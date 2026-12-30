#!/usr/bin/env python3
"""
Step 04: Production-Ready Reusable Pipeline for the Upcoming 10-Sample Canine MDCK scRNA-seq Study.
Designed specifically for:
  - Parental (n=1, evolutionary root & heterogeneity background pool)
  - Weak / Medium / Strong tumorigenicity groups (each = 1 derived subclone x 3 parallel freeze-thaw vials)

Implements:
  - Standardized Cell Ranger 10x MTX / 10x H5 / H5AD ingestion + CanFam3.1/CanFam4 dual-ID harmonization
  - Canine chrMT-aware QC + Scrublet doublet removal
  - Dual-Track Cell Cycle (Track A raw proliferation fractions; Track B cycle-regressed + G1-stratified)
  - Three-Layer Anti-Pseudoreplication Statistical Framework:
      Layer 1: Pseudobulk cross-vial stability (CV/ICC) + Weak->Medium->Strong monotonic ordinal trend (PyDESeq2)
      Layer 2: Parental (n=1) single-cell heterogeneity & kNN clonal-origin trace (Pre-existing vs De Novo)
      Layer 3: Orthogonal cross-validation against public canine MDCK multi-cohort consensus & freeze-thaw blacklist
  - 4-Dimensional Rare Subpopulation Scanner across all 10 samples (including Weak-group high-risk escapees).

Usage:
  python3 scripts/04_future_mdck_scrna_pipeline.py \
      --manifest templates/future_samples_manifest.csv \
      --config templates/pipeline_config.yaml \
      --outdir results/future_run
"""

import argparse
import json
import sys
import warnings
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import yaml
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from scipy import sparse, stats
from sklearn.ensemble import IsolationForest
from sklearn.neighbors import NearestNeighbors

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parent.parent


def _resolve_resource_path(path_str: str) -> Path:
    p = Path(path_str)
    return p if p.is_absolute() else (ROOT / p)


sys.path.insert(0, str(ROOT / "scripts"))
from utils_canine import (
    CanineAnnotationMapper,
    analyze_bimodality_and_tails,
    compute_gini_rare_genes,
    compute_ucell_rank_scores,
    fast_ols_regress_out,
    fast_scrublet_doublets,
)


def load_single_sample(row: pd.Series, mapper: CanineAnnotationMapper) -> ad.AnnData:
    """Load one sample from 10x_mtx, 10x_h5, or h5ad and harmonize canine gene IDs."""
    fmt = str(row["input_format"]).strip().lower()
    path = Path(str(row["input_path"]).strip())
    if fmt == "10x_mtx":
        adata = sc.read_10x_mtx(path, var_names="gene_ids", cache=False)
    elif fmt == "10x_h5":
        adata = sc.read_10x_h5(path)
        if "gene_ids" in adata.var.columns:
            adata.var_names = adata.var["gene_ids"].astype(str)
    elif fmt == "h5ad":
        adata = sc.read_h5ad(path)
    else:
        raise ValueError(f"Unsupported input_format '{fmt}' for sample {row['sample_id']}")

    adata.var_names_make_unique()
    adata.obs_names = [f"{row['sample_id']}_{bc}" for bc in adata.obs_names]
    adata.obs["sample_id"] = str(row["sample_id"])
    adata.obs["group"] = str(row["group"])
    adata.obs["replicate_vial"] = str(row["replicate_vial"])
    adata.obs["passage"] = str(row.get("passage", ""))
    rank_val = pd.to_numeric(row["tumorigenicity_rank"], errors="coerce")
    adata.obs["tumorigenicity_rank"] = float(rank_val) if pd.notna(rank_val) else np.nan
    return adata


def qc_and_concatenate(manifest: pd.DataFrame, cfg: dict, mapper: CanineAnnotationMapper) -> ad.AnnData:
    print("\n=== [Stage 1] Ingesting Samples, Canine chrMT QC & Scrublet Doublet Filtering ===")
    qc_cfg = cfg["qc"]
    adatas = []
    qc_rows = []
    for _, row in manifest.iterrows():
        ad_s = load_single_sample(row, mapper)
        raw_n = ad_s.n_obs
        gene_ids = ad_s.var["ensembl_gene_id"].values if "ensembl_gene_id" in ad_s.var.columns else ad_s.var_names.values
        ad_s.var["mt"] = mapper.is_mitochondrial_var(ad_s.var_names, gene_ids)
        sc.pp.calculate_qc_metrics(ad_s, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)

        # Adaptive MAD + hard threshold filtering
        mt_med = float(np.median(ad_s.obs["pct_counts_mt"]))
        mt_mad = float(np.median(np.abs(ad_s.obs["pct_counts_mt"] - mt_med)) * 1.4826)
        mt_cap = min(float(qc_cfg["max_mt_pct"]), max(8.0, mt_med + float(qc_cfg["mad_nmads"]) * mt_mad))
        cnt_cap = float(np.quantile(ad_s.obs["total_counts"], 0.995))

        keep = (
            (ad_s.obs["n_genes_by_counts"] >= int(qc_cfg["min_genes_per_cell"]))
            & (ad_s.obs["total_counts"] >= int(qc_cfg["min_counts_per_cell"]))
            & (ad_s.obs["total_counts"] <= cnt_cap)
            & (ad_s.obs["pct_counts_mt"] <= mt_cap)
        )
        ad_s = ad_s[keep].copy()

        n_dbl = 0
        if qc_cfg.get("run_scrublet", True) and ad_s.n_obs >= 150:
            try:
                dbl_scores, dbl_pred, _ = fast_scrublet_doublets(
                    ad_s.X,
                    expected_doublet_rate=float(qc_cfg["expected_doublet_rate"]),
                    random_state=int(cfg["random_seed"]),
                )
                ad_s.obs["doublet_score"] = dbl_scores
                ad_s.obs["predicted_doublet"] = dbl_pred
                n_dbl = int(dbl_pred.sum())
                ad_s = ad_s[~ad_s.obs["predicted_doublet"]].copy()
            except Exception as e:
                print(f"  [WARN] Scrublet skipped on {row['sample_id']}: {e}")

        qc_rows.append({
            "sample_id": row["sample_id"], "group": row["group"],
            "raw_cells": raw_n, "post_qc_cells": ad_s.n_obs, "removed_doublets": n_dbl,
            "median_umi": float(ad_s.obs["total_counts"].median()),
            "median_genes": float(ad_s.obs["n_genes_by_counts"].median()),
            "median_mt_pct": float(ad_s.obs["pct_counts_mt"].median()),
        })
        adatas.append(ad_s)

    adata = ad.concat(adatas, join="inner", merge="first")
    adata.obs_names_make_unique()
    sc.pp.filter_genes(adata, min_cells=int(qc_cfg["min_cells_per_gene"]))

    # Attach dual-ID canine-human annotations & canine coordinates
    var_ids = adata.var_names.astype(str)
    ens_ids = [v if v.startswith("ENSCAFG") else mapper.symbol_upper_to_ens.get(v.upper(), v) for v in var_ids]
    adata.var["ensembl_gene_id"] = ens_ids
    adata.var["canine_symbol"] = [mapper.ens_to_symbol.get(e, v) for e, v in zip(ens_ids, var_ids)]
    adata.var["human_ortholog"] = [mapper.ens_to_human.get(e, "") for e in ens_ids]
    ann_idx = mapper.ens_to_row
    adata.var["chromosome"] = pd.Series(ens_ids).map(ann_idx["chromosome"]).fillna("").values
    adata.var["start"] = pd.Series(ens_ids).map(ann_idx["start"]).values
    adata.var["end"] = pd.Series(ens_ids).map(ann_idx["end"]).values

    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    adata.raw = adata.copy()

    qc_df = pd.DataFrame(qc_rows)
    print(qc_df.to_string(index=False))
    return adata, qc_df


def run_dual_track_cc(adata: ad.AnnData, cfg: dict, mapper: CanineAnnotationMapper, curated: dict) -> pd.DataFrame:
    print("\n=== [Stage 2] Dual-Track Cell-Cycle Processing ===")
    s_genes = mapper.map_human_set_to_vars(curated["CellCycle_S"], adata.var_names, adata.var["ensembl_gene_id"])
    g2m_genes = mapper.map_human_set_to_vars(curated["CellCycle_G2M"], adata.var_names, adata.var["ensembl_gene_id"])
    if len(s_genes) >= 3 and len(g2m_genes) >= 3:
        sc.tl.score_genes_cell_cycle(adata, s_genes=s_genes, g2m_genes=g2m_genes)
    else:
        adata.obs["S_score"] = 0.0
        adata.obs["G2M_score"] = 0.0
        adata.obs["phase"] = "G1"

    # Track A proliferation proportions per sample & group
    cc_prop = (
        adata.obs.groupby(["group", "sample_id", "phase"], observed=True).size()
        .unstack(fill_value=0)
    )
    cc_prop = cc_prop.div(cc_prop.sum(axis=1), axis=0).reset_index()

    # Track A embedding
    n_hvg = min(2000, max(50, adata.n_vars))
    sc.pp.highly_variable_genes(adata, n_top_genes=n_hvg, flavor="seurat")
    ad_a = adata[:, adata.var["highly_variable"]].copy()
    sc.pp.scale(ad_a, max_value=10)
    n_pcs = min(25, ad_a.n_obs - 2, ad_a.n_vars - 2)
    sc.tl.pca(ad_a, n_comps=n_pcs, random_state=int(cfg["random_seed"]))
    sc.pp.neighbors(ad_a, n_neighbors=15, n_pcs=min(20, n_pcs), random_state=int(cfg["random_seed"]))
    sc.tl.umap(ad_a, random_state=int(cfg["random_seed"]))
    adata.obsm["X_umap_raw"] = ad_a.obsm["X_umap"].copy()

    # Track B embedding (cycle-regressed + non-CC HVGs)
    cc_set = set(s_genes) | set(g2m_genes)
    ad_b = adata[:, adata.var["highly_variable"] & (~adata.var_names.isin(cc_set))].copy()
    if ad_b.n_vars < 20:
        ad_b = adata[:, adata.var["highly_variable"]].copy()
    if cfg["cell_cycle"].get("run_dual_track", True) and adata.obs["S_score"].std() > 1e-6:
        fast_ols_regress_out(ad_b, ["S_score", "G2M_score"])
    sc.pp.scale(ad_b, max_value=10)
    n_pcs_b = min(25, ad_b.n_obs - 2, ad_b.n_vars - 2)
    sc.tl.pca(ad_b, n_comps=n_pcs_b, random_state=int(cfg["random_seed"]))
    sc.pp.neighbors(ad_b, n_neighbors=15, n_pcs=min(20, n_pcs_b), random_state=int(cfg["random_seed"]))
    sc.tl.umap(ad_b, random_state=int(cfg["random_seed"]))
    sc.tl.leiden(ad_b, resolution=1.5, key_added="leiden_ccreg_r1.5", random_state=int(cfg["random_seed"]), flavor="igraph", n_iterations=2)
    adata.obsm["X_pca_ccreg"] = ad_b.obsm["X_pca"].copy()
    adata.obsm["X_umap_ccreg"] = ad_b.obsm["X_umap"].copy()
    adata.obs["leiden_ccreg_r1.5"] = ad_b.obs["leiden_ccreg_r1.5"].values
    print(cc_prop.to_string(index=False))
    return cc_prop


def run_layer1_pseudobulk_monotonic(
    adata: ad.AnnData,
    cfg: dict,
    cell_subset_mask: Optional[np.ndarray] = None,
    label: str = "all_cells",
) -> pd.DataFrame:
    """
    Layer 1 Anti-Pseudoreplication:
      - Aggregates raw UMI counts per biological vial (Weak x3, Medium x3, Strong x3)
      - Fits PyDESeq2 ordinal trend (~ tumorigenicity_rank)
      - Computes within-group replicate CV & ICC (between-group / total variance)
      - Enforces strict monotonicity (Weak < Medium < Strong or >) & non-overlapping Strong vs Weak intervals
      - Flags non-monotonic clonal-drift genes (e.g., aberrant only in Medium) for transparent exclusion!
    """
    print(f"\n=== [Layer 1: Pseudobulk Monotonic & Replicate Stability ({label})] ===")
    l1_cfg = cfg["layer1_pseudobulk_monotonic"]
    mask = np.isfinite(adata.obs["tumorigenicity_rank"].values)
    if cell_subset_mask is not None:
        mask = mask & cell_subset_mask
    sub = adata[mask].copy()

    samples = sorted(sub.obs["sample_id"].unique())
    pb_dict = {}
    meta_rows = []
    X_cnt = sub.layers["counts"]
    for sid in samples:
        sm = (sub.obs["sample_id"] == sid).values
        s_vec = np.asarray(X_cnt[sm].sum(axis=0)).ravel()
        pb_dict[sid] = np.round(s_vec).astype(int)
        grp = sub.obs.loc[sm, "group"].iloc[0]
        rnk = float(sub.obs.loc[sm, "tumorigenicity_rank"].iloc[0])
        meta_rows.append({"sample_id": sid, "group": grp, "tumorigenicity_rank": rnk, "n_cells": int(sm.sum())})

    pb_counts = pd.DataFrame(pb_dict, index=sub.var_names)  # genes x samples
    pb_meta = pd.DataFrame(meta_rows).set_index("sample_id")
    print("  Pseudobulk sample table:", pb_meta.to_dict("index"))

    # Filter lowly expressed genes
    keep_g = (pb_counts >= int(l1_cfg["min_pseudobulk_counts"])).sum(axis=1) >= min(int(l1_cfg["min_samples_expressed"]), pb_counts.shape[1])
    pb_f = pb_counts.loc[keep_g]
    print(f"  Expressed genes entering PyDESeq2: {pb_f.shape[0]:,} / {pb_counts.shape[0]:,}")

    # Log2(CPM+1) for CV, ICC, Spearman, and monotonicity
    lib = pb_f.sum(axis=0)
    lcpm = np.log2(pb_f.div(np.maximum(lib, 1), axis=1) * 1e6 + 1.0)

    # PyDESeq2 ordinal model (~ tumorigenicity_rank)
    dds = DeseqDataSet(
        counts=pb_f.T,
        metadata=pb_meta[["tumorigenicity_rank"]],
        design="~tumorigenicity_rank",
        refit_cooks=False,
        quiet=True,
    )
    dds.deseq2()
    stat = DeseqStats(dds, contrast=np.array([0.0, 1.0]), cooks_filter=False, quiet=True)
    stat.summary()
    res = stat.results_df.copy()
    res.index.name = "var_name"
    res["padj"] = res["padj"].fillna(1.0)

    # Compute group means, non-overlapping bounds, within-group CV, ICC, and Spearman rho
    ranks_unique = sorted(pb_meta["tumorigenicity_rank"].unique())
    assert len(ranks_unique) == 3, f"Expected 3 tumorigenicity ranks (0,1,2), got {ranks_unique}"
    r0_cols = pb_meta.index[pb_meta["tumorigenicity_rank"] == ranks_unique[0]]
    r1_cols = pb_meta.index[pb_meta["tumorigenicity_rank"] == ranks_unique[1]]
    r2_cols = pb_meta.index[pb_meta["tumorigenicity_rank"] == ranks_unique[2]]

    m0 = lcpm[r0_cols].mean(axis=1)
    m1 = lcpm[r1_cols].mean(axis=1)
    m2 = lcpm[r2_cols].mean(axis=1)

    cv0 = lcpm[r0_cols].std(axis=1, ddof=1) / (m0 + 0.5)
    cv1 = lcpm[r1_cols].std(axis=1, ddof=1) / (m1 + 0.5)
    cv2 = lcpm[r2_cols].std(axis=1, ddof=1) / (m2 + 0.5)
    max_cv = pd.concat([cv0, cv1, cv2], axis=1).max(axis=1)
    med_cv = pd.concat([cv0, cv1, cv2], axis=1).median(axis=1)

    # ICC-like variance partition: between-group variance / total variance across the 9 vials
    v_within = (lcpm[r0_cols].var(axis=1, ddof=1) + lcpm[r1_cols].var(axis=1, ddof=1) + lcpm[r2_cols].var(axis=1, ddof=1)) / 3.0
    v_total = lcpm.var(axis=1, ddof=1) + 1e-8
    icc_proxy = np.clip(1.0 - (v_within / v_total), 0.0, 1.0)

    # Non-overlapping Strong vs Weak intervals across the 3 parallel freeze-thaw vials
    non_overlap_up = lcpm[r2_cols].min(axis=1) > lcpm[r0_cols].max(axis=1)
    non_overlap_dn = lcpm[r2_cols].max(axis=1) < lcpm[r0_cols].min(axis=1)

    strict_mono_up = (m0 < m1) & (m1 < m2)
    strict_mono_dn = (m0 > m1) & (m1 > m2)

    # Spearman rho across the 9 vials
    rank_vec = pb_meta["tumorigenicity_rank"].values
    mat_arr = lcpm.to_numpy()
    rhos = np.array([stats.spearmanr(mat_arr[i], rank_vec)[0] for i in range(len(mat_arr))])
    rhos = np.where(np.isfinite(rhos), rhos, 0.0)

    # Detect non-monotonic Medium-only clonal drift (e.g., Medium deviates sharply from BOTH Weak & Strong)
    mid_dev = np.abs(m1 - 0.5 * (m0 + m2))
    span_sw = np.abs(m2 - m0) + 0.1
    is_clonal_drift_artifact = (mid_dev > 1.2 * span_sw) & (~(strict_mono_up | strict_mono_dn))

    res["mean_lcpm_Weak"] = m0
    res["mean_lcpm_Medium"] = m1
    res["mean_lcpm_Strong"] = m2
    res["spearman_rho"] = rhos
    res["within_group_cv_med"] = med_cv
    res["within_group_cv_max"] = max_cv
    res["icc_stability"] = icc_proxy
    res["strict_monotonic"] = strict_mono_up | strict_mono_dn
    res["non_overlapping_S_vs_W"] = non_overlap_up | non_overlap_dn
    res["clonal_drift_artifact_flag"] = is_clonal_drift_artifact

    # Layer-1 Pass Criterion
    pass_l1 = (
        (res["padj"] < float(l1_cfg["fdr_threshold"]))
        & (res["log2FoldChange"].abs() >= float(l1_cfg["min_abs_log2fc_per_tier"]))
        & (res["spearman_rho"].abs() >= float(l1_cfg["min_abs_spearman_rho"]))
        & (res["within_group_cv_max"] <= float(l1_cfg["max_within_group_cv"]))
        & (~res["clonal_drift_artifact_flag"])
    )
    if l1_cfg.get("require_strict_monotonic_means", True):
        pass_l1 = pass_l1 & res["strict_monotonic"]
    if l1_cfg.get("require_non_overlapping_strong_vs_weak", True):
        pass_l1 = pass_l1 & res["non_overlapping_S_vs_W"]

    res["layer1_pass"] = pass_l1
    res["layer1_direction"] = np.where(
        pass_l1 & (res["log2FoldChange"] > 0), "Strong_Up",
        np.where(pass_l1 & (res["log2FoldChange"] < 0), "Weak_Up", "Filtered")
    )

    # Attach dual-ID metadata
    for col in ["ensembl_gene_id", "canine_symbol", "human_ortholog"]:
        if col in adata.var.columns:
            res[col] = adata.var.loc[res.index, col].values

    print(f"  Layer 1 PASS ({label}): Strong_Up={(res['layer1_direction']=='Strong_Up').sum():,}, "
          f"Weak_Up={(res['layer1_direction']=='Weak_Up').sum():,}; "
          f"Flagged clonal-drift non-monotonic artifacts={int(is_clonal_drift_artifact.sum()):,}")
    return res.reset_index()


def run_layer2_parental_heterogeneity_trace(
    adata: ad.AnnData,
    l1_df: pd.DataFrame,
    cfg: dict,
) -> Tuple[pd.DataFrame, pd.DataFrame, dict]:
    """
    Layer 2 Anti-Pseudoreplication:
      - Evaluates whether Layer-1 Strong/Weak markers already show heterogeneity / bimodality / tail skewness
        inside the Parental (n=1) single-cell pool (Darwinian selection of pre-existing subpopulations
        vs. post-subcloning de novo drift).
      - Projects every Parental cell onto the Weak/Medium/Strong transcriptional space via kNN in cycle-regressed PCA.
    """
    print("\n=== [Layer 2: Parental (n=1) Pre-existing Heterogeneity & Clonal-Origin Trace] ===")
    l2_cfg = cfg["layer2_parental_trace"]
    p_grp = str(l2_cfg["parental_group_name"])
    p_mask = (adata.obs["group"] == p_grp).values
    if p_mask.sum() < 20:
        print("  [WARN] Parental group has <20 cells; skipping Layer 2 trace.")
        return l1_df, pd.DataFrame(), {}

    ad_p = adata[p_mask].copy()
    X_p = ad_p.X.toarray() if sparse.issparse(ad_p.X) else np.asarray(ad_p.X)
    var_to_idx = {v: i for i, v in enumerate(ad_p.var_names)}

    # Gene-level heterogeneity audit in Parental cells for Layer-1 pass genes
    l1_df = l1_df.copy()
    l1_df["parental_mean_log1p"] = np.nan
    l1_df["parental_cv"] = np.nan
    l1_df["parental_pct_expressed"] = np.nan
    l1_df["parental_origin_class"] = "Not_Evaluated"

    # Background CV reference across all expressed genes in Parental
    p_means = X_p.mean(axis=0)
    p_stds = X_p.std(axis=0)
    p_cvs = p_stds / (p_means + 0.05)
    p_cv_med = float(np.median(p_cvs[p_means > 0.05])) if np.any(p_means > 0.05) else 1.0

    for idx_r, row in l1_df[l1_df["layer1_pass"]].iterrows():
        vn = row["var_name"]
        if vn not in var_to_idx:
            continue
        vec = X_p[:, var_to_idx[vn]]
        m = float(vec.mean())
        sd = float(vec.std())
        cv = sd / (m + 0.05)
        pct = float((vec > 0).mean())
        l1_df.loc[idx_r, "parental_mean_log1p"] = m
        l1_df.loc[idx_r, "parental_cv"] = cv
        l1_df.loc[idx_r, "parental_pct_expressed"] = pct
        # Heuristic: high dispersion or rare-fraction expression in Parental supports pre-existing subpopulation heterogeneity
        if (pct >= 0.02 and pct <= 0.85 and cv >= p_cv_med) or (cv >= 1.25 * p_cv_med):
            l1_df.loc[idx_r, "parental_origin_class"] = "Preexisting_Heterogeneity_in_Parental"
        else:
            l1_df.loc[idx_r, "parental_origin_class"] = "Uniform_in_Parental_Possible_PostSubclone_Shift"

    # Module-level UCell score inside Parental cells using Layer-1 Strong_Up and Weak_Up sets
    strong_genes = l1_df[l1_df["layer1_direction"] == "Strong_Up"].sort_values("log2FoldChange", ascending=False)["var_name"].head(60).tolist()
    weak_genes = l1_df[l1_df["layer1_direction"] == "Weak_Up"].sort_values("log2FoldChange", ascending=True)["var_name"].head(60).tolist()

    mod_stats = {}
    if strong_genes and weak_genes:
        uc = compute_ucell_rank_scores(
            adata.layers["counts"],
            adata.var_names,
            {"Layer1_Strong_Sig": strong_genes, "Layer1_Weak_Sig": weak_genes},
            max_rank=1500,
        )
        adata.obs["ucell_Layer1_Strong"] = uc["Layer1_Strong_Sig"].values
        adata.obs["ucell_Layer1_Weak"] = uc["Layer1_Weak_Sig"].values
        adata.obs["ucell_Layer1_TumorIndex"] = uc["Layer1_Strong_Sig"].values - uc["Layer1_Weak_Sig"].values
        mod_stats = analyze_bimodality_and_tails(
            adata.obs.loc[p_mask, "ucell_Layer1_TumorIndex"].values,
            high_q=float(l2_cfg["tail_quantile_high"]),
            low_q=float(l2_cfg["tail_quantile_low"]),
        )
        print(f"  Parental Layer1_TumorIndex bimodality: Dip p={mod_stats['dip_pval']:.3g}, "
              f"GMM deltaBIC={mod_stats['gmm_delta_bic']:.1f}, Cohen's d={mod_stats['gmm_cohens_d']:.2f}")

    # kNN transcriptional mapping of Parental cells onto Weak / Medium / Strong reference space
    ref_mask = np.isfinite(adata.obs["tumorigenicity_rank"].values)
    X_ref = adata.obsm["X_pca_ccreg"][ref_mask, :20]
    y_ref = adata.obs.loc[ref_mask, "group"].values
    X_par = adata.obsm["X_pca_ccreg"][p_mask, :20]

    k = min(int(l2_cfg["knn_neighbors"]), len(X_ref) - 1)
    nn = NearestNeighbors(n_neighbors=k, metric="cosine").fit(X_ref)
    _, idxs = nn.kneighbors(X_par)
    mapped_groups = []
    mapped_conf = []
    for nbrs in idxs:
        lbls, cnts = np.unique(y_ref[nbrs], return_counts=True)
        best_i = int(np.argmax(cnts))
        mapped_groups.append(lbls[best_i])
        mapped_conf.append(float(cnts[best_i] / k))
    adata.obs["parental_knn_mapped_group"] = ""
    adata.obs.loc[p_mask, "parental_knn_mapped_group"] = mapped_groups
    adata.obs["parental_knn_confidence"] = np.nan
    adata.obs.loc[p_mask, "parental_knn_confidence"] = mapped_conf

    proj_df = pd.Series(mapped_groups).value_counts().rename_axis("mapped_subclone_group").reset_index(name="n_parental_cells")
    proj_df["pct_parental"] = proj_df["n_parental_cells"] / len(mapped_groups) * 100.0
    print("  Parental single-cell kNN transcriptional affinity:")
    print(proj_df.to_string(index=False))
    return l1_df, proj_df, mod_stats


def run_layer3_orthogonal_and_rare_scanner(
    adata: ad.AnnData,
    l1_l2_df: pd.DataFrame,
    cfg: dict,
    mapper: CanineAnnotationMapper,
    curated: dict,
    outdir: Path,
):
    """
    Layer 3: Orthogonal cross-validation with Pilot Multi-Cohort Consensus + Freeze-Thaw Blacklist + Surfaceome,
    followed by 4-Dimensional Rare Subpopulation Scanning across all 10 samples.
    """
    print("\n=== [Layer 3: Orthogonal Consensus Integration & 4D Rare-Cell Scanner Across All Samples] ===")
    res_cfg = cfg["resources"]
    surf = pd.read_csv(_resolve_resource_path(res_cfg["human_surfaceome_tsv"]), sep="\t")
    surf_map = surf.set_index("human_symbol").to_dict("index")

    pilot_cons_path = _resolve_resource_path(res_cfg["pilot_consensus_csv"])
    ft_bl_path = _resolve_resource_path(res_cfg["freeze_thaw_blacklist_csv"])
    pilot_cons = pd.read_csv(pilot_cons_path) if pilot_cons_path.exists() else pd.DataFrame()
    ft_bl = pd.read_csv(ft_bl_path) if ft_bl_path.exists() else pd.DataFrame()

    ft_ens = set(ft_bl["ensembl_gene_id"].dropna().astype(str)) if len(ft_bl) else set()
    ft_hum = set(ft_bl["human_ortholog"].dropna().astype(str).str.upper()) if len(ft_bl) else set()
    cc_genes = (
        set(curated["CellCycle_S"])
        | set(curated["CellCycle_G2M"])
        | set(curated.get("HALLMARK_E2F_Targets", []))
        | set(curated.get("HALLMARK_G2_M_Checkpoint", []))
    )

    df = l1_l2_df.copy()
    df["human_ortholog_u"] = df["human_ortholog"].fillna("").astype(str).str.upper()
    df["is_cell_cycle"] = df["human_ortholog_u"].isin(cc_genes)
    df["is_freeze_thaw_sensitive"] = df["ensembl_gene_id"].isin(ft_ens) | df["human_ortholog_u"].isin(ft_hum)
    df["is_surfaceome"] = df["human_ortholog_u"].isin(surf_map)
    df["facs_priority"] = df["human_ortholog_u"].map(lambda h: surf_map[h]["facs_priority"] if h in surf_map else "")

    if len(pilot_cons):
        pc_sub = pilot_cons[["human_ortholog", "direction", "concordant_cohorts", "meta_signed_score"]].copy()
        pc_sub["human_ortholog_u"] = pc_sub["human_ortholog"].fillna("").astype(str).str.upper()
        pc_sub = pc_sub[pc_sub["human_ortholog_u"] != ""].sort_values("concordant_cohorts", ascending=False).drop_duplicates("human_ortholog_u")
        pc_sub = pc_sub.rename(columns={
            "direction": "pilot_external_direction",
            "concordant_cohorts": "pilot_external_cohorts",
            "meta_signed_score": "pilot_meta_score",
        })
        df = df.merge(pc_sub[["human_ortholog_u", "pilot_external_direction", "pilot_external_cohorts", "pilot_meta_score"]], on="human_ortholog_u", how="left")
    else:
        df["pilot_external_direction"] = "Unknown"
        df["pilot_external_cohorts"] = 0
        df["pilot_meta_score"] = np.nan

    concordant_ext = (
        ((df["layer1_direction"] == "Strong_Up") & (df["pilot_external_direction"].isin(["High_Tumorigenic", "High_Candidate_Mixed"])))
        | ((df["layer1_direction"] == "Weak_Up") & (df["pilot_external_direction"].isin(["Low_Tumorigenic_Epithelial", "Low_Candidate_Mixed"])))
    )
    df["external_concordant"] = concordant_ext

    # Final Anti-Pseudoreplication Confidence Stratification
    df["confidence_tier"] = np.where(
        df["layer1_pass"] & (~df["is_freeze_thaw_sensitive"]) & (~df["is_cell_cycle"]) & df["external_concordant"],
        "Tier_A_HighConfidence_CrossValidated",
        np.where(
            df["layer1_pass"] & (~df["is_freeze_thaw_sensitive"]) & (~df["is_cell_cycle"]),
            "Tier_B_LineSpecific_Monotonic_Stable",
            np.where(df["layer1_pass"], "Tier_C_CycleOrStressLinked", "Filtered"),
        ),
    )

    df.to_csv(outdir / "three_layer_biomarker_results.csv", index=False)
    print("  Final Confidence Tier Counts:", df["confidence_tier"].value_counts().to_dict())

    # --- 4D Rare Subpopulation Scan Per Sample ---
    # Use Layer1_TumorIndex (if available) or fallback to pilot consensus UCell score
    score_col = "ucell_Layer1_TumorIndex" if "ucell_Layer1_TumorIndex" in adata.obs.columns else None
    if score_col is None:
        hi_v = mapper.map_human_set_to_vars(curated["MDCK_Partial_Hybrid_EMT"] + curated["MDCK_Full_Mesenchymal_EMT"], adata.var_names, adata.var["ensembl_gene_id"])
        lo_v = mapper.map_human_set_to_vars(curated["MDCK_Epithelial_Polarity_TJ"], adata.var_names, adata.var["ensembl_gene_id"])
        uc = compute_ucell_rank_scores(adata.layers["counts"], adata.var_names, {"Hi": hi_v, "Lo": lo_v}, max_rank=1500)
        adata.obs["ucell_Layer1_TumorIndex"] = uc["Hi"].values - uc["Lo"].values
        score_col = "ucell_Layer1_TumorIndex"

    # Compute Strong-like threshold from Strong group 15th percentile (or Weak 97th percentile if Strong missing)
    strong_mask = adata.obs["group"] == "Strong"
    weak_mask = adata.obs["group"] == "Weak"
    if strong_mask.sum() >= 20 and weak_mask.sum() >= 20:
        s_med = float(adata.obs.loc[strong_mask, score_col].median())
        w_med = float(adata.obs.loc[weak_mask, score_col].median())
        # Decision boundary for "Strong-like high-risk escapee" = midpoint + 0.25*(Strong_med - Weak_med), bounded by Weak 95th pct
        hi_thresh = max(0.5 * (s_med + w_med), float(np.quantile(adata.obs.loc[weak_mask, score_col], 0.95)))
        lo_thresh = min(0.5 * (s_med + w_med), float(np.quantile(adata.obs.loc[strong_mask, score_col], 0.05)))
    else:
        hi_thresh = float(np.quantile(adata.obs[score_col], 0.97))
        lo_thresh = float(np.quantile(adata.obs[score_col], 0.03))

    adata.obs["rare_strong_like_escapee"] = adata.obs[score_col] >= hi_thresh
    adata.obs["rare_weak_like_revertant"] = adata.obs[score_col] <= lo_thresh

    # Unsupervised IsolationForest rareness on top Gini genes
    X_cp10k = adata.layers["counts"].copy().astype(np.float32)
    rs = np.asarray(X_cp10k.sum(axis=1)).ravel()
    X_cp10k = sparse.diags(1e4 / np.maximum(rs, 1.0)) @ X_cp10k
    gini_df = compute_gini_rare_genes(X_cp10k, adata.var_names, min_cells=5, max_frac=0.25)
    top_g = gini_df[gini_df["gini_norm"].notna()].head(min(100, len(gini_df)))["gene"].tolist()
    if len(top_g) >= 10:
        Xg = adata[:, top_g].X
        if sparse.issparse(Xg):
            Xg = Xg.toarray()
        Xgz = (Xg - Xg.mean(axis=0)) / (Xg.std(axis=0) + 1e-6)
        iso = IsolationForest(n_estimators=150, contamination=float(cfg["rare_subpopulations"]["isolation_forest_contamination"]), random_state=int(cfg["random_seed"]))
        adata.obs["dim2_iforest_rare"] = iso.fit_predict(Xgz) == -1
    else:
        adata.obs["dim2_iforest_rare"] = False

    # Per-sample rare subpopulation summary
    rare_rows = []
    for (grp, sid), df_s in adata.obs.groupby(["group", "sample_id"], observed=True):
        rare_rows.append({
            "group": grp,
            "sample_id": sid,
            "n_cells": len(df_s),
            "median_tumor_index": float(df_s[score_col].median()),
            "pct_strong_like_cells": float(df_s["rare_strong_like_escapee"].mean() * 100),
            "n_strong_like_cells": int(df_s["rare_strong_like_escapee"].sum()),
            "pct_weak_like_cells": float(df_s["rare_weak_like_revertant"].mean() * 100),
            "n_weak_like_cells": int(df_s["rare_weak_like_revertant"].sum()),
            "pct_unsup_rare_cells": float(df_s["dim2_iforest_rare"].mean() * 100),
        })
    rare_sum = pd.DataFrame(rare_rows)
    rare_sum.to_csv(outdir / "rare_subpop_summary_by_sample.csv", index=False)
    print("\n  Per-Sample Rare Subpopulation Summary:")
    print(rare_sum.to_string(index=False))
    return df, rare_sum


def run_pipeline(manifest_path: Path, config_path: Path, outdir: Path):
    outdir.mkdir(parents=True, exist_ok=True)
    with open(config_path) as f:
        cfg = yaml.safe_load(f)
    manifest = pd.read_csv(manifest_path)
    mapper = CanineAnnotationMapper(_resolve_resource_path(cfg["resources"]["canine_annotation_tsv"]))
    with open(_resolve_resource_path(cfg["resources"]["curated_gene_sets_json"])) as f:
        curated = json.load(f)

    adata, qc_df = qc_and_concatenate(manifest, cfg, mapper)
    qc_df.to_csv(outdir / "sample_qc_summary.csv", index=False)

    cc_prop = run_dual_track_cc(adata, cfg, mapper, curated)
    cc_prop.to_csv(outdir / "cell_cycle_proportions.csv", index=False)

    # Layer 1 on ALL cells and on G1-only cells (Dual-Track!)
    l1_all = run_layer1_pseudobulk_monotonic(adata, cfg, cell_subset_mask=None, label="all_cells")
    l1_all.to_csv(outdir / "layer1_pseudobulk_all_cells.csv", index=False)

    g1_mask = (adata.obs["phase"] == cfg["cell_cycle"].get("g1_phase_label", "G1")).values
    if g1_mask.sum() >= 90 and adata.obs.loc[g1_mask, "sample_id"].nunique() >= 9:
        l1_g1 = run_layer1_pseudobulk_monotonic(adata, cfg, cell_subset_mask=g1_mask, label="G1_only")
        l1_g1.to_csv(outdir / "layer1_pseudobulk_G1_only.csv", index=False)
        g1_pass_set = set(l1_g1.loc[l1_g1["layer1_pass"], "var_name"])
        l1_all["confirmed_in_G1_only"] = l1_all["var_name"].isin(g1_pass_set)
    else:
        l1_all["confirmed_in_G1_only"] = False

    # Layer 2: Parental heterogeneity & kNN trace
    l1_l2, proj_df, mod_stats = run_layer2_parental_heterogeneity_trace(adata, l1_all, cfg)
    if len(proj_df):
        proj_df.to_csv(outdir / "layer2_parental_knn_projection.csv", index=False)
    with open(outdir / "layer2_parental_bimodality.json", "w") as f:
        json.dump(mod_stats, f, indent=2)

    # Layer 3 + 4D Rare Scanner
    final_df, rare_sum = run_layer3_orthogonal_and_rare_scanner(adata, l1_l2, cfg, mapper, curated, outdir)
    adata.write_h5ad(outdir / "analyzed_10sample_mdck.h5ad")
    print(f"\n=== Reusable 10-Sample MDCK Pipeline COMPLETE -> {outdir} ===")
    return final_df, rare_sum, proj_df


def main():
    parser = argparse.ArgumentParser(description="Reusable 10-sample Canine MDCK Tumorigenicity scRNA-seq Pipeline")
    parser.add_argument("--manifest", type=Path, required=True, help="CSV manifest of samples (Parental + Weak/Medium/Strong)")
    parser.add_argument("--config", type=Path, required=True, help="YAML configuration file")
    parser.add_argument("--outdir", type=Path, required=True, help="Output directory")
    args = parser.parse_args()
    run_pipeline(args.manifest, args.config, args.outdir)


if __name__ == "__main__":
    main()
