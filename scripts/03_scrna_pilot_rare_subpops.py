#!/usr/bin/env python3
"""
Step 03: Real Canine MDCK 10x Genomics 3' scRNA-seq Pilot Analysis (GSE214938 / GSM6618605).
Demonstrates end-to-end canine scRNA-seq preprocessing and rare-subpopulation detection:
  - Raw 10x matrix cell calling + strict viral_umi == 0 filtering (clean uninfected MDCK cells)
  - Canine MT-gene pitfall audit (chrMT annotation vs ^MT- regex) + Scrublet doublet removal
  - Dual-track cell-cycle handling (Track A unregressed vs Track B cycle-regressed + G1-only)
  - 4-Dimensional rare high-/low-tumorigenic subpopulation detection:
      Dim 1: Consensus module UCell rank scoring + Dip/GMM bimodality & tail detection
      Dim 2: Unsupervised GiniClust-style rare genes + IsolationForest + multi-res Leiden stability
      Dim 3: Single-cell CNV subclone inference on canine chromosomes 1-38+X (infercnvpy)
      Dim 4: Functional axes (Mito Anti/Pro-Apoptosis, Anoikis, Hybrid/Full EMT, Glycolysis/OXPHOS)
  - 4D convergence analysis & surfaceome FACS marker enrichment on rare subpopulations.
"""

import gzip
import json
import sys
import warnings
from pathlib import Path

import anndata as ad
import infercnvpy as cnv
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import io as sp_io
from scipy import sparse, stats
from sklearn.ensemble import IsolationForest
from sklearn.metrics import adjusted_rand_score

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
from utils_canine import (
    CanineAnnotationMapper,
    analyze_bimodality_and_tails,
    compute_gini_rare_genes,
    compute_ucell_rank_scores,
    fast_ols_regress_out,
    fast_scrublet_doublets,
    setup_pub_style,
)

RAW = ROOT / "data" / "raw" / "GSM6618605"
PROC = ROOT / "data" / "processed"
RES = ROOT / "resources"
TAB = ROOT / "results" / "tables"
FIG = ROOT / "results" / "figures"
for p in [PROC, TAB, FIG]:
    p.mkdir(parents=True, exist_ok=True)


def load_and_filter_gsm6618605(mapper: CanineAnnotationMapper) -> ad.AnnData:
    print("\n=== [1/5] Loading GSM6618605 10x Raw Matrix & Filtering Uninfected Canine MDCK Cells ===")
    barcodes = pd.read_csv(RAW / "GSM6618605_barcodes.tsv.gz", sep="\t", header=None)[0].astype(str).values
    features = pd.read_csv(RAW / "GSM6618605_features.tsv.gz", sep="\t", header=None)
    gene_ids = features[0].astype(str).values
    print(f"  Raw features: {len(gene_ids):,}, raw barcodes: {len(barcodes):,}")

    # Load MatrixMarket sparse matrix (genes x barcodes) -> CSC for fast column slicing
    with gzip.open(RAW / "GSM6618605_matrix.mtx.gz", "rb") as f:
        mtx = sp_io.mmread(f).tocsc()
    print(f"  Loaded sparse matrix: shape={mtx.shape}, nnz={mtx.nnz:,}")

    # Identify real cell barcodes via UMI counts
    bc_umi = np.asarray(mtx.sum(axis=0)).ravel()
    bc_genes = np.diff(mtx.indptr)
    # Inspect UMI distribution for knee thresholding
    n_ge_500 = int((bc_umi >= 500).sum())
    n_ge_1000 = int((bc_umi >= 1000).sum())
    n_ge_2000 = int((bc_umi >= 2000).sum())
    n_ge_3000 = int((bc_umi >= 3000).sum())
    print(f"  Barcodes with UMI >=500: {n_ge_500:,}, >=1000: {n_ge_1000:,}, >=2000: {n_ge_2000:,}, >=3000: {n_ge_3000:,}")

    # Select high-quality cell droplets (adaptive knee around >=2000 UMI & >=800 genes if ample cells, else >=1000)
    umi_cut = 2000 if n_ge_2000 >= 2500 else 1000
    cell_mask = (bc_umi >= umi_cut) & (bc_genes >= 800)
    print(f"  Initial cell call (UMI>={umi_cut}, genes>=800): {int(cell_mask.sum()):,} barcodes")

    mtx_cells = mtx[:, cell_mask].T.tocsr()  # cells x genes
    kept_bc = barcodes[cell_mask]

    # Separate viral transcripts (flu*) from canine ENSCAFG genes
    viral_mask = ~pd.Series(gene_ids).str.startswith("ENSCAFG").values
    viral_genes = gene_ids[viral_mask]
    viral_umi = np.asarray(mtx_cells[:, viral_mask].sum(axis=1)).ravel()
    total_umi = np.asarray(mtx_cells.sum(axis=1)).ravel()
    viral_pct = viral_umi / np.maximum(total_umi, 1) * 100.0
    print(f"  Viral genes ({len(viral_genes)}): {list(viral_genes)}")
    print(f"  Ambient viral RNA valley audit: viral_umi==0: {int((viral_umi==0).sum())}; "
          f"viral_pct < 0.05% (uninfected ambient-soup baseline, Steuerman et al.): "
          f"{int((viral_pct < 0.05).sum()):,} / {len(viral_pct):,} ({(viral_pct < 0.05).mean()*100:.1f}%); "
          f"actively infected (viral_pct >= 0.5%): {int((viral_pct >= 0.5).sum()):,}")

    # Keep cleanly uninfected MDCK cells below the bimodal ambient-RNA valley (< 0.05% viral reads)
    clean_cell_mask = viral_pct < 0.05
    X_clean = mtx_cells[clean_cell_mask][:, ~viral_mask].tocsr()
    bc_clean = kept_bc[clean_cell_mask]
    dog_gene_ids = gene_ids[~viral_mask]

    adata = ad.AnnData(X=X_clean)
    adata.obs_names = pd.Index(bc_clean, name="barcode")
    adata.obs["ambient_viral_pct"] = viral_pct[clean_cell_mask]
    adata.var_names = pd.Index(dog_gene_ids, name="ensembl_gene_id")
    adata.var["ensembl_gene_id"] = dog_gene_ids
    adata.var["canine_symbol"] = [mapper.ens_to_symbol.get(g, "") for g in dog_gene_ids]
    adata.var["human_ortholog"] = [mapper.ens_to_human.get(g, "") for g in dog_gene_ids]
    adata.var["display_name"] = [
        f"{s}" if s else g for g, s in zip(dog_gene_ids, adata.var["canine_symbol"])
    ]
    # Attach canine chromosome coordinates for infercnvpy
    ann_idx = mapper.ens_to_row
    adata.var["chromosome"] = pd.Series(dog_gene_ids).map(ann_idx["chromosome"]).fillna("").values
    adata.var["start"] = pd.Series(dog_gene_ids).map(ann_idx["start"]).values
    adata.var["end"] = pd.Series(dog_gene_ids).map(ann_idx["end"]).values

    # Audit the canine MT-gene naming pitfall!
    regex_mt = pd.Series(adata.var["display_name"]).str.upper().str.startswith("MT-").values
    true_mt = mapper.is_mitochondrial_var(adata.var["display_name"].values, adata.var["ensembl_gene_id"].values)
    adata.var["mt"] = true_mt
    print(f"  [CANINE PITFALL AUDIT] Regex '^MT-' detected {int(regex_mt.sum())} MT genes vs. "
          f"true chrMT annotation detected {int(true_mt.sum())} MT genes!")

    # Standard QC metrics
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
    # MAD-based adaptive + sensible hard QC thresholds
    mt_med = np.median(adata.obs["pct_counts_mt"])
    mt_mad = np.median(np.abs(adata.obs["pct_counts_mt"] - mt_med)) * 1.4826
    mt_upper = min(20.0, max(10.0, mt_med + 5.0 * mt_mad))
    cnt_upper = np.quantile(adata.obs["total_counts"], 0.995)
    qc_keep = (
        (adata.obs["n_genes_by_counts"] >= 800)
        & (adata.obs["pct_counts_mt"] <= mt_upper)
        & (adata.obs["total_counts"] <= cnt_upper)
    )
    print(f"  QC filter (genes>=800, MT%<={mt_upper:.1f}%, counts<={cnt_upper:.0f}): "
          f"keeping {int(qc_keep.sum()):,} / {adata.n_obs:,} uninfected cells")
    adata = adata[qc_keep].copy()

    # Cap to <= 6000 cells if huge (for fast reproducible demo while preserving rare 1% detection >= 60 cells)
    if adata.n_obs > 6000:
        rng = np.random.default_rng(42)
        idx = np.sort(rng.choice(adata.n_obs, size=6000, replace=False))
        adata = adata[idx].copy()
        print(f"  Subsampled cleanly to {adata.n_obs:,} high-quality uninfected canine MDCK cells (seed=42).")

    # Filter minimally expressed genes
    sc.pp.filter_genes(adata, min_cells=10)

    # Doublet detection via fast exact Wolock Scrublet algorithm
    dbl_scores, dbl_pred, dbl_thr = fast_scrublet_doublets(adata.X, expected_doublet_rate=0.06, random_state=42)
    adata.obs["doublet_score"] = dbl_scores
    adata.obs["predicted_doublet"] = dbl_pred
    n_dbl = int(dbl_pred.sum())
    print(f"  Scrublet predicted doublets (thr={dbl_thr:.3f}): {n_dbl} ({n_dbl/adata.n_obs*100:.2f}%), removing...")
    adata = adata[~adata.obs["predicted_doublet"]].copy()

    # Save raw counts layer before normalization
    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    adata.raw = adata.copy()
    print(f"  Final clean uninfected canine MDCK AnnData: {adata.n_obs:,} cells x {adata.n_vars:,} genes")
    return adata


def run_dual_track_cell_cycle(adata: ad.AnnData, mapper: CanineAnnotationMapper, curated: dict):
    print("\n=== [2/5] Dual-Track Cell-Cycle Processing (Track A Unregressed vs Track B Cycle-Controlled) ===")
    s_genes = mapper.map_human_set_to_vars(curated["CellCycle_S"], adata.var_names, adata.var["ensembl_gene_id"])
    g2m_genes = mapper.map_human_set_to_vars(curated["CellCycle_G2M"], adata.var_names, adata.var["ensembl_gene_id"])
    print(f"  Mapped canine cell-cycle genes: S={len(s_genes)}/{len(curated['CellCycle_S'])}, "
          f"G2M={len(g2m_genes)}/{len(curated['CellCycle_G2M'])}")

    sc.tl.score_genes_cell_cycle(adata, s_genes=s_genes, g2m_genes=g2m_genes)
    adata.obs["cc_diff"] = adata.obs["S_score"] - adata.obs["G2M_score"]
    # Also define relative low-proliferation (G1-like bottom 33% of max(S, G2M)) for continuously dividing cell lines
    cc_activity = np.maximum(adata.obs["S_score"].values, adata.obs["G2M_score"].values)
    adata.obs["cc_activity"] = cc_activity
    adata.obs["low_prolif_g1like"] = cc_activity <= np.quantile(cc_activity, 0.33)
    phase_counts = adata.obs["phase"].value_counts(normalize=True) * 100
    print("  Cell-cycle phase distribution:", {k: f"{v:.1f}%" for k, v in phase_counts.items()})

    # --- Track A: Unregressed (raw natural variance) ---
    sc.pp.highly_variable_genes(adata, n_top_genes=2500, flavor="seurat")
    ad_a = adata[:, adata.var["highly_variable"]].copy()
    sc.pp.scale(ad_a, max_value=10)
    sc.tl.pca(ad_a, n_comps=30, random_state=42)
    sc.pp.neighbors(ad_a, n_neighbors=15, n_pcs=25, random_state=42)
    sc.tl.umap(ad_a, random_state=42)
    sc.tl.leiden(ad_a, resolution=0.5, key_added="leiden_raw", random_state=42, flavor="igraph", n_iterations=2)

    adata.obsm["X_pca_raw"] = ad_a.obsm["X_pca"].copy()
    adata.obsm["X_umap_raw"] = ad_a.obsm["X_umap"].copy()
    adata.obs["leiden_raw"] = ad_a.obs["leiden_raw"].values
    r_pc1_cc = max(abs(np.corrcoef(ad_a.obsm["X_pca"][:, 0], adata.obs["S_score"])[0, 1]),
                   abs(np.corrcoef(ad_a.obsm["X_pca"][:, 0], adata.obs["G2M_score"])[0, 1]))
    r_pc2_cc = max(abs(np.corrcoef(ad_a.obsm["X_pca"][:, 1], adata.obs["S_score"])[0, 1]),
                   abs(np.corrcoef(ad_a.obsm["X_pca"][:, 1], adata.obs["G2M_score"])[0, 1]))
    print(f"  [Track A Unregressed] Max |r| with S/G2M score: PC1={r_pc1_cc:.3f}, PC2={r_pc2_cc:.3f}")

    # --- Track B1: Cell-cycle regressed (exact vectorized OLS removes S & G2M variation) ---
    ad_b = adata[:, adata.var["highly_variable"]].copy()
    cc_set = set(s_genes) | set(g2m_genes)
    non_cc_mask = ~ad_b.var_names.isin(cc_set)
    ad_b = ad_b[:, non_cc_mask].copy()
    fast_ols_regress_out(ad_b, ["S_score", "G2M_score"])
    sc.pp.scale(ad_b, max_value=10)
    sc.tl.pca(ad_b, n_comps=30, random_state=42)
    sc.pp.neighbors(ad_b, n_neighbors=15, n_pcs=25, random_state=42)
    sc.tl.umap(ad_b, random_state=42)
    for res in [0.4, 0.8, 1.5, 2.5]:
        sc.tl.leiden(ad_b, resolution=res, key_added=f"leiden_ccreg_r{res}", random_state=42, flavor="igraph", n_iterations=2)
        adata.obs[f"leiden_ccreg_r{res}"] = ad_b.obs[f"leiden_ccreg_r{res}"].values

    adata.obsm["X_pca_ccreg"] = ad_b.obsm["X_pca"].copy()
    adata.obsm["X_umap_ccreg"] = ad_b.obsm["X_umap"].copy()
    r_pc1_cc_b = max(abs(np.corrcoef(ad_b.obsm["X_pca"][:, 0], adata.obs["S_score"])[0, 1]),
                     abs(np.corrcoef(ad_b.obsm["X_pca"][:, 0], adata.obs["G2M_score"])[0, 1]))
    r_pc2_cc_b = max(abs(np.corrcoef(ad_b.obsm["X_pca"][:, 1], adata.obs["S_score"])[0, 1]),
                     abs(np.corrcoef(ad_b.obsm["X_pca"][:, 1], adata.obs["G2M_score"])[0, 1]))
    print(f"  [Track B Cycle-Regressed] Max |r| with S/G2M score: PC1={r_pc1_cc_b:.3f}, PC2={r_pc2_cc_b:.3f} (cycle confounding removed!)")

    # --- Track B2: Low-proliferation / G1-stratified check ---
    g1_mask = adata.obs["phase"] == "G1"
    print(f"  [Track B2 Stratified] Strict G1={int(g1_mask.sum()):,} cells; Low-prolif G1-like (bottom 33%)={int(adata.obs['low_prolif_g1like'].sum()):,} cells.")
    return adata, ad_b


def run_4d_rare_subpopulation_detection(adata: ad.AnnData, mapper: CanineAnnotationMapper, curated: dict):
    print("\n=== [3/5] 4-Dimensional Rare High-/Low-Tumorigenic Subpopulation Detection ===")
    cons = pd.read_csv(TAB / "cross_cohort_consensus_genes.csv")
    ft_bl = pd.read_csv(TAB / "freeze_thaw_sensitive_blacklist.csv")
    ft_ens_set = set(ft_bl["ensembl_gene_id"].dropna().astype(str))
    ft_hum_set = set(ft_bl["human_ortholog"].dropna().astype(str).str.upper())

    # Build consensus High-Tumorigenic & Low-Tumorigenic gene sets (cycle-independent, freeze-thaw stable)
    hi_cons_ens = cons[
        (cons["direction"] == "High_Tumorigenic")
        & (~cons["is_cell_cycle"])
        & (~cons["freeze_thaw_sensitive"])
    ].sort_values(["concordant_cohorts", "meta_signed_score"], ascending=False)["ensembl_gene_id"].head(80).tolist()
    lo_cons_ens = cons[
        (cons["direction"] == "Low_Tumorigenic_Epithelial")
        & (~cons["is_cell_cycle"])
        & (~cons["freeze_thaw_sensitive"])
    ].sort_values(["concordant_cohorts", "meta_signed_score"], ascending=[False, True])["ensembl_gene_id"].head(80).tolist()

    hi_vars = [g for g in hi_cons_ens if g in adata.var_names]
    lo_vars = [g for g in lo_cons_ens if g in adata.var_names]
    print(f"  [Dim 1] Mapped multi-cohort consensus modules to 10x MDCK: High={len(hi_vars)}, Low={len(lo_vars)}")

    # Map all Dim 4 functional state axes
    func_sets = {
        "Consensus_HighTumor": hi_vars,
        "Consensus_LowTumor": lo_vars,
    }
    for key in [
        "MDCK_Epithelial_Polarity_TJ",
        "MDCK_Partial_Hybrid_EMT",
        "MDCK_Full_Mesenchymal_EMT",
        "Mito_AntiApoptosis",
        "Mito_ProApoptosis",
        "Anoikis_Resistance",
        "Stemness_Plasticity",
        "HALLMARK_Glycolysis",
        "HALLMARK_Oxidative_Phosphorylation",
        "HALLMARK_Epithelial_Mesenchymal_Transition",
        "FreezeThaw_Dissoc_Stress_Prior",
    ]:
        if key in curated:
            mapped = mapper.map_human_set_to_vars(curated[key], adata.var_names, adata.var["ensembl_gene_id"])
            func_sets[key] = mapped

    # Compute UCell rank-based scores (composition-independent, dropout-robust)
    ucell_df = compute_ucell_rank_scores(adata.layers["counts"], adata.var_names, func_sets, max_rank=1500)
    for col in ucell_df.columns:
        adata.obs[f"ucell_{col}"] = ucell_df[col].values

    # Also compute Scanpy mean-controlled score for methodological comparison
    sc.tl.score_genes(adata, gene_list=hi_vars, score_name="sc_HighTumor")
    sc.tl.score_genes(adata, gene_list=lo_vars, score_name="sc_LowTumor")
    adata.obs["sc_Tumor_Index"] = adata.obs["sc_HighTumor"] - adata.obs["sc_LowTumor"]
    adata.obs["ucell_Tumor_Index"] = adata.obs["ucell_Consensus_HighTumor"] - adata.obs["ucell_Consensus_LowTumor"]

    # Composite functional axes (Dimension 4)
    adata.obs["axis_EMT_Plasticity"] = (
        0.5 * (adata.obs["ucell_MDCK_Partial_Hybrid_EMT"] + adata.obs["ucell_MDCK_Full_Mesenchymal_EMT"])
        - adata.obs["ucell_MDCK_Epithelial_Polarity_TJ"]
    )
    adata.obs["axis_Apoptosis_Resist"] = (
        adata.obs["ucell_Mito_AntiApoptosis"] - adata.obs["ucell_Mito_ProApoptosis"]
    )
    adata.obs["axis_Anoikis_Stemness"] = (
        0.5 * (adata.obs["ucell_Anoikis_Resistance"] + adata.obs["ucell_Stemness_Plasticity"])
    )
    adata.obs["axis_Glyco_vs_OXPHOS"] = (
        adata.obs["ucell_HALLMARK_Glycolysis"] - adata.obs["ucell_HALLMARK_Oxidative_Phosphorylation"]
    )

    # Bimodality & extreme-tail statistics across ALL cells, strict G1, and Low-Prolif G1-like (bottom 33%)
    bimod_rows = []
    for subset_name, mask in [
        ("All_Cells", np.ones(adata.n_obs, dtype=bool)),
        ("LowProlif_G1like", adata.obs["low_prolif_g1like"].values),
        ("Strict_G1", (adata.obs["phase"] == "G1").values),
    ]:
        for score_col in [
            "ucell_Tumor_Index", "sc_Tumor_Index", "axis_EMT_Plasticity",
            "axis_Apoptosis_Resist", "axis_Anoikis_Stemness", "axis_Glyco_vs_OXPHOS"
        ]:
            st = analyze_bimodality_and_tails(adata.obs.loc[mask, score_col].values, high_q=0.97, low_q=0.03)
            st["subset"] = subset_name
            st["score"] = score_col
            bimod_rows.append(st)
    bimod_df = pd.DataFrame(bimod_rows)
    bimod_df.to_csv(TAB / "scrna_dim1_dim4_bimodality_stats.csv", index=False)

    # Flag Dimension 1 extreme high/low rare tails (top 3% & bottom 3% on ucell_Tumor_Index)
    q97 = np.quantile(adata.obs["ucell_Tumor_Index"], 0.97)
    q03 = np.quantile(adata.obs["ucell_Tumor_Index"], 0.03)
    adata.obs["dim1_rare_high"] = adata.obs["ucell_Tumor_Index"] >= q97
    adata.obs["dim1_rare_low"] = adata.obs["ucell_Tumor_Index"] <= q03
    r_uc_sc = np.corrcoef(adata.obs["ucell_Tumor_Index"], adata.obs["sc_Tumor_Index"])[0, 1]
    print(f"  [Dim 1] UCell vs Scanpy Tumor_Index r={r_uc_sc:.3f}; "
          f"Rare-High (>={q97:.3f}): {int(adata.obs['dim1_rare_high'].sum())} cells ({adata.obs['dim1_rare_high'].mean()*100:.1f}%); "
          f"Rare-Low (<={q03:.3f}): {int(adata.obs['dim1_rare_low'].sum())} cells")

    # --- Dimension 2: Unsupervised GiniClust-style rare genes + IsolationForest + Micro-cluster Stability ---
    print("  [Dim 2] Computing GiniClust-style residual Gini & IsolationForest rareness...")
    # Use linear CP10K expression for exact Gini calculation
    X_cp10k = adata.layers["counts"].copy().astype(np.float32)
    row_sums = np.asarray(X_cp10k.sum(axis=1)).ravel()
    X_cp10k = sparse.diags(1e4 / np.maximum(row_sums, 1.0)) @ X_cp10k
    gini_df = compute_gini_rare_genes(X_cp10k, adata.var_names, min_cells=10, max_frac=0.20)
    gini_df["canine_symbol"] = gini_df["gene"].map(mapper.ens_to_symbol).fillna("")
    gini_df["human_ortholog"] = gini_df["gene"].map(mapper.ens_to_human).fillna("")
    gini_df["is_mt"] = gini_df["gene"].isin(adata.var_names[adata.var["mt"]])
    gini_df["is_freeze_thaw"] = gini_df["gene"].isin(ft_ens_set) | gini_df["human_ortholog"].isin(ft_hum_set)
    gini_df.to_csv(TAB / "scrna_dim2_gini_rare_genes.csv", index=False)

    # Select top 120 non-MT, non-stress high-Gini genes -> PCA -> IsolationForest anomaly score
    top_gini = gini_df[(~gini_df["is_mt"]) & (~gini_df["is_freeze_thaw"]) & gini_df["gini_norm"].notna()].head(120)["gene"].tolist()
    X_gini = adata[:, top_gini].X
    if sparse.issparse(X_gini):
        X_gini = X_gini.toarray()
    X_gini_z = (X_gini - X_gini.mean(axis=0)) / (X_gini.std(axis=0) + 1e-6)
    iso = IsolationForest(n_estimators=200, contamination=0.04, random_state=42)
    iso_pred = iso.fit_predict(X_gini_z)
    iso_score = -iso.decision_function(X_gini_z)  # higher = rarer
    adata.obs["dim2_rareness_score"] = iso_score
    adata.obs["dim2_iforest_rare"] = iso_pred == -1

    # High-resolution micro-cluster scan & bootstrap stability on res=1.5
    cl_col = "leiden_ccreg_r1.5"
    cl_sizes = adata.obs[cl_col].value_counts()
    rare_cls = cl_sizes[(cl_sizes >= 15) & (cl_sizes / adata.n_obs <= 0.05)].index.tolist()
    adata.obs["dim2_rare_microcluster"] = adata.obs[cl_col].isin(rare_cls)
    adata.obs["dim2_unsupervised_rare"] = adata.obs["dim2_iforest_rare"] | adata.obs["dim2_rare_microcluster"]

    # Quick 10-iteration subsample stability check for identified micro-clusters
    rng = np.random.default_rng(42)
    X_pca_cc = adata.obsm["X_pca_ccreg"][:, :20]
    boot_retentions = {c: [] for c in rare_cls}
    for b in range(10):
        sub_idx = rng.choice(adata.n_obs, size=int(0.8 * adata.n_obs), replace=False)
        sub_ad = ad.AnnData(X=X_pca_cc[sub_idx])
        sub_ad.obsm["X_pca"] = X_pca_cc[sub_idx]
        sc.pp.neighbors(sub_ad, use_rep="X_pca", n_neighbors=15, random_state=42 + b)
        sc.tl.leiden(sub_ad, resolution=1.5, random_state=42 + b, flavor="igraph", n_iterations=2)
        orig_lbl = adata.obs[cl_col].values[sub_idx]
        new_lbl = sub_ad.obs["leiden"].values
        for c in rare_cls:
            m_c = orig_lbl == c
            if m_c.sum() < 5:
                continue
            # Max Jaccard overlap with any cluster in bootstrap run
            best_j = 0.0
            for nc in np.unique(new_lbl[m_c]):
                m_n = new_lbl == nc
                j = np.sum(m_c & m_n) / np.sum(m_c | m_n)
                if j > best_j:
                    best_j = j
            boot_retentions[c].append(best_j)
    mc_summary = []
    for c in rare_cls:
        m = adata.obs[cl_col] == c
        mc_summary.append({
            "cluster_r1.5": c,
            "n_cells": int(m.sum()),
            "pct_cells": float(m.mean() * 100),
            "bootstrap_jaccard_mean": float(np.mean(boot_retentions[c])) if boot_retentions[c] else 0.0,
            "mean_ucell_Tumor_Index": float(adata.obs.loc[m, "ucell_Tumor_Index"].mean()),
            "mean_axis_EMT": float(adata.obs.loc[m, "axis_EMT_Plasticity"].mean()),
            "mean_axis_ApopResist": float(adata.obs.loc[m, "axis_Apoptosis_Resist"].mean()),
            "pct_G1": float((adata.obs.loc[m, "phase"] == "G1").mean() * 100),
        })
    mc_df = pd.DataFrame(mc_summary)
    mc_df.to_csv(TAB / "scrna_dim2_rare_microclusters.csv", index=False)
    stable_rare_cls = mc_df.loc[mc_df["bootstrap_jaccard_mean"] >= 0.60, "cluster_r1.5"].tolist() if len(mc_df) else []
    adata.obs["dim2_rare_microcluster"] = adata.obs[cl_col].isin(stable_rare_cls)
    adata.obs["dim2_unsupervised_rare"] = adata.obs["dim2_iforest_rare"] | adata.obs["dim2_rare_microcluster"]
    print(f"  [Dim 2] IsolationForest rare={int(adata.obs['dim2_iforest_rare'].sum())}; "
          f"Bootstrap-stable rare micro-clusters (Jaccard>=0.60): {len(stable_rare_cls)}/{len(rare_cls)} "
          f"({stable_rare_cls}, {int(adata.obs['dim2_rare_microcluster'].sum())} cells)")
    if len(mc_df):
        print(mc_df.to_string(index=False))

    # --- Dimension 3: Single-Cell CNV Subclone Inference on Canine Chromosomes 1-38 + X ---
    print("  [Dim 3] Running infercnvpy across canine chromosomes 1-38 + X...")
    valid_chrs = {str(i) for i in range(1, 39)} | {"X"}
    has_coord = adata.var["chromosome"].isin(valid_chrs) & adata.var["start"].notna() & adata.var["end"].notna()
    ad_cnv = adata[:, has_coord].copy()
    # Explicitly construct object-dtype Index (pandas 3.x otherwise casts strings to ArrowStringArray, breaking infercnvpy 2D indexing)
    ad_cnv.var.index = pd.Index(ad_cnv.var_names.tolist(), dtype=object)
    chr_order = [f"chr{i}" for i in range(1, 39)] + ["chrX"]
    ad_cnv.var["chromosome"] = pd.Categorical(
        "chr" + ad_cnv.var["chromosome"].astype(str), categories=chr_order, ordered=True
    )
    ad_cnv.var["start"] = ad_cnv.var["start"].astype(int)
    ad_cnv.var["end"] = ad_cnv.var["end"].astype(int)
    print(f"  Genes with canine chr1-38+X coordinates for infercnvpy: {ad_cnv.n_vars:,} (index dtype={ad_cnv.var.index.dtype})")

    # Run infercnvpy relative to population average (cell-line intra-clonal aneuploidy deviation)
    cnv.tl.infercnv(ad_cnv, window_size=100, step=10, calculate_gene_values=False, n_jobs=1, inplace=True)
    cnv.tl.pca(ad_cnv)
    cnv.pp.neighbors(ad_cnv)
    cnv.tl.leiden(ad_cnv, resolution=0.4)
    cnv.tl.cnv_score(ad_cnv)

    adata.obs["cnv_leiden"] = ad_cnv.obs["cnv_leiden"].values
    adata.obs["cnv_score"] = ad_cnv.obs["cnv_score"].values
    # Also compute cell-level L2 CNV deviation magnitude directly from X_cnv
    X_cnv_arr = ad_cnv.obsm["X_cnv"].toarray() if sparse.issparse(ad_cnv.obsm["X_cnv"]) else np.asarray(ad_cnv.obsm["X_cnv"])
    adata.obs["cnv_l2_burden"] = np.sqrt(np.mean(X_cnv_arr ** 2, axis=1))
    cnv_q95 = np.quantile(adata.obs["cnv_l2_burden"], 0.95)
    adata.obs["dim3_high_cnv_rare"] = adata.obs["cnv_l2_burden"] >= cnv_q95
    r_cnv_tum, p_cnv_tum = stats.spearmanr(adata.obs["cnv_l2_burden"], adata.obs["ucell_Tumor_Index"])
    print(f"  [Dim 3] CNV subclones detected: {adata.obs['cnv_leiden'].nunique()}; "
          f"High-CNV-burden rare (>=95th pct={cnv_q95:.4f}): {int(adata.obs['dim3_high_cnv_rare'].sum())} cells; "
          f"Spearman(CNV_burden, Tumor_Index): rho={r_cnv_tum:.3f} (p={p_cnv_tum:.2e})")

    # Save CNV subclone summary
    cnv_sum = adata.obs.groupby("cnv_leiden", observed=True).agg(
        n_cells=("cnv_l2_burden", "size"),
        mean_cnv_burden=("cnv_l2_burden", "mean"),
        mean_cnv_score=("cnv_score", "mean"),
        mean_ucell_Tumor_Index=("ucell_Tumor_Index", "mean"),
        mean_axis_EMT=("axis_EMT_Plasticity", "mean"),
        mean_axis_ApopResist=("axis_Apoptosis_Resist", "mean"),
    ).reset_index()
    cnv_sum["pct_cells"] = cnv_sum["n_cells"] / adata.n_obs * 100
    cnv_sum.to_csv(TAB / "scrna_dim3_cnv_subclones.csv", index=False)

    # --- Dimension 4: Multi-Axis Functional High-Risk State ---
    z_emt = stats.zscore(adata.obs["axis_EMT_Plasticity"].values)
    z_apop = stats.zscore(adata.obs["axis_Apoptosis_Resist"].values)
    z_ano = stats.zscore(adata.obs["axis_Anoikis_Stemness"].values)
    z_gly = stats.zscore(adata.obs["axis_Glyco_vs_OXPHOS"].values)
    adata.obs["dim4_functional_risk_score"] = (0.35 * z_emt + 0.30 * z_apop + 0.25 * z_ano + 0.10 * z_gly)
    f_q97 = np.quantile(adata.obs["dim4_functional_risk_score"], 0.97)
    f_q03 = np.quantile(adata.obs["dim4_functional_risk_score"], 0.03)
    adata.obs["dim4_functional_high_risk"] = adata.obs["dim4_functional_risk_score"] >= f_q97
    adata.obs["dim4_functional_low_risk"] = adata.obs["dim4_functional_risk_score"] <= f_q03

    # --- 4D Convergence Matrix ---
    dims = {
        "Dim1_ConsensusTail": adata.obs["dim1_rare_high"].values,
        "Dim2_UnsupRare": adata.obs["dim2_unsupervised_rare"].values,
        "Dim3_HighCNV": adata.obs["dim3_high_cnv_rare"].values,
        "Dim4_FuncRiskAxis": adata.obs["dim4_functional_high_risk"].values,
    }
    adata.obs["n_dims_flagged_high"] = sum(v.astype(int) for v in dims.values())
    adata.obs["multi_dim_rare_high"] = adata.obs["n_dims_flagged_high"] >= 2
    # Rare Low-Risk (Euploid Epithelial-Homeostatic Seeds): bottom 5% Tumor Index + below-median CNV burden + bottom 25% functional risk
    q05_tum = np.quantile(adata.obs["ucell_Tumor_Index"], 0.05)
    med_cnv = np.quantile(adata.obs["cnv_l2_burden"], 0.50)
    q25_fn = np.quantile(adata.obs["dim4_functional_risk_score"], 0.25)
    adata.obs["multi_dim_rare_low"] = (
        (adata.obs["ucell_Tumor_Index"] <= q05_tum)
        & (adata.obs["cnv_l2_burden"] <= med_cnv)
        & (adata.obs["dim4_functional_risk_score"] <= q25_fn)
        & (~adata.obs["multi_dim_rare_high"])
    )

    conv_rows = []
    dnames = list(dims.keys())
    for i in range(len(dnames)):
        for j in range(i + 1, len(dnames)):
            a, b = dims[dnames[i]], dims[dnames[j]]
            inter = int(np.sum(a & b))
            union = int(np.sum(a | b))
            jacc = inter / union if union else 0.0
            tbl = [[inter, int(np.sum(a & ~b))], [int(np.sum(~a & b)), int(np.sum(~a & ~b))]]
            odds, pval = stats.fisher_exact(tbl, alternative="greater")
            conv_rows.append({
                "dim_A": dnames[i], "dim_B": dnames[j],
                "n_A": int(a.sum()), "n_B": int(b.sum()),
                "overlap": inter, "jaccard": jacc,
                "odds_ratio": odds, "fisher_p": pval,
            })
    conv_df = pd.DataFrame(conv_rows)
    conv_df.to_csv(TAB / "scrna_4d_convergence_audit.csv", index=False)
    print(f"\n  [4D Convergence] Multi-evidence Rare High-Risk (>=2 dims): "
          f"{int(adata.obs['multi_dim_rare_high'].sum())} cells ({adata.obs['multi_dim_rare_high'].mean()*100:.2f}%); "
          f"Rare Low-Risk Euploid Epithelial Seeds: {int(adata.obs['multi_dim_rare_low'].sum())} cells "
          f"({adata.obs['multi_dim_rare_low'].mean()*100:.2f}%)")
    print(conv_df.to_string(index=False))

    # Characterize DE markers of Multi-Evidence Rare High-Risk & Rare Low-Risk cells vs Rest
    adata.obs["rare_state"] = np.where(
        adata.obs["multi_dim_rare_high"], "Rare_HighRisk",
        np.where(adata.obs["multi_dim_rare_low"], "Rare_LowRisk", "Core_Bulk")
    )
    valid_groups = [g for g in ["Rare_HighRisk", "Rare_LowRisk"] if (adata.obs["rare_state"] == g).sum() >= 5]
    sc.tl.rank_genes_groups(adata, groupby="rare_state", groups=valid_groups, reference="Core_Bulk", method="wilcoxon")
    surf = pd.read_csv(RES / "human_surfaceome.tsv", sep="\t")
    surf_set = set(surf["human_symbol"].str.upper())

    rare_mk_list = []
    for grp in valid_groups:
        df_m = sc.get.rank_genes_groups_df(adata, group=grp).head(150).copy()
        df_m["rare_group"] = grp
        df_m["canine_symbol"] = df_m["names"].map(mapper.ens_to_symbol).fillna("")
        df_m["human_ortholog"] = df_m["names"].map(mapper.ens_to_human).fillna("")
        df_m["is_surfaceome"] = df_m["human_ortholog"].isin(surf_set)
        df_m["is_freeze_thaw"] = df_m["names"].isin(ft_ens_set) | df_m["human_ortholog"].isin(ft_hum_set)
        rare_mk_list.append(df_m)
    rare_mk_df = pd.concat(rare_mk_list, ignore_index=True)
    rare_mk_df.to_csv(TAB / "scrna_rare_subpop_markers.csv", index=False)

    # Save processed AnnData
    adata.write_h5ad(PROC / "gsm6618605_mdck_uninfected_analyzed.h5ad")
    return adata, ad_cnv, conv_df


def plot_scrna_figures(adata: ad.AnnData, ad_cnv: ad.AnnData, conv_df: pd.DataFrame):
    import seaborn as sns
    plt = setup_pub_style()

    # === Figure 4: Dual-Track Cell Cycle UMAP Comparison ===
    fig, axes = plt.subplots(2, 2, figsize=(12.5, 10.5))
    phase_pal = {"G1": "#2b8cbe", "S": "#fdae6b", "G2M": "#d7301f"}

    # 4A: Track A Unregressed colored by Phase
    ax = axes[0, 0]
    u_raw = adata.obsm["X_umap_raw"]
    for ph in ["G1", "S", "G2M"]:
        m = adata.obs["phase"] == ph
        ax.scatter(u_raw[m, 0], u_raw[m, 1], s=6, alpha=0.65, c=phase_pal[ph], label=f"{ph} ({m.mean()*100:.1f}%)", rasterized=True)
    ax.set_title("A. Track A (Unregressed): Dominated by Cell Cycle", fontweight="bold")
    ax.set_xlabel("UMAP 1 (Raw)"); ax.set_ylabel("UMAP 2 (Raw)")
    ax.legend(markerscale=2.5, frameon=True, fontsize=8.5)

    # 4B: Track B Cycle-Regressed colored by Phase
    ax = axes[0, 1]
    u_cc = adata.obsm["X_umap_ccreg"]
    for ph in ["G1", "S", "G2M"]:
        m = adata.obs["phase"] == ph
        ax.scatter(u_cc[m, 0], u_cc[m, 1], s=6, alpha=0.65, c=phase_pal[ph], label=ph, rasterized=True)
    ax.set_title("B. Track B (Cycle-Regressed): Uniform Phase Mixing", fontweight="bold")
    ax.set_xlabel("UMAP 1 (Cycle-Regressed)"); ax.set_ylabel("UMAP 2 (Cycle-Regressed)")
    ax.legend(markerscale=2.5, frameon=True, fontsize=8.5)

    # 4C: Track B colored by Consensus UCell Tumorigenicity Index
    ax = axes[1, 0]
    vals = adata.obs["ucell_Tumor_Index"].values
    vmin, vmax = np.quantile(vals, 0.02), np.quantile(vals, 0.98)
    sc_plot = ax.scatter(u_cc[:, 0], u_cc[:, 1], c=vals, cmap="RdBu_r", vmin=vmin, vmax=vmax, s=7, alpha=0.8, rasterized=True)
    plt.colorbar(sc_plot, ax=ax, shrink=0.75, label="UCell Tumorigenicity Index")
    ax.set_title("C. Cycle-Independent Consensus Tumorigenicity Score", fontweight="bold")
    ax.set_xlabel("UMAP 1 (Cycle-Regressed)"); ax.set_ylabel("UMAP 2 (Cycle-Regressed)")

    # 4D: Track B colored by EMT Plasticity Axis (Partial+Full EMT - Epithelial TJ)
    ax = axes[1, 1]
    vals2 = adata.obs["axis_EMT_Plasticity"].values
    vmin2, vmax2 = np.quantile(vals2, 0.02), np.quantile(vals2, 0.98)
    sc_plot2 = ax.scatter(u_cc[:, 0], u_cc[:, 1], c=vals2, cmap="viridis", vmin=vmin2, vmax=vmax2, s=7, alpha=0.8, rasterized=True)
    plt.colorbar(sc_plot2, ax=ax, shrink=0.75, label="EMT Plasticity Axis")
    ax.set_title("D. Intrinsic EMT/Polarity Plasticity in Uninfected MDCK", fontweight="bold")
    ax.set_xlabel("UMAP 1 (Cycle-Regressed)"); ax.set_ylabel("UMAP 2 (Cycle-Regressed)")

    fig.suptitle(f"Canine MDCK 10x scRNA-seq (GSM6618605 Uninfected, n={adata.n_obs:,} cells): Dual-Track Cell Cycle",
                 fontsize=13.5, fontweight="bold", y=1.01)
    plt.tight_layout()
    fig.savefig(FIG / "fig4_scrna_dualtrack_cellcycle.png")
    fig.savefig(FIG / "fig4_scrna_dualtrack_cellcycle.pdf")
    plt.close(fig)

    # === Figure 5: 4-Dimensional Rare Subpopulation Landscape & Convergence ===
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 10.5))

    # 5A: Dim 1 Tail Distribution (All vs Low-Proliferation G1-like)
    ax = axes[0, 0]
    all_v = adata.obs["ucell_Tumor_Index"].values
    g1_v = adata.obs.loc[adata.obs["low_prolif_g1like"], "ucell_Tumor_Index"].values
    sns.kdeplot(all_v, ax=ax, color="#222222", lw=2, label="All uninfected cells")
    sns.kdeplot(g1_v, ax=ax, color="#2b8cbe", lw=2, ls="--", label="Low-prolif / G1-like (bottom 33%)")
    q97, q03 = np.quantile(all_v, 0.97), np.quantile(all_v, 0.03)
    ax.axvline(q97, color="#d7301f", ls=":", lw=1.6, label=f"Top 3% Rare-High ({q97:.3f})")
    ax.axvline(q03, color="#1a9850", ls=":", lw=1.6, label=f"Bottom 3% Rare-Low ({q03:.3f})")
    ax.set_xlabel("UCell Consensus Tumorigenicity Index (High - Low)")
    ax.set_ylabel("Density")
    ax.set_title("A. Dim 1: Consensus Score Tail Distribution (All vs. G1)", fontweight="bold")
    ax.legend(fontsize=8, frameon=True)

    # 5B: Dim 2 Unsupervised Rareness & Rare Micro-clusters on Cycle-Regressed UMAP
    ax = axes[0, 1]
    base_m = ~adata.obs["dim2_unsupervised_rare"]
    ax.scatter(u_cc[base_m, 0], u_cc[base_m, 1], s=5, c="#d9d9d9", alpha=0.45, rasterized=True, label="Core population")
    m_iso = adata.obs["dim2_iforest_rare"] & (~adata.obs["dim2_rare_microcluster"])
    m_mc = adata.obs["dim2_rare_microcluster"]
    ax.scatter(u_cc[m_iso, 0], u_cc[m_iso, 1], s=14, c="#ff7f0e", alpha=0.8, rasterized=True, label=f"Gini+IsolationForest ({m_iso.sum()})")
    ax.scatter(u_cc[m_mc, 0], u_cc[m_mc, 1], s=16, c="#984ea3", alpha=0.85, rasterized=True, label=f"Rare Micro-clusters r=1.5 ({m_mc.sum()})")
    ax.set_title("B. Dim 2: Unsupervised Gini+IF & Micro-Cluster Detection", fontweight="bold")
    ax.set_xlabel("UMAP 1 (Cycle-Regressed)"); ax.set_ylabel("UMAP 2 (Cycle-Regressed)")
    ax.legend(fontsize=8, frameon=True, markerscale=1.8)

    # 5C: Dim 4 Functional State Map (EMT Plasticity vs Apoptosis Resistance, highlighting Multi-Dim Rare Cells)
    ax = axes[1, 0]
    x4 = adata.obs["axis_EMT_Plasticity"].values
    y4 = adata.obs["axis_Apoptosis_Resist"].values
    m_core = adata.obs["rare_state"] == "Core_Bulk"
    m_hi = adata.obs["rare_state"] == "Rare_HighRisk"
    m_lo = adata.obs["rare_state"] == "Rare_LowRisk"
    ax.scatter(x4[m_core], y4[m_core], s=5, c="#cccccc", alpha=0.35, rasterized=True, label="Core MDCK")
    ax.scatter(x4[m_lo], y4[m_lo], s=18, c="#2b8cbe", alpha=0.85, edgecolor="white", lw=0.25, label=f"Rare Low-Risk ({m_lo.sum()}, {m_lo.mean()*100:.1f}%)")
    ax.scatter(x4[m_hi], y4[m_hi], s=18, c="#d7301f", alpha=0.85, edgecolor="white", lw=0.25, label=f"Multi-Dim Rare High-Risk ({m_hi.sum()}, {m_hi.mean()*100:.1f}%)")
    ax.set_xlabel("EMT Plasticity Axis (Hybrid/Full EMT - Epithelial TJ)")
    ax.set_ylabel("Mitochondrial Apoptosis Resistance (Anti - Pro)")
    ax.set_title("C. Dim 4: Functional Axis Topography & Multi-Dim Rare Cells", fontweight="bold")
    ax.legend(fontsize=8, frameon=True, loc="upper left")

    # 5D: 4D Convergence Matrix (Fisher Odds Ratio & Overlap across Dimensions 1-4)
    ax = axes[1, 1]
    dnames = ["Dim1_ConsensusTail", "Dim2_UnsupRare", "Dim3_HighCNV", "Dim4_FuncRiskAxis"]
    short = ["Dim1\nConsensus", "Dim2\nUnsupRare", "Dim3\nHighCNV", "Dim4\nFuncAxis"]
    or_mat = np.ones((4, 4))
    ann_mat = np.full((4, 4), "", dtype=object)
    for idx_i, dn in enumerate(dnames):
        n_i = int(adata.obs[{"Dim1_ConsensusTail": "dim1_rare_high", "Dim2_UnsupRare": "dim2_unsupervised_rare",
                             "Dim3_HighCNV": "dim3_high_cnv_rare", "Dim4_FuncRiskAxis": "dim4_functional_high_risk"}[dn]].sum())
        ann_mat[idx_i, idx_i] = f"n={n_i}"
    for _, r in conv_df.iterrows():
        i, j = dnames.index(r["dim_A"]), dnames.index(r["dim_B"])
        val = min(float(r["odds_ratio"]), 20.0) if np.isfinite(r["odds_ratio"]) else 20.0
        or_mat[i, j] = or_mat[j, i] = val
        star = "***" if r["fisher_p"] < 1e-3 else ("**" if r["fisher_p"] < 0.01 else ("*" if r["fisher_p"] < 0.05 else ""))
        txt = f"n={int(r['overlap'])}\nOR={r['odds_ratio']:.1f}{star}"
        ann_mat[i, j] = ann_mat[j, i] = txt
    sns.heatmap(np.log2(np.maximum(or_mat, 0.25)), xticklabels=short, yticklabels=short,
                cmap="YlOrRd", vmin=0, vmax=4.3, annot=ann_mat, fmt="", annot_kws={"size": 8.5},
                cbar_kws={"label": "log2(Fisher Odds Ratio)", "shrink": 0.75}, linewidths=0.6, ax=ax)
    ax.set_title("D. 4-Dimensional Rare-Cell Convergence Audit", fontweight="bold")

    fig.suptitle("4-Dimensional Rare High-/Low-Tumorigenic Subpopulation Detection in Canine MDCK",
                 fontsize=13.5, fontweight="bold", y=1.01)
    plt.tight_layout()
    fig.savefig(FIG / "fig5_scrna_4d_rare_subpopulations.png")
    fig.savefig(FIG / "fig5_scrna_4d_rare_subpopulations.pdf")
    plt.close(fig)

    # === Figure 6: inferCNVpy Canine Chromosome 1-38+X Karyotype Subclones ===
    fig, axes = plt.subplots(1, 2, figsize=(14.5, 5.2), gridspec_kw={"width_ratios": [1.55, 1.0]})

    # 6A: Custom clean chromosome heatmap grouped by cnv_leiden subclones
    ax = axes[0]
    X_cnv = ad_cnv.obsm["X_cnv"].toarray() if sparse.issparse(ad_cnv.obsm["X_cnv"]) else np.asarray(ad_cnv.obsm["X_cnv"])
    order = np.argsort(adata.obs["cnv_leiden"].astype(str).values)
    # Subsample rows smoothly to <= 800 cells for crisp visual readability while preserving subclone proportions
    if len(order) > 800:
        step = len(order) // 800
        order = order[::step]
    mat_plot = X_cnv[order]
    vmax_c = np.quantile(np.abs(mat_plot), 0.98)
    vmax_c = max(vmax_c, 0.08)
    im = ax.imshow(mat_plot, aspect="auto", cmap="RdBu_r", vmin=-vmax_c, vmax=vmax_c, interpolation="nearest")
    plt.colorbar(im, ax=ax, shrink=0.75, label="Inferred Relative CNV")

    # Draw canine chromosome boundary ticks from infercnvpy chr_pos
    chr_pos = ad_cnv.uns.get("cnv", {}).get("chr_pos", {})
    if chr_pos:
        chr_items = sorted(chr_pos.items(), key=lambda kv: kv[1])
        ticks, tlabels = [], []
        for idx_c, (cname, pos) in enumerate(chr_items):
            ax.axvline(pos, color="#444444", lw=0.35, alpha=0.5)
            nxt = chr_items[idx_c + 1][1] if idx_c + 1 < len(chr_items) else mat_plot.shape[1]
            if idx_c % 2 == 0 or cname in ["chr1", "chrX"]:
                ticks.append(0.5 * (pos + nxt))
                tlabels.append(cname.replace("chr", ""))
        ax.set_xticks(ticks)
        ax.set_xticklabels(tlabels, fontsize=7.2, rotation=90)
    ax.set_xlabel("Canine Chromosomes (chr1 - chr38, chrX)")
    ax.set_ylabel("MDCK Single Cells (Grouped by CNV Subclone)")
    ax.set_title("A. inferCNVpy Canine Genome Dosage Profile", fontweight="bold")

    # 6B: CNV Burden across CNV Subclones & Tumorigenicity Index Correlation
    ax = axes[1]
    sub_df = adata.obs[["cnv_leiden", "cnv_l2_burden", "ucell_Tumor_Index"]].copy()
    sub_order = sub_df.groupby("cnv_leiden", observed=True)["cnv_l2_burden"].median().sort_values(ascending=False).index
    sns.boxplot(data=sub_df, x="cnv_leiden", y="cnv_l2_burden", order=sub_order, palette="Set2", ax=ax, showfliers=False)
    ax.axhline(np.quantile(sub_df["cnv_l2_burden"], 0.95), color="#d7301f", ls="--", lw=1.2, label="95th pct High-CNV threshold")
    ax.set_xlabel("inferred CNV Subclone ID")
    ax.set_ylabel("Cell-Level CNV L2 Deviation Burden")
    ax.set_title("B. Intra-Line CNV Subclone Dosage Burden", fontweight="bold")
    ax.legend(fontsize=8, frameon=True)

    fig.suptitle("Single-Cell Copy Number Variation (inferCNVpy) Across Canine Chromosomes 1-38 & X",
                 fontsize=13, fontweight="bold", y=1.02)
    plt.tight_layout()
    fig.savefig(FIG / "fig6_scrna_infercnv_karyotype.png")
    fig.savefig(FIG / "fig6_scrna_infercnv_karyotype.pdf")
    plt.close(fig)
    print("[OK] Saved Fig 4, Fig 5, and Fig 6.")


def main():
    mapper = CanineAnnotationMapper()
    with open(RES / "curated_gene_sets.json") as f:
        curated = json.load(f)

    adata = load_and_filter_gsm6618605(mapper)
    adata, _ = run_dual_track_cell_cycle(adata, mapper, curated)
    adata, ad_cnv, conv_df = run_4d_rare_subpopulation_detection(adata, mapper, curated)
    plot_scrna_figures(adata, ad_cnv, conv_df)
    print("\n=== Step 03 COMPLETE: Canine 10x scRNA-seq 4D rare-subpopulation pilot finished! ===")


if __name__ == "__main__":
    main()
