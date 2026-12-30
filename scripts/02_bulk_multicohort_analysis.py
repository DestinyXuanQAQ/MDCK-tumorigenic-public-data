#!/usr/bin/env python3
"""
Step 02: Multi-Cohort Canine MDCK Bulk Analysis, Freeze-Thaw Blacklist,
Pathway/TF Activity Inference, and Three-Tier Practical Biomarker Panel Discovery.

Cohorts analyzed:
  1A. GSE164488 (MDCK-NBL2 vs MDCK-II matched-culture baseline, PyDESeq2)
  1B. GSE164488 (Epithelial -> Partial EMT -> Full EMT 3-tier ordinal gradient, PyDESeq2 + CV stability)
  2.  PMC11649150 (WT high-tumorigenic vs Bcl-xL KO BY-02 low/non-tumorigenic, direction-aligned)
  3.  GSE14837 (Late vs Early passage MDCK microarray, GPL3738 + empirical Bayes moderated t-test)
  4.  GSE85534 (Fresh vs Cryopreserved MDCK scRNA-seq -> empirical freeze-thaw stability blacklist)

Outputs:
  - results/tables/gse164488_nbl2_vs_mdck2_deg.csv
  - results/tables/gse164488_emt_3tier_gradient.csv
  - results/tables/pmc11649150_wt_vs_bclxlko_aligned.csv
  - results/tables/gse14837_late_vs_early_deg.csv
  - results/tables/freeze_thaw_sensitive_blacklist.csv
  - results/tables/cross_cohort_consensus_genes.csv
  - results/tables/hallmark_gsea_multicohort.csv
  - results/tables/progeny_pathway_activity.csv
  - results/tables/collectri_tf_activity.csv
  - results/tables/tier1_surfaceome_facs_markers.csv
  - results/tables/tier2_qpcr_qc_panel.csv
  - results/tables/tier3_upstream_tf_pathway_switches.csv
  - results/tables/mdck_biomarker_panel_3tiers.xlsx
  - results/figures/fig1_bulk_multicohort_overview.{png,pdf}
  - results/figures/fig2_pathways_tf_and_3tier_markers.{png,pdf}
  - results/figures/fig3_gse85534_freezethaw_stability.{png,pdf}
"""

import gzip
import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
from utils_canine import CanineAnnotationMapper, moderated_ttest_matrix, setup_pub_style

RAW = ROOT / "data" / "raw"
PROC = ROOT / "data" / "processed"
RES = ROOT / "resources"
TAB = ROOT / "results" / "tables"
FIG = ROOT / "results" / "figures"
for p in [PROC, TAB, FIG]:
    p.mkdir(parents=True, exist_ok=True)


# ---------------------------------------------------------------------------
# 1. GSE164488: MDCK-II vs MDCK-NBL2 + Epithelial -> Partial EMT -> Full EMT
# ---------------------------------------------------------------------------
def parse_gse164488():
    print("\n=== [Cohort 1] GSE164488: Parsing metadata & raw counts ===")
    meta_rows = {}
    titles, gsms = [], []
    char_lines = []
    with gzip.open(RAW / "GSE164488/GSE164488_series_matrix.txt.gz", "rt", errors="ignore") as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("!Sample_title\t"):
                titles = [x.strip('"') for x in line.split("\t")[1:]]
            elif line.startswith("!Sample_geo_accession\t"):
                gsms = [x.strip('"') for x in line.split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1\t"):
                char_lines.append([x.strip('"') for x in line.split("\t")[1:]])

    records = []
    for i in range(len(titles)):
        rec = {
            "sample_id": titles[i].split("_")[0],
            "title": titles[i],
            "gsm": gsms[i],
        }
        for cl in char_lines:
            if i < len(cl) and ":" in cl[i]:
                k, v = cl[i].split(":", 1)
                rec[k.strip()] = v.strip()
        records.append(rec)
    meta = pd.DataFrame(records).set_index("sample_id")
    # Clean typo in GEO ("Untretaed" -> "Untreated")
    meta["treatment"] = meta["treatment"].str.replace("Untretaed", "Untreated", regex=False)
    meta["phenotype"] = meta["description (phenotype)"].fillna("epithelial").str.strip()
    pheno_map = {"epithelial": 0, "partial EMT": 1, "full EMT": 2}
    meta["emt_tier"] = meta["phenotype"].map(pheno_map).astype(int)
    meta["time_day"] = meta["time"].str.extract(r"(\d+)").astype(int)
    meta["cell_line_clean"] = meta["cell line"].str.replace("-", "_", regex=False)
    meta.to_csv(PROC / "gse164488_sample_metadata.csv")
    print(meta[["title", "cell line", "time", "treatment", "phenotype", "emt_tier"]].to_string())

    raw = pd.read_csv(RAW / "GSE164488/GSE164488_COUNTS_genes_NIETO_02.txt.gz", sep="\t")
    id_split = raw["id_gene,gene_name,gene_type"].str.split(",", n=2, expand=True)
    id_split.columns = ["ensembl_gene_id", "raw_gene_name", "raw_gene_type"]
    counts = raw.drop(columns=["id_gene,gene_name,gene_type"]).copy()
    counts.index = id_split["ensembl_gene_id"].values
    # Align sample columns with metadata
    common_samples = [s for s in meta.index if s in counts.columns]
    counts = counts[common_samples].round().astype(int)
    meta = meta.loc[common_samples].copy()
    print(f"Aligned GSE164488 counts: {counts.shape[0]:,} genes x {counts.shape[1]} samples")
    return counts, meta, id_split.set_index("ensembl_gene_id")


def run_gse164488_analyses(counts: pd.DataFrame, meta: pd.DataFrame, id_info: pd.DataFrame, mapper: CanineAnnotationMapper):
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats

    # Compute library-size normalized log2(CPM+1) for stability / CV / visualization
    lib_sizes = counts.sum(axis=0)
    cpm = counts.div(lib_sizes, axis=1) * 1e6
    log2_cpm = np.log2(cpm + 1.0)
    log2_cpm.to_csv(PROC / "gse164488_log2cpm.csv.gz")

    # --- 1A: Baseline subline comparison (MDCK-NBL2 vs MDCK-II, untreated d0 & d4, adjusting for day) ---
    print("\n--- [1A] PyDESeq2: MDCK-NBL2 (parental tumorigenic) vs MDCK-II (epithelial subline), untreated ---")
    base_meta = meta[meta["treatment"] == "Untreated"].copy()
    base_meta["time_f"] = base_meta["time_day"].astype(str)
    base_counts = counts[base_meta.index]
    keep_1a = (base_counts >= 10).sum(axis=1) >= 3
    base_counts_f = base_counts.loc[keep_1a].T  # samples x genes

    dds_1a = DeseqDataSet(
        counts=base_counts_f,
        metadata=base_meta[["cell_line_clean", "time_f"]],
        design="~time_f + cell_line_clean",
        refit_cooks=False,
        quiet=True,
    )
    dds_1a.deseq2()
    stat_1a = DeseqStats(dds_1a, contrast=["cell_line_clean", "MDCK_NBL2", "MDCK_II"], cooks_filter=False, quiet=True)
    stat_1a.summary()
    res_1a = stat_1a.results_df.copy()
    res_1a.index.name = "ensembl_gene_id"
    res_1a["padj"] = res_1a["padj"].fillna(1.0)
    n_sig_1a = ((res_1a["padj"] < 0.05) & (res_1a["log2FoldChange"].abs() >= 1.0)).sum()
    print(f"  NBL2 vs MDCK-II DEGs (FDR<0.05, |LFC|>=1): {n_sig_1a:,} "
          f"(UP={((res_1a['padj']<0.05)&(res_1a['log2FoldChange']>=1)).sum():,}, "
          f"DOWN={((res_1a['padj']<0.05)&(res_1a['log2FoldChange']<=-1)).sum():,})")

    # --- 1B: 3-tier ordered progression on Day 4 samples (Epithelial 0 -> Partial EMT 1 -> Full EMT 2) ---
    print("\n--- [1B] PyDESeq2: 3-Tier Ordinal Progression (Epithelial 0 -> Partial EMT 1 -> Full EMT 2) ---")
    d4_meta = meta[meta["time_day"] == 4].copy()
    d4_meta["tier_str"] = d4_meta["emt_tier"].map({0: "T0_Epi", 1: "T1_Partial", 2: "T2_Full"})
    d4_counts = counts[d4_meta.index]
    keep_1b = (d4_counts >= 10).sum(axis=1) >= 4
    d4_counts_f = d4_counts.loc[keep_1b].T

    # Continuous ordinal slope model (~ emt_tier)
    dds_ord = DeseqDataSet(
        counts=d4_counts_f,
        metadata=d4_meta[["emt_tier"]],
        design="~emt_tier",
        refit_cooks=False,
        quiet=True,
    )
    dds_ord.deseq2()
    # Continuous ordinal slope test via numpy contrast vector [intercept=0, emt_tier=1]
    try:
        stat_ord = DeseqStats(dds_ord, contrast=np.array([0.0, 1.0]), cooks_filter=False, quiet=True)
        stat_ord.summary()
        res_ord = stat_ord.results_df.copy()
    except Exception as e:
        print(f"  [WARN] Continuous contrast fallback ({e})")
        res_ord = None

    # Also fit categorical 3-tier model to distinguish early-onset (Partial vs Epi) vs late-onset (Full vs Partial)
    dds_cat = DeseqDataSet(
        counts=d4_counts_f,
        metadata=d4_meta[["tier_str"]],
        design="~tier_str",
        refit_cooks=False,
        quiet=True,
    )
    dds_cat.deseq2()

    st_p_vs_e = DeseqStats(dds_cat, contrast=["tier_str", "T1_Partial", "T0_Epi"], cooks_filter=False, quiet=True)
    st_p_vs_e.summary()
    df_p_vs_e = st_p_vs_e.results_df[["log2FoldChange", "stat", "pvalue", "padj"]].add_suffix("_Partial_vs_Epi")

    st_f_vs_p = DeseqStats(dds_cat, contrast=["tier_str", "T2_Full", "T1_Partial"], cooks_filter=False, quiet=True)
    st_f_vs_p.summary()
    df_f_vs_p = st_f_vs_p.results_df[["log2FoldChange", "stat", "pvalue", "padj"]].add_suffix("_Full_vs_Partial")

    st_f_vs_e = DeseqStats(dds_cat, contrast=["tier_str", "T2_Full", "T0_Epi"], cooks_filter=False, quiet=True)
    st_f_vs_e.summary()
    df_f_vs_e = st_f_vs_e.results_df[["baseMean", "log2FoldChange", "stat", "pvalue", "padj"]].add_suffix("_Full_vs_Epi")

    res_1b = df_f_vs_e.join(df_p_vs_e).join(df_f_vs_p)
    if res_ord is not None:
        res_1b["lfc_per_tier"] = res_ord["log2FoldChange"]
        res_1b["stat_ordinal"] = res_ord["stat"]
        res_1b["padj_ordinal"] = res_ord["padj"].fillna(1.0)
    else:
        res_1b["lfc_per_tier"] = res_1b["log2FoldChange_Full_vs_Epi"] / 2.0
        res_1b["stat_ordinal"] = res_1b["stat_Full_vs_Epi"]
        res_1b["padj_ordinal"] = res_1b["padj_Full_vs_Epi"].fillna(1.0)

    # Monotonicity, Spearman correlation, and within-group CV stability across Day 4 subgroups
    d4_lcpm = log2_cpm.loc[res_1b.index, d4_meta.index]
    tiers_arr = d4_meta["emt_tier"].to_numpy()
    t0_cols = d4_meta.index[d4_meta["emt_tier"] == 0]
    t1_cols = d4_meta.index[d4_meta["emt_tier"] == 1]
    t2_cols = d4_meta.index[d4_meta["emt_tier"] == 2]

    m0 = d4_lcpm[t0_cols].mean(axis=1)
    m1 = d4_lcpm[t1_cols].mean(axis=1)
    m2 = d4_lcpm[t2_cols].mean(axis=1)

    res_1b["mean_lcpm_T0"] = m0
    res_1b["mean_lcpm_T1"] = m1
    res_1b["mean_lcpm_T2"] = m2
    res_1b["strict_monotonic_up"] = (m0 < m1) & (m1 < m2)
    res_1b["strict_monotonic_down"] = (m0 > m1) & (m1 > m2)
    res_1b["strict_monotonic"] = res_1b["strict_monotonic_up"] | res_1b["strict_monotonic_down"]

    # Within-subgroup (each n=3 replicate condition) CV on log2(CPM+1) to measure replicate stability
    subgroups = d4_meta.groupby(["cell_line_clean", "treatment"]).groups
    cvs = []
    for _, cols in subgroups.items():
        if len(cols) >= 3:
            sub_m = d4_lcpm[cols]
            cv = sub_m.std(axis=1, ddof=1) / (sub_m.mean(axis=1) + 0.5)
            cvs.append(cv)
    res_1b["within_rep_cv_median"] = pd.concat(cvs, axis=1).median(axis=1)
    res_1b["within_rep_cv_max"] = pd.concat(cvs, axis=1).max(axis=1)

    # Spearman rho across the 18 day-4 samples against emt_tier (0, 1, 2)
    expr_mat = d4_lcpm.to_numpy()
    rhos = np.zeros(len(expr_mat))
    for i in range(len(expr_mat)):
        r, _ = stats.spearmanr(expr_mat[i], tiers_arr)
        rhos[i] = r if np.isfinite(r) else 0.0
    res_1b["spearman_rho_3tier"] = rhos

    # Classify Early-onset (already changed in Partial EMT) vs Late-onset (only Full EMT)
    def classify_onset(row):
        p_e = row["padj_Partial_vs_Epi"]
        f_p = row["padj_Full_vs_Partial"]
        l_pe = row["log2FoldChange_Partial_vs_Epi"]
        l_fp = row["log2FoldChange_Full_vs_Partial"]
        if pd.notna(p_e) and p_e < 0.05 and abs(l_pe) >= 0.75:
            if pd.notna(f_p) and f_p < 0.05 and np.sign(l_pe) == np.sign(l_fp) and abs(l_fp) >= 0.5:
                return "Progressive_Gradient"
            return "Early_Onset_PartialEMT"
        if pd.notna(f_p) and f_p < 0.05 and abs(l_fp) >= 0.75:
            return "Late_Onset_FullEMT"
        return "Other"

    res_1b["progression_pattern"] = res_1b.apply(classify_onset, axis=1)
    res_1b.index.name = "ensembl_gene_id"

    # Attach dual-ID annotations
    for df_out, fname in [
        (res_1a, "gse164488_nbl2_vs_mdck2_deg.csv"),
        (res_1b, "gse164488_emt_3tier_gradient.csv"),
    ]:
        df_out["canine_symbol"] = df_out.index.map(mapper.ens_to_symbol).fillna("")
        # Backfill raw_gene_name from GSE164488 if Ensembl lacked symbol
        raw_sym = id_info["raw_gene_name"].fillna("")
        empty_s = df_out["canine_symbol"] == ""
        df_out.loc[empty_s, "canine_symbol"] = df_out.index[empty_s].map(raw_sym).fillna("")
        df_out["human_ortholog"] = df_out.index.map(mapper.ens_to_human).fillna("")
        df_out.to_csv(TAB / fname)

    n_mono = ((res_1b["padj_ordinal"] < 0.05) & res_1b["strict_monotonic"] & (res_1b["lfc_per_tier"].abs() >= 0.5)).sum()
    print(f"  3-tier monotonic DEGs (FDR<0.05, |LFC/tier|>=0.5, strict monotonic): {n_mono:,}")
    print("  Pattern breakdown among FDR_ord<0.05:", res_1b.loc[res_1b["padj_ordinal"] < 0.05, "progression_pattern"].value_counts().to_dict())
    return res_1a, res_1b, log2_cpm


# ---------------------------------------------------------------------------
# 2. PMC11649150: WT High-Tumorigenic (A) vs Bcl-xL KO BY-02 Non-Tumorigenic (B)
# ---------------------------------------------------------------------------
def parse_pmc11649150(mapper: CanineAnnotationMapper) -> pd.DataFrame:
    print("\n=== [Cohort 2] PMC11649150: WT High-Tumorigenic vs Bcl-xL KO Low-Tumorigenic MDCK ===")
    df = pd.read_csv(RAW / "PMC11649150/extracted/B_vs_A.gene_DE.addAnno.xls", sep="\t", low_memory=False)
    df = df.rename(columns={
        "Gene id": "pmc_gene_id",
        "MeanTPM (A)": "tpm_WT_HighTumor",
        "MeanTPM (B)": "tpm_BY02_LowTumor",
        "log2FoldChange": "lfc_B_vs_A_raw",
        "pValue": "pvalue",
        "qValue": "padj",
    })
    df["pmc_symbol_upper"] = df["pmc_gene_id"].astype(str).str.strip().str.upper()

    # Empirically verified direction: Group A = WT (BCL2L1 TPM=161.5), Group B = Bcl-xL KO BY-02 (BCL2L1 TPM=6.6)
    bcl_row = df[df["pmc_symbol_upper"] == "BCL2L1"].iloc[0]
    assert bcl_row["tpm_WT_HighTumor"] > 10 * bcl_row["tpm_BY02_LowTumor"], "PMC11649150 direction assertion failed!"
    print(f"  [VERIFIED] BCL2L1 TPM: WT(A)={bcl_row['tpm_WT_HighTumor']:.2f} vs BY-02(B)={bcl_row['tpm_BY02_LowTumor']:.2f}")

    # Align positive = UP in High-Tumorigenic WT vs Low-Tumorigenic BY-02
    df["lfc_high_vs_low_raw"] = -pd.to_numeric(df["lfc_B_vs_A_raw"], errors="coerce")
    # Regularized log2FC with pseudocount=0.5 TPM to avoid zero-inflation artifacts (±15 LFC from 0.0001 pseudocount)
    df["lfc_high_vs_low_reg"] = np.log2((df["tpm_WT_HighTumor"] + 0.5) / (df["tpm_BY02_LowTumor"] + 0.5))
    df["max_tpm"] = np.maximum(df["tpm_WT_HighTumor"], df["tpm_BY02_LowTumor"])
    df["padj"] = pd.to_numeric(df["padj"], errors="coerce").fillna(1.0)
    df["pvalue"] = pd.to_numeric(df["pvalue"], errors="coerce").fillna(1.0)
    # Signed Wald-like score from p-value & regularized LFC direction
    z_mag = stats.norm.isf(np.clip(df["pvalue"] / 2.0, 1e-300, 0.5))
    df["signed_z"] = np.sign(df["lfc_high_vs_low_reg"]) * np.minimum(z_mag, 35.0)

    # Map to canine Ensembl ID and human ortholog
    df["ensembl_gene_id"] = df["pmc_symbol_upper"].map(mapper.symbol_upper_to_ens).fillna("")
    df["human_ortholog"] = df["ensembl_gene_id"].map(mapper.ens_to_human).fillna("")
    # Backfill direct human symbol when PMC symbol is a standard non-LOC symbol
    miss_h = (df["human_ortholog"] == "") & (~df["pmc_symbol_upper"].str.startswith("LOC"))
    df.loc[miss_h, "human_ortholog"] = df.loc[miss_h, "pmc_symbol_upper"]

    out = df[[
        "pmc_gene_id", "ensembl_gene_id", "human_ortholog",
        "tpm_WT_HighTumor", "tpm_BY02_LowTumor", "max_tpm",
        "lfc_high_vs_low_raw", "lfc_high_vs_low_reg", "pvalue", "padj", "signed_z", "GeneDescription"
    ]].copy()
    out.to_csv(TAB / "pmc11649150_wt_vs_bclxlko_aligned.csv", index=False)
    n_sig = ((out["padj"] < 0.05) & (out["lfc_high_vs_low_reg"].abs() >= 0.5) & (out["max_tpm"] >= 1.0)).sum()
    print(f"  Aligned PMC11649150 expressed DEGs (q<0.05, |LFC_reg|>=0.5, maxTPM>=1): {n_sig:,}")
    return out


# ---------------------------------------------------------------------------
# 3. GSE14837: MDCK Early Passage vs Late Passage (Affymetrix Canine 2.0)
# ---------------------------------------------------------------------------
def analyze_gse14837(mapper: CanineAnnotationMapper) -> pd.DataFrame:
    print("\n=== [Cohort 3] GSE14837: MDCK Early Passage (n=3) vs Late Passage (n=3) ===")
    # Parse GPL3738 probe -> gene symbol
    gpl_lines = []
    in_tbl = False
    with gzip.open(RAW / "GSE14837/GPL3738.annot.gz", "rt", errors="ignore") as f:
        for line in f:
            if line.startswith("!platform_table_begin"):
                in_tbl = True
                continue
            if line.startswith("!platform_table_end"):
                break
            if in_tbl:
                gpl_lines.append(line)
    import io
    gpl = pd.read_csv(io.StringIO("".join(gpl_lines)), sep="\t", dtype=str, low_memory=False)
    gpl["symbol_clean"] = gpl["Gene symbol"].fillna("").str.split("///").str[0].str.strip().str.upper()
    probe_to_sym = dict(zip(gpl["ID"], gpl["symbol_clean"]))

    # Parse series matrix
    mat_lines = []
    titles, gsms = [], []
    in_tbl = False
    with gzip.open(RAW / "GSE14837/GSE14837_series_matrix.txt.gz", "rt", errors="ignore") as f:
        for line in f:
            if line.startswith("!Sample_title\t"):
                titles = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_geo_accession\t"):
                gsms = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!series_matrix_table_begin"):
                in_tbl = True
                continue
            elif line.startswith("!series_matrix_table_end"):
                break
            elif in_tbl:
                mat_lines.append(line)
    expr = pd.read_csv(io.StringIO("".join(mat_lines)), sep="\t", index_col=0)
    expr.index = expr.index.astype(str).str.strip('"')
    expr.columns = [c.strip('"') for c in expr.columns]

    early_cols = [g for g, t in zip(gsms, titles) if "early" in t.lower()]
    late_cols = [g for g, t in zip(gsms, titles) if "late" in t.lower()]
    print(f"  Early={early_cols}, Late={late_cols}; probes={len(expr):,}")

    # Check if values are already log2-scale (max < 30 -> log2; otherwise log2 transform)
    if np.nanmax(expr.to_numpy()) > 30:
        expr = np.log2(np.maximum(expr, 1.0))

    expr["symbol"] = expr.index.map(probe_to_sym).fillna("")
    expr = expr[(expr["symbol"] != "") & (~expr["symbol"].str.startswith("---"))].copy()
    # Collapse probes per gene by highest variance/mean (max mean expression among probes)
    expr["mean_val"] = expr[early_cols + late_cols].mean(axis=1)
    expr_gene = expr.sort_values("mean_val", ascending=False).drop_duplicates(subset=["symbol"], keep="first")
    expr_gene = expr_gene.set_index("symbol")[early_cols + late_cols]

    res = moderated_ttest_matrix(expr_gene, early_cols, late_cols).reset_index()
    res = res.rename(columns={"gene": "canine_symbol", "log2FC": "lfc_late_vs_early"})
    res["ensembl_gene_id"] = res["canine_symbol"].map(mapper.symbol_upper_to_ens).fillna("")
    res["human_ortholog"] = res["ensembl_gene_id"].map(mapper.ens_to_human).fillna("")
    miss_h = (res["human_ortholog"] == "") & (~res["canine_symbol"].str.startswith("LOC"))
    res.loc[miss_h, "human_ortholog"] = res.loc[miss_h, "canine_symbol"]

    res.to_csv(TAB / "gse14837_late_vs_early_deg.csv", index=False)
    print(f"  GSE14837 mapped genes={len(res):,}; p<0.05 & |LFC|>=0.5: "
          f"{((res['pval']<0.05)&(res['lfc_late_vs_early'].abs()>=0.5)).sum():,}; "
          f"FDR<0.10: {(res['padj']<0.10).sum():,}")
    return res


# ---------------------------------------------------------------------------
# 4. GSE85534: Fresh vs Cryopreserved MDCK scRNA-seq -> Freeze-Thaw Blacklist
# ---------------------------------------------------------------------------
def analyze_gse85534_freezethaw(mapper: CanineAnnotationMapper, curated: dict) -> pd.DataFrame:
    print("\n=== [Cohort 4] GSE85534: Fresh vs Cryopreserved Canine MDCK scRNA-seq ===")
    fresh = pd.read_csv(RAW / "GSE85534/GSE85534_MDCK_Fresh.tsv.gz", sep="\t", index_col=0)
    cryo = pd.read_csv(RAW / "GSE85534/GSE85534_MDCK_Cryo.tsv.gz", sep="\t", index_col=0)

    all_genes = sorted(set(fresh.index) | set(cryo.index))
    fresh = fresh.reindex(all_genes, fill_value=0)
    cryo = cryo.reindex(all_genes, fill_value=0)

    # Cell QC stats
    n_genes_f = (fresh > 0).sum(axis=0)
    n_umi_f = fresh.sum(axis=0)
    n_genes_c = (cryo > 0).sum(axis=0)
    n_umi_c = cryo.sum(axis=0)
    is_mt = mapper.is_mitochondrial_var(all_genes)
    mt_pct_f = fresh.loc[is_mt].sum(axis=0) / np.maximum(n_umi_f, 1) * 100
    mt_pct_c = cryo.loc[is_mt].sum(axis=0) / np.maximum(n_umi_c, 1) * 100
    print(f"  Fresh (n={fresh.shape[1]}): median UMI={n_umi_f.median():.0f}, median genes={n_genes_f.median():.0f}, median MT%={mt_pct_f.median():.2f}%")
    print(f"  Cryo  (n={cryo.shape[1]}): median UMI={n_umi_c.median():.0f}, median genes={n_genes_c.median():.0f}, median MT%={mt_pct_c.median():.2f}%")

    # Normalize each cell to CP10K + log1p
    f_norm = np.log1p(fresh.div(np.maximum(n_umi_f, 1), axis=1) * 1e4)
    c_norm = np.log1p(cryo.div(np.maximum(n_umi_c, 1), axis=1) * 1e4)

    # Pseudobulk CPM comparison
    pb_f = fresh.sum(axis=1)
    pb_c = cryo.sum(axis=1)
    pb_f_cpm = pb_f / max(pb_f.sum(), 1) * 1e6
    pb_c_cpm = pb_c / max(pb_c.sum(), 1) * 1e6
    lfc_cryo_vs_fresh = np.log2((pb_c_cpm + 1.0) / (pb_f_cpm + 1.0))

    # Single-cell Mann-Whitney U test on expressed genes (detected in >= 5 cells)
    det_total = (fresh > 0).sum(axis=1) + (cryo > 0).sum(axis=1)
    pvals = np.ones(len(all_genes))
    f_arr = f_norm.to_numpy()
    c_arr = c_norm.to_numpy()
    for i in range(len(all_genes)):
        if det_total.iloc[i] >= 5:
            _, p = stats.mannwhitneyu(c_arr[i], f_arr[i], alternative="two-sided")
            pvals[i] = p if np.isfinite(p) else 1.0
    _, padj, _, _ = multipletests(pvals, method="fdr_bh")

    df_ft = pd.DataFrame({
        "ensembl_gene_id": all_genes,
        "canine_symbol": [mapper.ens_to_symbol.get(g, "") for g in all_genes],
        "human_ortholog": [mapper.ens_to_human.get(g, "") for g in all_genes],
        "is_mt": is_mt,
        "pb_cpm_fresh": pb_f_cpm.values,
        "pb_cpm_cryo": pb_c_cpm.values,
        "lfc_cryo_vs_fresh": lfc_cryo_vs_fresh.values,
        "mean_log1p_fresh": f_norm.mean(axis=1).values,
        "mean_log1p_cryo": c_norm.mean(axis=1).values,
        "mwu_pval": pvals,
        "mwu_padj": padj,
        "n_cells_detected": det_total.values,
    })
    prior_stress = set(curated["FreezeThaw_Dissoc_Stress_Prior"])
    df_ft["in_dissoc_stress_prior"] = df_ft["human_ortholog"].isin(prior_stress)
    df_ft["empirical_cryo_perturbed"] = (
        ((df_ft["mwu_pval"] < 0.05) & (df_ft["lfc_cryo_vs_fresh"].abs() >= 0.6))
        | ((df_ft["pb_cpm_fresh"] + df_ft["pb_cpm_cryo"] >= 20) & (df_ft["lfc_cryo_vs_fresh"].abs() >= 1.2))
    )
    df_ft["freeze_thaw_sensitive"] = (
        df_ft["empirical_cryo_perturbed"] | df_ft["in_dissoc_stress_prior"] | df_ft["is_mt"]
    )
    df_ft.to_csv(PROC / "gse85534_fresh_vs_cryo_all.csv", index=False)

    blacklist = df_ft[df_ft["freeze_thaw_sensitive"]].sort_values(
        ["in_dissoc_stress_prior", "mwu_pval"], ascending=[False, True]
    )
    blacklist.to_csv(TAB / "freeze_thaw_sensitive_blacklist.csv", index=False)
    print(f"  Empirical cryo-perturbed genes: {int(df_ft['empirical_cryo_perturbed'].sum()):,}; "
          f"Total freeze-thaw/stress blacklist: {len(blacklist):,}")

    # Plot Fig 3: GSE85534 Fresh vs Cryo conservation & perturbation diagnostic
    plt = setup_pub_style()
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.2))

    # Panel A: Pseudobulk correlation Fresh vs Cryo
    ax = axes[0]
    x = np.log2(df_ft["pb_cpm_fresh"] + 1)
    y = np.log2(df_ft["pb_cpm_cryo"] + 1)
    r_val = np.corrcoef(x, y)[0, 1]
    ax.scatter(x[~df_ft["freeze_thaw_sensitive"]], y[~df_ft["freeze_thaw_sensitive"]],
               s=5, alpha=0.25, color="#6c757d", rasterized=True, label="Stable genes")
    sens = df_ft["empirical_cryo_perturbed"]
    ax.scatter(x[sens], y[sens], s=14, alpha=0.75, color="#d62728", label=f"Cryo-shifted (n={sens.sum()})")
    pri = df_ft["in_dissoc_stress_prior"]
    ax.scatter(x[pri], y[pri], s=26, alpha=0.95, color="#ff7f0e", edgecolor="black", linewidth=0.4,
               label=f"Stress/IEG prior (n={pri.sum()})")
    ax.plot([0, 15], [0, 15], "--", color="#222222", lw=0.8)
    ax.set_xlabel("Fresh MDCK Pseudobulk log2(CPM+1)")
    ax.set_ylabel("Cryo MDCK Pseudobulk log2(CPM+1)")
    ax.set_title(f"A. GSE85534 Global Conservation (r = {r_val:.3f})", fontweight="bold")
    ax.legend(fontsize=8, frameon=True, loc="upper left")

    # Panel B: QC metrics Fresh vs Cryo
    ax = axes[1]
    qc_df = pd.DataFrame({
        "Condition": ["Fresh"] * len(mt_pct_f) + ["Cryopreserved"] * len(mt_pct_c),
        "MT%": np.concatenate([mt_pct_f.values, mt_pct_c.values]),
        "Detected Genes": np.concatenate([n_genes_f.values, n_genes_c.values]),
    })
    import seaborn as sns
    sns.boxplot(data=qc_df, x="Condition", y="MT%", palette=["#2b8cbe", "#e34a33"], width=0.45, ax=ax, showfliers=False)
    sns.stripplot(data=qc_df, x="Condition", y="MT%", color="#222222", alpha=0.55, size=3.5, ax=ax)
    _, p_mt = stats.mannwhitneyu(mt_pct_f, mt_pct_c)
    ax.set_title(f"B. Mitochondrial % Shift (MWU p={p_mt:.3g})", fontweight="bold")
    ax.set_xlabel("")

    # Panel C: Top Freeze-Thaw Perturbed Genes
    ax = axes[2]
    top_ft = df_ft[df_ft["empirical_cryo_perturbed"] & (df_ft["human_ortholog"] != "") & (df_ft["pb_cpm_fresh"] + df_ft["pb_cpm_cryo"] >= 30)].copy()
    top_ft["abs_lfc"] = top_ft["lfc_cryo_vs_fresh"].abs()
    top_ft = top_ft.sort_values("abs_lfc", ascending=False).head(15).sort_values("lfc_cryo_vs_fresh")
    colors = ["#d62728" if v > 0 else "#1f77b4" for v in top_ft["lfc_cryo_vs_fresh"]]
    ax.barh(top_ft["human_ortholog"], top_ft["lfc_cryo_vs_fresh"], color=colors, alpha=0.85)
    ax.axvline(0, color="#333333", lw=0.8)
    ax.set_xlabel("log2FC (Cryopreserved / Fresh)")
    ax.set_title("C. Top Cryo-Sensitive MDCK Genes", fontweight="bold")

    fig.suptitle("GSE85534 Canine MDCK Fresh vs. Cryopreserved Single-Cell Stability Audit", fontsize=13, fontweight="bold", y=1.02)
    plt.tight_layout()
    fig.savefig(FIG / "fig3_gse85534_freezethaw_stability.png")
    fig.savefig(FIG / "fig3_gse85534_freezethaw_stability.pdf")
    plt.close(fig)
    return df_ft


# ---------------------------------------------------------------------------
# 5. Cross-Cohort Consensus, Pathway GSEA, TF/PROGENy Activity & 3-Tier Markers
# ---------------------------------------------------------------------------
def run_pathway_and_tf_inference(res_1a, res_1b, pmc_df, gse14837_df, hallmark):
    import gseapy as gp
    import decoupler as dc

    print("\n=== [Pathways & TFs] Multi-Cohort Hallmark GSEA + PROGENy + CollecTRI ===")

    # Build human-symbol ranked stat vectors for each cohort (collapsing duplicates by max |stat|)
    def collapse_rank(df, sym_col, stat_col):
        sub = df[[sym_col, stat_col]].dropna().copy()
        sub[sym_col] = sub[sym_col].astype(str).str.strip().str.upper()
        sub = sub[(sub[sym_col] != "") & np.isfinite(sub[stat_col])]
        sub["abs_s"] = sub[stat_col].abs()
        sub = sub.sort_values("abs_s", ascending=False).drop_duplicates(subset=[sym_col], keep="first")
        return sub.set_index(sym_col)[stat_col].sort_values(ascending=False)

    ranks = {
        "GSE164488_NBL2_vs_MDCKII": collapse_rank(res_1a, "human_ortholog", "stat"),
        "GSE164488_EMT_3Tier": collapse_rank(res_1b, "human_ortholog", "stat_ordinal"),
        "PMC11649150_WT_vs_BclxLKO": collapse_rank(pmc_df[pmc_df["max_tpm"] >= 0.5], "human_ortholog", "signed_z"),
        "GSE14837_Late_vs_Early": collapse_rank(gse14837_df, "human_ortholog", "t_mod"),
    }

    # Preranked GSEA on MSigDB Hallmark
    gsea_rows = []
    for cname, rser in ranks.items():
        print(f"  [GSEA] Running Hallmark prerank on {cname} ({len(rser):,} human orthologs)...")
        pre = gp.prerank(
            rnk=rser,
            gene_sets=hallmark,
            min_size=10,
            max_size=500,
            permutation_num=500,
            seed=42,
            outdir=None,
            verbose=False,
        )
        gdf = pre.res2d.copy()
        gdf["cohort"] = cname
        gsea_rows.append(gdf)
    gsea_all = pd.concat(gsea_rows, ignore_index=True)
    gsea_all.to_csv(TAB / "hallmark_gsea_multicohort.csv", index=False)

    # Combine ranked stats into a 4 x genes matrix for decoupler PROGENy & CollecTRI
    all_syms = sorted(set().union(*[set(s.index) for s in ranks.values()]))
    mat = pd.DataFrame({k: s.reindex(all_syms).fillna(0.0) for k, s in ranks.items()}).T  # cohorts x genes

    # PROGENy 14 signaling pathways
    progeny_net = dc.op.progeny(organism="human", top=500)
    pw_acts, pw_pvals = dc.mt.ulm(data=mat, net=progeny_net, tmin=5)
    pw_long = pw_acts.reset_index().melt(id_vars="index", var_name="pathway", value_name="activity_score").rename(columns={"index": "cohort"})
    pw_p_long = pw_pvals.reset_index().melt(id_vars="index", var_name="pathway", value_name="pvalue").rename(columns={"index": "cohort"})
    pw_df = pw_long.merge(pw_p_long, on=["cohort", "pathway"])
    pw_df.to_csv(TAB / "progeny_pathway_activity.csv", index=False)
    print(f"  [PROGENy] Computed {pw_acts.shape[1]} pathways across {pw_acts.shape[0]} contrasts.")

    # CollecTRI transcription factors
    collectri_net = dc.op.collectri(organism="human")
    tf_acts, tf_pvals = dc.mt.ulm(data=mat, net=collectri_net, tmin=8)
    tf_long = tf_acts.reset_index().melt(id_vars="index", var_name="tf", value_name="activity_score").rename(columns={"index": "cohort"})
    tf_p_long = tf_pvals.reset_index().melt(id_vars="index", var_name="tf", value_name="pvalue").rename(columns={"index": "cohort"})
    tf_df = tf_long.merge(tf_p_long, on=["cohort", "tf"])
    tf_df.to_csv(TAB / "collectri_tf_activity.csv", index=False)
    print(f"  [CollecTRI] Computed {tf_acts.shape[1]} TFs across {tf_acts.shape[0]} contrasts.")

    return gsea_all, pw_acts, pw_pvals, tf_acts, tf_pvals


def integrate_consensus_and_3tiers(
    res_1a: pd.DataFrame,
    res_1b: pd.DataFrame,
    pmc_df: pd.DataFrame,
    gse14837_df: pd.DataFrame,
    ft_df: pd.DataFrame,
    mapper: CanineAnnotationMapper,
    curated: dict,
    pw_acts: pd.DataFrame,
    pw_pvals: pd.DataFrame,
    tf_acts: pd.DataFrame,
    tf_pvals: pd.DataFrame,
):
    print("\n=== [Integration] Cross-Cohort Consensus & Three-Tier Biomarker Panel ===")
    surf = pd.read_csv(RES / "human_surfaceome.tsv", sep="\t")
    surf_map = surf.set_index("human_symbol").to_dict("index")

    # Anchor master table on GSE164488 dual-ID genes (canine ENSCAFG + canine_symbol + human_ortholog)
    # Collapse cohort 2 & 3 by human_ortholog (and also match by ensembl_gene_id where available)
    base = res_1b.reset_index()[[
        "ensembl_gene_id", "canine_symbol", "human_ortholog",
        "baseMean_Full_vs_Epi", "lfc_per_tier", "stat_ordinal", "padj_ordinal",
        "log2FoldChange_Partial_vs_Epi", "padj_Partial_vs_Epi",
        "log2FoldChange_Full_vs_Partial", "padj_Full_vs_Partial",
        "mean_lcpm_T0", "mean_lcpm_T1", "mean_lcpm_T2",
        "strict_monotonic", "spearman_rho_3tier", "within_rep_cv_median", "within_rep_cv_max",
        "progression_pattern",
    ]].copy()

    # Merge 1A (NBL2 vs MDCK-II)
    r1a_sub = res_1a.reset_index()[["ensembl_gene_id", "log2FoldChange", "stat", "padj"]].rename(
        columns={"log2FoldChange": "lfc_nbl2_vs_ii", "stat": "stat_nbl2_vs_ii", "padj": "padj_nbl2_vs_ii"}
    )
    cons = base.merge(r1a_sub, on="ensembl_gene_id", how="left")

    # Merge Cohort 2 (PMC11649150 WT vs Bcl-xL KO) via human_ortholog (best expressed / largest |signed_z|)
    pmc_dedup = pmc_df[pmc_df["human_ortholog"] != ""].copy()
    pmc_dedup["abs_z"] = pmc_dedup["signed_z"].abs()
    pmc_dedup = pmc_dedup.sort_values(["max_tpm", "abs_z"], ascending=False).drop_duplicates("human_ortholog", keep="first")
    pmc_sub = pmc_dedup[[
        "human_ortholog", "tpm_WT_HighTumor", "tpm_BY02_LowTumor",
        "lfc_high_vs_low_reg", "padj", "signed_z"
    ]].rename(columns={"padj": "padj_pmc", "signed_z": "z_pmc"})
    cons = cons.merge(pmc_sub, on="human_ortholog", how="left")

    # Merge Cohort 3 (GSE14837 Late vs Early) via human_ortholog
    g14_dedup = gse14837_df[gse14837_df["human_ortholog"] != ""].copy()
    g14_dedup["abs_t"] = g14_dedup["t_mod"].abs()
    g14_dedup = g14_dedup.sort_values("abs_t", ascending=False).drop_duplicates("human_ortholog", keep="first")
    g14_sub = g14_dedup[["human_ortholog", "lfc_late_vs_early", "t_mod", "pval", "padj"]].rename(
        columns={"t_mod": "t_late_vs_early", "pval": "pval_late_vs_early", "padj": "padj_late_vs_early"}
    )
    cons = cons.merge(g14_sub, on="human_ortholog", how="left")

    # Merge Cohort 4 (GSE85534 Freeze-Thaw stability)
    ft_sub = ft_df[["ensembl_gene_id", "lfc_cryo_vs_fresh", "mwu_pval", "freeze_thaw_sensitive"]].drop_duplicates("ensembl_gene_id")
    cons = cons.merge(ft_sub, on="ensembl_gene_id", how="left")
    prior_stress = set(curated["FreezeThaw_Dissoc_Stress_Prior"])
    cons["freeze_thaw_sensitive"] = cons["freeze_thaw_sensitive"].fillna(False) | cons["human_ortholog"].isin(prior_stress)

    # Cell cycle flag (Tirosh S/G2M union MSigDB Hallmark E2F Targets & G2M Checkpoint for strict cycle independence)
    cc_genes = (
        set(curated["CellCycle_S"])
        | set(curated["CellCycle_G2M"])
        | set(curated.get("HALLMARK_E2F_Targets", []))
        | set(curated.get("HALLMARK_G2_M_Checkpoint", []))
    )
    cons["is_cell_cycle"] = cons["human_ortholog"].isin(cc_genes)

    # Surfaceome annotations
    cons["is_surfaceome"] = cons["human_ortholog"].isin(surf_map)
    cons["facs_priority"] = cons["human_ortholog"].map(lambda h: surf_map[h]["facs_priority"] if h in surf_map else "")
    cons["is_cd_antigen"] = cons["human_ortholog"].map(lambda h: bool(surf_map[h]["is_cd_antigen"]) if h in surf_map else False)
    cons["surface_protein_name"] = cons["human_ortholog"].map(lambda h: surf_map[h]["protein_name"] if h in surf_map else "")

    # Curated biological axis membership
    axes_sets = {
        "Epithelial_TJ": set(curated["MDCK_Epithelial_Polarity_TJ"]),
        "Partial_EMT": set(curated["MDCK_Partial_Hybrid_EMT"]),
        "Full_EMT": set(curated["MDCK_Full_Mesenchymal_EMT"]),
        "AntiApoptosis": set(curated["Mito_AntiApoptosis"]),
        "ProApoptosis": set(curated["Mito_ProApoptosis"]),
        "Anoikis_Res": set(curated["Anoikis_Resistance"]),
        "Stemness": set(curated["Stemness_Plasticity"]),
    }
    def tag_axes(h):
        hits = [k for k, s in axes_sets.items() if h in s]
        return ";".join(hits)
    cons["functional_axes"] = cons["human_ortholog"].map(tag_axes)

    # Evidence votes across the 4 independent contrasts (positive = High-Tumorigenic / Malignant; negative = Low-Tumorigenic / Epithelial)
    c1_up = (cons["padj_nbl2_vs_ii"] < 0.05) & (cons["lfc_nbl2_vs_ii"] >= 0.5)
    c1_dn = (cons["padj_nbl2_vs_ii"] < 0.05) & (cons["lfc_nbl2_vs_ii"] <= -0.5)
    c2_up = (cons["padj_ordinal"] < 0.05) & (cons["lfc_per_tier"] >= 0.4) & (cons["strict_monotonic"])
    c2_dn = (cons["padj_ordinal"] < 0.05) & (cons["lfc_per_tier"] <= -0.4) & (cons["strict_monotonic"])
    c3_up = (cons["padj_pmc"] < 0.05) & (cons["lfc_high_vs_low_reg"] >= 0.4)
    c3_dn = (cons["padj_pmc"] < 0.05) & (cons["lfc_high_vs_low_reg"] <= -0.4)
    c4_up = (cons["pval_late_vs_early"] < 0.05) & (cons["lfc_late_vs_early"] >= 0.35)
    c4_dn = (cons["pval_late_vs_early"] < 0.05) & (cons["lfc_late_vs_early"] <= -0.35)

    cons["n_cohorts_high"] = c1_up.astype(int) + c2_up.astype(int) + c3_up.astype(int) + c4_up.astype(int)
    cons["n_cohorts_low"] = c1_dn.astype(int) + c2_dn.astype(int) + c3_dn.astype(int) + c4_dn.astype(int)

    # Standardized signed meta-Z across the 4 contrasts (Winsorized at ±10 per cohort so one huge cohort cannot dominate)
    def clip_z(s):
        return np.clip(pd.to_numeric(s, errors="coerce").fillna(0.0), -10.0, 10.0)

    z_nbl2 = clip_z(cons["stat_nbl2_vs_ii"])
    z_emt = clip_z(cons["stat_ordinal"])
    z_pmc = clip_z(cons["z_pmc"])
    z_pass = clip_z(cons["t_late_vs_early"])
    cons["meta_signed_score"] = (1.1 * z_nbl2 + 1.2 * z_emt + 1.3 * z_pmc + 0.8 * z_pass) / np.sqrt(1.1**2 + 1.2**2 + 1.3**2 + 0.8**2)

    # Determine direction & net concordant cohort support (penalize conflicting directions)
    cons["direction"] = np.where(
        (cons["n_cohorts_high"] >= 2) & (cons["n_cohorts_low"] == 0),
        "High_Tumorigenic",
        np.where(
            (cons["n_cohorts_low"] >= 2) & (cons["n_cohorts_high"] == 0),
            "Low_Tumorigenic_Epithelial",
            np.where(cons["meta_signed_score"] >= 3.0, "High_Candidate_Mixed",
                     np.where(cons["meta_signed_score"] <= -3.0, "Low_Candidate_Mixed", "Neutral")),
        ),
    )
    cons["concordant_cohorts"] = np.where(
        cons["direction"] == "High_Tumorigenic", cons["n_cohorts_high"],
        np.where(cons["direction"] == "Low_Tumorigenic_Epithelial", cons["n_cohorts_low"], 0)
    )

    cons = cons.sort_values(["concordant_cohorts", "meta_signed_score"], ascending=[False, False])
    cons.to_csv(TAB / "cross_cohort_consensus_genes.csv", index=False)

    n_high = (cons["direction"] == "High_Tumorigenic").sum()
    n_low = (cons["direction"] == "Low_Tumorigenic_Epithelial").sum()
    print(f"  Strict concordant (>=2 cohorts, 0 conflicts): High_Tumorigenic={n_high:,}, Low_Tumorigenic={n_low:,}")
    print(f"  >=3 concordant cohorts: High={((cons['direction']=='High_Tumorigenic')&(cons['concordant_cohorts']>=3)).sum():,}, "
          f"Low={((cons['direction']=='Low_Tumorigenic_Epithelial')&(cons['concordant_cohorts']>=3)).sum():,}")

    # --- Tier 1: Cell Surface Protein Markers (FACS sorting panel for rare subpopulations) ---
    t1_pool = cons[
        cons["is_surfaceome"]
        & cons["direction"].isin(["High_Tumorigenic", "Low_Tumorigenic_Epithelial"])
        & (~cons["is_cell_cycle"])
        & (~cons["freeze_thaw_sensitive"])
        & (cons["baseMean_Full_vs_Epi"] >= 50)
        & (cons["within_rep_cv_median"] <= 0.20)
    ].copy()
    t1_pool["abs_meta"] = t1_pool["meta_signed_score"].abs()
    t1_pool["is_high_facs"] = t1_pool["facs_priority"].str.startswith("High").astype(int)
    t1_high = t1_pool[t1_pool["direction"] == "High_Tumorigenic"].sort_values(
        ["concordant_cohorts", "is_high_facs", "abs_meta"], ascending=False
    ).head(30)
    t1_low = t1_pool[t1_pool["direction"] == "Low_Tumorigenic_Epithelial"].sort_values(
        ["concordant_cohorts", "is_high_facs", "abs_meta"], ascending=False
    ).head(30)
    tier1 = pd.concat([t1_high, t1_low], ignore_index=True)
    tier1["tier_role"] = np.where(
        tier1["direction"] == "High_Tumorigenic",
        "FACS Positive-Sort: Rare High-Tumorigenic Cells",
        "FACS Positive-Sort: Low-Tumorigenic Epithelial / Negative Gate",
    )
    tier1.to_csv(TAB / "tier1_surfaceome_facs_markers.csv", index=False)

    # --- Tier 2: High-SNR Monotonic qPCR / Transcript QC Panel ---
    t2_pool = cons[
        cons["direction"].isin(["High_Tumorigenic", "Low_Tumorigenic_Epithelial"])
        & (~cons["is_cell_cycle"])
        & (~cons["freeze_thaw_sensitive"])
        & (cons["strict_monotonic"])
        & (cons["baseMean_Full_vs_Epi"] >= 150)
        & (cons["within_rep_cv_median"] <= 0.12)
        & (cons["spearman_rho_3tier"].abs() >= 0.70)
    ].copy()
    t2_pool["abs_meta"] = t2_pool["meta_signed_score"].abs()
    t2_pool["qc_snr_score"] = t2_pool["abs_meta"] * t2_pool["spearman_rho_3tier"].abs() / (t2_pool["within_rep_cv_median"] + 0.02)
    t2_high = t2_pool[t2_pool["direction"] == "High_Tumorigenic"].sort_values(
        ["concordant_cohorts", "qc_snr_score"], ascending=False
    ).head(25)
    t2_low = t2_pool[t2_pool["direction"] == "Low_Tumorigenic_Epithelial"].sort_values(
        ["concordant_cohorts", "qc_snr_score"], ascending=False
    ).head(25)
    tier2 = pd.concat([t2_high, t2_low], ignore_index=True)
    tier2["tier_role"] = np.where(
        tier2["direction"] == "High_Tumorigenic",
        "qPCR QC Risk Marker (Higher = Stronger Tumorigenicity)",
        "qPCR QC Safety Marker (Higher = Lower Tumorigenicity)",
    )
    tier2.to_csv(TAB / "tier2_qpcr_qc_panel.csv", index=False)

    # --- Tier 3: Upstream Master Regulators (TFs & PROGENy Signaling Pathways) ---
    tf_summary = pd.DataFrame({
        "regulator": tf_acts.columns,
        "type": "Transcription_Factor (CollecTRI)",
        "score_NBL2_vs_II": tf_acts.loc["GSE164488_NBL2_vs_MDCKII"].values,
        "score_EMT_3Tier": tf_acts.loc["GSE164488_EMT_3Tier"].values,
        "score_WT_vs_BclxLKO": tf_acts.loc["PMC11649150_WT_vs_BclxLKO"].values,
        "score_Late_vs_Early": tf_acts.loc["GSE14837_Late_vs_Early"].values,
        "p_NBL2_vs_II": tf_pvals.loc["GSE164488_NBL2_vs_MDCKII"].values,
        "p_EMT_3Tier": tf_pvals.loc["GSE164488_EMT_3Tier"].values,
        "p_WT_vs_BclxLKO": tf_pvals.loc["PMC11649150_WT_vs_BclxLKO"].values,
        "p_Late_vs_Early": tf_pvals.loc["GSE14837_Late_vs_Early"].values,
    })
    pw_summary = pd.DataFrame({
        "regulator": pw_acts.columns,
        "type": "Signaling_Pathway (PROGENy)",
        "score_NBL2_vs_II": pw_acts.loc["GSE164488_NBL2_vs_MDCKII"].values,
        "score_EMT_3Tier": pw_acts.loc["GSE164488_EMT_3Tier"].values,
        "score_WT_vs_BclxLKO": pw_acts.loc["PMC11649150_WT_vs_BclxLKO"].values,
        "score_Late_vs_Early": pw_acts.loc["GSE14837_Late_vs_Early"].values,
        "p_NBL2_vs_II": pw_pvals.loc["GSE164488_NBL2_vs_MDCKII"].values,
        "p_EMT_3Tier": pw_pvals.loc["GSE164488_EMT_3Tier"].values,
        "p_WT_vs_BclxLKO": pw_pvals.loc["PMC11649150_WT_vs_BclxLKO"].values,
        "p_Late_vs_Early": pw_pvals.loc["GSE14837_Late_vs_Early"].values,
    })
    t3_all = pd.concat([pw_summary, tf_summary], ignore_index=True)
    score_cols = ["score_NBL2_vs_II", "score_EMT_3Tier", "score_WT_vs_BclxLKO", "score_Late_vs_Early"]
    p_cols = ["p_NBL2_vs_II", "p_EMT_3Tier", "p_WT_vs_BclxLKO", "p_Late_vs_Early"]
    t3_all["mean_activity"] = t3_all[score_cols].mean(axis=1)
    t3_all["n_sig_pos"] = sum((t3_all[sc] > 1.5) & (t3_all[pc] < 0.05) for sc, pc in zip(score_cols, p_cols))
    t3_all["n_sig_neg"] = sum((t3_all[sc] < -1.5) & (t3_all[pc] < 0.05) for sc, pc in zip(score_cols, p_cols))
    t3_all["concordant_sig"] = np.maximum(t3_all["n_sig_pos"], t3_all["n_sig_neg"])
    t3_all["abs_mean"] = t3_all["mean_activity"].abs()
    tier3 = pd.concat([
        t3_all[t3_all["type"].str.startswith("Signaling")].sort_values("mean_activity", ascending=False),
        t3_all[t3_all["type"].str.startswith("Transcription") & (t3_all["concordant_sig"] >= 2)].sort_values("abs_mean", ascending=False).head(40),
    ], ignore_index=True)
    tier3.to_csv(TAB / "tier3_upstream_tf_pathway_switches.csv", index=False)

    # Export unified multi-sheet Excel deliverable
    with pd.ExcelWriter(TAB / "mdck_biomarker_panel_3tiers.xlsx", engine="openpyxl") as writer:
        tier1.to_excel(writer, sheet_name="Tier1_Surfaceome_FACS", index=False)
        tier2.to_excel(writer, sheet_name="Tier2_qPCR_QC_Panel", index=False)
        tier3.to_excel(writer, sheet_name="Tier3_Upstream_TF_Pathways", index=False)
        cons[cons["concordant_cohorts"] >= 2].head(500).to_excel(writer, sheet_name="Consensus_Top500", index=False)

    print(f"  [OK] Tier 1 Surfaceome FACS markers: {len(tier1)} (High={len(t1_high)}, Low={len(t1_low)})")
    print(f"  [OK] Tier 2 qPCR QC markers:         {len(tier2)} (High={len(t2_high)}, Low={len(t2_low)})")
    print(f"  [OK] Tier 3 Upstream switches:       {len(tier3)}")
    print("  Top Tier 1 High-Tumorigenic Surfaceome:", list(t1_high["human_ortholog"].head(10)))
    print("  Top Tier 1 Low-Tumorigenic Surfaceome: ", list(t1_low["human_ortholog"].head(10)))
    print("  Top Tier 2 High qPCR QC:", list(t2_high["human_ortholog"].head(10)))
    print("  Top Tier 2 Low qPCR QC: ", list(t2_low["human_ortholog"].head(10)))
    return cons, tier1, tier2, tier3


# ---------------------------------------------------------------------------
# 6. Publication-Quality Bulk Multi-Cohort Figures
# ---------------------------------------------------------------------------
def plot_bulk_figures(log2_cpm, meta, res_1a, res_1b, cons, tier1, tier2, gsea_all, pw_acts, tf_acts):
    import seaborn as sns
    from sklearn.decomposition import PCA
    plt = setup_pub_style()

    # === Figure 1: GSE164488 PCA + 3-tier gradient + Cross-Cohort Concordance ===
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 10.5))

    # 1A: PCA of GSE164488 (24 samples)
    ax = axes[0, 0]
    top_var = log2_cpm.var(axis=1).sort_values(ascending=False).head(2000).index
    pca = PCA(n_components=2, random_state=42)
    coords = pca.fit_transform(log2_cpm.loc[top_var].T)
    pdf_pca = meta.copy()
    pdf_pca["PC1"] = coords[:, 0]
    pdf_pca["PC2"] = coords[:, 1]
    palette_p = {"epithelial": "#2b8cbe", "partial EMT": "#fdae6b", "full EMT": "#d7301f"}
    markers_l = {"MDCK-II": "o", "MDCK-NBL2": "^"}
    for cl, mk in markers_l.items():
        for ph, col in palette_p.items():
            sub = pdf_pca[(pdf_pca["cell line"] == cl) & (pdf_pca["phenotype"] == ph)]
            if len(sub):
                ax.scatter(sub["PC1"], sub["PC2"], c=col, marker=mk, s=75, edgecolor="#222222", lw=0.6, label=f"{cl} | {ph}")
    ax.set_xlabel(f"PC1 ({pca.explained_variance_ratio_[0]*100:.1f}%)")
    ax.set_ylabel(f"PC2 ({pca.explained_variance_ratio_[1]*100:.1f}%)")
    ax.set_title("A. GSE164488 PCA: Subline & 3-Tier EMT Progression", fontweight="bold")
    ax.legend(fontsize=7.5, frameon=True, loc="best")

    # 1B: Volcano of GSE164488 Baseline NBL2 vs MDCK-II
    ax = axes[0, 1]
    vdf = res_1a.copy()
    vdf["neglog10p"] = -np.log10(np.clip(vdf["padj"], 1e-50, 1.0))
    sig_up = (vdf["padj"] < 0.05) & (vdf["log2FoldChange"] >= 1.0)
    sig_dn = (vdf["padj"] < 0.05) & (vdf["log2FoldChange"] <= -1.0)
    ax.scatter(vdf.loc[~(sig_up | sig_dn), "log2FoldChange"], vdf.loc[~(sig_up | sig_dn), "neglog10p"],
               s=6, color="#bbbbbb", alpha=0.45, rasterized=True)
    ax.scatter(vdf.loc[sig_up, "log2FoldChange"], vdf.loc[sig_up, "neglog10p"],
               s=10, color="#d7301f", alpha=0.75, rasterized=True, label=f"Up in NBL2 ({sig_up.sum()})")
    ax.scatter(vdf.loc[sig_dn, "log2FoldChange"], vdf.loc[sig_dn, "neglog10p"],
               s=10, color="#2b8cbe", alpha=0.75, rasterized=True, label=f"Up in MDCK-II ({sig_dn.sum()})")
    # Label top biological genes
    lbl_candidates = vdf[vdf["human_ortholog"].isin(["VIM", "CDH1", "CLDN1", "CLDN2", "CLDN4", "FN1", "EGFR", "BCL2L1", "CD44", "CDH2", "EPCAM", "KRT19", "ZEB1", "SNAI2", "MMP2", "SPARC"])]
    for _, r in lbl_candidates.iterrows():
        if r["neglog10p"] > 1.3:
            ax.annotate(r["human_ortholog"], (r["log2FoldChange"], r["neglog10p"]),
                        fontsize=7.5, fontweight="bold", xytext=(3, 3), textcoords="offset points")
    ax.axvline(1, ls="--", lw=0.7, color="#444444")
    ax.axvline(-1, ls="--", lw=0.7, color="#444444")
    ax.axhline(-np.log10(0.05), ls="--", lw=0.7, color="#444444")
    ax.set_xlabel("log2FC (MDCK-NBL2 / MDCK-II, Matched Untreated)")
    ax.set_ylabel("-log10(FDR)")
    ax.set_title("B. Intrinsic Subline Divergence (NBL2 vs. MDCK-II)", fontweight="bold")
    ax.legend(fontsize=8, frameon=True)

    # 1C: 3-Tier Monotonic Expression Trajectories of Top Tier-2 QC Panel Genes
    ax = axes[1, 0]
    top_q_hi = tier2[tier2["direction"] == "High_Tumorigenic"].head(6)
    top_q_lo = tier2[tier2["direction"] == "Low_Tumorigenic_Epithelial"].head(6)
    for _, r in top_q_hi.iterrows():
        vals = np.array([r["mean_lcpm_T0"], r["mean_lcpm_T1"], r["mean_lcpm_T2"]])
        zvals = (vals - vals.mean()) / (vals.std() + 1e-6)
        ax.plot([0, 1, 2], zvals, marker="o", color="#d7301f", alpha=0.75, lw=1.6)
        ax.text(2.04, zvals[2], r["human_ortholog"], fontsize=7.5, color="#b30000", va="center")
    for _, r in top_q_lo.iterrows():
        vals = np.array([r["mean_lcpm_T0"], r["mean_lcpm_T1"], r["mean_lcpm_T2"]])
        zvals = (vals - vals.mean()) / (vals.std() + 1e-6)
        ax.plot([0, 1, 2], zvals, marker="s", color="#2b8cbe", alpha=0.75, lw=1.6)
        ax.text(2.04, zvals[2], r["human_ortholog"], fontsize=7.5, color="#045a8d", va="center")
    ax.set_xticks([0, 1, 2])
    ax.set_xticklabels(["Tier 0\nEpithelial", "Tier 1\nPartial EMT", "Tier 2\nFull EMT"])
    ax.set_xlim(-0.15, 2.55)
    ax.set_ylabel("Row Z-score of log2(CPM+1)")
    ax.set_title("C. Strictly Monotonic Tier-2 QC Markers Across Gradient", fontweight="bold")

    # 1D: Cross-Cohort Directional Scatter (GSE164488 EMT/NBL2 vs PMC11649150 WT/Bcl-xL KO)
    ax = axes[1, 1]
    sc_df = cons.dropna(subset=["lfc_per_tier", "lfc_high_vs_low_reg"]).copy()
    hi_m = sc_df["direction"] == "High_Tumorigenic"
    lo_m = sc_df["direction"] == "Low_Tumorigenic_Epithelial"
    ax.scatter(sc_df.loc[~(hi_m | lo_m), "lfc_per_tier"], sc_df.loc[~(hi_m | lo_m), "lfc_high_vs_low_reg"],
               s=5, color="#cccccc", alpha=0.35, rasterized=True)
    ax.scatter(sc_df.loc[hi_m, "lfc_per_tier"], sc_df.loc[hi_m, "lfc_high_vs_low_reg"],
               s=14, color="#d7301f", alpha=0.75, rasterized=True, label=f"High-Tumorigenic Consensus ({hi_m.sum()})")
    ax.scatter(sc_df.loc[lo_m, "lfc_per_tier"], sc_df.loc[lo_m, "lfc_high_vs_low_reg"],
               s=14, color="#2b8cbe", alpha=0.75, rasterized=True, label=f"Low-Tumorigenic Consensus ({lo_m.sum()})")
    # Label top concordant hits
    top_lbl = pd.concat([
        sc_df[hi_m].sort_values("meta_signed_score", ascending=False).head(8),
        sc_df[lo_m].sort_values("meta_signed_score", ascending=True).head(8),
    ])
    for _, r in top_lbl.iterrows():
        if r["human_ortholog"]:
            ax.annotate(r["human_ortholog"], (r["lfc_per_tier"], r["lfc_high_vs_low_reg"]),
                        fontsize=7.2, fontweight="bold", xytext=(3, 2), textcoords="offset points")
    ax.axhline(0, color="#444444", lw=0.7, ls="--")
    ax.axvline(0, color="#444444", lw=0.7, ls="--")
    ax.set_xlim(-4.5, 4.5)
    ax.set_ylim(-5.5, 5.5)
    ax.set_xlabel("GSE164488 3-Tier Ordinal Slope (log2FC / Tier)")
    ax.set_ylabel("PMC11649150 Regularized log2FC (WT High / Bcl-xL KO Low)")
    ax.set_title("D. Cross-Cohort Concordance (EMT Progression vs. In Vivo Tumorigenicity)", fontweight="bold")
    ax.legend(fontsize=8, frameon=True, loc="upper left")

    fig.suptitle("Multi-Cohort Canine MDCK Bulk Transcriptome Analysis", fontsize=14, fontweight="bold", y=1.01)
    plt.tight_layout()
    fig.savefig(FIG / "fig1_bulk_multicohort_overview.png")
    fig.savefig(FIG / "fig1_bulk_multicohort_overview.pdf")
    plt.close(fig)

    # === Figure 2: Hallmark GSEA + PROGENy/CollecTRI + Tier 1 Surfaceome & Tier 2 QC Heatmap ===
    fig, axes = plt.subplots(1, 3, figsize=(16.5, 6.2), gridspec_kw={"width_ratios": [1.15, 0.95, 1.15]})

    # 2A: Hallmark GSEA NES across 4 cohorts
    ax = axes[0]
    piv_nes = gsea_all.pivot(index="Term", columns="cohort", values="NES").fillna(0.0)
    piv_fdr = gsea_all.pivot(index="Term", columns="cohort", values="FDR q-val").fillna(1.0)
    # Pick top 18 pathways by mean absolute NES & relevance
    piv_nes["score"] = piv_nes.abs().mean(axis=1)
    top_hk = piv_nes.sort_values("score", ascending=False).head(18).drop(columns=["score"])
    top_hk = top_hk.loc[top_hk.mean(axis=1).sort_values(ascending=False).index]
    short_cols = {
        "GSE164488_NBL2_vs_MDCKII": "NBL2/II",
        "GSE164488_EMT_3Tier": "3-Tier\nEMT",
        "PMC11649150_WT_vs_BclxLKO": "WT/KO\nTumor",
        "GSE14837_Late_vs_Early": "Late/Early\nPassage",
    }
    top_hk_disp = top_hk.rename(columns=short_cols)
    fdr_disp = piv_fdr.loc[top_hk.index, top_hk.columns].rename(columns=short_cols)
    annot_stars = fdr_disp.map(lambda q: "**" if q < 0.01 else ("*" if q < 0.05 else ""))
    sns.heatmap(top_hk_disp, cmap="RdBu_r", center=0, vmin=-2.6, vmax=2.6, annot=annot_stars, fmt="",
                cbar_kws={"label": "GSEA NES", "shrink": 0.7}, linewidths=0.4, ax=ax)
    ax.set_title("A. MSigDB Hallmark Enrichment\n(*FDR<0.05, **FDR<0.01)", fontweight="bold")
    ax.set_ylabel("")
    ax.tick_params(axis="y", labelsize=8)

    # 2B: PROGENy 14 Signaling Pathways Activity
    ax = axes[1]
    pw_plot = pw_acts.T.rename(columns=short_cols)
    pw_plot = pw_plot.loc[pw_plot.mean(axis=1).sort_values(ascending=False).index]
    sns.heatmap(pw_plot, cmap="RdBu_r", center=0, vmin=-5, vmax=5, annot=True, fmt=".1f", annot_kws={"size": 7.5},
                cbar_kws={"label": "PROGENy ULM Score", "shrink": 0.7}, linewidths=0.4, ax=ax)
    ax.set_title("B. PROGENy Signaling Activity\nAcross 4 Canine Contrasts", fontweight="bold")
    ax.set_ylabel("")
    ax.tick_params(axis="y", labelsize=8.5)

    # 2C: Tier 1 Surfaceome FACS Candidates Multi-Cohort Signed Z Heatmap
    ax = axes[2]
    t1_show = pd.concat([
        tier1[tier1["direction"] == "High_Tumorigenic"].head(12),
        tier1[tier1["direction"] == "Low_Tumorigenic_Epithelial"].head(12),
    ])
    t1_mat = pd.DataFrame({
        "NBL2/II": np.clip(t1_show["stat_nbl2_vs_ii"].fillna(0), -8, 8).values,
        "3-Tier\nEMT": np.clip(t1_show["stat_ordinal"].fillna(0), -8, 8).values,
        "WT/KO\nTumor": np.clip(t1_show["z_pmc"].fillna(0), -8, 8).values,
        "Late/Early": np.clip(t1_show["t_late_vs_early"].fillna(0), -8, 8).values,
    }, index=[f"{h} {'[CD]' if cd else ''}".strip() for h, cd in zip(t1_show["human_ortholog"], t1_show["is_cd_antigen"])])
    sns.heatmap(t1_mat, cmap="RdBu_r", center=0, vmin=-8, vmax=8,
                cbar_kws={"label": "Signed Stat (Winsorized ±8)", "shrink": 0.7}, linewidths=0.4, ax=ax)
    ax.axhline(12, color="black", lw=1.5)
    ax.set_title("C. Tier-1 Surfaceome FACS Panel\n(Top 12 High vs. Top 12 Low)", fontweight="bold")
    ax.tick_params(axis="y", labelsize=8)

    fig.suptitle("Conserved Pathways, Upstream Regulators & Tier-1 Surfaceome Panel in MDCK", fontsize=13.5, fontweight="bold", y=1.02)
    plt.tight_layout()
    fig.savefig(FIG / "fig2_pathways_tf_and_3tier_markers.png")
    fig.savefig(FIG / "fig2_pathways_tf_and_3tier_markers.pdf")
    plt.close(fig)
    print("[OK] Saved Fig 1, Fig 2, and Fig 3.")


def main():
    mapper = CanineAnnotationMapper()
    with open(RES / "curated_gene_sets.json") as f:
        curated = json.load(f)
    with open(RES / "msigdb_hallmark.json") as f:
        hallmark = json.load(f)

    counts, meta, id_info = parse_gse164488()
    res_1a, res_1b, log2_cpm = run_gse164488_analyses(counts, meta, id_info, mapper)
    pmc_df = parse_pmc11649150(mapper)
    gse14837_df = analyze_gse14837(mapper)
    ft_df = analyze_gse85534_freezethaw(mapper, curated)

    gsea_all, pw_acts, pw_pvals, tf_acts, tf_pvals = run_pathway_and_tf_inference(
        res_1a, res_1b, pmc_df, gse14837_df, hallmark
    )
    cons, tier1, tier2, tier3 = integrate_consensus_and_3tiers(
        res_1a, res_1b, pmc_df, gse14837_df, ft_df, mapper, curated,
        pw_acts, pw_pvals, tf_acts, tf_pvals,
    )
    plot_bulk_figures(log2_cpm, meta, res_1a, res_1b, cons, tier1, tier2, gsea_all, pw_acts, tf_acts)
    print("\n=== Step 02 COMPLETE: Multi-cohort bulk analysis & 3-tier biomarkers finished! ===")


if __name__ == "__main__":
    main()
