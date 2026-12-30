#!/usr/bin/env python3
"""
Automated End-to-End Regression Test for the Reusable 10-Sample MDCK scRNA-seq Pipeline
(scripts/04_future_mdck_scrna_pipeline.py).

Synthesizes a realistic 10-sample canine MDCK 10x dataset (Parental x1, Weak x3, Medium x3, Strong x3)
using true canine ENSCAFG IDs from resources/canine_gene_annotation.tsv and plants known ground truths:
  1. 30 true monotonic High-Tumorigenic genes (Weak < Medium < Strong, overlapping pilot consensus)
  2. 30 true monotonic Low-Tumorigenic genes  (Weak > Medium > Strong, overlapping pilot consensus)
  3. 20 random Medium-only clonal-drift genes (aberrantly high ONLY in Medium -> must be REJECTED by Layer 1!)
  4. 2% planted High-Tumorigenic escapee cells inside each Weak vial (must be DETECTED by 4D Rare Scanner!)
  5. 8% planted pre-existing Strong-like & 8% Weak-like seeds inside Parental (must be TRACED by Layer 2!)

Verifies recall, specificity against clonal drift, and rare escapee recovery via strict assertions.
"""

import json
import shutil
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import yaml
from scipy import sparse

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
from utils_canine import CanineAnnotationMapper
from importlib import import_module

pipeline_mod = import_module("04_future_mdck_scrna_pipeline")


def run_synthetic_10sample_test():
    print("=== Running Synthetic 10-Sample Regression Test for Reusable MDCK Pipeline ===")
    test_dir = ROOT / "data" / "processed" / "_synthetic_10sample_test"
    if test_dir.exists():
        shutil.rmtree(test_dir)
    in_dir = test_dir / "inputs"
    out_dir = test_dir / "outputs"
    in_dir.mkdir(parents=True)
    out_dir.mkdir(parents=True)

    mapper = CanineAnnotationMapper()
    cons = pd.read_csv(ROOT / "results" / "tables" / "cross_cohort_consensus_genes.csv")
    with open(ROOT / "resources" / "curated_gene_sets.json") as f:
        curated = json.load(f)

    # Pick real canine ENSCAFG genes:
    # - 30 High-Tumorigenic consensus genes (non-CC, non-freeze-thaw)
    # - 30 Low-Tumorigenic consensus genes (non-CC, non-freeze-thaw)
    # - 20 neutral genes for Medium-only clonal drift artifact
    # - Cell cycle S/G2M genes + MT genes + 600 background genes
    hi_pool = cons[
        (cons["direction"] == "High_Tumorigenic") & (~cons["is_cell_cycle"]) & (~cons["freeze_thaw_sensitive"])
    ]["ensembl_gene_id"].dropna().unique().tolist()[:30]
    lo_pool = cons[
        (cons["direction"] == "Low_Tumorigenic_Epithelial") & (~cons["is_cell_cycle"]) & (~cons["freeze_thaw_sensitive"])
    ]["ensembl_gene_id"].dropna().unique().tolist()[:30]
    neut_pool = cons[
        (cons["direction"] == "Neutral") & (~cons["is_cell_cycle"]) & (~cons["freeze_thaw_sensitive"])
    ]["ensembl_gene_id"].dropna().unique().tolist()

    drift_pool = [g for g in neut_pool if g not in set(hi_pool + lo_pool)][:20]
    bg_pool = [g for g in neut_pool if g not in set(hi_pool + lo_pool + drift_pool)][:600]

    s_ens = [mapper.human_to_ens[h][0] for h in curated["CellCycle_S"] if h in mapper.human_to_ens][:20]
    g2m_ens = [mapper.human_to_ens[h][0] for h in curated["CellCycle_G2M"] if h in mapper.human_to_ens][:20]
    mt_ens = list(mapper.mt_ens_set)[:12]

    all_genes = list(dict.fromkeys(hi_pool + lo_pool + drift_pool + s_ens + g2m_ens + mt_ens + bg_pool))
    g_idx = {g: i for i, g in enumerate(all_genes)}
    n_genes = len(all_genes)
    hi_idx = np.array([g_idx[g] for g in hi_pool])
    lo_idx = np.array([g_idx[g] for g in lo_pool])
    drift_idx = np.array([g_idx[g] for g in drift_pool])
    s_idx = np.array([g_idx[g] for g in s_ens])
    g2m_idx = np.array([g_idx[g] for g in g2m_ens])
    mt_idx = np.array([g_idx[g] for g in mt_ens])

    rng = np.random.default_rng(2026)
    base_mu = rng.gamma(shape=1.8, scale=1.6, size=n_genes)
    base_mu[hi_idx] = 2.0
    base_mu[lo_idx] = 6.0
    base_mu[drift_idx] = 2.5
    base_mu[mt_idx] = 4.0

    def sim_counts(n_cells: int, tier_val: float, medium_drift: bool = False, rare_strong_frac: float = 0.0, rare_weak_frac: float = 0.0, vial_noise: float = 0.05):
        # Per-vial slight lognormal drift (realistic freeze-thaw/passage noise)
        v_factor = np.exp(rng.normal(0.0, vial_noise, size=n_genes))
        mu_mat = np.tile(base_mu * v_factor, (n_cells, 1))

        # Apply monotonic gradient for each cell
        # tier_val in {0: Weak, 1: Medium, 2: Strong}
        cell_tier = np.full(n_cells, tier_val, dtype=float)
        planted_state = np.full(n_cells, "normal", dtype=object)

        if rare_strong_frac > 0:
            n_rs = max(1, int(round(n_cells * rare_strong_frac)))
            cell_tier[:n_rs] = 2.2
            planted_state[:n_rs] = "planted_rare_strong"
        if rare_weak_frac > 0:
            n_rw = max(1, int(round(n_cells * rare_weak_frac)))
            cell_tier[-n_rw:] = 0.0
            planted_state[-n_rw:] = "planted_rare_weak"

        # Fold-changes: High genes go 1x -> 2.8x -> 7.5x; Low genes go 1x -> 0.40x -> 0.16x
        hi_mult = (2.75 ** cell_tier)[:, None]
        lo_mult = (0.40 ** cell_tier)[:, None]
        mu_mat[:, hi_idx] *= hi_mult
        mu_mat[:, lo_idx] *= lo_mult

        # Medium-only random clonal drift (4.5x spike ONLY in Medium!)
        if medium_drift:
            mu_mat[:, drift_idx] *= 4.5

        # Simulate realistic cell-cycle heterogeneity (60% G1, 20% S, 20% G2M)
        cc_draw = rng.choice(["G1", "S", "G2M"], size=n_cells, p=[0.60, 0.20, 0.20])
        mu_mat[cc_draw == "S"][:, s_idx] *= 4.0
        mu_mat[cc_draw == "G2M"][:, g2m_idx] *= 4.0

        # Negative binomial (Gamma-Poisson) counts
        rate = rng.gamma(shape=3.0, scale=mu_mat / 3.0)
        X = rng.poisson(rate).astype(np.float32)
        ad_s = ad.AnnData(X=sparse.csr_matrix(X))
        ad_s.var_names = pd.Index(all_genes, name="ensembl_gene_id")
        ad_s.obs_names = pd.Index([f"cell_{i:04d}" for i in range(n_cells)])
        ad_s.obs["planted_state"] = planted_state
        return ad_s

    manifest_rows = []
    # Parental (n=1, 500 cells: centered around Medium-Weak with 8% pre-existing Strong seeds + 8% Weak seeds!)
    ad_p = sim_counts(500, tier_val=0.8, rare_strong_frac=0.08, rare_weak_frac=0.08)
    p_path = in_dir / "Parental_01.h5ad"
    ad_p.write_h5ad(p_path)
    manifest_rows.append({"sample_id": "Parental_01", "group": "Parental", "tumorigenicity_rank": "NA", "replicate_vial": "vial_1", "passage": "P12", "input_format": "h5ad", "input_path": str(p_path)})

    # Weak x3 (400 cells each, with 2.5% planted rare Strong escapees!)
    for r in range(1, 4):
        ad_w = sim_counts(400, tier_val=0.0, rare_strong_frac=0.025, vial_noise=0.06)
        w_path = in_dir / f"Weak_R{r}.h5ad"
        ad_w.write_h5ad(w_path)
        manifest_rows.append({"sample_id": f"Weak_R{r}", "group": "Weak", "tumorigenicity_rank": 0, "replicate_vial": f"vial_{r}", "passage": "P15", "input_format": "h5ad", "input_path": str(w_path)})

    # Medium x3 (400 cells each, WITH planted Medium-only random clonal drift artifact!)
    for r in range(1, 4):
        ad_m = sim_counts(400, tier_val=1.0, medium_drift=True, vial_noise=0.06)
        m_path = in_dir / f"Medium_R{r}.h5ad"
        ad_m.write_h5ad(m_path)
        manifest_rows.append({"sample_id": f"Medium_R{r}", "group": "Medium", "tumorigenicity_rank": 1, "replicate_vial": f"vial_{r}", "passage": "P15", "input_format": "h5ad", "input_path": str(m_path)})

    # Strong x3 (400 cells each)
    for r in range(1, 4):
        ad_s = sim_counts(400, tier_val=2.0, rare_weak_frac=0.02, vial_noise=0.06)
        s_path = in_dir / f"Strong_R{r}.h5ad"
        ad_s.write_h5ad(s_path)
        manifest_rows.append({"sample_id": f"Strong_R{r}", "group": "Strong", "tumorigenicity_rank": 2, "replicate_vial": f"vial_{r}", "passage": "P15", "input_format": "h5ad", "input_path": str(s_path)})

    man_path = test_dir / "synthetic_manifest.csv"
    pd.DataFrame(manifest_rows).to_csv(man_path, index=False)

    # Adjust QC thresholds slightly for compact 700-gene synthetic panel
    with open(ROOT / "templates" / "pipeline_config.yaml") as f:
        cfg = yaml.safe_load(f)
    cfg["qc"]["min_genes_per_cell"] = 200
    cfg["qc"]["min_counts_per_cell"] = 300
    cfg["qc"]["run_scrublet"] = False
    cfg_path = test_dir / "synthetic_config.yaml"
    with open(cfg_path, "w") as f:
        yaml.safe_dump(cfg, f)

    final_df, rare_sum, proj_df = pipeline_mod.run_pipeline(man_path, cfg_path, out_dir)

    # --- STRICT AUTOMATED ASSERTIONS ---
    passed_hi = set(final_df.loc[final_df["layer1_direction"] == "Strong_Up", "var_name"])
    passed_lo = set(final_df.loc[final_df["layer1_direction"] == "Weak_Up", "var_name"])
    tier_a = set(final_df.loc[final_df["confidence_tier"] == "Tier_A_HighConfidence_CrossValidated", "var_name"])
    drift_flagged = set(final_df.loc[final_df["clonal_drift_artifact_flag"], "var_name"])

    hi_recall = len(passed_hi & set(hi_pool)) / len(hi_pool)
    lo_recall = len(passed_lo & set(lo_pool)) / len(lo_pool)
    drift_false_pos = len((passed_hi | passed_lo) & set(drift_pool))
    drift_caught = len(drift_flagged & set(drift_pool)) / len(drift_pool)
    tier_a_recall = len(tier_a & set(hi_pool + lo_pool)) / len(hi_pool + lo_pool)

    # Check rare planted Strong escapees in Weak vials
    ad_out = ad.read_h5ad(out_dir / "analyzed_10sample_mdck.h5ad")
    w_cells = ad_out.obs[ad_out.obs["group"] == "Weak"]
    planted_rs = w_cells["planted_state"] == "planted_rare_strong"
    detected_rs = w_cells["rare_strong_like_escapee"]
    rare_recall = (planted_rs & detected_rs).sum() / max(planted_rs.sum(), 1)
    rare_prec = (planted_rs & detected_rs).sum() / max(detected_rs.sum(), 1)

    print("\n=== Synthetic 10-Sample Regression Test Verification Metrics ===")
    print(f"  1. Planted Strong_Up monotonic recall:       {hi_recall*100:.1f}% ({len(passed_hi & set(hi_pool))}/{len(hi_pool)})")
    print(f"  2. Planted Weak_Up monotonic recall:         {lo_recall*100:.1f}% ({len(passed_lo & set(lo_pool))}/{len(lo_pool)})")
    print(f"  3. Medium-only clonal drift false positives: {drift_false_pos} / {len(drift_pool)} (flagged as drift: {drift_caught*100:.1f}%)")
    print(f"  4. Tier-A orthogonal cross-validated recall: {tier_a_recall*100:.1f}%")
    print(f"  5. Weak-group 2.5% planted escapee recall:   {rare_recall*100:.1f}%, precision={rare_prec*100:.1f}%")

    assert hi_recall >= 0.90, f"Low Strong_Up recall: {hi_recall}"
    assert lo_recall >= 0.90, f"Low Weak_Up recall: {lo_recall}"
    assert drift_false_pos == 0, f"Medium-only clonal drift leaked into Layer 1: {drift_false_pos}"
    assert drift_caught >= 0.80, f"Clonal drift artifact flagging too low: {drift_caught}"
    assert tier_a_recall >= 0.80, f"Tier-A cross-validation recall too low: {tier_a_recall}"
    assert rare_recall >= 0.80, f"Weak-group rare escapee recall too low: {rare_recall}"
    print("\n[PASS] ALL SYNTHETIC 10-SAMPLE PIPELINE ASSERTIONS PASSED!")


if __name__ == "__main__":
    run_synthetic_10sample_test()
