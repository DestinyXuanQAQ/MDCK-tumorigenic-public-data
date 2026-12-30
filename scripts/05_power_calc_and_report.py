#!/usr/bin/env python3
"""
Step 05: Rare-Subpopulation Sequencing Power Calculator, Experimental Design SOP Table,
and Publication-Grade Power Visualization (Fig 7).
"""

import sys
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))
from utils_canine import setup_pub_style

TAB = ROOT / "results" / "tables"
FIG = ROOT / "results" / "figures"
TAB.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)


def min_cells_for_power(prevalence: float, min_rare_cells: int, power: float = 0.95) -> int:
    """Smallest post-QC cell count N such that P(Binomial(N, prevalence) >= min_rare_cells) >= power."""
    lo = min_rare_cells
    hi = max(int(min_rare_cells / prevalence * 3), 200)
    while stats.binom.sf(min_rare_cells - 1, hi, prevalence) < power:
        hi *= 2
    while lo < hi:
        mid = (lo + hi) // 2
        if stats.binom.sf(min_rare_cells - 1, mid, prevalence) >= power:
            hi = mid
        else:
            lo = mid + 1
    return int(lo)


def build_power_table(qc_retention: float = 0.80) -> pd.DataFrame:
    rows = []
    prevalences = [0.001, 0.0025, 0.005, 0.01, 0.02, 0.05]
    for p in prevalences:
        for k_min, purpose in [
            (10, "Detection_Only (presence/absence)"),
            (20, "Reliable_MicroCluster_&_MarkerCalling"),
            (50, "HighPower_DE_&_CNV_Subclone_Confirmation"),
        ]:
            n_postqc = min_cells_for_power(p, k_min, power=0.95)
            n_target_load = int(np.ceil(n_postqc / qc_retention))
            n_per_vial_if_3 = int(np.ceil(n_target_load / 3.0))
            rows.append({
                "rare_prevalence_pct": p * 100.0,
                "min_rare_cells_required": k_min,
                "analysis_capability": purpose,
                "power": 0.95,
                "post_qc_cells_needed": n_postqc,
                "target_captured_cells_1sample_80pctQC": n_target_load,
                "target_captured_cells_per_vial_3vials_pooled": n_per_vial_if_3,
                "recommended_reads_per_cell": 50000 if p <= 0.005 else 40000,
                "est_Gb_per_sample_PE150": round(n_target_load * (50000 if p <= 0.005 else 40000) * 300 / 1e9, 1),
            })
    df = pd.DataFrame(rows)
    df.to_csv(TAB / "sequencing_design_power_table.csv", index=False)
    print("=== Rare-Subpopulation Sequencing Power Table (Power >= 95%, QC retention = 80%) ===")
    print(df[df["min_rare_cells_required"].isin([20, 50])].to_string(index=False))
    return df


def plot_power_curves(power_df: pd.DataFrame):
    plt = setup_pub_style()
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 4.8))

    # Panel A: Power vs Post-QC Cells per Sample across rare prevalences (for >= 20 rare cells)
    ax = axes[0]
    n_grid = np.geomspace(500, 30000, 300)
    palette = {0.0025: "#756bb1", 0.005: "#d7301f", 0.01: "#fc8d59", 0.02: "#2b8cbe", 0.05: "#1a9850"}
    for p, col in palette.items():
        pw = stats.binom.sf(19, np.round(n_grid).astype(int), p)
        ax.plot(n_grid, pw * 100, lw=2.2, color=col, label=f"Prevalence = {p*100:.2f}%")
    ax.axhline(95, color="#333333", ls="--", lw=1.0, label="95% Power target")
    ax.axvline(8000, color="#2b8cbe", ls=":", lw=1.3, label="8,000 post-QC (per Weak/Med/Strong vial)")
    ax.axvline(15000, color="#d7301f", ls=":", lw=1.3, label="15,000 post-QC (Parental n=1 pool)")
    ax.set_xscale("log")
    ax.set_xlim(450, 35000)
    ax.set_ylim(-2, 105)
    ax.set_xlabel("Post-QC Valid Cells Captured (log scale)")
    ax.set_ylabel("Statistical Power to Capture ≥20 Rare Cells (%)")
    ax.set_title("A. Rare-Subpopulation Capture Power (k ≥ 20 Cells)", fontweight="bold")
    ax.legend(fontsize=7.2, frameon=True, framealpha=0.94, loc="lower right")

    # Panel B: Required Captured Cells (80% QC retention) vs Prevalence for k=10, 20, 50
    ax = axes[1]
    styles = {
        10: ("o--", "#66c2a5", "k ≥ 10 (Detection only)"),
        20: ("s-", "#fc8d62", "k ≥ 20 (Micro-cluster & markers)"),
        50: ("^-", "#8da0cb", "k ≥ 50 (High-power DE & CNV)"),
    }
    for k_min, (fmt, col, lbl) in styles.items():
        sub = power_df[power_df["min_rare_cells_required"] == k_min]
        ax.plot(sub["rare_prevalence_pct"], sub["target_captured_cells_1sample_80pctQC"], fmt, color=col, lw=2.2, ms=6, label=lbl)
    ax.axhline(10000, color="#2b8cbe", ls=":", lw=1.2, label="10k target / derived vial (30k/group)")
    ax.axhline(18000, color="#d7301f", ls=":", lw=1.2, label="18k target / Parental n=1")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Target Rare Subpopulation Prevalence (%)")
    ax.set_ylabel("Target 10x Captured Cells (assuming 80% QC retention)")
    ax.set_title("B. Recommended Cell Load by Target Prevalence (95% Power)", fontweight="bold")
    ax.legend(fontsize=7.8, frameon=True, loc="upper right")

    fig.suptitle("Experimental & Sequencing Design Power Guide for Canine MDCK scRNA-seq",
                 fontsize=13, fontweight="bold", y=1.02)
    plt.tight_layout()
    fig.savefig(FIG / "fig7_sequencing_power_and_sop.png")
    fig.savefig(FIG / "fig7_sequencing_power_and_sop.pdf")
    plt.close(fig)
    print("[OK] Saved Fig 7 sequencing power curves.")


def main():
    df = build_power_table(qc_retention=0.80)
    plot_power_curves(df)
    print("\n=== Step 05 COMPLETE: Power table & Fig 7 generated! ===")


if __name__ == "__main__":
    main()
