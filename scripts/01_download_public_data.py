#!/usr/bin/env python3
"""
Step 01: Download and validate all 5 public canine MDCK datasets:
  1. GSE164488 (MDCK-II vs MDCK-NBL2 & Epithelial -> Partial EMT -> Full EMT bulk RNA-seq counts, n=24)
  2. PMC11649150 (WT high-tumorigenic vs Bcl-xL KO non-tumorigenic MDCK RNA-seq DEG supplement)
  3. GSE14837 (Early vs Late passage MDCK Affymetrix Canine 2.0 microarray, n=6 + GPL3738 annotation)
  4. GSE85534 (Fresh vs Cryopreserved MDCK MARS-seq scRNA-seq, freeze-thaw baseline)
  5. GSE214938 / GSM6618605 (10x Genomics 3' MDCK scRNA-seq raw UMI matrix; filtered to uninfected cells)
"""

import gzip
import io
import os
import zipfile
from pathlib import Path
import requests
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
RAW = ROOT / "data" / "raw"
RAW.mkdir(parents=True, exist_ok=True)
HEADERS = {"User-Agent": "Mozilla/5.0 (MDCK-Tumorigenicity-Pilot/1.0)"}


def download_file(url: str, dest: Path, min_bytes: int = 500) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size >= min_bytes:
        print(f"  [SKIP] Already exists: {dest.name} ({dest.stat().st_size/1e6:.2f} MB)")
        return dest
    print(f"  [GET] {url} -> {dest.name}")
    with requests.get(url, headers=HEADERS, stream=True, timeout=180) as r:
        r.raise_for_status()
        tmp = dest.with_suffix(dest.suffix + ".part")
        with open(tmp, "wb") as f:
            for chunk in r.iter_content(chunk_size=1024 * 256):
                if chunk:
                    f.write(chunk)
        tmp.rename(dest)
    size = dest.stat().st_size
    assert size >= min_bytes, f"Downloaded file too small: {dest} ({size} bytes)"
    print(f"  [OK] {dest.name} ({size/1e6:.2f} MB)")
    return dest


def download_gse164488():
    print("\n=== [1/5] GSE164488: MDCK-II vs MDCK-NBL2 & Partial/Full EMT Bulk RNA-seq ===")
    d = RAW / "GSE164488"
    download_file(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE164nnn/GSE164488/suppl/GSE164488_COUNTS_genes_NIETO_02.txt.gz",
        d / "GSE164488_COUNTS_genes_NIETO_02.txt.gz",
        min_bytes=100_000,
    )
    download_file(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE164nnn/GSE164488/matrix/GSE164488_series_matrix.txt.gz",
        d / "GSE164488_series_matrix.txt.gz",
        min_bytes=2_000,
    )


def download_pmc11649150():
    print("\n=== [2/5] PMC11649150: WT High-Tumorigenic vs Bcl-xL KO Low-Tumorigenic MDCK ===")
    d = RAW / "PMC11649150"
    zpath = download_file(
        "https://journals.plos.org/plosone/article/file?type=supplementary&id=10.1371/journal.pone.0311069.s002",
        d / "journal.pone.0311069.s002.zip",
        min_bytes=10_000_000,
    )
    extract_dir = d / "extracted"
    extract_dir.mkdir(exist_ok=True)
    # Extract only the key tabular DEG & enrichment files (skipping hundreds of HTML/PNG pathway maps)
    needed = [
        "S2_File/1_DEA/DEG/B_vs_A.gene_DE.addAnno.xls",
        "S2_File/1_DEA/DEG/B_vs_A.gene_DE.signi.addAnno.xls",
        "S2_File/1_DEA/DEG/B_vs_A.gene_DE.xls",
        "S2_File/1_DEA/barplot/DE_gene_count.xls",
        "S2_File/2_GO_enrichment/barplot/B_vs_A.sign_GO_categorie.xls",
    ]
    with zipfile.ZipFile(zpath, "r") as zf:
        all_names = zf.namelist()
        kegg_tables = [n for n in all_names if "3_KEGG_enrichment" in n and n.endswith(".xls") and "pathwaymap" not in n]
        for member in needed + kegg_tables:
            if member in all_names:
                out_f = extract_dir / Path(member).name
                if not out_f.exists():
                    with zf.open(member) as src, open(out_f, "wb") as dst:
                        dst.write(src.read())
                    print(f"  [EXTRACT] {member} -> {out_f.name} ({out_f.stat().st_size/1e6:.2f} MB)")
    assert (extract_dir / "B_vs_A.gene_DE.addAnno.xls").exists(), "Missing B_vs_A.gene_DE.addAnno.xls!"


def download_gse14837():
    print("\n=== [3/5] GSE14837: MDCK Early vs Late Passage Microarray (GPL3738) ===")
    d = RAW / "GSE14837"
    download_file(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE14nnn/GSE14837/matrix/GSE14837_series_matrix.txt.gz",
        d / "GSE14837_series_matrix.txt.gz",
        min_bytes=100_000,
    )
    download_file(
        "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL3nnn/GPL3738/annot/GPL3738.annot.gz",
        d / "GPL3738.annot.gz",
        min_bytes=100_000,
    )


def download_gse85534():
    print("\n=== [4/5] GSE85534: Canine MDCK Fresh vs Cryopreserved scRNA-seq ===")
    d = RAW / "GSE85534"
    for fn in ["GSE85534_MDCK_Fresh.tsv.gz", "GSE85534_MDCK_Cryo.tsv.gz"]:
        download_file(
            f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE85nnn/GSE85534/suppl/{fn}",
            d / fn,
            min_bytes=50_000,
        )


def download_gsm6618605():
    print("\n=== [5/5] GSE214938 / GSM6618605: Canine MDCK 10x Genomics 3' scRNA-seq ===")
    d = RAW / "GSM6618605"
    for fn, min_b in [
        ("GSM6618605_barcodes.tsv.gz", 500_000),
        ("GSM6618605_features.tsv.gz", 50_000),
        ("GSM6618605_matrix.mtx.gz", 50_000_000),
    ]:
        download_file(
            f"https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6618nnn/GSM6618605/suppl/{fn}",
            d / fn,
            min_bytes=min_b,
        )


def quick_verify():
    print("\n=== Quick Integrity Summary ===")
    # 1. GSE164488
    df1 = pd.read_csv(RAW / "GSE164488/GSE164488_COUNTS_genes_NIETO_02.txt.gz", sep="\t", nrows=5)
    print(f"GSE164488 counts cols ({len(df1.columns)}): {list(df1.columns[:6])} ...")
    # 2. PMC11649150
    df2 = pd.read_csv(RAW / "PMC11649150/extracted/B_vs_A.gene_DE.addAnno.xls", sep="\t", nrows=5, low_memory=False)
    print(f"PMC11649150 DEG cols ({len(df2.columns)}): {list(df2.columns[:10])} ...")
    # 3. GSE85534
    df_f = pd.read_csv(RAW / "GSE85534/GSE85534_MDCK_Fresh.tsv.gz", sep="\t", index_col=0)
    df_c = pd.read_csv(RAW / "GSE85534/GSE85534_MDCK_Cryo.tsv.gz", sep="\t", index_col=0)
    print(f"GSE85534 MDCK Fresh={df_f.shape}, Cryo={df_c.shape}")
    # 4. GSM6618605
    with gzip.open(RAW / "GSM6618605/GSM6618605_matrix.mtx.gz", "rt") as f:
        for _ in range(3):
            line = f.readline().strip()
    print(f"GSM6618605 mtx header: {line}")
    print("\n=== Step 01 COMPLETE: All 5 canine MDCK cohorts downloaded & verified! ===")


def main():
    download_gse164488()
    download_pmc11649150()
    download_gse14837()
    download_gse85534()
    download_gsm6618605()
    quick_verify()


if __name__ == "__main__":
    main()
