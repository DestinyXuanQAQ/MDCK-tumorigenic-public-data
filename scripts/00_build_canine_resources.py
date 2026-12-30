#!/usr/bin/env python3
"""
Step 00: Build dual-ID canine-human annotation table, canine chromosome coordinates,
human surfaceome catalog, and curated MDCK tumorigenicity gene sets using official
Ensembl FTP (CanFam3.1.104 + ROS_Cfam_1.0.113 GTF + Compara.104 homologies),
NCBI Homo_sapiens.gene_info, UniProt REST (Surfaceome), and MSigDB/KEGG via gseapy.

Outputs (under resources/):
  - canine_gene_annotation.tsv
  - human_surfaceome.tsv
  - curated_gene_sets.json
  - msigdb_hallmark.json
  - kegg_pathways.json
"""

import gzip
import io
import json
import re
from pathlib import Path
import requests
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
RES_DIR = ROOT / "resources"
CACHE_DIR = RES_DIR / "cache"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

HEADERS = {"User-Agent": "Mozilla/5.0 (MDCK-Tumorigenicity-Pilot/1.0)"}


def download_cached(url: str, dest: Path) -> Path:
    if dest.exists() and dest.stat().st_size > 1000:
        print(f"  [CACHE] {dest.name} ({dest.stat().st_size/1e6:.2f} MB)")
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
    print(f"  [OK] {dest.name} ({dest.stat().st_size/1e6:.2f} MB)")
    return dest


def parse_gtf_genes(gtf_gz: Path, release_tag: str) -> pd.DataFrame:
    """Parse 'gene' feature lines from an Ensembl GTF.gz file cleanly."""
    re_id = re.compile(r'gene_id "([^"]+)"')
    re_name = re.compile(r'gene_name "([^"]+)"')
    re_bio = re.compile(r'gene_biotype "([^"]+)"')
    rows = []
    with gzip.open(gtf_gz, "rt", errors="ignore") as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 9 or parts[2] != "gene":
                continue
            chrom, start, end, attr = parts[0], parts[3], parts[4], parts[8]
            m_id = re_id.search(attr)
            if not m_id:
                continue
            m_name = re_name.search(attr)
            m_bio = re_bio.search(attr)
            rows.append((
                m_id.group(1),
                m_name.group(1) if m_name else "",
                chrom,
                int(start),
                int(end),
                m_bio.group(1) if m_bio else "",
                release_tag,
            ))
    df = pd.DataFrame(
        rows,
        columns=["ensembl_gene_id", "canine_symbol", "chromosome", "start", "end", "gene_biotype", "source_release"],
    )
    print(f"  [GTF] Parsed {len(df):,} genes from {gtf_gz.name}")
    return df


def build_human_ensg_to_symbol(gene_info_gz: Path) -> dict:
    """Map Human Ensembl ENSG IDs -> official HGNC Gene Symbols from NCBI Homo_sapiens.gene_info.gz."""
    ensg_to_sym = {}
    with gzip.open(gene_info_gz, "rt", errors="ignore") as f:
        header = f.readline()
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 6 or parts[0] != "9606":
                continue
            sym = parts[2].strip()
            dbxrefs = parts[5]
            if "Ensembl:" in dbxrefs:
                for token in dbxrefs.split("|"):
                    if token.startswith("Ensembl:ENSG"):
                        ensg = token.split("Ensembl:", 1)[1].strip()
                        ensg_to_sym[ensg] = sym
    print(f"  [NCBI] Mapped {len(ensg_to_sym):,} Human ENSG -> HGNC symbols")
    return ensg_to_sym


def parse_compara_human_to_canine(compara_url: str, cache_tsv: Path, ensg_to_sym: dict) -> pd.DataFrame:
    """
    Stream-filter Ensembl Compara.104 homo_sapiens homologies TSV.gz directly for
    canis_lupus_familiaris (Ensembl stores human-dog pairs under homo_sapiens/).
    Saves compact canine<->human TSV cache (~2 MB).
    """
    import subprocess
    if not (cache_tsv.exists() and cache_tsv.stat().st_size > 10_000):
        print(f"  [STREAM] Extracting human<->canine pairs from {compara_url} ...")
        cmd = f'curl -sL "{compara_url}" | gzip -dc | grep -E "^gene_stable_id|canis_lupus_familiaris" > "{cache_tsv}.part" && mv "{cache_tsv}.part" "{cache_tsv}"'
        subprocess.run(cmd, shell=True, check=True)
        print(f"  [OK] Cached {cache_tsv.name} ({cache_tsv.stat().st_size/1e6:.2f} MB)")
    else:
        print(f"  [CACHE] {cache_tsv.name} ({cache_tsv.stat().st_size/1e6:.2f} MB)")

    df = pd.read_csv(cache_tsv, sep="\t", dtype=str)
    # In homo_sapiens file: gene_stable_id = ENSG (human), homology_gene_stable_id = ENSCAFG (dog)
    df = df[df["homology_species"] == "canis_lupus_familiaris"].copy()
    df["human_ortholog_symbol"] = df["gene_stable_id"].map(ensg_to_sym).fillna("")
    df = df.rename(columns={
        "homology_gene_stable_id": "ensembl_gene_id",
        "gene_stable_id": "human_ensembl_id",
        "homology_type": "orthology_type",
        "is_high_confidence": "orthology_confidence",
    })
    df["is_one2one"] = (df["orthology_type"] == "ortholog_one2one").astype(int)
    df["conf_num"] = pd.to_numeric(df["orthology_confidence"], errors="coerce").fillna(0)
    df["pid_num"] = pd.to_numeric(df["homology_identity"], errors="coerce").fillna(0)
    df["has_sym"] = (df["human_ortholog_symbol"] != "").astype(int)
    df = df.sort_values(
        ["ensembl_gene_id", "is_one2one", "has_sym", "conf_num", "pid_num"],
        ascending=[True, False, False, False, False],
    )
    best = df.drop_duplicates(subset=["ensembl_gene_id"], keep="first")[
        ["ensembl_gene_id", "human_ensembl_id", "human_ortholog_symbol", "orthology_type", "orthology_confidence"]
    ]
    print(f"  [Compara] Extracted {len(best):,} canine->human homologs "
          f"(one2one={(best['orthology_type']=='ortholog_one2one').sum():,})")
    return best


def build_canine_annotation_table() -> pd.DataFrame:
    print("=== [1/3] Downloading Ensembl Canine GTFs, Compara Orthologs, and Human Gene Info ===", flush=True)
    gtf_cf3 = download_cached(
        "https://ftp.ensembl.org/pub/release-104/gtf/canis_lupus_familiaris/Canis_lupus_familiaris.CanFam3.1.104.gtf.gz",
        CACHE_DIR / "CanFam3.1.104.gtf.gz",
    )
    gtf_ros = download_cached(
        "https://ftp.ensembl.org/pub/release-113/gtf/canis_lupus_familiaris/Canis_lupus_familiaris.ROS_Cfam_1.0.113.gtf.gz",
        CACHE_DIR / "ROS_Cfam_1.0.113.gtf.gz",
    )
    human_info = download_cached(
        "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz",
        CACHE_DIR / "Homo_sapiens.gene_info.gz",
    )

    g_cf3 = parse_gtf_genes(gtf_cf3, "CanFam3.1_ens104")
    g_ros = parse_gtf_genes(gtf_ros, "ROS_Cfam_1.0_ens113")

    genes_all = pd.concat([g_cf3, g_ros], ignore_index=True)
    genes_all["canine_symbol"] = genes_all["canine_symbol"].fillna("").str.strip()
    ros_sym_map = dict(zip(g_ros["ensembl_gene_id"], g_ros["canine_symbol"]))
    genes_all = genes_all.drop_duplicates(subset=["ensembl_gene_id"], keep="first").copy()
    empty_mask = genes_all["canine_symbol"] == ""
    genes_all.loc[empty_mask, "canine_symbol"] = genes_all.loc[empty_mask, "ensembl_gene_id"].map(ros_sym_map).fillna("")

    ensg_to_sym = build_human_ensg_to_symbol(human_info)
    human_sym_set = set(s.upper() for s in ensg_to_sym.values() if s)
    orthos = parse_compara_human_to_canine(
        "https://ftp.ensembl.org/pub/release-104/tsv/ensembl-compara/homologies/homo_sapiens/Compara.104.protein_default.homologies.tsv.gz",
        CACHE_DIR / "compara104_human_canine_pairs.tsv",
        ensg_to_sym,
    )

    ann = genes_all.merge(orthos, on="ensembl_gene_id", how="left")
    ann["canine_symbol_upper"] = ann["canine_symbol"].str.upper()

    # Backfill human ortholog when canine_symbol exactly matches an official Human HGNC symbol
    missing_h = ann["human_ortholog_symbol"].isna() | (ann["human_ortholog_symbol"] == "")
    exact_match = missing_h & ann["canine_symbol_upper"].isin(human_sym_set)
    ann.loc[exact_match, "human_ortholog_symbol"] = ann.loc[exact_match, "canine_symbol_upper"]
    ann.loc[exact_match, "orthology_type"] = "symbol_exact_match"

    # Also backfill missing canine_symbol with human_ortholog_symbol tag only in display_name? No, keep canine_symbol raw!
    ann["primary_display_name"] = ann.apply(
        lambda r: r["canine_symbol"] if r["canine_symbol"] else (
            f"{r['ensembl_gene_id']}({r['human_ortholog_symbol']})"
            if pd.notna(r["human_ortholog_symbol"]) and r["human_ortholog_symbol"] != ""
            else r["ensembl_gene_id"]
        ),
        axis=1,
    )
    ann["chromosome"] = ann["chromosome"].fillna("").astype(str).str.strip()
    ann["is_mt"] = ann["chromosome"].isin(["MT", "chrM", "M"]) | ann["canine_symbol_upper"].str.startswith("MT-")

    out_path = RES_DIR / "canine_gene_annotation.tsv"
    ann.to_csv(out_path, sep="\t", index=False)

    n_pc = (ann["gene_biotype"] == "protein_coding").sum()
    pc_ortho = ann.loc[ann["gene_biotype"] == "protein_coding", "human_ortholog_symbol"].notna().mean()
    cf3_pc_ortho = ann.loc[(ann["source_release"] == "CanFam3.1_ens104") & (ann["gene_biotype"] == "protein_coding"), "human_ortholog_symbol"].notna().mean()
    print(f"[OK] Saved {out_path} ({len(ann):,} total genes; protein_coding={n_pc:,}; "
          f"CanFam3.1_pc_ortho={(cf3_pc_ortho*100):.1f}%; all_pc_ortho={(pc_ortho*100):.1f}%; "
          f"MT_genes={int(ann['is_mt'].sum())})", flush=True)
    return ann


def fetch_human_surfaceome() -> pd.DataFrame:
    print("\n=== [2/3] Fetching Reviewed Human Surfaceome Catalog from UniProt REST ===", flush=True)
    base = "https://rest.uniprot.org/uniprotkb/stream"
    params = {
        "format": "tsv",
        "fields": "accession,gene_primary,protein_name,cc_subcellular_location,ft_transmem,ft_topo_dom",
        "query": "(organism_id:9606) AND (reviewed:true) AND (cc_scl_term:SL-0039) AND (keyword:KW-0812 OR keyword:KW-0325 OR cc_scl_term:SL-9902)",
    }
    r = requests.get(base, params=params, headers=HEADERS, timeout=120)
    r.raise_for_status()
    df = pd.read_csv(io.StringIO(r.text), sep="\t", dtype=str)
    df.columns = [
        "uniprot_acc",
        "human_symbol",
        "protein_name",
        "subcellular_location",
        "transmembrane_raw",
        "topology_raw",
    ]
    df["human_symbol"] = df["human_symbol"].fillna("").str.strip().str.upper()
    df = df[df["human_symbol"] != ""].copy()
    df["has_extracellular_domain"] = df["topology_raw"].fillna("").str.contains("Extracellular", case=False)
    df["n_tm_domains"] = df["transmembrane_raw"].fillna("").str.count("TRANSMEM")
    df["is_cd_antigen"] = (
        df["human_symbol"].str.match(r"^CD\d+[A-Z0-9]*$")
        | df["protein_name"].fillna("").str.contains(r"\bCD\d+[a-zA-Z]?\b", regex=True)
    )
    df["facs_priority"] = df.apply(
        lambda r: "High (Extracellular/CD)"
        if (r["has_extracellular_domain"] or r["is_cd_antigen"])
        else "Moderate (Plasma Membrane TM)",
        axis=1,
    )
    df = df.sort_values(["is_cd_antigen", "has_extracellular_domain", "n_tm_domains"], ascending=False)
    df = df.drop_duplicates(subset=["human_symbol"], keep="first").copy()

    out_path = RES_DIR / "human_surfaceome.tsv"
    df[["uniprot_acc", "human_symbol", "protein_name", "n_tm_domains",
        "has_extracellular_domain", "is_cd_antigen", "facs_priority"]].to_csv(
        out_path, sep="\t", index=False
    )
    print(f"[OK] Saved {out_path} ({len(df):,} surfaceome genes; "
          f"High-FACS={(df['facs_priority'].str.startswith('High')).sum():,}; "
          f"CD_antigens={df['is_cd_antigen'].sum():,})")
    return df


def fetch_msigdb_and_build_curated():
    import gseapy as gp

    print("\n=== [3/3] Fetching MSigDB Hallmark & KEGG Pathways + Curated MDCK Gene Sets ===")
    hallmark = gp.get_library(name="MSigDB_Hallmark_2020", organism="Human")
    kegg = gp.get_library(name="KEGG_2021_Human", organism="Human")

    with open(RES_DIR / "msigdb_hallmark.json", "w") as f:
        json.dump(hallmark, f, indent=2)
    with open(RES_DIR / "kegg_pathways.json", "w") as f:
        json.dump(kegg, f, indent=2)

    curated = {
        "CellCycle_S": [
            "MCM5", "PCNA", "TYMS", "FEN1", "MCM2", "MCM4", "RRM1", "UNG", "GINS2",
            "MCM6", "CDCA7", "DTL", "PRIM1", "UHRF1", "MLF1IP", "HELLS", "RFC2",
            "RPA2", "NASP", "RAD51AP1", "GMNN", "WDR76", "SLBP", "CCNE2", "UBR7",
            "POLD3", "MSH2", "ATAD2", "RAD51", "RRM2", "CDC45", "CDC6", "EXO1",
            "TIPIN", "DSCC1", "BLM", "CASP8AP2", "USP1", "CLSPN", "POLA1", "CHAF1B",
            "BRIP1", "E2F8",
        ],
        "CellCycle_G2M": [
            "HMGB2", "CDK1", "NUSAP1", "UBE2C", "BIRC5", "TPX2", "TOP2A", "NDC80",
            "CKS2", "NUF2", "CKS1B", "MKI67", "TMPO", "CENPF", "TACC3", "FAM64A",
            "SMC4", "CCNB2", "CKAP2L", "CKAP2", "AURKB", "BUB1", "KIF11", "ANP32E",
            "TUBB4B", "GTSE1", "KIF20B", "HJURP", "CDCA3", "HN1", "CDC20", "TTK",
            "CDC25C", "KIF2C", "RANGAP1", "NCAPD2", "DLGAP5", "CDCA2", "CDCA8",
            "ECT2", "KIF23", "HMMR", "AURKA", "PSRC1", "ANLN", "LBR", "CKAP5",
            "CENPE", "CTCF", "NEK2", "G2E3", "GAS2L3", "CBX5", "CENPA",
        ],
        "MDCK_Epithelial_Polarity_TJ": [
            "CDH1", "EPCAM", "CLDN1", "CLDN2", "CLDN3", "CLDN4", "CLDN7", "OCLN",
            "TJP1", "TJP2", "TJP3", "CRB3", "PARD3", "PARD6B", "LLGL2", "SCRIB",
            "DLG1", "DSP", "PKP2", "PKP3", "JUP", "KRT8", "KRT18", "KRT19",
            "ESRP1", "ESRP2", "GRHL2", "OVOL1", "OVOL2", "ELF3", "MUC1", "PODXL",
            "CDH16", "CGN", "MARVELD2", "MPZL2", "ST14", "PRSS8", "RAB25", "MAL2",
        ],
        "MDCK_Partial_Hybrid_EMT": [
            "LAMC2", "LAMB3", "LAMA3", "ITGA3", "ITGB4", "ITGA6", "PDPN", "SERPINE1",
            "TGFBI", "P4HA2", "MMP14", "PLAU", "PLAUR", "KRT17", "KRT14", "KRT6A",
            "S100A2", "CD44", "SNAI2", "JAG1", "NUMB", "GRHL2", "NFE2L2", "THBS1",
            "CXCL8", "IL6", "CCL2", "PTGS2", "CDCP1", "EMP3", "ITGA2", "AREG",
        ],
        "MDCK_Full_Mesenchymal_EMT": [
            "VIM", "FN1", "CDH2", "ZEB1", "ZEB2", "SNAI1", "SNAI2", "TWIST1",
            "TWIST2", "PRRX1", "COL1A1", "COL1A2", "COL3A1", "COL5A1", "COL6A1",
            "COL6A2", "MMP2", "MMP9", "MMP1", "SPARC", "POSTN", "ACTA2", "TAGLN",
            "FAP", "AXL", "PDGFRB", "THY1", "LOXL2", "LOX", "CDH11", "ITGA5",
            "ITGB3", "TPM1", "TPM2", "CNN1", "FBN1", "BGN", "DCN", "S100A4",
        ],
        "Mito_AntiApoptosis": [
            "BCL2L1", "BCL2", "MCL1", "BCL2L2", "BIRC5", "BIRC2", "BIRC3", "XIAP",
            "CFLAR", "BAG3", "HSPA5", "BNIP3L", "TNFAIP3", "NFKB1", "RELA",
        ],
        "Mito_ProApoptosis": [
            "BAX", "BAK1", "BID", "BBC3", "PMAIP1", "BCL2L11", "CYCS", "APAF1",
            "CASP3", "CASP7", "CASP8", "CASP9", "TNFRSF10A", "TNFRSF10B", "FAS",
            "TP53", "CDKN1A", "CDKN2A", "BOK", "HRK", "BMF",
        ],
        "Anoikis_Resistance": [
            "BCL2L1", "MCL1", "BIRC5", "PTK2", "SRC", "PIK3CA", "AKT1", "AKT2",
            "EGFR", "ERBB2", "MET", "NTRK2", "ITGB1", "ITGA5", "ITGAV", "CAV1",
            "YAP1", "WWTR1", "CTNNB1", "CD44", "MUC1", "CDCP1", "TIMP1", "MYC",
            "IGF1R", "STAT3", "HIF1A", "PDK1", "SLC2A1",
        ],
        "Stemness_Plasticity": [
            "CD44", "ALDH1A1", "ALDH1A3", "SOX2", "SOX9", "MYC", "KLF4", "NANOG",
            "POU5F1", "PROM1", "ITGA6", "LGR5", "BMI1", "EZH2", "NOTCH1", "NOTCH2",
            "JAG1", "HES1", "YAP1", "WWTR1", "ABCG2", "EPCAM", "CD24",
        ],
        "FreezeThaw_Dissoc_Stress_Prior": [
            "FOS", "FOSB", "JUN", "JUNB", "JUND", "EGR1", "EGR2", "ATF3", "IER2",
            "IER3", "HSPA1A", "HSPA1B", "HSP90AA1", "HSP90AB1", "HSPH1", "HSPA6",
            "HSPB1", "DNAJB1", "DNAJA1", "BTG2", "PPP1R15A", "DDIT3", "GADD45B",
            "ZFP36", "NR4A1", "DUSP1", "RHOB", "NFKBIA", "SOCS3",
        ],
    }

    for hk in [
        "Epithelial Mesenchymal Transition",
        "Glycolysis",
        "Oxidative Phosphorylation",
        "Hypoxia",
        "PI3K AKT mTOR Signaling",
        "KRAS Signaling Up",
        "Wnt-beta Catenin Signaling",
        "TGF-beta Signaling",
        "Apoptosis",
        "p53 Pathway",
        "G2-M Checkpoint",
        "E2F Targets",
        "Myc Targets V1",
        "TNF-alpha Signaling via NF-kB",
    ]:
        if hk in hallmark:
            curated[f"HALLMARK_{hk.replace(' ', '_').replace('-', '_')}"] = hallmark[hk]

    with open(RES_DIR / "curated_gene_sets.json", "w") as f:
        json.dump(curated, f, indent=2)
    print(f"[OK] Cached {len(hallmark)} Hallmark, {len(kegg)} KEGG, and {len(curated)} curated MDCK gene sets.")


def main():
    ann = build_canine_annotation_table()
    fetch_human_surfaceome()
    fetch_msigdb_and_build_curated()

    # Automated integrity assertions
    assert len(ann) > 18000, f"Canine gene table too small: {len(ann)}"
    pc_ortho = ann.loc[ann["gene_biotype"] == "protein_coding", "human_ortholog_symbol"].notna().mean()
    assert pc_ortho > 0.75, f"Protein-coding ortholog rate too low: {pc_ortho:.3f}"
    assert int(ann["is_mt"].sum()) >= 10, f"Canine MT genes missing: {int(ann['is_mt'].sum())}"
    print(f"\n=== Step 00 COMPLETE: {len(ann):,} canine genes, protein-coding ortholog rate={pc_ortho*100:.1f}%, MT={int(ann['is_mt'].sum())} ===")


if __name__ == "__main__":
    main()
