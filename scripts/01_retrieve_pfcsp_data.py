"""Step 1: Retrieve publicly available Plasmodium falciparum CSP sequences.

Combines three complementary public data sources:
1. 3D7 Reference PfCSP (NCBI RefSeq XP_001351122.1 / XM_001351086.1).
2. Primary Nigerian Field Cohort from MalariaGEN Pf8 (PF3D7_0304600,
   Pf3D7_03_v3:221323-222516, reverse strand), streamed directly from the
   public Pf8 Zarr store at Wellcome Sanger Institute.
   (Note: NCBI GenBank currently holds 0 standalone Nigerian pfcsp entries.)
3. Complementary West African Cohort from NCBI GenBank (Ghana, Mali, Senegal,
   Gambia, Cameroon, Burkina Faso, Benin, Guinea) via Biopython Entrez,
   providing full-length / repeat-spanning Sanger/amplicon sequences alongside
   C-terminal records.
"""

from __future__ import annotations

import io
import re
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import requests
import zarr
from Bio import Entrez, SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
Entrez.email = "pfcsp.vaccinology.study@example.org"
Entrez.tool = "pfcsp_nigeria_study"

PROJECT_ROOT = Path(__file__).resolve().parent.parent
RAW_DIR = PROJECT_ROOT / "data" / "raw"
PROC_DIR = PROJECT_ROOT / "data" / "processed"

PF8_SAMPLES_URL = "https://pf8-release.cog.sanger.ac.uk/metadata/Pf8_samples.txt"
PF8_FWS_URL = "https://pf8-release.cog.sanger.ac.uk/Pf8_fws.tsv"
PF8_ZARR_URL = "https://pf8-release.cog.sanger.ac.uk/zarr"

CSP_CHROM = "Pf3D7_03_v3"
CSP_START = 221323  # 1-based inclusive (stop codon on reverse strand)
CSP_END = 222516    # 1-based inclusive (start codon ATG on reverse strand)

RATE_LIMIT_SEC = 0.35
BATCH_SIZE = 100

WEST_AFRICA_COUNTRIES = [
    "Ghana",
    "Mali",
    "Senegal",
    "Gambia",
    "Cameroon",
    "Burkina Faso",
    "Benin",
    "Guinea",
]

CTERM_ANCHORS = ("SDKHI", "EPSDK", "SVFNVV", "NKNNQG", "KPKD", "DYEND", "CGV")
CSP_MOTIFS = ("NANP", "NVDP", "KLKQP") + CTERM_ANCHORS


# ---------------------------------------------------------------------------
# 1. 3D7 Reference
# ---------------------------------------------------------------------------
def load_or_fetch_3d7_reference() -> tuple[SeqRecord, SeqRecord]:
    """Load cached 3D7 reference PfCSP protein/mRNA or fetch from NCBI Entrez."""
    prot_path = RAW_DIR / "pfcsp_3d7_ref.fasta"
    nuc_path = RAW_DIR / "pfcsp_3d7_ref_nuccore.fasta"

    if prot_path.exists() and prot_path.stat().st_size > 0:
        prot_rec = SeqIO.read(prot_path, "fasta")
    else:
        time.sleep(RATE_LIMIT_SEC)
        with Entrez.efetch(db="protein", id="XP_001351122.1", rettype="fasta", retmode="text") as h:
            prot_rec = SeqIO.read(h, "fasta")
        SeqIO.write([prot_rec], prot_path, "fasta")

    if nuc_path.exists() and nuc_path.stat().st_size > 0:
        nuc_rec = SeqIO.read(nuc_path, "fasta")
    else:
        time.sleep(RATE_LIMIT_SEC)
        with Entrez.efetch(db="nuccore", id="XM_001351086.1", rettype="fasta", retmode="text") as h:
            nuc_rec = SeqIO.read(h, "fasta")
        SeqIO.write([nuc_rec], nuc_path, "fasta")

    return prot_rec, nuc_rec


# ---------------------------------------------------------------------------
# 2. MalariaGEN Pf8 Nigerian Cohort
# ---------------------------------------------------------------------------
def download_if_missing(url: str, dest: Path) -> Path:
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    resp = requests.get(url, timeout=60)
    resp.raise_for_status()
    dest.write_bytes(resp.content)
    return dest


def locate_csp_variant_slice(root: zarr.Group) -> tuple[int, int]:
    """Binary-search Zarr chunks of variants/CHROM and variants/POS for PF3D7_0304600."""
    chrom_arr = root["variants/CHROM"]
    pos_arr = root["variants/POS"]
    n_vars = chrom_arr.shape[0]
    chunk_size = chrom_arr.chunks[0]
    n_chunks = (n_vars + chunk_size - 1) // chunk_size

    # Find chunks that overlap Pf3D7_03_v3
    chr_chunks: list[int] = []
    # Binary search for first chunk >= Pf3D7_03_v3
    lo, hi = 0, n_chunks - 1
    first_chr_chunk = n_chunks
    while lo <= hi:
        mid = (lo + hi) // 2
        end_idx = min((mid + 1) * chunk_size - 1, n_vars - 1)
        c_end = str(chrom_arr[end_idx])
        if c_end >= CSP_CHROM:
            first_chr_chunk = mid
            hi = mid - 1
        else:
            lo = mid + 1

    for c_idx in range(first_chr_chunk, n_chunks):
        s = c_idx * chunk_size
        e = min((c_idx + 1) * chunk_size, n_vars)
        c_start = str(chrom_arr[s])
        if c_start > CSP_CHROM:
            break
        p_start = int(pos_arr[s])
        p_end = int(pos_arr[e - 1])
        c_end = str(chrom_arr[e - 1])
        # Check if chunk could overlap [CSP_START, CSP_END] on CSP_CHROM
        if c_end == CSP_CHROM and p_end < CSP_START:
            continue
        if c_start == CSP_CHROM and p_start > CSP_END:
            break
        chr_chunks.append(c_idx)

    if not chr_chunks:
        raise RuntimeError(f"Could not locate {CSP_CHROM}:{CSP_START}-{CSP_END} in Pf8 Zarr.")

    win_start = chr_chunks[0] * chunk_size
    win_end = min((chr_chunks[-1] + 1) * chunk_size, n_vars)
    chrom_slice = [str(x) for x in chrom_arr[win_start:win_end]]
    pos_slice = np.asarray(pos_arr[win_start:win_end], dtype=np.int64)

    mask = np.array([c == CSP_CHROM for c in chrom_slice]) & (pos_slice >= CSP_START) & (pos_slice <= CSP_END)
    rel_idx = np.where(mask)[0]
    if len(rel_idx) == 0:
        raise RuntimeError(f"No variants found in {CSP_CHROM}:{CSP_START}-{CSP_END}.")
    return int(win_start + rel_idx[0]), int(win_start + rel_idx[-1] + 1)


def retrieve_nigeria_pf8(ref_nuc: SeqRecord, ref_prot: SeqRecord) -> tuple[pd.DataFrame, list[SeqRecord]]:
    """Retrieve Nigerian PfCSP sequences and metadata from MalariaGEN Pf8."""
    samples_path = download_if_missing(PF8_SAMPLES_URL, RAW_DIR / "Pf8_samples.txt")
    fws_path = download_if_missing(PF8_FWS_URL, RAW_DIR / "Pf8_fws.tsv")

    df_samples = pd.read_csv(samples_path, sep="\t", low_memory=False)
    df_fws = pd.read_csv(fws_path, sep="\t", low_memory=False)

    df_ng = df_samples[(df_samples["Country"] == "Nigeria") & (df_samples["QC pass"] == True)].copy()
    df_ng = df_ng.merge(df_fws[["Sample", "Fws"]], on="Sample", how="left")
    df_ng["is_monoclonal"] = df_ng["Fws"].fillna(0.0) >= 0.95

    print(
        f"Pf8 Nigerian samples: {len(df_samples[df_samples['Country'] == 'Nigeria'])} total | "
        f"{len(df_ng)} QC pass | {int(df_ng['is_monoclonal'].sum())} monoclonal (Fws >= 0.95)"
    )

    store = zarr.storage.FsspecStore.from_url(PF8_ZARR_URL)
    root = zarr.open_group(store=store, mode="r", zarr_format=2)

    zarr_samples = [str(x) for x in root["samples"][:]]
    sample_to_idx = {s: i for i, s in enumerate(zarr_samples)}
    ng_indices = [sample_to_idx[s] for s in df_ng["Sample"]]

    v_start, v_end = locate_csp_variant_slice(root)
    pos = np.asarray(root["variants/POS"][v_start:v_end], dtype=np.int64)
    ref = [str(x) for x in root["variants/REF"][v_start:v_end]]
    alt = [[str(y) for y in row] for row in root["variants/ALT"][v_start:v_end]]
    fpass = np.asarray(root["variants/FILTER_PASS"][v_start:v_end], dtype=bool)

    # Verify 3D7 coordinate & strand alignment against XM_001351086.1
    ref_mrna = str(ref_nuc.seq).upper().strip()
    assert len(ref_mrna) == CSP_END - CSP_START + 1, (
        f"Expected 3D7 mRNA length {CSP_END - CSP_START + 1}, got {len(ref_mrna)}"
    )
    ref_fwd_genome = str(Seq(ref_mrna).reverse_complement())

    snp_mismatches = 0
    for p, r in zip(pos, ref):
        if len(r) == 1:
            expected_base = ref_fwd_genome[int(p) - CSP_START]
            if r.upper() != expected_base:
                snp_mismatches += 1
    assert snp_mismatches == 0, f"Reference mismatch at {snp_mismatches} SNP positions!"
    print(f"3D7 coordinate/strand verification PASSED (0 mismatches across {sum(len(r)==1 for r in ref)} SNPs in PF3D7_0304600).")

    # Fetch genotypes only for the Nigerian QC-pass sample indices
    gt = np.asarray(root["calldata/GT"][v_start:v_end][:, ng_indices, :], dtype=np.int8)

    # Identify C-terminal genomic region: 3D7 aa 273..397
    # Reverse strand: aa 1..397 => nt 1..1191 (plus stop 1192..1194)
    # aa 273 starts at mRNA 0-based index (273-1)*3 = 816, so genome pos <= CSP_END - 816 = 221700
    cterm_genomic_max = CSP_END - (273 - 1) * 3  # 221700
    is_cterm_pos = (pos >= CSP_START) & (pos <= cterm_genomic_max)

    # Filter to FILTER_PASS variants
    pass_idx = np.where(fpass)[0]
    pass_snps = [i for i in pass_idx if len(ref[i]) == 1]
    pass_indels = [i for i in pass_idx if len(ref[i]) != 1]

    # Count polymorphic sites in Nigeria QC-pass monoclonal samples
    mono_mask = df_ng["is_monoclonal"].to_numpy()
    poly_nterm, poly_rep, poly_cterm = 0, 0, 0
    for i in pass_snps:
        gts_mono = gt[i, mono_mask, :]
        has_alt = np.any(gts_mono > 0)
        if not has_alt:
            continue
        p = int(pos[i])
        mrna_1based = CSP_END - p + 1
        aa_pos = (mrna_1based - 1) // 3 + 1
        if aa_pos <= 104:
            poly_nterm += 1
        elif aa_pos <= 272:
            poly_rep += 1
        else:
            poly_cterm += 1

    print(
        f"Pf8 PF3D7_0304600 variants: {len(pos)} total, {len(pass_idx)} FILTER_PASS "
        f"({len(pass_snps)} SNPs, {len(pass_indels)} indels)."
    )
    print(
        f"Polymorphic FILTER_PASS SNPs in Nigerian monoclonal isolates: "
        f"N-term (aa 1-104)={poly_nterm}, Central repeats (aa 105-272)={poly_rep}, "
        f"C-term (aa 273-397)={poly_cterm}."
    )
    print(
        "Note: Short-read Illumina WGS (Pf8) has reduced/unresolvable coverage in the "
        "repetitive central NANP core; it is high-confidence in the non-repetitive C-terminal domain."
    )

    # Reconstruct sequences for each Nigerian QC-pass isolate
    ref_aa_str = str(ref_prot.seq).strip()
    meta_rows: list[dict[str, Any]] = []
    fasta_recs: list[SeqRecord] = []

    for s_idx, (_, row) in enumerate(df_ng.iterrows()):
        seq_chars = list(ref_fwd_genome)
        missing_all = 0
        het_all = 0
        missing_cterm = 0
        het_cterm = 0
        nonref_snps = 0
        cterm_muts = 0

        for i in pass_snps:
            a1, a2 = int(gt[i, s_idx, 0]), int(gt[i, s_idx, 1])
            in_cterm = bool(is_cterm_pos[i])
            if a1 < 0 or a2 < 0:
                missing_all += 1
                if in_cterm:
                    missing_cterm += 1
                continue
            if a1 != a2:
                het_all += 1
                if in_cterm:
                    het_cterm += 1
                continue
            if a1 > 0:
                alt_base = alt[i][a1 - 1]
                if len(alt_base) == 1 and alt_base in ("A", "C", "G", "T"):
                    seq_chars[int(pos[i]) - CSP_START] = alt_base
                    nonref_snps += 1
                    if in_cterm:
                        cterm_muts += 1

        recon_mrna = str(Seq("".join(seq_chars)).reverse_complement())
        recon_aa = str(Seq(recon_mrna).translate(table=1, to_stop=True))
        clean_cterm = (missing_cterm == 0) and (het_cterm == 0) and (len(recon_aa) == len(ref_aa_str))

        aa_diffs_cterm = sum(
            1 for a, b in zip(recon_aa[272:], ref_aa_str[272:]) if a != b
        ) if len(recon_aa) == len(ref_aa_str) else -1

        year_str = str(int(row["Year"])) if pd.notna(row["Year"]) else ""
        loc_detail = str(row["Admin level 1"]) if pd.notna(row["Admin level 1"]) else ""

        meta_rows.append(
            {
                "accession": row["Sample"],
                "protein_id": f"{row['Sample']}_PF3D7_0304600",
                "db_source": "MalariaGEN_Pf8",
                "region_group": "Nigeria",
                "country": "Nigeria",
                "location_detail": loc_detail,
                "country_confirmed": True,
                "isolate": row["Sample"],
                "collection_date": year_str,
                "collection_year": year_str,
                "record_date": "2025-Pf8",
                "record_year": "2025",
                "pubmed_id": "",
                "study": str(row.get("Study", "")),
                "fws": round(float(row["Fws"]), 4) if pd.notna(row["Fws"]) else np.nan,
                "is_monoclonal": bool(row["is_monoclonal"]),
                "nt_length": len(recon_mrna),
                "aa_length": len(recon_aa),
                "translation_source": "Pf8_SNP_reconstructed",
                "domain_coverage": "full_length_snp_recon",
                "verified_csp": True,
                "missing_cterm_calls": missing_cterm,
                "het_cterm_calls": het_cterm,
                "clean_cterm_for_analysis": bool(row["is_monoclonal"]) and clean_cterm,
                "nonref_snps_total": nonref_snps,
                "cterm_aa_diffs_vs_3d7": aa_diffs_cterm,
            }
        )

        if bool(row["is_monoclonal"]) and clean_cterm:
            desc = (
                f"source=MalariaGEN_Pf8|country=Nigeria|loc={loc_detail}|"
                f"year={year_str}|fws={row['Fws']:.3f}|cterm_diffs={aa_diffs_cterm}"
            )
            fasta_recs.append(SeqRecord(Seq(recon_aa), id=str(row["Sample"]), description=desc))

    df_pf8_meta = pd.DataFrame(meta_rows)
    return df_pf8_meta, fasta_recs


# ---------------------------------------------------------------------------
# 3. West African NCBI GenBank Cohort
# ---------------------------------------------------------------------------
def _first_qual(qualifiers: dict[str, list[str]], *keys: str) -> str:
    for key in keys:
        vals = qualifiers.get(key)
        if vals:
            return str(vals[0]).strip()
    return ""


def classify_domain_coverage(aa_seq: str) -> str:
    if not aa_seq or len(aa_seq) < 50:
        return "other_or_short"
    nanp_count = aa_seq.count("NANP")
    has_cterm = any(anchor in aa_seq for anchor in CTERM_ANCHORS)
    has_nterm = "KLKQP" in aa_seq or aa_seq.startswith("MMRKLAILSV")
    if len(aa_seq) >= 320 and has_nterm and nanp_count >= 5 and has_cterm:
        return "full_length"
    if nanp_count >= 2 and has_cterm:
        return "repeat_plus_cterm"
    if has_cterm and nanp_count < 2:
        return "cterm_only"
    if nanp_count >= 2 and not has_cterm:
        return "repeat_only"
    return "other_or_short"


def retrieve_west_africa_ncbi() -> tuple[pd.DataFrame, list[SeqRecord]]:
    """Retrieve complementary West African PfCSP records from NCBI GenBank."""
    country_clause = " OR ".join(f'"{c}"[All Fields]' for c in WEST_AFRICA_COUNTRIES)
    wa_query = (
        f'txid5833[Organism] AND circumsporozoite[All Fields] AND ({country_clause})'
    )
    time.sleep(RATE_LIMIT_SEC)
    with Entrez.esearch(db="nuccore", term=wa_query, retmax=200) as h:
        res = Entrez.read(h)
    wa_ids = list(res.get("IdList", []))
    total_count = res.get("Count", "0")
    print(f"\nNCBI West Africa query total={total_count}, fetching up to {len(wa_ids)} records...")

    raw_chunks: list[str] = []
    for start in range(0, len(wa_ids), BATCH_SIZE):
        batch = wa_ids[start : start + BATCH_SIZE]
        time.sleep(RATE_LIMIT_SEC)
        with Entrez.efetch(db="nuccore", id=",".join(batch), rettype="gb", retmode="text") as h:
            raw_chunks.append(h.read())
    gb_text = "".join(raw_chunks)
    (RAW_DIR / "pfcsp_west_africa_ncbi_raw.gb").write_text(gb_text, encoding="utf-8")

    records = list(SeqIO.parse(io.StringIO(gb_text), "genbank"))
    rows: list[dict[str, Any]] = []
    fasta_recs: list[SeqRecord] = []

    for rec in records:
        source_quals: dict[str, list[str]] = {}
        aa_seq, prot_id, trans_src = "", "", "none"
        for feat in rec.features:
            if feat.type == "source":
                source_quals = feat.qualifiers
            elif feat.type == "CDS" and not aa_seq:
                trans = _first_qual(feat.qualifiers, "translation")
                prot_id = _first_qual(feat.qualifiers, "protein_id")
                if trans:
                    aa_seq = trans.replace("*", "").strip()
                    trans_src = "CDS_translation"

        geo_raw = _first_qual(source_quals, "geo_loc_name", "country")
        parts = [p.strip() for p in geo_raw.split(":", 1)] if geo_raw else ["", ""]
        country = parts[0]
        loc_detail = parts[1] if len(parts) > 1 else ""
        if not country:
            for c in WEST_AFRICA_COUNTRIES:
                if c.lower() in rec.description.lower():
                    country = c
                    break

        cdate = _first_qual(source_quals, "collection_date")
        cyear_m = re.search(r"(19|20)\d{2}", cdate)
        cyear = cyear_m.group(0) if cyear_m else ""
        rdate = str(rec.annotations.get("date", "")).strip()
        ryear_m = re.search(r"(19|20)\d{2}", rdate)
        ryear = ryear_m.group(0) if ryear_m else ""

        refs = rec.annotations.get("references", [])
        pmids = ";".join(dict.fromkeys(str(r.pubmed_id).strip() for r in refs if getattr(r, "pubmed_id", "")))

        dom_cov = classify_domain_coverage(aa_seq)
        verified = any(m in aa_seq for m in CSP_MOTIFS) and len(aa_seq) >= 50
        if not country or not verified:
            continue

        rows.append(
            {
                "accession": rec.id,
                "protein_id": prot_id,
                "db_source": "NCBI_GenBank",
                "region_group": "West_Africa_Supplement",
                "country": country,
                "location_detail": loc_detail,
                "country_confirmed": True,
                "isolate": _first_qual(source_quals, "isolate", "strain", "clone"),
                "collection_date": cdate,
                "collection_year": cyear,
                "record_date": rdate,
                "record_year": ryear,
                "pubmed_id": pmids,
                "study": "",
                "fws": np.nan,
                "is_monoclonal": True,
                "nt_length": len(rec.seq),
                "aa_length": len(aa_seq),
                "translation_source": trans_src,
                "domain_coverage": dom_cov,
                "verified_csp": True,
                "missing_cterm_calls": 0,
                "het_cterm_calls": 0,
                "clean_cterm_for_analysis": dom_cov in ("full_length", "repeat_plus_cterm", "cterm_only"),
                "nonref_snps_total": np.nan,
                "cterm_aa_diffs_vs_3d7": np.nan,
            }
        )
        desc = f"source=NCBI|country={country}|year={cyear}|cov={dom_cov}"
        fasta_recs.append(SeqRecord(Seq(aa_seq), id=rec.id, description=desc))

    return pd.DataFrame(rows), fasta_recs


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main() -> None:
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    PROC_DIR.mkdir(parents=True, exist_ok=True)

    print("=== 1. 3D7 Reference PfCSP ===")
    ref_prot, ref_nuc = load_or_fetch_3d7_reference()
    ref_aa = str(ref_prot.seq).strip()
    print(f"3D7 Protein: {ref_prot.id} ({len(ref_aa)} aa) | mRNA: {ref_nuc.id} ({len(ref_nuc.seq)} nt)")

    print("\n=== 2. Nigerian PfCSP Cohort (MalariaGEN Pf8) ===")
    df_ng_meta, ng_fasta_recs = retrieve_nigeria_pf8(ref_prot_nuc := ref_nuc, ref_prot)
    ref_seq_rec = SeqRecord(Seq(ref_aa), id="3D7_XP_001351122.1", description="Reference_3D7")
    SeqIO.write([ref_seq_rec] + ng_fasta_recs, PROC_DIR / "pfcsp_nigeria_pf8_proteins.fasta", "fasta")
    df_ng_meta.to_csv(PROC_DIR / "pfcsp_nigeria_pf8_metadata.csv", index=False)

    print("\n=== 3. West African Supplement (NCBI GenBank) ===")
    df_wa_meta, wa_fasta_recs = retrieve_west_africa_ncbi()
    SeqIO.write([ref_seq_rec] + wa_fasta_recs, PROC_DIR / "pfcsp_west_africa_ncbi_proteins.fasta", "fasta")
    df_wa_meta.to_csv(PROC_DIR / "pfcsp_west_africa_ncbi_metadata.csv", index=False)

    ref_row = pd.DataFrame(
        [
            {
                "accession": ref_prot.id,
                "protein_id": ref_prot.id,
                "db_source": "NCBI_RefSeq",
                "region_group": "Reference_3D7",
                "country": "Reference (3D7/NF54)",
                "location_detail": "Vaccine strain",
                "country_confirmed": True,
                "isolate": "3D7",
                "collection_date": "",
                "collection_year": "",
                "record_date": "",
                "record_year": "",
                "pubmed_id": "",
                "study": "",
                "fws": 1.0,
                "is_monoclonal": True,
                "nt_length": len(ref_nuc.seq),
                "aa_length": len(ref_aa),
                "translation_source": "RefSeq",
                "domain_coverage": "full_length",
                "verified_csp": True,
                "missing_cterm_calls": 0,
                "het_cterm_calls": 0,
                "clean_cterm_for_analysis": True,
                "nonref_snps_total": 0,
                "cterm_aa_diffs_vs_3d7": 0,
            }
        ]
    )
    df_combined = pd.concat([ref_row, df_ng_meta, df_wa_meta], ignore_index=True)
    df_combined.to_csv(PROC_DIR / "pfcsp_combined_metadata.csv", index=False)

    print("\n=== Summary of Retrieved Datasets ===")
    clean_ng = df_ng_meta[df_ng_meta["clean_cterm_for_analysis"]]
    print(f"Nigerian Pf8 QC-pass isolates: {len(df_ng_meta)}")
    print(f"Nigerian Pf8 clean monoclonal (Fws >= 0.95, 0 missing/het C-term): {len(clean_ng)}")
    print("\nNigerian clean monoclonal breakdown by State (Admin level 1):")
    print(clean_ng["location_detail"].value_counts().to_string())
    print("\nNigerian clean monoclonal breakdown by Collection Year:")
    print(clean_ng["collection_year"].value_counts().sort_index().to_string())

    print(f"\nWest African NCBI GenBank verified PfCSP isolates: {len(df_wa_meta)}")
    print("West African NCBI breakdown by Country:")
    print(df_wa_meta["country"].value_counts().to_string())
    print("\nWest African NCBI breakdown by domain_coverage:")
    print(df_wa_meta["domain_coverage"].value_counts().to_string())


if __name__ == "__main__":
    main()
