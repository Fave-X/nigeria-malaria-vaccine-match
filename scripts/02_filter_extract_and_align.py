"""Step 2: Filter West/Central Africa NCBI supplement, align C-terminal domains
with MAFFT L-INS-i, and summarise central NANP/NVDP repeat diversity.

Outputs:
- data/processed/pfcsp_west_central_africa_ncbi_metadata.csv
- data/processed/pfcsp_west_central_africa_ncbi_proteins.fasta
- data/processed/pfcsp_nigeria_pf8_cterm_unaligned.fasta
- data/processed/pfcsp_nigeria_pf8_cterm_aligned.fasta
- data/processed/pfcsp_wca_ncbi_cterm_unaligned.fasta
- data/processed/pfcsp_wca_ncbi_cterm_aligned.fasta
- results/tables/step2_alignment_qc.csv
- results/tables/pfcsp_wca_repeat_summary.csv
"""

from __future__ import annotations

import subprocess
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
PROJECT_ROOT = Path(__file__).resolve().parent.parent
PROC_DIR = PROJECT_ROOT / "data" / "processed"
TABLES_DIR = PROJECT_ROOT / "results" / "tables"
TOOLS_DIR = PROJECT_ROOT / "tools" / "mafft-win"

WCA_COUNTRIES = {"Cameroon", "Ghana"}
CTERM_ELIGIBLE_COV = {"full_length", "repeat_plus_cterm", "cterm_only"}
REPEAT_ELIGIBLE_COV = {"full_length", "repeat_plus_cterm", "repeat_only"}
CTERM_ANCHORS = ("NKNNQG", "NGV", "SDKHI", "EPSDK")

# 3D7 reference (XP_001351122.1, 397 aa) coordinates (1-based inclusive)
REF_CTERM_START_1BASED = 273
TH2R_1BASED = (311, 327)
TH3R_1BASED = (352, 363)


def find_mafft_bat() -> Path:
    """Locate mafft.bat inside tools/mafft-win."""
    matches = list(TOOLS_DIR.rglob("mafft.bat"))
    if not matches:
        raise FileNotFoundError(f"mafft.bat not found under {TOOLS_DIR}")
    return matches[0]


def get_mafft_version(mafft_bat: Path) -> str:
    """Return MAFFT version string."""
    res = subprocess.run(
        [str(mafft_bat), "--version"],
        capture_output=True,
        text=True,
        check=False,
    )
    out = (res.stdout + "\n" + res.stderr).strip()
    return out.splitlines()[0] if out else "unknown"


# ---------------------------------------------------------------------------
# A. Filter NCBI supplement to Cameroon + Ghana
# ---------------------------------------------------------------------------
def filter_wca_ncbi() -> tuple[pd.DataFrame, list[SeqRecord]]:
    meta_in = pd.read_csv(PROC_DIR / "pfcsp_west_africa_ncbi_metadata.csv")
    df_wca = meta_in[meta_in["country"].isin(WCA_COUNTRIES)].copy()
    wca_ids = set(df_wca["accession"].astype(str))

    all_recs = list(SeqIO.parse(PROC_DIR / "pfcsp_west_africa_ncbi_proteins.fasta", "fasta"))
    kept_recs = [r for r in all_recs if r.id.startswith("3D7_") or r.id in wca_ids]

    df_wca.to_csv(PROC_DIR / "pfcsp_west_central_africa_ncbi_metadata.csv", index=False)
    SeqIO.write(kept_recs, PROC_DIR / "pfcsp_west_central_africa_ncbi_proteins.fasta", "fasta")

    removed = len(meta_in) - len(df_wca)
    print(f"Filtered NCBI supplement: kept {len(df_wca)} (Cameroon + Ghana), removed {removed} East African records.")
    return df_wca, kept_recs


# ---------------------------------------------------------------------------
# B. Extract C-terminal domain separately from central repeats
# ---------------------------------------------------------------------------
def extract_cterm_from_full_or_partial(seq_str: str) -> str:
    """Slice strictly after the last NANP/NVDP tetrapeptide if repeats are present."""
    last_end = -1
    for motif in ("NANP", "NVDP"):
        idx = seq_str.rfind(motif)
        if idx != -1:
            last_end = max(last_end, idx + len(motif))
    if last_end != -1:
        return seq_str[last_end:]
    return seq_str


def prepare_cterm_fastas(df_wca: pd.DataFrame, wca_recs: list[SeqRecord]) -> tuple[Path, Path]:
    # 1. Nigerian Pf8 (3D7 + 121 clean monoclonal isolates)
    ng_recs = list(SeqIO.parse(PROC_DIR / "pfcsp_nigeria_pf8_proteins.fasta", "fasta"))
    ng_cterm_recs: list[SeqRecord] = []
    for r in ng_recs:
        cterm_seq = str(r.seq)[REF_CTERM_START_1BASED - 1 :]
        ng_cterm_recs.append(SeqRecord(Seq(cterm_seq), id=r.id, description=r.description))
    ng_unaligned = PROC_DIR / "pfcsp_nigeria_pf8_cterm_unaligned.fasta"
    SeqIO.write(ng_cterm_recs, ng_unaligned, "fasta")

    # 2. Cameroon + Ghana NCBI (3D7 + cterm-covering sequences)
    cov_map = dict(zip(df_wca["accession"].astype(str), df_wca["domain_coverage"].astype(str)))
    wca_cterm_recs: list[SeqRecord] = []
    excluded: list[str] = []
    for r in wca_recs:
        if r.id.startswith("3D7_"):
            cterm_seq = str(r.seq)[REF_CTERM_START_1BASED - 1 :]
            wca_cterm_recs.append(SeqRecord(Seq(cterm_seq), id=r.id, description=r.description))
            continue
        cov = cov_map.get(r.id, "")
        if cov not in CTERM_ELIGIBLE_COV:
            continue
        cterm_seq = extract_cterm_from_full_or_partial(str(r.seq))
        if len(cterm_seq) < 50:
            excluded.append(f"{r.id} (len={len(cterm_seq)})")
            continue
        wca_cterm_recs.append(SeqRecord(Seq(cterm_seq), id=r.id, description=r.description))

    if excluded:
        print(f"Excluded {len(excluded)} WCA sequences < 50 aa after C-term extraction: {excluded}")
    wca_unaligned = PROC_DIR / "pfcsp_wca_ncbi_cterm_unaligned.fasta"
    SeqIO.write(wca_cterm_recs, wca_unaligned, "fasta")
    print(
        f"Prepared unaligned C-term FASTAs: Nigeria Pf8={len(ng_cterm_recs)} seqs, "
        f"Cameroon+Ghana NCBI={len(wca_cterm_recs)} seqs."
    )
    return ng_unaligned, wca_unaligned


# ---------------------------------------------------------------------------
# C. Run MAFFT L-INS-i
# ---------------------------------------------------------------------------
def run_mafft_linsi(mafft_bat: Path, in_fasta: Path, out_fasta: Path) -> None:
    """Run MAFFT L-INS-i (--localpair --maxiterate 1000) and write aligned FASTA."""
    cmd = [
        str(mafft_bat),
        "--localpair",
        "--maxiterate",
        "1000",
        "--thread",
        "4",
        str(in_fasta),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if res.returncode != 0:
        raise RuntimeError(f"MAFFT failed on {in_fasta} (exit {res.returncode}):\n{res.stderr}")
    out_fasta.write_text(res.stdout, encoding="utf-8")
    in_n = sum(1 for _ in SeqIO.parse(in_fasta, "fasta"))
    out_n = sum(1 for _ in SeqIO.parse(out_fasta, "fasta"))
    assert in_n == out_n and out_n > 0, f"Sequence count mismatch: {in_n} vs {out_n}"


# ---------------------------------------------------------------------------
# D. Central Repeat Summary (Cameroon + Ghana vs 3D7)
# ---------------------------------------------------------------------------
def summarise_central_repeats(df_wca: pd.DataFrame, wca_recs: list[SeqRecord]) -> pd.DataFrame:
    meta_map = df_wca.set_index("accession").to_dict(orient="index")
    rows: list[dict[str, Any]] = []

    for r in wca_recs:
        is_ref = r.id.startswith("3D7_")
        if not is_ref:
            info = meta_map.get(r.id, {})
            if info.get("domain_coverage", "") not in REPEAT_ELIGIBLE_COV:
                continue
            country = str(info.get("country", ""))
            year = str(info.get("collection_year", ""))
            cov = str(info.get("domain_coverage", ""))
        else:
            country = "Reference_3D7"
            year = ""
            cov = "full_length"

        seq_str = str(r.seq)
        starts = [seq_str.find(m) for m in ("NPDP", "NANP", "NVDP") if seq_str.find(m) != -1]
        ends = [seq_str.rfind(m) + len(m) for m in ("NANP", "NVDP") if seq_str.rfind(m) != -1]
        if not starts or not ends:
            continue
        rep_start = min(starts)
        rep_end = max(ends)
        rep_region = seq_str[rep_start:rep_end]

        upstream = seq_str[:rep_start]
        downstream = seq_str[rep_end:]
        has_upstream = ("KLKQP" in upstream) or ("PADG" in upstream) or (len(upstream) >= 10)
        has_downstream = any(anc in downstream for anc in CTERM_ANCHORS)
        completeness = "complete" if (has_upstream and has_downstream) else "partial"

        nanp_n = rep_region.count("NANP")
        nvdp_n = rep_region.count("NVDP")
        npdp_n = rep_region.count("NPDP")

        rows.append(
            {
                "accession": r.id,
                "country": country,
                "collection_year": year,
                "domain_coverage": cov,
                "repeat_completeness": completeness,
                "repeat_aa_length": len(rep_region),
                "nanp_count": nanp_n,
                "nvdp_count": nvdp_n,
                "npdp_count": npdp_n,
                "total_nanp_nvdp": nanp_n + nvdp_n,
                "has_junctional_klkqp_npdp": ("KLKQP" in seq_str and "NPDP" in seq_str),
            }
        )

    df_rep = pd.DataFrame(rows)
    df_rep.to_csv(TABLES_DIR / "pfcsp_wca_repeat_summary.csv", index=False)
    return df_rep


# ---------------------------------------------------------------------------
# E. Alignment QC
# ---------------------------------------------------------------------------
def compute_alignment_qc(cohort_name: str, aligned_fasta: Path) -> dict[str, Any]:
    recs = list(SeqIO.parse(aligned_fasta, "fasta"))
    ref_rec = next(r for r in recs if r.id.startswith("3D7_"))
    field_recs = [r for r in recs if not r.id.startswith("3D7_")]

    aln_len = len(ref_rec.seq)
    unaligned_lens = [len(str(r.seq).replace("-", "")) for r in field_recs]

    total_cells = len(recs) * aln_len
    total_gaps = 0
    internal_gaps = 0
    terminal_gaps = 0

    for r in recs:
        s = str(r.seq)
        g_all = s.count("-")
        total_gaps += g_all
        stripped_left = s.lstrip("-")
        lead_g = len(s) - len(stripped_left)
        trail_g = len(stripped_left) - len(stripped_left.rstrip("-"))
        t_g = lead_g + trail_g
        terminal_gaps += t_g
        internal_gaps += g_all - t_g

    # Column non-gap coverage across field sequences
    mat = np.array([list(str(r.seq)) for r in field_recs])
    col_nongap_frac = (mat != "-").mean(axis=0)
    cols_ge90 = int((col_nongap_frac >= 0.90).sum())
    cols_ge50 = int((col_nongap_frac >= 0.50).sum())

    # Map 3D7 Th2R (311-327) and Th3R (352-363) onto alignment columns
    # 3D7 C-term starts at REF_CTERM_START_1BASED (273)
    ref_aa_pos = REF_CTERM_START_1BASED - 1
    th2r_cols: list[int] = []
    th3r_cols: list[int] = []
    for col_idx, ch in enumerate(str(ref_rec.seq)):
        if ch != "-":
            ref_aa_pos += 1
            if TH2R_1BASED[0] <= ref_aa_pos <= TH2R_1BASED[1]:
                th2r_cols.append(col_idx)
            if TH3R_1BASED[0] <= ref_aa_pos <= TH3R_1BASED[1]:
                th3r_cols.append(col_idx)

    th2r_full = float(np.mean([(mat[i, th2r_cols] != "-").all() for i in range(len(field_recs))]) * 100.0)
    th3r_full = float(np.mean([(mat[i, th3r_cols] != "-").all() for i in range(len(field_recs))]) * 100.0)

    return {
        "cohort": cohort_name,
        "total_seqs_incl_3d7": len(recs),
        "field_seqs": len(field_recs),
        "alignment_length_aa": aln_len,
        "unaligned_min_aa": int(min(unaligned_lens)),
        "unaligned_median_aa": float(np.median(unaligned_lens)),
        "unaligned_max_aa": int(max(unaligned_lens)),
        "overall_gap_pct": round(100.0 * total_gaps / total_cells, 3),
        "internal_gap_pct": round(100.0 * internal_gaps / total_cells, 3),
        "terminal_gap_pct": round(100.0 * terminal_gaps / total_cells, 3),
        "cols_ge90_coverage": cols_ge90,
        "cols_ge50_coverage": cols_ge50,
        "th2r_full_cov_pct": round(th2r_full, 2),
        "th3r_full_cov_pct": round(th3r_full, 2),
    }


def main() -> None:
    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    mafft_bat = find_mafft_bat()
    print(f"Using MAFFT: {mafft_bat} | Version: {get_mafft_version(mafft_bat)}")

    df_wca, wca_recs = filter_wca_ncbi()
    ng_unaligned, wca_unaligned = prepare_cterm_fastas(df_wca, wca_recs)

    ng_aligned = PROC_DIR / "pfcsp_nigeria_pf8_cterm_aligned.fasta"
    wca_aligned = PROC_DIR / "pfcsp_wca_ncbi_cterm_aligned.fasta"

    print("\nRunning MAFFT L-INS-i on Nigerian Pf8 C-terminal cohort...")
    run_mafft_linsi(mafft_bat, ng_unaligned, ng_aligned)
    print("Running MAFFT L-INS-i on Cameroon + Ghana NCBI C-terminal cohort...")
    run_mafft_linsi(mafft_bat, wca_unaligned, wca_aligned)

    qc_rows = [
        compute_alignment_qc("Nigeria_Pf8_Cterm", ng_aligned),
        compute_alignment_qc("Cameroon_Ghana_NCBI_Cterm", wca_aligned),
    ]
    df_qc = pd.DataFrame(qc_rows)
    df_qc.to_csv(TABLES_DIR / "step2_alignment_qc.csv", index=False)

    print("\n=== Step 2 C-Terminal Alignment QC ===")
    print(df_qc.to_string(index=False))

    df_rep = summarise_central_repeats(df_wca, wca_recs)
    ref_rep = df_rep[df_rep["country"] == "Reference_3D7"]
    comp_rep = df_rep[(df_rep["country"] != "Reference_3D7") & (df_rep["repeat_completeness"] == "complete")]
    part_rep = df_rep[(df_rep["country"] != "Reference_3D7") & (df_rep["repeat_completeness"] == "partial")]

    print("\n=== Central NANP/NVDP Repeat Summary (Cameroon + Ghana vs 3D7) ===")
    print(f"3D7 reference: {ref_rep[['repeat_aa_length', 'nanp_count', 'nvdp_count', 'npdp_count', 'total_nanp_nvdp']].to_dict(orient='records')[0]}")
    print(f"Complete-repeat field isolates (n={len(comp_rep)}):")
    if not comp_rep.empty:
        for col in ("repeat_aa_length", "nanp_count", "nvdp_count", "total_nanp_nvdp"):
            s = comp_rep[col]
            print(
                f"  {col}: min={s.min()}, Q25={s.quantile(0.25):.1f}, median={s.median():.1f}, "
                f"Q75={s.quantile(0.75):.1f}, max={s.max()}"
            )
    print(f"Partial-repeat field isolates (n={len(part_rep)}): median NANP={part_rep['nanp_count'].median():.1f}, range={part_rep['nanp_count'].min()}-{part_rep['nanp_count'].max()}")


if __name__ == "__main__":
    main()
