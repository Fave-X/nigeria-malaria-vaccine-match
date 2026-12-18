"""Step 4: Vaccine match and C-terminal haplotype analysis vs. 3D7 reference.

Compares Nigerian Pf8 monoclonal isolates (n = 121) and Cameroon + Ghana NCBI
isolates (n = 92 C-term, n = 106 junctional) to the 3D7 reference PfCSP
(XP_001351122.1) used in WHO-recommended RTS,S/AS01 and R21/Matrix-M vaccines.

Outputs:
- results/tables/step4_vaccine_match_summary.csv        (Output b)
- results/tables/step4_nigeria_dominant_haplotypes.csv
- results/tables/step4_majority_non3d7_positions.csv
- results/tables/step4_nigeria_state_year_summary.csv
- results/figures/fig2_vaccine_match_haplotypes.png
"""

from __future__ import annotations

from collections import Counter
from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from Bio import SeqIO

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
PROJECT_ROOT = Path(__file__).resolve().parent.parent
PROC_DIR = PROJECT_ROOT / "data" / "processed"
TABLES_DIR = PROJECT_ROOT / "results" / "tables"
FIGURES_DIR = PROJECT_ROOT / "results" / "figures"

REF_CTERM_START = 273
STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")


def haplotype_diversity(seqs: list[str]) -> float:
    """Compute Nei's haplotype diversity Hd = (n/(n-1)) * (1 - sum(p_i^2))."""
    n = len(seqs)
    if n < 2:
        return 0.0
    counts = Counter(seqs)
    sum_p2 = sum((c / n) ** 2 for c in counts.values())
    return round((n / (n - 1)) * (1.0 - sum_p2), 4)


def extract_subseq(seq: str, start_3d7: int, end_3d7: int, base_3d7: int = REF_CTERM_START) -> str:
    return seq[start_3d7 - base_3d7 : end_3d7 - base_3d7 + 1]


def evaluate_region(
    cohort: str,
    region_label: str,
    field_subseqs: list[str],
    ref_subseq: str,
) -> dict[str, Any]:
    """Evaluate exact 3D7 match, haplotype diversity, and AA diff distribution."""
    # Filter to sequences with zero gaps/ambiguous AAs in this region
    valid = [s for s in field_subseqs if len(s) == len(ref_subseq) and all(c in STANDARD_AA for c in s)]
    n_eval = len(valid)
    matches = sum(1 for s in valid if s == ref_subseq)
    diffs_list = [sum(1 for a, b in zip(s, ref_subseq) if a != b) for s in valid]

    return {
        "cohort": cohort,
        "region": region_label,
        "region_len_aa": len(ref_subseq),
        "n_evaluated": n_eval,
        "exact_3d7_match_n": matches,
        "exact_3d7_match_pct": round(100.0 * matches / n_eval, 2) if n_eval else np.nan,
        "differing_n": n_eval - matches,
        "differing_pct": round(100.0 * (n_eval - matches) / n_eval, 2) if n_eval else np.nan,
        "unique_haplotypes": len(set(valid)),
        "haplotype_diversity_Hd": haplotype_diversity(valid),
        "median_aa_diffs": round(float(np.median(diffs_list)), 2) if n_eval else np.nan,
        "iqr_aa_diffs": (
            f"{np.quantile(diffs_list, 0.25):.1f}–{np.quantile(diffs_list, 0.75):.1f}"
            if n_eval
            else ""
        ),
        "max_aa_diffs": int(max(diffs_list)) if n_eval else np.nan,
    }


def load_aligned_dict(fasta_path: Path) -> tuple[str, dict[str, str]]:
    recs = list(SeqIO.parse(fasta_path, "fasta"))
    ref_seq = str(next(r for r in recs if r.id.startswith("3D7_")).seq)
    field = {r.id: str(r.seq) for r in recs if not r.id.startswith("3D7_")}
    return ref_seq, field


def main() -> None:
    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)

    # Load alignments & metadata
    ng_ref_ct, ng_ct_dict = load_aligned_dict(PROC_DIR / "pfcsp_nigeria_pf8_cterm_aligned.fasta")
    wca_ref_ct, wca_ct_dict = load_aligned_dict(PROC_DIR / "pfcsp_wca_ncbi_cterm_aligned.fasta")

    ng_meta = pd.read_csv(PROC_DIR / "pfcsp_nigeria_pf8_metadata.csv")
    ng_meta_clean = ng_meta[ng_meta["clean_cterm_for_analysis"]].copy()

    # Full-length Nigeria Pf8 for junctional region (aa 93-112)
    ng_full_recs = list(SeqIO.parse(PROC_DIR / "pfcsp_nigeria_pf8_proteins.fasta", "fasta"))
    ng_full_ref = str(next(r for r in ng_full_recs if r.id.startswith("3D7_")).seq)
    ng_full_seqs = [str(r.seq) for r in ng_full_recs if not r.id.startswith("3D7_")]

    # Cameroon+Ghana full/partial proteins for junctional motif KLKQPADGNPDP
    wca_full_recs = list(SeqIO.parse(PROC_DIR / "pfcsp_west_central_africa_ncbi_proteins.fasta", "fasta"))
    wca_klkqp = [str(r.seq) for r in wca_full_recs if not r.id.startswith("3D7_") and "KLKQP" in str(r.seq)]

    # 1. Build match/mismatch summary table (Output b)
    ng_ct_list = list(ng_ct_dict.values())
    wca_ct_list = list(wca_ct_dict.values())

    summary_rows = [
        evaluate_region("Nigeria_Pf8", "Full C-term (273-397)", ng_ct_list, ng_ref_ct),
        evaluate_region(
            "Nigeria_Pf8",
            "Th2R (311-327)",
            [extract_subseq(s, 311, 327) for s in ng_ct_list],
            extract_subseq(ng_ref_ct, 311, 327),
        ),
        evaluate_region(
            "Nigeria_Pf8",
            "Th3R (352-363)",
            [extract_subseq(s, 352, 363) for s in ng_ct_list],
            extract_subseq(ng_ref_ct, 352, 363),
        ),
        evaluate_region(
            "Nigeria_Pf8",
            "Th2R+Th3R combined (29 aa)",
            [extract_subseq(s, 311, 327) + extract_subseq(s, 352, 363) for s in ng_ct_list],
            extract_subseq(ng_ref_ct, 311, 327) + extract_subseq(ng_ref_ct, 352, 363),
        ),
        evaluate_region(
            "Nigeria_Pf8",
            "RII+ (331-348)",
            [extract_subseq(s, 331, 348) for s in ng_ct_list],
            extract_subseq(ng_ref_ct, 331, 348),
        ),
        evaluate_region(
            "Nigeria_Pf8",
            "CS.T3 (364-383)",
            [extract_subseq(s, 364, 383) for s in ng_ct_list],
            extract_subseq(ng_ref_ct, 364, 383),
        ),
        evaluate_region(
            "Nigeria_Pf8",
            "Junctional (93-112)",
            [s[92:112] for s in ng_full_seqs],
            ng_full_ref[92:112],
        ),
        evaluate_region(
            "Cameroon_Ghana_NCBI",
            "Th2R (311-327)",
            [extract_subseq(s, 311, 327) for s in wca_ct_list],
            extract_subseq(wca_ref_ct, 311, 327),
        ),
        evaluate_region(
            "Cameroon_Ghana_NCBI",
            "Th3R (352-363)",
            [extract_subseq(s, 352, 363) for s in wca_ct_list],
            extract_subseq(wca_ref_ct, 352, 363),
        ),
        evaluate_region(
            "Cameroon_Ghana_NCBI",
            "Th2R+Th3R combined (29 aa)",
            [extract_subseq(s, 311, 327) + extract_subseq(s, 352, 363) for s in wca_ct_list],
            extract_subseq(wca_ref_ct, 311, 327) + extract_subseq(wca_ref_ct, 352, 363),
        ),
        evaluate_region(
            "Cameroon_Ghana_NCBI",
            "RII+ (331-348)",
            [extract_subseq(s, 331, 348) for s in wca_ct_list],
            extract_subseq(wca_ref_ct, 331, 348),
        ),
    ]

    # Add Cameroon+Ghana junctional KLKQPADGNPDP row
    wca_junc_match = sum(1 for s in wca_klkqp if "KLKQPADGNPDP" in s)
    summary_rows.append(
        {
            "cohort": "Cameroon_Ghana_NCBI",
            "region": "Junctional motif (KLKQPADGNPDP)",
            "region_len_aa": 12,
            "n_evaluated": len(wca_klkqp),
            "exact_3d7_match_n": wca_junc_match,
            "exact_3d7_match_pct": round(100.0 * wca_junc_match / len(wca_klkqp), 2),
            "differing_n": len(wca_klkqp) - wca_junc_match,
            "differing_pct": round(100.0 * (len(wca_klkqp) - wca_junc_match) / len(wca_klkqp), 2),
            "unique_haplotypes": np.nan,
            "haplotype_diversity_Hd": np.nan,
            "median_aa_diffs": np.nan,
            "iqr_aa_diffs": "",
            "max_aa_diffs": np.nan,
        }
    )

    df_summary = pd.DataFrame(summary_rows)
    df_summary.to_csv(TABLES_DIR / "step4_vaccine_match_summary.csv", index=False)

    # 2. Rank Nigerian C-terminal haplotypes (n = 121)
    hap_counts = Counter(ng_ct_list)
    hap_rows: list[dict[str, Any]] = []
    for rank, (seq, cnt) in enumerate(hap_counts.most_common(), start=1):
        subs = [
            f"{r}{REF_CTERM_START + idx}{a}"
            for idx, (a, r) in enumerate(zip(seq, ng_ref_ct))
            if a != r
        ]
        hap_rows.append(
            {
                "haplotype_id": f"NG_H{rank:02d}",
                "count": cnt,
                "freq_pct": round(100.0 * cnt / len(ng_ct_list), 2),
                "n_diffs_vs_3d7": len(subs),
                "is_3d7_match": len(subs) == 0,
                "substitutions_vs_3d7": ", ".join(subs) if subs else "3D7_exact_match",
                "th2r_seq": extract_subseq(seq, 311, 327),
                "th3r_seq": extract_subseq(seq, 352, 363),
            }
        )
    df_haps = pd.DataFrame(hap_rows)
    df_haps.to_csv(TABLES_DIR / "step4_nigeria_dominant_haplotypes.csv", index=False)

    # 3. Positions where majority (<50%) of Nigerian isolates match 3D7
    df_ent = pd.read_csv(TABLES_DIR / "step3_cterm_per_site_entropy.csv")
    df_non3d7 = df_ent[df_ent["ng_ref_3d7_freq_pct"] < 50.0].copy()
    df_non3d7["ng_non3d7_pct"] = (100.0 - df_non3d7["ng_ref_3d7_freq_pct"]).round(2)
    df_non3d7 = df_non3d7.sort_values("ng_non3d7_pct", ascending=False)
    cols_non3d7 = [
        "pos_3d7",
        "ref_3d7_aa",
        "epitope_region",
        "ng_ref_3d7_freq_pct",
        "ng_non3d7_pct",
        "ng_major_aa",
        "ng_major_freq_pct",
        "ng_alleles",
        "wca_in_ge90_core",
        "wca_ref_3d7_freq_pct",
        "wca_major_aa",
        "wca_alleles",
    ]
    df_non3d7 = df_non3d7[cols_non3d7]
    df_non3d7.to_csv(TABLES_DIR / "step4_majority_non3d7_positions.csv", index=False)

    # 4. State & Year breakdown in Nigeria
    ng_meta_clean["cterm_seq"] = ng_meta_clean["accession"].map(ng_ct_dict)
    ng_meta_clean["is_3d7_cterm_match"] = ng_meta_clean["cterm_seq"] == ng_ref_ct
    state_grp = (
        ng_meta_clean.groupby("location_detail", as_index=False)
        .agg(
            n=("accession", "count"),
            exact_3d7_match_n=("is_3d7_cterm_match", "sum"),
            median_cterm_diffs=("cterm_aa_diffs_vs_3d7", "median"),
            mean_cterm_diffs=("cterm_aa_diffs_vs_3d7", "mean"),
        )
        .sort_values("n", ascending=False)
    )
    state_grp["mean_cterm_diffs"] = state_grp["mean_cterm_diffs"].round(2)
    state_grp.to_csv(TABLES_DIR / "step4_nigeria_state_year_summary.csv", index=False)

    # 5. Plot Figure 2: Vaccine Match & Dominant Haplotypes
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
    fig, (ax0, ax1) = plt.subplots(1, 2, figsize=(14.2, 5.4), gridspec_kw={"width_ratios": [1.05, 1.35], "wspace": 0.44})

    regions_plot = ["Full C-term (273-397)", "Th2R (311-327)", "Th3R (352-363)", "RII+ (331-348)", "CS.T3 (364-383)", "Junctional (93-112)"]
    ng_sub = df_summary[(df_summary["cohort"] == "Nigeria_Pf8") & (df_summary["region"].isin(regions_plot))].set_index("region").loc[regions_plot]
    y_pos = np.arange(len(regions_plot))
    bars = ax0.barh(y_pos, ng_sub["exact_3d7_match_pct"], color=["#b22222", "#d95f02", "#e67e22", "#1f4e79", "#1f4e79", "#2e7d32"], height=0.6)
    ax0.set_yticks(y_pos)
    ax0.set_yticklabels(["Full C-term\n(273–397)", "Th2R\n(311–327)", "Th3R\n(352–363)", "RII+\n(331–348)", "CS.T3\n(364–383)", "Junctional\n(93–112)"])
    ax0.invert_yaxis()
    ax0.set_xlim(0, 140)
    ax0.set_xlabel("Exact Match to 3D7 Vaccine Strain (%)")
    ax0.set_title("A. Nigeria Pf8 (n=121): 3D7 Match by Region", fontweight="bold")
    for bar, (_, r) in zip(bars, ng_sub.iterrows()):
        ax0.text(bar.get_width() + 2, bar.get_y() + bar.get_height() / 2, f"{r['exact_3d7_match_pct']:.1f}% ({int(r['exact_3d7_match_n'])}/{int(r['n_evaluated'])})", va="center", fontsize=8.5)

    top10 = df_haps.head(10).copy()
    y_h = np.arange(len(top10))
    colors_h = ["#1f77b4" if m else "#4a6572" for m in top10["is_3d7_match"]]
    bars_h = ax1.barh(y_h, top10["freq_pct"], color=colors_h, height=0.65)
    labels_h = [f"{r['haplotype_id']} ({r['n_diffs_vs_3d7']} aa)" for _, r in top10.iterrows()]
    ax1.set_yticks(y_h)
    ax1.set_yticklabels(labels_h)
    ax1.invert_yaxis()
    ax1.set_xlim(0, max(top10["freq_pct"]) + 10)
    ax1.set_xlabel("Frequency in Nigeria Pf8 (%)")
    ax1.set_title("B. Top 10 Nigerian C-Terminal Haplotypes", fontweight="bold")
    for bar, (_, r) in zip(bars_h, top10.iterrows()):
        note = "3D7 match" if r["is_3d7_match"] else f"n={int(r['count'])} ({r['freq_pct']:.1f}%)"
        ax1.text(bar.get_width() + 0.5, bar.get_y() + bar.get_height() / 2, note, va="center", fontsize=8.5)

    fig.savefig(FIGURES_DIR / "fig2_vaccine_match_haplotypes.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    print("=== Step 4: Vaccine Match Summary (Output b) ===")
    print(df_summary.to_string(index=False))
    print(f"\n=== Top 10 Nigerian C-terminal Haplotypes (Total unique: {len(df_haps)}) ===")
    print(df_haps.head(10)[["haplotype_id", "count", "freq_pct", "n_diffs_vs_3d7", "substitutions_vs_3d7"]].to_string(index=False))
    print("\n=== Positions Where <50% of Nigerian Isolates Match 3D7 ===")
    print(df_non3d7[["pos_3d7", "ref_3d7_aa", "epitope_region", "ng_ref_3d7_freq_pct", "ng_non3d7_pct", "ng_major_aa", "ng_major_freq_pct"]].to_string(index=False))
    print("\n=== Nigerian State Breakdown ===")
    print(state_grp.to_string(index=False))


if __name__ == "__main__":
    main()
