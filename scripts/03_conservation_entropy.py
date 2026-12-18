"""Step 3: Per-site Shannon entropy, amino-acid conservation, and coverage analysis.

Computes per-site Shannon entropy (bits) and normalized conservation score
(1 - H / log2(20)) for:
1. Nigerian Pf8 C-terminal alignment (n = 121 field isolates; all 125 positions,
   3D7 aa 273-397, 100% coverage).
2. Cameroon + Ghana NCBI C-terminal alignment (n = 92 field isolates after
   excluding 37 repeat-end fragments < 50 aa; masked strictly to the >= 90%
   coverage 65-aa Th2R-Th3R core).
3. Junctional antibody-binding region (3D7 aa 93-112, KLKQPADGNPDPNANPNVDP)
   in Nigerian Pf8 (n = 121) and Cameroon+Ghana full-length isolates.

Explicitly treats gaps ('-') and non-standard amino acids as missing data,
never as a 21st amino-acid state.

Outputs:
- results/tables/step3_cterm_per_site_entropy.csv
- results/tables/step3_top_variable_positions.csv
- results/tables/step3_domain_conservation_summary.csv
- results/figures/fig1_pfcsp_cterm_conservation.png
"""

from __future__ import annotations

import math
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

STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")
LOG2_20 = math.log2(20.0)
REF_CTERM_START = 273
WCA_COV_THRESHOLD = 90.0

# Published 3D7 functional epitope boundaries (1-based inclusive)
EPITOPE_RANGES = {
    "Th2R": (311, 327),
    "RII+": (331, 348),
    "Th3R": (352, 363),
    "CS.T3": (363, 383),  # Note: aa 363 overlaps Th3R and CS.T3
}


def annotate_epitope(pos_3d7: int) -> str:
    if 311 <= pos_3d7 <= 327:
        return "Th2R"
    if 331 <= pos_3d7 <= 348:
        return "RII+"
    if pos_3d7 == 363:
        return "Th3R/CS.T3"
    if 352 <= pos_3d7 <= 362:
        return "Th3R"
    if 364 <= pos_3d7 <= 383:
        return "CS.T3"
    return "C-term_other"


def compute_column_stats(residues: list[str], total_n: int, ref_aa: str) -> dict[str, Any]:
    """Compute Shannon entropy & conservation treating gaps/non-standard AAs as missing."""
    valid = [aa for aa in residues if aa in STANDARD_AA]
    n_valid = len(valid)
    cov_pct = 100.0 * n_valid / total_n if total_n > 0 else 0.0

    if n_valid == 0:
        return {
            "n_valid": 0,
            "cov_pct": 0.0,
            "entropy_bits": np.nan,
            "conservation": np.nan,
            "n_alleles": 0,
            "major_aa": "",
            "major_freq_pct": np.nan,
            "ref_3d7_freq_pct": np.nan,
            "alleles": "",
        }

    counts = Counter(valid)
    entropy = 0.0
    for cnt in counts.values():
        p = cnt / n_valid
        entropy -= p * math.log2(p)
    if abs(entropy) < 1e-12:
        entropy = 0.0
    conservation = 1.0 - (entropy / LOG2_20)

    sorted_alleles = sorted(counts.items(), key=lambda kv: (-kv[1], kv[0]))
    major_aa, major_cnt = sorted_alleles[0]
    allele_str = ", ".join(f"{aa}:{100.0 * cnt / n_valid:.1f}%" for aa, cnt in sorted_alleles)

    return {
        "n_valid": n_valid,
        "cov_pct": round(cov_pct, 2),
        "entropy_bits": round(entropy, 4),
        "conservation": round(conservation, 4),
        "n_alleles": len(counts),
        "major_aa": major_aa,
        "major_freq_pct": round(100.0 * major_cnt / n_valid, 2),
        "ref_3d7_freq_pct": round(100.0 * counts.get(ref_aa, 0) / n_valid, 2),
        "alleles": allele_str,
    }


def load_aligned_cohort(fasta_path: Path) -> tuple[str, list[str]]:
    recs = list(SeqIO.parse(fasta_path, "fasta"))
    ref_rec = next(r for r in recs if r.id.startswith("3D7_"))
    field_seqs = [str(r.seq) for r in recs if not r.id.startswith("3D7_")]
    return str(ref_rec.seq), field_seqs


def analyze_cterm() -> pd.DataFrame:
    ng_ref, ng_seqs = load_aligned_cohort(PROC_DIR / "pfcsp_nigeria_pf8_cterm_aligned.fasta")
    wca_ref, wca_seqs = load_aligned_cohort(PROC_DIR / "pfcsp_wca_ncbi_cterm_aligned.fasta")

    assert ng_ref == wca_ref and "-" not in ng_ref, "Expected ungapped 125-aa 3D7 reference in both alignments."
    n_ng = len(ng_seqs)
    n_wca = len(wca_seqs)
    assert n_ng == 121 and n_wca == 92, f"Unexpected counts: ng={n_ng}, wca={n_wca}"

    rows: list[dict[str, Any]] = []
    for idx, ref_aa in enumerate(ng_ref):
        pos_3d7 = REF_CTERM_START + idx
        ng_col = [s[idx] for s in ng_seqs]
        wca_col = [s[idx] for s in wca_seqs]

        ng_st = compute_column_stats(ng_col, n_ng, ref_aa)
        wca_st = compute_column_stats(wca_col, n_wca, ref_aa)
        in_core = wca_st["cov_pct"] >= WCA_COV_THRESHOLD

        rows.append(
            {
                "pos_3d7": pos_3d7,
                "ref_3d7_aa": ref_aa,
                "epitope_region": annotate_epitope(pos_3d7),
                "ng_n": ng_st["n_valid"],
                "ng_cov_pct": ng_st["cov_pct"],
                "ng_entropy_bits": ng_st["entropy_bits"],
                "ng_conservation": ng_st["conservation"],
                "ng_n_alleles": ng_st["n_alleles"],
                "ng_major_aa": ng_st["major_aa"],
                "ng_major_freq_pct": ng_st["major_freq_pct"],
                "ng_ref_3d7_freq_pct": ng_st["ref_3d7_freq_pct"],
                "ng_alleles": ng_st["alleles"],
                "wca_n": wca_st["n_valid"],
                "wca_cov_pct": wca_st["cov_pct"],
                "wca_in_ge90_core": in_core,
                "wca_entropy_bits": wca_st["entropy_bits"] if in_core else np.nan,
                "wca_conservation": wca_st["conservation"] if in_core else np.nan,
                "wca_n_alleles": wca_st["n_alleles"] if in_core else np.nan,
                "wca_major_aa": wca_st["major_aa"] if in_core else "",
                "wca_major_freq_pct": wca_st["major_freq_pct"] if in_core else np.nan,
                "wca_ref_3d7_freq_pct": wca_st["ref_3d7_freq_pct"] if in_core else np.nan,
                "wca_alleles": wca_st["alleles"] if in_core else "",
            }
        )

    df = pd.DataFrame(rows)
    df.to_csv(TABLES_DIR / "step3_cterm_per_site_entropy.csv", index=False)
    return df


def analyze_junctional_region() -> dict[str, Any]:
    """Analyze 3D7 junctional antibody-binding region (aa 93-112: KLKQPADGNPDPNANPNVDP)."""
    ng_recs = list(SeqIO.parse(PROC_DIR / "pfcsp_nigeria_pf8_proteins.fasta", "fasta"))
    ref_rec = next(r for r in ng_recs if r.id.startswith("3D7_"))
    field_recs = [r for r in ng_recs if not r.id.startswith("3D7_")]

    ref_seq = str(ref_rec.seq)
    junc_start_1based = 93
    junc_end_1based = 112
    ref_junc = ref_seq[junc_start_1based - 1 : junc_end_1based]

    entropies: list[float] = []
    conservations: list[float] = []
    poly_sites: list[str] = []

    for offset, ref_aa in enumerate(ref_junc):
        pos = junc_start_1based + offset
        col = [str(r.seq)[pos - 1] for r in field_recs]
        st = compute_column_stats(col, len(field_recs), ref_aa)
        entropies.append(st["entropy_bits"])
        conservations.append(st["conservation"])
        if st["entropy_bits"] > 0:
            poly_sites.append(f"{ref_aa}{pos} ({st['alleles']}, H={st['entropy_bits']:.4f})")

    # Also check KLKQPADGNPDP conservation in Cameroon+Ghana full-length/junctional NCBI sequences
    wca_recs = list(SeqIO.parse(PROC_DIR / "pfcsp_west_central_africa_ncbi_proteins.fasta", "fasta"))
    wca_klkqp = [r for r in wca_recs if not r.id.startswith("3D7_") and "KLKQP" in str(r.seq)]
    wca_exact_junc = sum(1 for r in wca_klkqp if "KLKQPADGNPDP" in str(r.seq))

    print(f"\nJunctional region (3D7 aa 93-112: {ref_junc}) in Nigeria Pf8 (n={len(field_recs)}):")
    print(f"  Polymorphic sites: {len(poly_sites)} -> {poly_sites if poly_sites else 'None (100% invariant)'}")
    print(
        f"Cameroon+Ghana NCBI sequences containing Region I (KLKQP): {len(wca_klkqp)} | "
        f"Exact KLKQPADGNPDP match: {wca_exact_junc}/{len(wca_klkqp)}"
    )

    return {
        "region": "Junctional (93-112)",
        "n_sites": len(ref_junc),
        "ng_n_cov": len(field_recs),
        "ng_poly_sites": len(poly_sites),
        "ng_mean_entropy": round(float(np.mean(entropies)), 4),
        "ng_median_entropy": round(float(np.median(entropies)), 4),
        "ng_max_entropy": round(float(np.max(entropies)), 4),
        "ng_mean_conservation": round(float(np.mean(conservations)), 4),
        "wca_n_sites_ge90": np.nan,
        "wca_poly_sites_ge90": np.nan,
        "wca_mean_entropy_ge90": np.nan,
        "wca_mean_conservation_ge90": np.nan,
    }


def build_domain_summary(df: pd.DataFrame, junc_summary: dict[str, Any]) -> pd.DataFrame:
    groups = [
        ("All C-term (273-397)", df),
        ("Th2R (311-327)", df[(df["pos_3d7"] >= 311) & (df["pos_3d7"] <= 327)]),
        ("RII+ (331-348)", df[(df["pos_3d7"] >= 331) & (df["pos_3d7"] <= 348)]),
        ("Th3R (352-363)", df[(df["pos_3d7"] >= 352) & (df["pos_3d7"] <= 363)]),
        ("CS.T3 (364-383)", df[(df["pos_3d7"] >= 364) & (df["pos_3d7"] <= 383)]),
        ("C-term_other", df[df["epitope_region"] == "C-term_other"]),
    ]

    summary_rows: list[dict[str, Any]] = []
    for label, sub in groups:
        wca_core = sub[sub["wca_in_ge90_core"]]
        summary_rows.append(
            {
                "region": label,
                "n_sites": len(sub),
                "ng_n_cov": int(sub["ng_n"].iloc[0]),
                "ng_poly_sites": int((sub["ng_entropy_bits"] > 0).sum()),
                "ng_mean_entropy": round(float(sub["ng_entropy_bits"].mean()), 4),
                "ng_median_entropy": round(float(sub["ng_entropy_bits"].median()), 4),
                "ng_max_entropy": round(float(sub["ng_entropy_bits"].max()), 4),
                "ng_mean_conservation": round(float(sub["ng_conservation"].mean()), 4),
                "wca_n_sites_ge90": len(wca_core),
                "wca_poly_sites_ge90": int((wca_core["wca_entropy_bits"] > 0).sum()) if len(wca_core) else 0,
                "wca_mean_entropy_ge90": round(float(wca_core["wca_entropy_bits"].mean()), 4) if len(wca_core) else np.nan,
                "wca_mean_conservation_ge90": round(float(wca_core["wca_conservation"].mean()), 4) if len(wca_core) else np.nan,
            }
        )
    summary_rows.append(junc_summary)
    df_dom = pd.DataFrame(summary_rows)
    df_dom.to_csv(TABLES_DIR / "step3_domain_conservation_summary.csv", index=False)
    return df_dom


def build_top_variable_table(df: pd.DataFrame) -> pd.DataFrame:
    var_df = df[(df["ng_entropy_bits"] > 0) | (df["wca_entropy_bits"].fillna(0) > 0)].copy()
    var_df = var_df.sort_values(by=["ng_entropy_bits", "wca_entropy_bits"], ascending=[False, False])
    cols = [
        "pos_3d7",
        "ref_3d7_aa",
        "epitope_region",
        "ng_n",
        "ng_cov_pct",
        "ng_entropy_bits",
        "ng_conservation",
        "ng_alleles",
        "wca_n",
        "wca_cov_pct",
        "wca_in_ge90_core",
        "wca_entropy_bits",
        "wca_conservation",
        "wca_alleles",
    ]
    var_df = var_df[cols]
    var_df.to_csv(TABLES_DIR / "step3_top_variable_positions.csv", index=False)
    return var_df


def plot_conservation(df: pd.DataFrame) -> Path:
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(
        3,
        1,
        figsize=(13, 8.8),
        sharex=True,
        gridspec_kw={"height_ratios": [2.2, 1.8, 1.1], "hspace": 0.14},
    )

    x = df["pos_3d7"].to_numpy()
    wca_core = df[df["wca_in_ge90_core"]]
    wca_x = wca_core["pos_3d7"].to_numpy()

    domain_bands = [
        ("Th2R\n(311–327)", 311, 327, "#fde8e8"),
        ("RII+\n(331–348)", 331, 348, "#e8f5e9"),
        ("Th3R\n(352–363)", 352, 363, "#fff3e0"),
        ("CS.T3\n(364–383)", 364, 383, "#ede7f6"),
    ]

    for ax in axes:
        for _, start, end, color in domain_bands:
            ax.axvspan(start - 0.5, end + 0.5, color=color, alpha=0.85, zorder=0)

    # Panel A: Shannon Entropy
    ax0 = axes[0]
    ax0.plot(x, df["ng_entropy_bits"], color="#1f4e79", lw=1.6, marker="o", ms=3.0, label="Nigeria Pf8 (n=121, 100% cov)")
    ax0.plot(
        wca_x,
        wca_core["wca_entropy_bits"],
        color="#d95f02",
        lw=1.4,
        ls="--",
        marker="^",
        ms=3.5,
        label="Cameroon + Ghana NCBI (n=92, ≥90% cov core only)",
    )
    ax0.set_ylabel("Shannon Entropy (bits)")
    ax0.set_ylim(-0.08, max(df["ng_entropy_bits"].max(), wca_core["wca_entropy_bits"].max()) + 0.45)
    ax0.set_title(
        "Plasmodium falciparum CSP C-Terminal Domain (aa 273–397): Per-Site Variation & Coverage",
        fontsize=12.5,
        fontweight="bold",
        pad=28,
    )
    ax0.legend(
        loc="lower center",
        bbox_to_anchor=(0.5, 1.01),
        ncol=2,
        frameon=False,
        fontsize=9.5,
    )

    # Label domain bands cleanly at top of Panel A
    y_band_top = ax0.get_ylim()[1] - 0.05
    for label, start, end, _ in domain_bands:
        ax0.text((start + end) / 2, y_band_top, label, ha="center", va="top", fontsize=8.5, fontweight="bold", color="#333333")

    # Annotate top 8 highest-entropy Nigerian sites with non-overlapping offsets
    top8 = df.nlargest(8, "ng_entropy_bits").sort_values("pos_3d7")
    offsets = [(-14, 12), (4, -18), (-18, 12), (-18, -4), (0, 10), (16, 10), (-14, 10), (12, 10)]
    for (_, row), (dx, dy) in zip(top8.iterrows(), offsets):
        ax0.annotate(
            f"{row['ref_3d7_aa']}{int(row['pos_3d7'])}",
            xy=(row["pos_3d7"], row["ng_entropy_bits"]),
            xytext=(dx, dy),
            textcoords="offset points",
            ha="center",
            fontsize=8,
            color="#1f4e79",
            fontweight="bold",
            arrowprops=dict(arrowstyle="-", color="#777777", lw=0.6),
        )

    # Panel B: Conservation Score
    ax1 = axes[1]
    ax1.plot(x, df["ng_conservation"], color="#1f4e79", lw=1.6, label="Nigeria Pf8")
    ax1.plot(wca_x, wca_core["wca_conservation"], color="#d95f02", lw=1.4, ls="--", marker="^", ms=3.0, label="Cameroon + Ghana (≥90% core)")
    ax1.set_ylabel("Conservation\n(1 − H / log₂20)")
    ax1.set_ylim(0.55, 1.03)
    ax1.axhline(1.0, color="#aaaaaa", lw=0.7, ls=":")

    # Panel C: Coverage Track
    ax2 = axes[2]
    ax2.plot(x, df["ng_cov_pct"], color="#1f4e79", lw=1.6, label="Nigeria Pf8 coverage")
    ax2.fill_between(x, 0, df["wca_cov_pct"], color="#d95f02", alpha=0.18)
    ax2.plot(x, df["wca_cov_pct"], color="#d95f02", lw=1.5, label="Cameroon + Ghana coverage")
    ax2.axhline(WCA_COV_THRESHOLD, color="#b22222", lw=1.0, ls="--", label="90% coverage mask")
    ax2.set_ylabel("Coverage (%)")
    ax2.set_ylim(0, 108)
    ax2.set_xlim(271, 399)
    ax2.set_xlabel("3D7 PfCSP Amino Acid Position (XP_001351122.1, C-terminal domain aa 273–397)")
    ax2.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.9, fontsize=8.5, ncol=3)

    out_path = FIGURES_DIR / "fig1_pfcsp_cterm_conservation.png"
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)
    return out_path


def main() -> None:
    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)

    df_sites = analyze_cterm()
    junc_summary = analyze_junctional_region()
    df_dom = build_domain_summary(df_sites, junc_summary)
    df_top = build_top_variable_table(df_sites)
    fig_path = plot_conservation(df_sites)

    wca_core = df_sites[df_sites["wca_in_ge90_core"]]
    print(
        f"\nCameroon+Ghana >=90% coverage core: {len(wca_core)} positions "
        f"(aa {int(wca_core['pos_3d7'].min())}–{int(wca_core['pos_3d7'].max())})."
    )
    print("\n=== Domain Conservation Summary ===")
    print(df_dom.to_string(index=False))

    print(f"\n=== Top Variable Positions (Total polymorphic sites: {len(df_top)}) ===")
    print(df_top.head(15).to_string(index=False))
    print(f"\nSaved conservation plot: {fig_path}")


if __name__ == "__main__":
    main()
