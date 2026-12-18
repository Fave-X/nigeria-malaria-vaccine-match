"""Step 5: 3D structural mapping of PfCSP conservation, variation, and antibody footprints.

Maps Nigerian Pf8 Shannon entropy, vaccine-mismatch sites, and published
antibody-binding footprints onto three experimental PfCSP structures:
1. PDB 8EK1 (3.60 A cryo-EM): PfCSP minor-repeat/junctional peptide (chain P,
   3D7 aa 105-131) bound to potent protective human mAb L9 (chains A/B, C/D, H/L).
2. PDB 6MB3 (3.37 A cryo-EM): PfCSP central repeat spiral (chain E,
   3D7 aa 103-192) bound to vaccine-elicited human mAb 311 Fab array.
3. PDB 6B0S (1.95 A X-ray): PfCSP C-terminal alpha-TSR domain (chain C,
   3D7 aa 310-374) bound to human mAb 1710 Fab (chains H, L).

Explicitly reports construct coverage, unmapped polymorphic positions (e.g.,
N298, S301, A302 upstream of alpha-TSR; A98G upstream of 8EK1/6MB3), and
structural limitations.

Outputs:
- results/tables/step5_structural_mapping_summary.csv
- results/tables/step5_6b0s_residue_mapping.csv
- results/figures/fig3_3d_8ek1_6mb3_repeat_junctional.png
- results/figures/fig4_3d_6b0s_cterm_th2r_th3r.png
- results/figures/fig5_3d_overview_construct_coverage.png
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.PDB import MMCIFParser, NeighborSearch
from Bio.SeqUtils import seq1

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
PROJECT_ROOT = Path(__file__).resolve().parent.parent
PDB_DIR = PROJECT_ROOT / "data" / "raw" / "pdb"
RAW_DIR = PROJECT_ROOT / "data" / "raw"
TABLES_DIR = PROJECT_ROOT / "results" / "tables"
FIGURES_DIR = PROJECT_ROOT / "results" / "figures"

CONTACT_CUTOFF_ANG = 4.5


def get_chain_ca_coords(chain) -> tuple[list[int], list[str], np.ndarray]:
    """Return (resnums, 1-letter AAs, Nx3 CA coordinates) for standard residues."""
    resnums, aas, coords = [], [], []
    for res in chain:
        if res.id[0] != " ":
            continue
        if "CA" in res:
            resnums.append(int(res.id[1]))
            aas.append(seq1(res.resname))
            coords.append(res["CA"].get_coord())
    return resnums, aas, np.array(coords, dtype=float)


def compute_ab_contacts(ag_chain, ab_chains: list, cutoff: float = CONTACT_CUTOFF_ANG) -> dict[int, float]:
    """Return {ag_resnum: min_heavy_atom_distance_to_ab} for every antigen residue."""
    ab_atoms = [
        atom
        for ch in ab_chains
        for res in ch
        if res.id[0] == " "
        for atom in res
        if atom.element != "H"
    ]
    ns = NeighborSearch(ab_atoms)
    min_dists: dict[int, float] = {}
    for res in ag_chain:
        if res.id[0] != " ":
            continue
        rnum = int(res.id[1])
        d_min = 999.0
        for atom in res:
            if atom.element == "H":
                continue
            close = ns.search(atom.get_coord(), cutoff + 4.0, level="A")
            for c_atom in close:
                d = float(np.linalg.norm(atom.get_coord() - c_atom.get_coord()))
                if d < d_min:
                    d_min = d
        min_dists[rnum] = round(d_min, 2)
    return min_dists


def center_coords(coords: np.ndarray, ref_center: np.ndarray) -> np.ndarray:
    return coords - ref_center


# ---------------------------------------------------------------------------
# 1. Analyze 6B0S (C-terminal alpha-TSR + mAb 1710)
# ---------------------------------------------------------------------------
def analyze_6b0s(parser: MMCIFParser, ref_3d7: str, df_ent: pd.DataFrame) -> tuple[pd.DataFrame, dict[str, Any], Any]:
    struct = parser.get_structure("6B0S", str(PDB_DIR / "6B0S.cif"))[0]
    ag_chain = struct["C"]
    ab_chains = [struct["H"], struct["L"]]

    resnums, aas, _ = get_chain_ca_coords(ag_chain)
    pdb_seq = "".join(aas)
    expected_3d7 = ref_3d7[309:374]  # 1-based 310..374
    assert pdb_seq == expected_3d7, f"6B0S sequence mismatch vs 3D7 310-374:\n{pdb_seq}\n{expected_3d7}"

    min_dists = compute_ab_contacts(ag_chain, ab_chains)
    ent_map = df_ent.set_index("pos_3d7").to_dict(orient="index")

    rows: list[dict[str, Any]] = []
    for rnum, aa in zip(resnums, aas):
        info = ent_map[rnum]
        d_min = min_dists[rnum]
        is_contact = d_min <= CONTACT_CUTOFF_ANG
        rows.append(
            {
                "pdb_id": "6B0S",
                "pdb_resseq": rnum,
                "pos_3d7": rnum,
                "aa_3d7": aa,
                "epitope_region": info["epitope_region"],
                "ng_entropy_bits": float(info["ng_entropy_bits"]),
                "ng_conservation": float(info["ng_conservation"]),
                "ng_non3d7_pct": round(100.0 - float(info["ng_ref_3d7_freq_pct"]), 2),
                "ng_alleles": info["ng_alleles"],
                "min_dist_ab1710_A": d_min,
                "is_ab1710_contact": is_contact,
            }
        )
    df_6b0s = pd.DataFrame(rows)
    df_6b0s.to_csv(TABLES_DIR / "step5_6b0s_residue_mapping.csv", index=False)

    # Check which Nigerian C-term polymorphic sites are resolved vs unmapped
    poly_all = set(df_ent[df_ent["ng_entropy_bits"] > 0]["pos_3d7"].astype(int))
    resolved_set = set(resnums)
    mapped_poly = sorted(poly_all & resolved_set)
    unmapped_poly = sorted(poly_all - resolved_set)
    contact_poly = sorted(df_6b0s[(df_6b0s["ng_entropy_bits"] > 0) & df_6b0s["is_ab1710_contact"]]["pos_3d7"].astype(int))

    print(f"6B0S C-term (aa 310-374): {len(resnums)} resolved residues, {int(df_6b0s['is_ab1710_contact'].sum())} mAb 1710 contacts (<=4.5 A).")
    print(f"  Mapped Nigerian polymorphic sites ({len(mapped_poly)}/20): {mapped_poly}")
    print(f"  Unmapped Nigerian polymorphic sites ({len(unmapped_poly)}/20, outside construct): {unmapped_poly}")
    print(f"  Polymorphic sites directly contacting mAb 1710 ({len(contact_poly)}): {contact_poly}")

    summary = {
        "pdb_id": "6B0S",
        "method": "X-ray diffraction",
        "resolution_A": 1.95,
        "antibody": "mAb 1710 Fab",
        "antigen_chain": "C",
        "antibody_chains": "H, L",
        "resolved_3d7_range": "310–374 (alpha-TSR; 65 aa)",
        "ab_contact_residues_n": int(df_6b0s["is_ab1710_contact"].sum()),
        "mappable_ng_poly_sites": f"{len(mapped_poly)}/20 C-term sites ({len(contact_poly)} contact mAb 1710)",
        "unmapped_regions_and_limitations": (
            f"Truncated alpha-TSR construct; excludes N-term linker (aa 273–309, incl. polymorphic {unmapped_poly}) "
            "and GPI-anchor tail (aa 375–397). Illustrative mapping only; no neutralization assay."
        ),
    }
    return df_6b0s, summary, struct


# ---------------------------------------------------------------------------
# 2. Analyze 8EK1 (Junctional/minor repeat + mAb L9) and 6MB3 (Central repeat + mAb 311)
# ---------------------------------------------------------------------------
def analyze_repeat_structures(parser: MMCIFParser, ref_3d7: str) -> tuple[list[dict[str, Any]], dict[str, Any], dict[str, Any]]:
    # 8EK1
    s_8ek1 = parser.get_structure("8EK1", str(PDB_DIR / "8EK1.cif"))[0]
    ag_8ek1 = s_8ek1["P"]
    ab_8ek1 = [s_8ek1[cid] for cid in ("A", "B", "C", "D", "H", "L")]
    r_8ek1, aa_8ek1, _ = get_chain_ca_coords(ag_8ek1)
    seq_8ek1 = "".join(aa_8ek1)
    idx_3d7_8ek1 = ref_3d7.find(seq_8ek1)
    assert idx_3d7_8ek1 != -1, f"8EK1 peptide {seq_8ek1} not found in 3D7!"
    start_8ek1, end_8ek1 = idx_3d7_8ek1 + 1, idx_3d7_8ek1 + len(seq_8ek1)
    dists_8ek1 = compute_ab_contacts(ag_8ek1, ab_8ek1)
    contacts_8ek1 = [r for r, d in dists_8ek1.items() if d <= CONTACT_CUTOFF_ANG]

    # 6MB3
    s_6mb3 = parser.get_structure("6MB3", str(PDB_DIR / "6MB3.cif"))[0]
    ag_6mb3 = s_6mb3["E"]
    ab_6mb3 = [s_6mb3[cid] for cid in s_6mb3.child_dict if cid != "E"]
    r_6mb3, aa_6mb3, _ = get_chain_ca_coords(ag_6mb3)
    dists_6mb3 = compute_ab_contacts(ag_6mb3, ab_6mb3)
    contacts_6mb3 = [r for r, d in dists_6mb3.items() if d <= CONTACT_CUTOFF_ANG]

    print(f"8EK1 (mAb L9): chain P = 27 aa, maps to 3D7 aa {start_8ek1}-{end_8ek1}; {len(contacts_8ek1)}/27 residues contact L9 (<=4.5 A).")
    print(f"6MB3 (mAb 311): chain E = 90 aa, 3D7 aa {min(r_6mb3)}-{max(r_6mb3)}; {len(contacts_6mb3)}/90 residues contact 311 Fab array (<=4.5 A).")

    summaries = [
        {
            "pdb_id": "8EK1",
            "method": "Cryo-EM",
            "resolution_A": 3.60,
            "antibody": "mAb L9 Fab trimer",
            "antigen_chain": "P",
            "antibody_chains": "A/B, C/D, H/L",
            "resolved_3d7_range": f"{start_8ek1}–{end_8ek1} (minor-repeat/junctional; 27 aa)",
            "ab_contact_residues_n": len(contacts_8ek1),
            "mappable_ng_poly_sites": "0/1 junctional site (A98G is upstream of chain P)",
            "unmapped_regions_and_limitations": (
                "Short 27-aa NPNV minor-repeat peptide construct; excludes Region I (KLKQPADG, A98G) "
                "and C-terminal domain. Repeat-length diversity in Pf8 cannot be mapped onto short-read WGS."
            ),
        },
        {
            "pdb_id": "6MB3",
            "method": "Cryo-EM",
            "resolution_A": 3.37,
            "antibody": "mAb 311 Fab array (9 Fabs)",
            "antigen_chain": "E",
            "antibody_chains": "H/L, A/K, B/M, C/N, D/O, F/P, G/Q, I/R, J/S",
            "resolved_3d7_range": f"{min(r_6mb3)}–{max(r_6mb3)} (junctional DP + repeats; 90 aa)",
            "ab_contact_residues_n": len(contacts_6mb3),
            "mappable_ng_poly_sites": "0/1 junctional site (A98G is upstream of aa 103)",
            "unmapped_regions_and_limitations": (
                "Truncated recombinant repeat construct (aa 103–192); excludes A98G and C-terminal domain. "
                "Nigerian repeat-length variation is unresolvable by Pf8 short-read WGS (WCA median 36 vs 3D7 38 NANP)."
            ),
        },
    ]
    return summaries, {"struct": s_8ek1, "dists": dists_8ek1, "start_3d7": start_8ek1}, {"struct": s_6mb3, "dists": dists_6mb3}


# ---------------------------------------------------------------------------
# 3. 3D Figure Rendering
# ---------------------------------------------------------------------------
def _style_3d_ax(ax) -> None:
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_zticks([])
    ax.xaxis.pane.fill = False
    ax.yaxis.pane.fill = False
    ax.zaxis.pane.fill = False
    ax.xaxis.pane.set_edgecolor("none")
    ax.yaxis.pane.set_edgecolor("none")
    ax.zaxis.pane.set_edgecolor("none")
    ax.grid(False)


def render_fig3_repeat_junctional(info_8ek1: dict[str, Any], info_6mb3: dict[str, Any]) -> None:
    fig = plt.figure(figsize=(13.5, 6.2))

    # Left: 8EK1 (L9 + minor repeat peptide)
    ax1 = fig.add_subplot(1, 2, 1, projection="3d")
    s1 = info_8ek1["struct"]
    _, _, ag_c1 = get_chain_ca_coords(s1["P"])
    ctr1 = ag_c1.mean(axis=0)
    ag_c1 = center_coords(ag_c1, ctr1)

    for cid, col in [("A", "#b0bec5"), ("B", "#cfd8dc"), ("C", "#90a4ae"), ("D", "#cfd8dc"), ("H", "#78909c"), ("L", "#b0bec5")]:
        _, _, c = get_chain_ca_coords(s1[cid])
        c = center_coords(c, ctr1)
        ax1.plot(c[:, 0], c[:, 1], c[:, 2], color=col, lw=1.0, alpha=0.38)

    ax1.plot(ag_c1[:, 0], ag_c1[:, 1], ag_c1[:, 2], color="#0d47a1", lw=3.0, zorder=5)
    dists1 = info_8ek1["dists"]
    rnums1, aas1, _ = get_chain_ca_coords(s1["P"])
    is_c1 = np.array([dists1[r] <= CONTACT_CUTOFF_ANG for r in rnums1])
    ax1.scatter(ag_c1[is_c1, 0], ag_c1[is_c1, 1], ag_c1[is_c1, 2], c="#d32f2f", s=55, depthshade=False, zorder=6, label="L9 contact (≤4.5 Å)")
    ax1.scatter(ag_c1[~is_c1, 0], ag_c1[~is_c1, 1], ag_c1[~is_c1, 2], c="#1976d2", s=35, depthshade=False, zorder=6, label="Non-contact peptide")
    ax1.view_init(elev=22, azim=-55)
    _style_3d_ax(ax1)
    ax1.set_title("A. PDB 8EK1 (3.60 Å Cryo-EM)\nPfCSP Minor Repeats (3D7 aa 105–131) + mAb L9 Trimer", fontsize=11, fontweight="bold")
    ax1.legend(loc="lower left", fontsize=8.5, frameon=True, facecolor="white")

    # Right: 6MB3 (311 + central NANP spiral)
    ax2 = fig.add_subplot(1, 2, 2, projection="3d")
    s2 = info_6mb3["struct"]
    rnums2, _, ag_c2 = get_chain_ca_coords(s2["E"])
    ctr2 = ag_c2.mean(axis=0)
    ag_c2 = center_coords(ag_c2, ctr2)

    for cid in s2.child_dict:
        if cid == "E":
            continue
        _, _, c = get_chain_ca_coords(s2[cid])
        if len(c) == 0:
            continue
        c = center_coords(c, ctr2)
        col = "#90a4ae" if cid in ("H", "A", "B", "C", "D", "F", "G", "I", "J") else "#cfd8dc"
        ax2.plot(c[:, 0], c[:, 1], c[:, 2], color=col, lw=0.8, alpha=0.28)

    ax2.plot(ag_c2[:, 0], ag_c2[:, 1], ag_c2[:, 2], color="#1b5e20", lw=3.0, zorder=5)
    dists2 = info_6mb3["dists"]
    is_c2 = np.array([dists2[r] <= CONTACT_CUTOFF_ANG for r in rnums2])
    ax2.scatter(ag_c2[is_c2, 0], ag_c2[is_c2, 1], ag_c2[is_c2, 2], c="#e65100", s=40, depthshade=False, zorder=6, label="mAb 311 contact (≤4.5 Å)")
    ax2.scatter(ag_c2[~is_c2, 0], ag_c2[~is_c2, 1], ag_c2[~is_c2, 2], c="#2e7d32", s=25, depthshade=False, zorder=6, label="Non-contact repeat")
    ax2.view_init(elev=18, azim=35)
    _style_3d_ax(ax2)
    ax2.set_title("B. PDB 6MB3 (3.37 Å Cryo-EM)\nPfCSP Repeat Spiral (3D7 aa 103–192) + mAb 311 Array", fontsize=11, fontweight="bold")
    ax2.legend(loc="lower left", fontsize=8.5, frameon=True, facecolor="white")

    fig.suptitle(
        "3D Mapping of Protective Antibody Epitopes on PfCSP Central/Junctional Repeats",
        fontsize=13,
        fontweight="bold",
        y=0.98,
    )
    fig.savefig(FIGURES_DIR / "fig3_3d_8ek1_6mb3_repeat_junctional.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def render_fig4_6b0s_cterm(df_6b0s: pd.DataFrame, s_6b0s) -> None:
    fig = plt.figure(figsize=(14.0, 6.4))
    cmap = plt.get_cmap("YlOrRd")
    norm = Normalize(vmin=0.0, vmax=1.85)

    rnums, _, ag_c = get_chain_ca_coords(s_6b0s["C"])
    ctr = ag_c.mean(axis=0)
    ag_c = center_coords(ag_c, ctr)

    ent_vals = df_6b0s["ng_entropy_bits"].to_numpy()
    contacts = df_6b0s["is_ab1710_contact"].to_numpy()

    # Panel A: Full complex (alpha-TSR + mAb 1710 Fab)
    ax1 = fig.add_subplot(1, 2, 1, projection="3d")
    for cid, col, lbl in [("H", "#78909c", "mAb 1710 Heavy"), ("L", "#b0bec5", "mAb 1710 Light")]:
        _, _, c = get_chain_ca_coords(s_6b0s[cid])
        c = center_coords(c, ctr)
        ax1.plot(c[:, 0], c[:, 1], c[:, 2], color=col, lw=1.4, alpha=0.45, label=lbl)

    ax1.plot(ag_c[:, 0], ag_c[:, 1], ag_c[:, 2], color="#455a64", lw=2.2, zorder=4)
    sc1 = ax1.scatter(ag_c[:, 0], ag_c[:, 1], ag_c[:, 2], c=ent_vals, cmap=cmap, norm=norm, s=55, edgecolors="#222222", linewidths=0.4, depthshade=False, zorder=5)
    ax1.view_init(elev=20, azim=-45)
    _style_3d_ax(ax1)
    ax1.set_title("A. PDB 6B0S (1.95 Å X-Ray)\nPfCSP α-TSR (aa 310–374) + mAb 1710 Fab", fontsize=11, fontweight="bold")
    ax1.legend(loc="lower left", fontsize=8.5, frameon=True, facecolor="white")

    # Panel B: Zoomed alpha-TSR domain with labeled variable sites & mAb 1710 contacts
    ax2 = fig.add_subplot(1, 2, 2, projection="3d")
    # Color backbone segments by epitope
    epi_list = df_6b0s["epitope_region"].tolist()
    for i in range(len(ag_c) - 1):
        epi = epi_list[i]
        seg_col = "#e53935" if "Th2R" in epi else ("#fb8c00" if "Th3R" in epi else ("#1e88e5" if epi == "RII+" else "#78909c"))
        ax2.plot(ag_c[i : i + 2, 0], ag_c[i : i + 2, 1], ag_c[i : i + 2, 2], color=seg_col, lw=3.0, alpha=0.85, zorder=3)

    # Plot invariant vs variable spheres; ring around mAb 1710 contacts
    ax2.scatter(ag_c[:, 0], ag_c[:, 1], ag_c[:, 2], c=ent_vals, cmap=cmap, norm=norm, s=65, edgecolors="#222222", linewidths=0.5, depthshade=False, zorder=5)
    ax2.scatter(ag_c[contacts, 0], ag_c[contacts, 1], ag_c[contacts, 2], facecolors="none", edgecolors="#00897b", linewidths=1.8, s=150, depthshade=False, zorder=6, label="mAb 1710 contact (≤4.5 Å)")

    # Label top variable residues (H >= 0.5)
    for idx, row in df_6b0s.iterrows():
        if row["ng_entropy_bits"] >= 0.50:
            x, y, z = ag_c[idx]
            tag = f"{row['aa_3d7']}{int(row['pos_3d7'])}" + ("*" if row["is_ab1710_contact"] else "")
            ax2.text(x, y, z + 0.9, tag, fontsize=7.8, fontweight="bold", color="#1a237e", ha="center", zorder=10)

    ax2.view_init(elev=25, azim=125)
    _style_3d_ax(ax2)
    ax2.set_title("B. α-TSR Epitopes & Nigerian Entropy\n(* = contacts mAb 1710; RII+ blue = 100% invariant)", fontsize=11, fontweight="bold")
    legend_handles = [
        mpatches.Patch(color="#e53935", label="Th2R (311–327)"),
        mpatches.Patch(color="#1e88e5", label="RII+ (331–348, invariant)"),
        mpatches.Patch(color="#fb8c00", label="Th3R (352–363)"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="none", markeredgecolor="#00897b", markeredgewidth=1.8, markersize=9, label="mAb 1710 contact (≤4.5 Å)"),
    ]
    ax2.legend(handles=legend_handles, loc="lower left", fontsize=8, frameon=True, facecolor="white")

    cbar = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), ax=[ax1, ax2], fraction=0.022, pad=0.03, shrink=0.75)
    cbar.set_label("Nigerian Pf8 Shannon Entropy (bits)", fontsize=9.5)

    fig.savefig(FIGURES_DIR / "fig4_3d_6b0s_cterm_th2r_th3r.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def render_fig5_overview_coverage(df_6b0s: pd.DataFrame) -> None:
    plt.rcParams.update({"font.size": 9.5, "axes.spines.top": False, "axes.spines.right": False})
    fig, (ax0, ax1) = plt.subplots(
        1, 2, figsize=(13.8, 4.8), gridspec_kw={"width_ratios": [1.55, 1.0], "wspace": 0.28}
    )

    # Panel A: Full-length 3D7 PfCSP (1-397) + Vaccine span + PDB construct coverage
    ax0.set_xlim(0, 405)
    ax0.set_ylim(0, 5.2)
    ax0.set_yticks([1.0, 2.0, 3.0, 4.2])
    ax0.set_yticklabels(["PDB 6B0S\n(α-TSR)", "PDB 6MB3\n(Repeats)", "PDB 8EK1\n(Minor Rep.)", "3D7 PfCSP\n(397 aa)"])
    ax0.set_xlabel("3D7 PfCSP Amino Acid Position (XP_001351122.1)")
    ax0.set_title("A. Full-Length PfCSP Architecture & 3D Construct Coverage", fontweight="bold")

    # 3D7 domains at y=4.2
    domains = [
        (1, 18, "#cfd8dc", "SP"),
        (19, 92, "#b0bec5", "N-term"),
        (93, 112, "#81c784", "Junc."),
        (113, 272, "#a5d6a7", "Central NANP/NVDP Repeats"),
        (273, 309, "#ffe082", "Linker"),
        (311, 327, "#ef9a9a", "Th2R"),
        (331, 348, "#90caf9", "RII+"),
        (352, 363, "#ffcc80", "Th3R"),
        (364, 383, "#ce93d8", "CST3"),
        (384, 397, "#cfd8dc", ""),
    ]
    for s, e, col, lbl in domains:
        ax0.barh(4.2, e - s + 1, left=s, height=0.55, color=col, edgecolor="#444444", lw=0.6)
        if lbl and (e - s) >= 10:
            fs = 6.5 if lbl in ("Th3R", "CST3", "Th2R", "RII+") else 7.5
            ax0.text((s + e) / 2, 4.2, lbl, ha="center", va="center", fontsize=fs, fontweight="bold")

    # RTS,S / R21 vaccine antigen span bracket (aa ~207-397 / repeats + C-term)
    ax0.plot([199, 397], [4.72, 4.72], color="#1f4e79", lw=2.0)
    ax0.text(298, 4.85, "RTS,S / R21 Vaccine Antigen (NANP repeats + C-term)", ha="center", va="bottom", fontsize=8, fontweight="bold", color="#1f4e79")

    # PDB bars
    ax0.barh(3.0, 27, left=105, height=0.42, color="#1976d2", edgecolor="#111111", lw=0.6)
    ax0.text(136, 3.0, "aa 105–131 (mAb L9)", va="center", fontsize=8)

    ax0.barh(2.0, 90, left=103, height=0.42, color="#2e7d32", edgecolor="#111111", lw=0.6)
    ax0.text(197, 2.0, "aa 103–192 (mAb 311)", va="center", fontsize=8)

    ax0.barh(1.0, 65, left=310, height=0.42, color="#d32f2f", edgecolor="#111111", lw=0.6)
    ax0.text(305, 1.0, "aa 310–374 (mAb 1710)", ha="right", va="center", fontsize=8)

    # Mark unmapped polymorphic sites
    for pos, lbl in [(98, "A98G"), (298, "N298K/S301N/A302G")]:
        ax0.plot(pos, 3.75, marker="^", color="#b71c1c", ms=6)
        ax0.text(pos, 3.55, f"Unmapped: {lbl}", ha="center", va="top", fontsize=7.2, color="#b71c1c")

    # Panel B: mAb 1710 contact vs non-contact entropy in 6B0S
    c_ent = df_6b0s[df_6b0s["is_ab1710_contact"]]["ng_entropy_bits"]
    nc_ent = df_6b0s[~df_6b0s["is_ab1710_contact"]]["ng_entropy_bits"]
    bp = ax1.boxplot([c_ent, nc_ent], tick_labels=[f"mAb 1710 Contact\n(n={len(c_ent)})", f"Non-Contact\n(n={len(nc_ent)})"], patch_artist=True, widths=0.5, showfliers=False)
    for patch, col in zip(bp["boxes"], ["#80cbc4", "#b0bec5"]):
        patch.set_facecolor(col)
    for i, vals in enumerate([c_ent, nc_ent], start=1):
        jitter = np.linspace(-0.12, 0.12, len(vals))
        ax1.scatter(np.full(len(vals), i) + jitter, vals, color="#263238", s=16, alpha=0.65, zorder=5)
    ax1.set_ylabel("Nigerian Pf8 Shannon Entropy (bits)")
    ax1.set_title("B. 6B0S Variation by mAb 1710 Contact", fontweight="bold")
    ax1.text(1, 1.88, f"Poly: {int((c_ent > 0).sum())}/{len(c_ent)}", ha="center", fontsize=8.5, fontweight="bold", color="#00695c")
    ax1.text(2, 1.88, f"Poly: {int((nc_ent > 0).sum())}/{len(nc_ent)}", ha="center", fontsize=8.5, fontweight="bold", color="#37474f")
    ax1.set_ylim(-0.08, 2.05)

    fig.savefig(FIGURES_DIR / "fig5_3d_overview_construct_coverage.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)

    ref_rec = SeqIO.read(RAW_DIR / "pfcsp_3d7_ref.fasta", "fasta")
    ref_3d7 = str(ref_rec.seq).strip()
    df_ent = pd.read_csv(TABLES_DIR / "step3_cterm_per_site_entropy.csv")

    parser = MMCIFParser(QUIET=True)
    df_6b0s, sum_6b0s, s_6b0s = analyze_6b0s(parser, ref_3d7, df_ent)
    rep_sums, info_8ek1, info_6mb3 = analyze_repeat_structures(parser, ref_3d7)

    df_sum = pd.DataFrame(rep_sums + [sum_6b0s])
    df_sum.to_csv(TABLES_DIR / "step5_structural_mapping_summary.csv", index=False)

    render_fig3_repeat_junctional(info_8ek1, info_6mb3)
    render_fig4_6b0s_cterm(df_6b0s, s_6b0s)
    render_fig5_overview_coverage(df_6b0s)

    print("\n=== Step 5 Structural Mapping Summary ===")
    print(df_sum[["pdb_id", "method", "resolution_A", "antibody", "resolved_3d7_range", "ab_contact_residues_n", "mappable_ng_poly_sites"]].to_string(index=False))
    print("\nSaved 3D figures: fig3_3d_8ek1_6mb3_repeat_junctional.png, fig4_3d_6b0s_cterm_th2r_th3r.png, fig5_3d_overview_construct_coverage.png")


if __name__ == "__main__":
    main()
