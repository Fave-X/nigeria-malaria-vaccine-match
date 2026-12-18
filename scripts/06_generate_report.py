"""Step 6: Generate the 4-6 page plain-language vaccinology report (PDF + DOCX).

Title:
  Vaccine-mismatch analysis of the Plasmodium falciparum circumsporozoite
  protein in Nigerian field isolates relative to the 3D7 antigen of
  R21/Matrix-M and RTS,S/AS01

Outputs:
- report/PfCSP_Nigeria_Vaccine_Mismatch_Report.pdf  (strictly 4-6 pages)
- report/PfCSP_Nigeria_Vaccine_Mismatch_Report.docx
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd
from PIL import Image as PILImage
from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.shared import Inches, Pt, RGBColor as DocxRGB
from pypdf import PdfReader
from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER, TA_JUSTIFY, TA_LEFT
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import cm, inch
from reportlab.platypus import (
    Image as RLImage,
    Paragraph,
    SimpleDocTemplate,
    Spacer,
    Table,
    TableStyle,
)

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
PROJECT_ROOT = Path(__file__).resolve().parent.parent
PROC_DIR = PROJECT_ROOT / "data" / "processed"
TABLES_DIR = PROJECT_ROOT / "results" / "tables"
FIGURES_DIR = PROJECT_ROOT / "results" / "figures"
REPORT_DIR = PROJECT_ROOT / "report"

REPORT_TITLE = (
    "Vaccine-mismatch analysis of the Plasmodium falciparum circumsporozoite protein "
    "in Nigerian field isolates relative to the 3D7 antigen of R21/Matrix-M and RTS,S/AS01"
)


def load_study_data() -> dict[str, object]:
    ng_meta = pd.read_csv(PROC_DIR / "pfcsp_nigeria_pf8_metadata.csv")
    ng_clean = ng_meta[ng_meta["clean_cterm_for_analysis"]].copy()
    wca_meta = pd.read_csv(PROC_DIR / "pfcsp_west_central_africa_ncbi_metadata.csv")
    match_df = pd.read_csv(TABLES_DIR / "step4_vaccine_match_summary.csv")
    haps_df = pd.read_csv(TABLES_DIR / "step4_nigeria_dominant_haplotypes.csv")
    non3d7_df = pd.read_csv(TABLES_DIR / "step4_majority_non3d7_positions.csv")
    dom_df = pd.read_csv(TABLES_DIR / "step3_domain_conservation_summary.csv")
    pdb_df = pd.read_csv(TABLES_DIR / "step5_structural_mapping_summary.csv")

    ng_accs = sorted(ng_clean["accession"].astype(str).tolist())
    wca_accs = sorted(wca_meta["accession"].astype(str).tolist())
    cam_accs = sorted(wca_meta[wca_meta["country"] == "Cameroon"]["accession"].astype(str).tolist())
    gha_accs = sorted(wca_meta[wca_meta["country"] == "Ghana"]["accession"].astype(str).tolist())

    return {
        "ng_clean": ng_clean,
        "wca_meta": wca_meta,
        "match_df": match_df,
        "haps_df": haps_df,
        "non3d7_df": non3d7_df,
        "dom_df": dom_df,
        "pdb_df": pdb_df,
        "ng_accs": ng_accs,
        "wca_accs": wca_accs,
        "cam_accs": cam_accs,
        "gha_accs": gha_accs,
    }


def rl_scaled_image(img_path: Path, max_width: float, max_height: float) -> RLImage:
    with PILImage.open(img_path) as im:
        w, h = im.size
    aspect = h / float(w)
    draw_w = max_width
    draw_h = draw_w * aspect
    if draw_h > max_height:
        draw_h = max_height
        draw_w = draw_h / aspect
    return RLImage(str(img_path), width=draw_w, height=draw_h)


def build_sections(data: dict[str, object]) -> dict[str, str]:
    cam_accs = data["cam_accs"]
    gha_accs = data["gha_accs"]
    ng_accs = data["ng_accs"]

    return {
        "exec_summary": (
            "Malaria remains Nigeria's single largest infectious-disease burden, and the country began "
            "rolling out the WHO-recommended R21/Matrix-M vaccine in October 2024 alongside RTS,S/AS01. "
            "Both vaccines use a single reference sequence of the Plasmodium falciparum circumsporozoite "
            "protein (PfCSP) derived from the laboratory strain 3D7. In this purely observational, "
            "computational study of publicly available genomic and structural data, we evaluated how "
            "closely circulating Nigerian parasites match the 3D7 vaccine antigen. Across 121 clean "
            "monoclonal Nigerian isolates from MalariaGEN Pf8 (2008–2020, 11 states), only <b>8 of 121 "
            "(6.61%)</b> exactly match 3D7 across the C-terminal domain, whereas <b>113 of 121 (93.39%)</b> "
            "differ (median 8 amino-acid substitutions, 39 unique haplotypes). Encouragingly, key antibody-binding "
            "regions—the junctional region (aa 93–112; 84.30% exact match, with only A98G polymorphic) and "
            "the C-terminal Region II-plus (RII+, aa 331–348; 100.0% invariant)—are highly conserved, whereas "
            "variation concentrates in the CD4+/CD8+ T-cell epitopes Th2R and Th3R. We also identified a "
            "critical public-data surveillance gap: <b>0 standalone Nigerian pfcsp sequences</b> exist in NCBI "
            "GenBank, making large-scale whole-genome repositories like MalariaGEN Pf8 indispensable."
        ),
        "intro": (
            "Nigeria accounts for the highest share of global malaria morbidity and mortality. In October 2024, "
            "Nigeria initiated sub-national deployment of the R21/Matrix-M pre-erythrocytic malaria vaccine, "
            "complementing WHO prequalification of both RTS,S/AS01 and R21/Matrix-M. Both vaccines target the "
            "major sporozoite surface protein, PfCSP, using a truncated construct based on the <i>P. falciparum</i> "
            "3D7 (NF54) reference strain that comprises the central Asn-Ala-Asn-Pro (NANP) repeat array and the "
            "C-terminal thrombospondin type-1 repeat (α-TSR) domain. Because natural parasite populations in "
            "high-transmission settings harbour extensive genetic diversity, measuring how well circulating Nigerian "
            "parasites match the 3D7 vaccine antigen provides an essential baseline for molecular surveillance."
        ),
        "methods": (
            "<b>Cohorts and Data Retrieval:</b> The 3D7 reference PfCSP sequence (XP_001351122.1, 397 aa; mRNA "
            "XM_001351086.1) was retrieved from NCBI RefSeq. Because NCBI Entrez queries returned 0 standalone "
            "Nigerian <i>pfcsp</i> entries, we streamed the <i>PF3D7_0304600</i> locus directly from the public "
            "MalariaGEN Pf8 Zarr release (1,303 Nigerian samples; 400 QC-passing; 262 monoclonal with "
            "<i>F<sub>WS</sub></i> ≥ 0.95). After excluding isolates with missing or heterozygous C-terminal calls, "
            "<b>121 clean monoclonal Nigerian isolates</b> spanning 11 states (2008–2020) were retained. To examine "
            "length-variable central repeats that short-read WGS cannot resolve, we retrieved a complementary "
            "West/Central African NCBI GenBank cohort (158 records: Cameroon = 88, Ghana = 70; 42 East African "
            "records removed), yielding 92 C-terminal sequences (after excluding 37 fragments &lt;50 aa), "
            "79 complete-repeat sequences, and 31 partial-repeat sequences.<br/>"
            "<b>Alignment, Conservation &amp; Structural Mapping:</b> The 125-aa C-terminal domain (3D7 aa 273–397) "
            "was aligned separately for each cohort using MAFFT v7.526 (L-INS-i), while central NANP/NVDP repeats "
            "were summarised by motif counting without forced global alignment. Per-site Shannon entropy "
            "(<i>H</i>, bits) and conservation (1 − <i>H</i>/log<sub>2</sub>20) were computed treating gaps as missing "
            "data, with Cameroon+Ghana masked strictly to the ≥90%-coverage 65-aa Th2R–Th3R core (aa 311–375). "
            "Using Bio.PDB, we mapped Nigerian conservation and antibody footprints (heavy-atom distance ≤4.5 Å) "
            "onto three experimental structures: PDB <b>8EK1</b> (3.60 Å cryo-EM, minor repeats + mAb L9), "
            "<b>6MB3</b> (3.37 Å cryo-EM, central NANP spiral + mAb 311), and <b>6B0S</b> (1.95 Å X-ray, "
            "C-terminal α-TSR aa 310–374 + mAb 1710)."
        ),
        "results_text": (
            "<b>Surveillance Gap &amp; C-Terminal Conservation:</b> Standalone NCBI GenBank records for Nigerian "
            "<i>pfcsp</i> total zero, underscoring reliance on whole-genome consortia. Across the 125-aa C-terminal "
            "domain in Nigeria Pf8 (n = 121, 100% coverage; Fig. 1), 105 positions are invariant and 20 are "
            "polymorphic. Diversity concentrates sharply in the T-cell epitopes <b>Th2R</b> (aa 311–327; mean "
            "<i>H</i> = 0.4843 bits, 8/17 polymorphic) and <b>Th3R</b> (aa 352–363; mean <i>H</i> = 0.3015 bits, "
            "6/12 polymorphic). In contrast, <b>RII+</b> (aa 331–348) and <b>CS.T3</b> (aa 364–383) are 100% "
            "invariant (<i>H</i> = 0.0000). The junctional antibody-binding region (aa 93–112, target of potent "
            "monoclonal antibodies CIS43 and L9) is 99.27% conserved, with only position A98 showing polymorphism "
            "(15.70% A98G). At six C-terminal positions, &lt;50% of Nigerian isolates match 3D7: S301N (89.26% "
            "non-3D7), K317E (87.60% non-3D7; 79.34% E), E318 (79.34% non-3D7; 46.28% K), N321K (79.34% non-3D7; "
            "74.38% K), E357Q (68.60% Q), and K322 (59.50% non-3D7; K plurality at 40.50%).<br/>"
            "<b>Vaccine Match &amp; Central Repeats:</b> Only <b>8/121 (6.61%)</b> Nigerian isolates exactly match "
            "3D7 across the C-terminal domain (Table 1, Fig. 2). We observed 39 unique haplotypes (haplotype "
            "diversity <i>H<sub>d</sub></i> = 0.9470); the two most common haplotypes, NG_H01 (14.05%) and NG_H02 "
            "(12.40%), each differ from 3D7 at 8 amino-acid positions. In the Cameroon+Ghana supplement, 20.65% "
            "(19/92) match 3D7 in Th2R and 21.35% (19/89) in Th3R, while complete-repeat isolates (n = 79) carry "
            "a median of <b>36 NANP</b> repeats (IQR 36–38, range 28–39) compared with <b>38 NANP</b> in 3D7.<br/>"
            "<b>3D Structural Mapping:</b> PDB 8EK1 (aa 105–131) and 6MB3 (aa 103–192) illustrate conserved "
            "repeat/junctional recognition by protective mAbs L9 and 311 (Fig. 3), though A98G lies upstream of "
            "both constructs. PDB 6B0S resolves <b>14 of 20</b> Nigerian C-terminal polymorphic positions within the "
            "α-TSR domain (aa 310–374), whereas 6 linker polymorphisms (including S301N and N298K) lie outside "
            "the crystallized construct (Fig. 4–5). Strikingly, <b>11 of 15 mAb 1710 contact residues</b> (≤4.5 Å) "
            "are polymorphic in Nigeria, whereas RII+ and the TSR structural core remain completely invariant."
        ),
        "discussion": (
            "For Nigeria's R21/Matrix-M and RTS,S/AS01 programmes, these results present a nuanced picture. "
            "In the Phase 3 RTS,S trial across Africa, Neafsey et al. (2015) reported higher 1-year cumulative "
            "efficacy against parasites matching the 3D7 C-terminus (<b>50.3%</b>) than against mismatched "
            "parasites (<b>33.4%</b>), and Pringle et al. (2018) similarly highlighted balancing selection across "
            "Th2R/Th3R. We cite those trial figures strictly as published literature context—sequence match "
            "percentages cannot be converted directly into predicted vaccine efficacy, especially because R21 "
            "displays a higher density of CSP repeat epitopes per virus-like particle than RTS,S. Encouragingly, "
            "the primary neutralising antibody targets (the central NANP repeats and the junctional Region I–NPDP "
            "boundary, except for 15.7% A98G) and the functional RII+ motif are highly conserved in Nigeria. "
            "However, the fact that 93.39% of Nigerian isolates differ from 3D7 in Th2R/Th3R—including 11 sites "
            "directly contacting C-terminal mAb 1710—signals that cellular (CD4+/CD8+ T-cell) and C-terminal "
            "humoral immunity face substantial natural diversity."
        ),
        "limitations": (
            "Five limitations must be noted honestly: (1) Short-read Illumina WGS in MalariaGEN Pf8 cannot "
            "resolve tandem repeat-array length or motif order in the central NANP/NVDP core; (2) Nigerian "
            "sampling is geographically skewed toward South-West Nigeria (Lagos accounts for 57/121 [47.1%] "
            "isolates), with sparse representation from northern and eastern states; (3) the Cameroon+Ghana "
            "NCBI dataset is a small, opportunistic supplement rather than a representative pan-West-African "
            "survey; (4) all three PDB structures are truncated recombinant constructs (6B0S excludes S301N/N298K "
            "in the flexible linker, and Th2R/Th3R loop flexibility limits static structural inference); and "
            "(5) this study is purely observational and computational, with no wet-lab antibody binding or "
            "sporozoite neutralisation assays."
        ),
        "conclusion": (
            "In conclusion, while conserved central-repeat and RII+ antibody epitopes support the foundational "
            "rationale for R21/Matrix-M and RTS,S/AS01 deployment in Nigeria, the 93.39% C-terminal mismatch "
            "rate in Th2R/Th3R and the complete absence of standalone Nigerian <i>pfcsp</i> records in NCBI "
            "GenBank underscore an urgent need for prospective, geographically balanced genomic surveillance "
            "across Nigeria's malaria transmission zones as vaccine rollout scales up."
        ),
        "references": [
            "1. Neafsey DE et al. (2015). Genetic Diversity and Protective Efficacy of the RTS,S/AS01 Malaria Vaccine. N Engl J Med 373:2025–2037.",
            "2. Pringle JC et al. (2018). Genetic diversity of the Plasmodium falciparum circumsporozoite protein in the context of RTS,S. Malar J 17:392.",
            "3. Scally SW et al. (2018). Molecular basis of human antibody recognition of the Plasmodium falciparum CSP alpha-TSR domain (PDB: 6B0S). J Exp Med 215:63–75.",
            "4. Tripathi AK et al. (2023). Cryo-EM structure of PfCSP minor-repeat peptide bound to protective human mAb L9 (PDB: 8EK1). Structure 31:423–434.",
            "5. Oyen D et al. (2018). Cryo-EM structure of PfCSP repeat spiral bound to vaccine-elicited mAb 311 (PDB: 6MB3). Sci Adv 4:eaau8529.",
            "6. MalariaGEN Pf8 Consortium (2025). Pf8: Open dataset of P. falciparum genome variation in 33,325 samples (pf8-release.cog.sanger.ac.uk). Nigerian monoclonal accessions (n=121): e.g. "
            + ", ".join(ng_accs[:5])
            + " ... "
            + ", ".join(ng_accs[-3:])
            + " (full list in pfcsp_nigeria_pf8_metadata.csv).",
            "7. NCBI RefSeq & GenBank: 3D7 PfCSP XP_001351122.1 / XM_001351086.1; Cameroon (n=88, e.g. "
            + cam_accs[0]
            + "–"
            + cam_accs[-1]
            + "); Ghana (n=70, e.g. "
            + gha_accs[0]
            + "–"
            + gha_accs[-1]
            + ").",
            "8. World Health Organization (2024). Malaria vaccines (RTS,S/AS01 and R21/Matrix-M) & Nigeria October 2024 R21 rollout.",
        ],
    }


def add_page_number(canvas, doc) -> None:
    canvas.saveState()
    canvas.setFont("Helvetica", 8)
    canvas.setFillColor(colors.HexColor("#555555"))
    canvas.drawString(1.6 * cm, 1.1 * cm, "PfCSP Nigeria Vaccine-Mismatch Study (3D7 vs. Nigerian Field Isolates)")
    canvas.drawRightString(A4[0] - 1.6 * cm, 1.1 * cm, f"Page {doc.page}")
    canvas.restoreState()


def generate_pdf(data: dict[str, object], text: dict[str, str], out_pdf: Path) -> int:
    doc = SimpleDocTemplate(
        str(out_pdf),
        pagesize=A4,
        leftMargin=1.5 * cm,
        rightMargin=1.5 * cm,
        topMargin=1.4 * cm,
        bottomMargin=1.5 * cm,
    )
    styles = getSampleStyleSheet()
    s_title = ParagraphStyle("TitleCustom", parent=styles["Title"], fontSize=13.5, leading=16.5, alignment=TA_LEFT, textColor=colors.HexColor("#1a365d"), spaceAfter=4)
    s_sub = ParagraphStyle("SubCustom", parent=styles["Normal"], fontSize=8.5, leading=11, textColor=colors.HexColor("#4a5568"), spaceAfter=8)
    s_h1 = ParagraphStyle("H1Custom", parent=styles["Heading2"], fontSize=10.5, leading=13, textColor=colors.HexColor("#1a365d"), spaceBefore=7, spaceAfter=3)
    s_body = ParagraphStyle("BodyCustom", parent=styles["Normal"], fontSize=9.0, leading=12.2, alignment=TA_JUSTIFY, spaceAfter=5)
    s_cap = ParagraphStyle("CapCustom", parent=styles["Normal"], fontSize=8.0, leading=10.2, textColor=colors.HexColor("#333333"), alignment=TA_LEFT, spaceAfter=6)
    s_ref = ParagraphStyle("RefCustom", parent=styles["Normal"], fontSize=7.8, leading=10.0, textColor=colors.HexColor("#222222"), spaceAfter=2)

    avail_w = A4[0] - 3.0 * cm
    story = []

    story.append(Paragraph(REPORT_TITLE, s_title))
    story.append(Paragraph("Observational Public-Health Bioinformatics Study | Sources: MalariaGEN Pf8, NCBI GenBank, RCSB PDB", s_sub))

    story.append(Paragraph("1. Executive Summary", s_h1))
    story.append(Paragraph(text["exec_summary"], s_body))

    story.append(Paragraph("2. Introduction", s_h1))
    story.append(Paragraph(text["intro"], s_body))

    story.append(Paragraph("3. Materials and Methods", s_h1))
    story.append(Paragraph(text["methods"], s_body))

    story.append(Paragraph("4. Results", s_h1))
    story.append(Paragraph(text["results_text"], s_body))

    # Compact Table 1: Vaccine Match Summary
    m_df = data["match_df"]
    keep_rows = [
        ("Nigeria_Pf8", "Full C-term (273-397)"),
        ("Nigeria_Pf8", "Th2R (311-327)"),
        ("Nigeria_Pf8", "Th3R (352-363)"),
        ("Nigeria_Pf8", "RII+ (331-348)"),
        ("Nigeria_Pf8", "CS.T3 (364-383)"),
        ("Nigeria_Pf8", "Junctional (93-112)"),
        ("Cameroon_Ghana_NCBI", "Th2R (311-327)"),
        ("Cameroon_Ghana_NCBI", "Th3R (352-363)"),
    ]
    tbl_data = [["Cohort", "Region (3D7 aa)", "n", "Exact 3D7 Match", "Differing", "Haps (Hd)", "Med. Diffs"]]
    for coh, reg in keep_rows:
        r = m_df[(m_df["cohort"] == coh) & (m_df["region"] == reg)].iloc[0]
        tbl_data.append([
            "Nigeria Pf8" if coh == "Nigeria_Pf8" else "Cameroon+Ghana",
            reg,
            str(int(r["n_evaluated"])),
            f"{int(r['exact_3d7_match_n'])} ({r['exact_3d7_match_pct']:.1f}%)",
            f"{int(r['differing_n'])} ({r['differing_pct']:.1f}%)",
            f"{int(r['unique_haplotypes'])} ({r['haplotype_diversity_Hd']:.2f})",
            f"{r['median_aa_diffs']:.1f} (max {int(r['max_aa_diffs'])})",
        ])

    t = Table(tbl_data, colWidths=[2.8 * cm, 3.6 * cm, 1.0 * cm, 2.7 * cm, 2.5 * cm, 2.4 * cm, 2.6 * cm])
    t.setStyle(
        TableStyle([
            ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#1a365d")),
            ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
            ("FONTNAME", (0, 0), (-1, 0), "Helvetica-Bold"),
            ("FONTSIZE", (0, 0), (-1, -1), 7.6),
            ("ALIGN", (2, 0), (-1, -1), "CENTER"),
            ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f4f6f9")]),
            ("GRID", (0, 0), (-1, -1), 0.4, colors.HexColor("#cbd5e0")),
            ("TOPPADDING", (0, 0), (-1, -1), 2.5),
            ("BOTTOMPADDING", (0, 0), (-1, -1), 2.5),
        ])
    )
    story.append(Spacer(1, 3))
    story.append(t)
    story.append(Paragraph("<b>Table 1.</b> Exact 3D7 vaccine-antigen match, haplotype diversity, and amino-acid mismatch summary.", s_cap))

    # Embed Figures 1-5 compactly
    figs = [
        ("fig1_pfcsp_cterm_conservation.png", 3.15 * inch, "<b>Figure 1.</b> Per-site Shannon entropy, conservation score, and coverage track across the PfCSP C-terminal domain (aa 273–397). Cameroon+Ghana is masked strictly to the ≥90% coverage core (aa 311–375)."),
        ("fig2_vaccine_match_haplotypes.png", 2.15 * inch, "<b>Figure 2.</b> (A) Exact 3D7 match across PfCSP domains in Nigeria Pf8 (n=121). (B) Top 10 Nigerian C-terminal haplotypes; NG_H04 (6.61%) is the sole exact 3D7 match."),
        ("fig3_3d_8ek1_6mb3_repeat_junctional.png", 2.20 * inch, "<b>Figure 3.</b> 3D cryo-EM mapping of protective antibody epitopes on PfCSP minor repeats (PDB 8EK1, mAb L9) and central NANP spiral (PDB 6MB3, mAb 311)."),
        ("fig4_3d_6b0s_cterm_th2r_th3r.png", 2.20 * inch, "<b>Figure 4.</b> 3D mapping of Nigerian Shannon entropy onto the PfCSP α-TSR crystal structure (PDB 6B0S, aa 310–374) bound to mAb 1710 Fab; 11/15 antibody contact sites are polymorphic."),
        ("fig5_3d_overview_construct_coverage.png", 2.00 * inch, "<b>Figure 5.</b> (A) Full-length 3D7 PfCSP architecture vs. resolved PDB construct coverage. (B) Higher Nigerian entropy at mAb 1710 contact vs. non-contact residues in 6B0S."),
    ]
    for fname, max_h, cap in figs:
        story.append(rl_scaled_image(FIGURES_DIR / fname, avail_w, max_h))
        story.append(Paragraph(cap, s_cap))

    story.append(Paragraph("5. Discussion", s_h1))
    story.append(Paragraph(text["discussion"], s_body))

    story.append(Paragraph("6. Study Limitations", s_h1))
    story.append(Paragraph(text["limitations"], s_body))

    story.append(Paragraph("7. Conclusion", s_h1))
    story.append(Paragraph(text["conclusion"], s_body))

    story.append(Paragraph("8. References and Data Provenance", s_h1))
    for ref in text["references"]:
        story.append(Paragraph(ref, s_ref))

    doc.build(story, onFirstPage=add_page_number, onLaterPages=add_page_number)
    return len(PdfReader(str(out_pdf)).pages)


def generate_docx(data: dict[str, object], text: dict[str, str], out_docx: Path) -> None:
    import re

    def strip_html(s: str) -> str:
        s = s.replace("<br/>", "\n").replace("&lt;", "<").replace("&gt;", ">").replace("&amp;", "&")
        return re.sub(r"<[^>]+>", "", s)

    doc = Document()
    title_p = doc.add_heading(REPORT_TITLE, level=0)
    title_p.alignment = WD_ALIGN_PARAGRAPH.LEFT
    sub_p = doc.add_paragraph("Observational Public-Health Bioinformatics Study | Sources: MalariaGEN Pf8, NCBI GenBank, RCSB PDB")
    sub_p.runs[0].font.size = Pt(9.5)
    sub_p.runs[0].font.color.rgb = DocxRGB(0x4A, 0x55, 0x68)

    sections = [
        ("1. Executive Summary", text["exec_summary"]),
        ("2. Introduction", text["intro"]),
        ("3. Materials and Methods", text["methods"]),
        ("4. Results", text["results_text"]),
    ]
    for h, body in sections:
        doc.add_heading(h, level=1)
        for para in strip_html(body).split("\n"):
            p = doc.add_paragraph(para)
            p.paragraph_format.space_after = Pt(4)

    # Table 1 in DOCX
    m_df = data["match_df"]
    keep_rows = [
        ("Nigeria_Pf8", "Full C-term (273-397)"),
        ("Nigeria_Pf8", "Th2R (311-327)"),
        ("Nigeria_Pf8", "Th3R (352-363)"),
        ("Nigeria_Pf8", "RII+ (331-348)"),
        ("Nigeria_Pf8", "CS.T3 (364-383)"),
        ("Nigeria_Pf8", "Junctional (93-112)"),
        ("Cameroon_Ghana_NCBI", "Th2R (311-327)"),
        ("Cameroon_Ghana_NCBI", "Th3R (352-363)"),
    ]
    table = doc.add_table(rows=1, cols=7)
    table.style = "Light Grid Accent 1"
    headers = ["Cohort", "Region (3D7 aa)", "n", "Exact 3D7 Match", "Differing", "Haps (Hd)", "Med. Diffs"]
    for i, h in enumerate(headers):
        table.rows[0].cells[i].text = h
    for coh, reg in keep_rows:
        r = m_df[(m_df["cohort"] == coh) & (m_df["region"] == reg)].iloc[0]
        row_cells = table.add_row().cells
        row_cells[0].text = "Nigeria Pf8" if coh == "Nigeria_Pf8" else "Cameroon+Ghana"
        row_cells[1].text = reg
        row_cells[2].text = str(int(r["n_evaluated"]))
        row_cells[3].text = f"{int(r['exact_3d7_match_n'])} ({r['exact_3d7_match_pct']:.1f}%)"
        row_cells[4].text = f"{int(r['differing_n'])} ({r['differing_pct']:.1f}%)"
        row_cells[5].text = f"{int(r['unique_haplotypes'])} ({r['haplotype_diversity_Hd']:.2f})"
        row_cells[6].text = f"{r['median_aa_diffs']:.1f} (max {int(r['max_aa_diffs'])})"

    figs = [
        ("fig1_pfcsp_cterm_conservation.png", "Figure 1. Per-site Shannon entropy, conservation score, and coverage track across the PfCSP C-terminal domain (aa 273–397)."),
        ("fig2_vaccine_match_haplotypes.png", "Figure 2. Exact 3D7 match across PfCSP domains and top 10 Nigerian C-terminal haplotypes."),
        ("fig3_3d_8ek1_6mb3_repeat_junctional.png", "Figure 3. 3D cryo-EM mapping of protective antibody epitopes on PfCSP minor repeats (PDB 8EK1, mAb L9) and central NANP spiral (PDB 6MB3, mAb 311)."),
        ("fig4_3d_6b0s_cterm_th2r_th3r.png", "Figure 4. 3D mapping of Nigerian Shannon entropy onto the PfCSP alpha-TSR crystal structure (PDB 6B0S, aa 310–374) bound to mAb 1710 Fab."),
        ("fig5_3d_overview_construct_coverage.png", "Figure 5. Full-length 3D7 PfCSP architecture vs. resolved PDB construct coverage and mAb 1710 contact variation."),
    ]
    for fname, cap in figs:
        doc.add_picture(str(FIGURES_DIR / fname), width=Inches(6.2))
        cp = doc.add_paragraph(cap)
        cp.runs[0].font.size = Pt(8.5)

    for h, body in [
        ("5. Discussion", text["discussion"]),
        ("6. Study Limitations", text["limitations"]),
        ("7. Conclusion", text["conclusion"]),
    ]:
        doc.add_heading(h, level=1)
        doc.add_paragraph(strip_html(body))

    doc.add_heading("8. References and Data Provenance", level=1)
    for ref in text["references"]:
        rp = doc.add_paragraph(ref)
        rp.runs[0].font.size = Pt(9.0)

    doc.save(str(out_docx))


def main() -> None:
    REPORT_DIR.mkdir(parents=True, exist_ok=True)
    data = load_study_data()
    text = build_sections(data)

    out_pdf = REPORT_DIR / "PfCSP_Nigeria_Vaccine_Mismatch_Report.pdf"
    out_docx = REPORT_DIR / "PfCSP_Nigeria_Vaccine_Mismatch_Report.docx"

    n_pages = generate_pdf(data, text, out_pdf)
    generate_docx(data, text, out_docx)

    print(f"Generated PDF:  {out_pdf} ({n_pages} pages, {out_pdf.stat().st_size} bytes)")
    print(f"Generated DOCX: {out_docx} ({out_docx.stat().st_size} bytes)")
    assert 4 <= n_pages <= 6, f"Expected 4-6 pages, got {n_pages} pages!"


if __name__ == "__main__":
    main()
