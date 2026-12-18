# Vaccine-Mismatch Analysis of *Plasmodium falciparum* Circumsporozoite Protein (PfCSP) in Nigerian Field Isolates

[![Python](https://img.shields.io/badge/Python-3.14-blue.svg)](https://www.python.org/)
[![Scope](https://img.shields.io/badge/Scope-Observational%20Bioinformatics-green.svg)](#honest-scope--limitations)

**Full Title:** *Vaccine-mismatch analysis of the Plasmodium falciparum circumsporozoite protein in Nigerian field isolates relative to the 3D7 antigen of R21/Matrix-M and RTS,S/AS01.*

**Author:** Favour Tabugbo  
**Report:** [PfCSP_Nigeria_Vaccine_Mismatch_Report.pdf](report/PfCSP_Nigeria_Vaccine_Mismatch_Report.pdf) | [PfCSP_Nigeria_Vaccine_Mismatch_Report.docx](report/PfCSP_Nigeria_Vaccine_Mismatch_Report.docx)

---

## 1. Scientific Context
Nigeria carries the world's largest malaria burden and initiated rollout of the WHO-recommended **R21/Matrix-M** malaria vaccine in late 2024. Both **R21/Matrix-M** and **RTS,S/AS01** use the **3D7 reference strain** sequence of the *Plasmodium falciparum* **Circumsporozoite Protein (PfCSP, `XP_001351122.1`)**—specifically the central `NANP`/`NVDP` repeat region and the C-terminal $\alpha$-TSR domain.

Because prior RTS,S clinical analyses reported reduced efficacy against C-terminally mismatched parasites (50.3% matched vs. 33.4% mismatched; Neafsey et al., *NEJM* 2015), this observational study quantifies **sequence conservation, Shannon entropy, and exact 3D7 haplotype match rates** across Nigerian *P. falciparum* field isolates and maps those metrics onto experimentally solved 3D PfCSP–antibody structures.

---

## 2. Headline Findings

| Metric / Region | Cohort | Sample Size | Key Result |
| :--- | :--- | :---: | :--- |
| **NCBI GenBank Surveillance Gap** | Nigeria standalone *pfcsp* | 0 | **0** standalone Nigerian *pfcsp* entries in GenBank (prompting use of MalariaGEN Pf8) |
| **Full C-terminus (`aa 273–397`)** | Nigeria MalariaGEN Pf8 ($F_{ws} \ge 0.95$, 11 states) | 121 | **8 / 121 (6.61%)** exact 3D7 match; **93.39%** differ (39 haplotypes, $H_d = 0.9470$) |
| **Th2R Epitope (`aa 311–327`)** | Nigeria MalariaGEN Pf8 | 121 | Most variable region (mean $H = 0.4843$); **6.61%** exact 3D7 match |
| **Th3R Epitope (`aa 352–363`)** | Nigeria MalariaGEN Pf8 | 121 | Variable (mean $H = 0.3015$); **8.26%** exact 3D7 match |
| **RII+ (`aa 331–348`) & CS.T3 (`aa 364–383`)** | Nigeria MalariaGEN Pf8 | 121 | **100.00% invariant** ($H = 0.0000$) across all 121 isolates |
| **Junctional Region (`aa 93–112`)** | Nigeria MalariaGEN Pf8 | 121 | **84.30%** exact 3D7 match (only `A98G` polymorphic at 15.70%) |
| **3D Antibody Mapping (`PDB 6B0S`)** | mAb 1710 ($\alpha$-TSR) | 15 contacts | **11 / 15** mAb 1710 contact residues ($\le 4.5\text{ Å}$) are polymorphic in Nigeria |

---

## 3. Key Figures

### C-Terminal Conservation & Vaccine Match
![PfCSP C-terminal conservation](results/figures/fig1_pfcsp_cterm_conservation.png)
![PfCSP vaccine match haplotypes](results/figures/fig2_vaccine_match_haplotypes.png)

### 3D Structural Mapping (`8EK1`, `6MB3`, `6B0S`)
![3D mapping on 6B0S C-terminal alpha-TSR](results/figures/fig4_3d_6b0s_cterm_th2r_th3r.png)
![Construct coverage and mAb 1710 contact entropy](results/figures/fig5_3d_overview_construct_coverage.png)

---

## 4. Repository Structure
```text
nigeria-malaria-vaccine-match/
├── data/
│   └── processed/          # Cleaned alignments, haplotype tables, and processed metadata
├── report/
│   ├── PfCSP_Nigeria_Vaccine_Mismatch_Report.pdf
│   └── PfCSP_Nigeria_Vaccine_Mismatch_Report.docx
├── results/
│   ├── figures/            # Publication figures (fig1–fig5)
│   └── tables/             # Summary CSVs (steps 2–5)
├── scripts/                # End-to-end Python pipeline + PyMOL mapping script
├── requirements.txt
└── README.md
```

---

## 5. Honest Scope & Limitations
- **Observational Only:** This study performs descriptive sequence conservation and 3D structural co-localization only; it does **not** perform *in silico* vaccine design or wet-lab neutralization/binding validation.
- **Short-Read Repeat Limitation:** Short-read MalariaGEN Pf8 WGS cannot resolve full-length central `NANP`/`NVDP` repeat arrays; repeat-length counts were assessed separately from the West/Central African NCBI supplement.
- **Sampling Skew:** Within Nigeria Pf8 (`n = 121`), Lagos (`57 / 121`) and South-West Nigeria are over-represented; the Cameroon + Ghana NCBI supplement is opportunistic rather than a pan-West-African survey.
- **Truncated 3D Constructs:** Experimental structures (`8EK1`, `6MB3`, `6B0S`) represent truncated recombinant constructs and do not capture upstream linker variants (e.g., `S301N`, `A98G`) or Th2R/Th3R conformational flexibility.

---

## 6. Data & Structural Citations
- **MalariaGEN Pf8 Release:** https://pf8-release.cog.sanger.ac.uk/
- **3D7 PfCSP Reference (`XP_001351122.1`):** https://www.ncbi.nlm.nih.gov/protein/XP_001351122.1
- **RCSB PDB Structures:** [`8EK1`](https://www.rcsb.org/structure/8EK1) (mAb L9), [`6MB3`](https://www.rcsb.org/structure/6MB3) (mAb 311), [`6B0S`](https://www.rcsb.org/structure/6B0S) (mAb 1710)
- **Key Literature:** Neafsey et al. (*NEJM*, 2015); Pringle et al. (2018); Scally et al. (*J. Exp. Med.*, 2018); Tripathi et al. (2023).
