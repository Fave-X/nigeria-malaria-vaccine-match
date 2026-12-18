# Reproducible PyMOL script for PfCSP 3D structural mapping
# Usage in PyMOL: @scripts/pymol_map_pfcsp_structures.pml

reinitialize
bg_color white
set ray_opaque_background, 1
set cartoon_fancy_helices, 1
set antialias, 2

# 1. Load PDB 6B0S (C-terminal alpha-TSR aa 310-374 + mAb 1710 Fab)
load data/raw/pdb/6B0S.cif, pfcsp_6b0s
hide everything, pfcsp_6b0s
show cartoon, pfcsp_6b0s and chain C
show cartoon, pfcsp_6b0s and (chain H or chain L)
color gray80, pfcsp_6b0s and (chain H or chain L)
set cartoon_transparency, 0.55, pfcsp_6b0s and (chain H or chain L)

# Color functional epitopes on 6B0S chain C (3D7 numbering)
color slate, pfcsp_6b0s and chain C
color tv_red, pfcsp_6b0s and chain C and resi 311-327     # Th2R
color marine, pfcsp_6b0s and chain C and resi 331-348     # RII+ (100% invariant)
color tv_orange, pfcsp_6b0s and chain C and resi 352-363  # Th3R

# Highlight top Nigerian variable residues (H >= 0.50 bits) as spheres
select ng_var, pfcsp_6b0s and chain C and resi 314+317+318+321+322+324+327+352+357+359+361
show spheres, ng_var and name CA
set sphere_scale, 0.55, ng_var

# Highlight mAb 1710 contact residues (within 4.5 A)
select ab1710_contacts, pfcsp_6b0s and chain C within 4.5 of (pfcsp_6b0s and (chain H or chain L))
show sticks, ab1710_contacts

orient pfcsp_6b0s and chain C
# ray 1800, 1200
# png results/figures/pymol_6b0s_cterm.png

# 2. Load PDB 8EK1 (Junctional/minor repeat aa 105-131 + mAb L9 trimer)
load data/raw/pdb/8EK1.cif, pfcsp_8ek1
hide everything, pfcsp_8ek1
show cartoon, pfcsp_8ek1 and chain P
show cartoon, pfcsp_8ek1 and not chain P
color marine, pfcsp_8ek1 and chain P
color gray85, pfcsp_8ek1 and not chain P
set cartoon_transparency, 0.65, pfcsp_8ek1 and not chain P

# 3. Load PDB 6MB3 (Central NANP repeat spiral aa 103-192 + mAb 311 array)
load data/raw/pdb/6MB3.cif, pfcsp_6mb3
hide everything, pfcsp_6mb3
show cartoon, pfcsp_6mb3 and chain E
show cartoon, pfcsp_6mb3 and not chain E
color forest, pfcsp_6mb3 and chain E
color gray85, pfcsp_6mb3 and not chain E
set cartoon_transparency, 0.70, pfcsp_6mb3 and not chain E
