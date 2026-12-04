# PyMOL Visualization Script for SHH-Resveratrol Complex
# Run in PyMOL: @scripts/visualize_complex.pml

reinitialize

# Load simulated final complex structure
load final.pdb, shh_complex

# Color protein chains
color salmon, (shh_complex and chain A)
color slate, (shh_complex and chain B)
show cartoon, shh_complex
hide lines, shh_complex

# Style Ligand (Resveratrol / UNL)
show sticks, (resn UNL)
color cyan, (resn UNL and name C*)
show spheres, (resn UNL and name O*)
set sphere_scale, 0.25, (resn UNL and name O*)

# Define Resveratrol Direct Contact Residues
select rsv_contacts_A, (chain A and resi 73+74+76+77+78+80)
select rsv_contacts_B, (chain B and resi 45+46+47+52+53+54+172+174)
select all_rsv_contacts, (rsv_contacts_A or rsv_contacts_B)

show sticks, all_rsv_contacts
color marine, all_rsv_contacts and chain B
color warmpink, all_rsv_contacts and chain A

# Highlight Regulatory PPI Epitope Overlap (Yun et al. 2020 / 3MXW / 3HO5)
# Tyr44, Lys45, Tyr174, Glu176, His182
select ppi_overlap, (chain B and resi 44+45+174+176+182)
color orange, ppi_overlap

# Highlight Structural Zinc-Coordination Center (His140, Asp147, Glu176, His182)
select zn_coordination_site, (resi 140+147+176+182)
color limon, zn_coordination_site

# Set background and rendering settings
bg_color white
set ray_shadows, 0
set stick_radius, 0.2
set cartoon_transparency, 0.25
zoom (resn UNL), 8

echo "=== Visual Legend ==="
echo "Chain A: Salmon cartoon | Chain B: Slate cartoon"
echo "Resveratrol: Cyan sticks"
echo "Direct RSV Contacts: Sticks (Warmpink in A, Marine in B)"
echo "Yun et al. PPI Overlap (Y44, K45, Y174, E176, H182): Orange"
echo "Zinc-Coordination Residues (H140, D147, E176, H182): Limon"
