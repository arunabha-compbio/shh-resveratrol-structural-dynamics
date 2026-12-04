# -*- coding: utf-8 -*-
"""
Interface and Pocket Overlap Analysis for SHH-Resveratrol Project
Compares the Resveratrol binding pocket against:
1. Native Cryo-EM PTCH1 interface (PDB 6OEV)
2. Antibody 5E1 / HHIP surrogate PPI surface (Yun et al., 2020)
3. Structural Zinc-coordination site
4. Robotnikinin CB-Dock2 docked pocket
"""

import os
import json

# Define residue sets
rsv_direct_contacts = {
    'Chain_B': {'K45', 'Q46', 'F47', 'A52', 'E53', 'K54', 'W172', 'Y174'},
    'Chain_A': {'F73', 'K74', 'L76', 'T77', 'P78', 'Y80'}
}

# All residue numbers regardless of chain
rsv_contact_nums = {45, 46, 47, 52, 53, 54, 73, 74, 76, 77, 78, 80, 172, 174}

cb_dock2_c2 = {
    'Chain_A': {'R68', 'F73', 'K74', 'E75', 'L76', 'T77', 'P78', 'Y80', 'T92', 'G93', 'A94', 'R96', 'L97'},
    'Chain_B': {'Y44', 'K45', 'Q46', 'F47', 'N50', 'V51', 'A52', 'E53', 'K54', 'W172', 'Y174', 'E176', 'H182'}
}
c2_nums = {44, 45, 46, 47, 50, 51, 52, 53, 54, 68, 73, 74, 75, 76, 77, 78, 80, 92, 93, 94, 96, 97, 172, 174, 176, 182}

# PDB 6OEV Cryo-EM contacts (< 4.0 A from PTCH1)
ptch1_6oev = {23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 38, 83, 108, 111, 112, 114, 115, 160, 167}

# Yun et al. 2020 surrogate PPI surface (from 3MXW and 3HO5)
yun_ppi = {42, 43, 44, 45, 87, 89, 123, 125, 126, 131, 132, 133, 134, 135, 136, 138, 140, 147, 149, 152, 153, 155, 158, 174, 175, 176, 177, 178, 179, 180, 182}

# Zinc-coordination site
zn_site = {140, 147, 176, 182}

# Robotnikinin CB-Dock2 Cavity 1 contacts
robotnikinin_cavity1 = {43, 44, 45, 46, 47, 50, 51, 52, 53, 54, 68, 69, 73, 74, 75, 76, 77, 78, 80, 92, 93, 94, 96, 97, 134, 137, 138, 172, 174, 176, 182}

def run_analysis():
    print("=== SUMMARY OF STRUCTURAL INTERFACE COMPARISONS ===\n")
    
    # 1. Resveratrol vs 6OEV PTCH1 Native Interface
    overlap_rsv_6oev = rsv_contact_nums.intersection(ptch1_6oev)
    overlap_c2_6oev = c2_nums.intersection(ptch1_6oev)
    print("1. OVERLAP WITH CRYO-EM NATIVE PTCH1 INTERFACE (6OEV):")
    print("   Resveratrol Contact Residues Overlap: %s (Count: %d)" % (list(overlap_rsv_6oev), len(overlap_rsv_6oev)))
    print("   CB-Dock2 C2 Pocket Overlap:          %s (Count: %d)" % (list(overlap_c2_6oev), len(overlap_c2_6oev)))
    print("   -> Conclusion: ZERO residue overlap. Direct steric inhibition of native PTCH1 interface ruled out.\n")
    
    # 2. Resveratrol vs Yun et al. 2020 Surrogate PPI Surface (5E1/HHIP)
    overlap_rsv_yun = rsv_contact_nums.intersection(yun_ppi)
    overlap_c2_yun = c2_nums.intersection(yun_ppi)
    print("2. OVERLAP WITH REGULATORY PPI SURFACE (Yun et al. 2020 / 3MXW / 3HO5):")
    print("   Resveratrol Direct Contacts Overlap: %s (Count: %d)" % (sorted(list(overlap_rsv_yun)), len(overlap_rsv_yun)))
    print("   CB-Dock2 C2 Pocket Overlap:          %s (Count: %d)" % (sorted(list(overlap_c2_yun)), len(overlap_c2_yun)))
    print("   -> Key overlapping residues: Y44, K45, Y174, E176, H182.")
    print("   -> Direct ligand contacts K45 and Y174 sit directly on this regulatory epitope!\n")
    
    # 3. Resveratrol vs Zinc Site
    overlap_c2_zn = c2_nums.intersection(zn_site)
    overlap_rsv_zn = rsv_contact_nums.intersection(zn_site)
    print("3. RELATIONSHIP TO STRUCTURAL ZINC-COORDINATION SITE:")
    print("   Zinc Coordination Residues: H140, D147, E176, H182")
    print("   CB-Dock2 C2 Pocket Overlap: %s" % sorted(list(overlap_c2_zn)))
    print("   Resveratrol Direct Overlap: %s" % sorted(list(overlap_rsv_zn)))
    print("   -> C2 pocket envelops Glu176 and His182 (50% of the coordination sphere).\n")
    
    # 4. Resveratrol vs Robotnikinin Benchmark
    overlap_rsv_rbn = rsv_contact_nums.intersection(robotnikinin_cavity1)
    overlap_c2_rbn = c2_nums.intersection(robotnikinin_cavity1)
    rbn_unique = robotnikinin_cavity1.difference(c2_nums)
    print("4. COMPARISON WITH ROBOTNIKININ (CB-Dock2 Cavity 1, Vina Score: -9.7 kcal/mol):")
    print("   Shared C2 / Cavity 1 Residues: %d / %d" % (len(overlap_c2_rbn), len(c2_nums)))
    print("   Robotnikinin unique deep-groove contacts: %s" % sorted(list(rbn_unique)))
    print("   -> Robotnikinin docks in the identical pocket but reaches deeper into the catalytic groove (H134, E137, S138, E176, H182).\n")

if __name__ == '__main__':
    run_analysis()
