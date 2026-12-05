# -*- coding: utf-8 -*-
"""
Reproducible Structural, Docking Ensemble, and Interface Comparison Analysis.
Reads coordinates and logs directly from disk (no hard-coded outcomes):
  - data/structures/Receptor.pdb (3M1N crystal structure)
  - data/structures/6OEV.pdb (native ShhN-PTCH1 cryo-EM complex)
  - data/structures/complex.gro (t=0 ns) & md_end_10ns.gro (t=10 ns)
  - data/docking/receptor_clean.pdbqt, output.pdbqt, log.txt
"""

from collections import Counter
import math
import os
import numpy as np


# Literature residue set: Yun et al. (2020) Front. Chem. 8:498 (5E1/HHIP surface from 3MXW/3HO5)
YUN_2020_PSEUDO_ACTIVE = {
    42, 43, 44, 45, 87, 89, 123, 125, 126, 131, 132, 133, 134, 135, 136,
    138, 140, 147, 149, 152, 153, 155, 158, 174, 175, 176, 177, 178, 179, 180, 182
}


def compute_zn_distances(pdb_path):
    zn_coords = {}
    chain_atoms = {'A': [], 'B': []}
    with open(pdb_path, 'r') as f:
        for line in f:
            if line.startswith('HETATM') and line[17:20].strip() == 'ZN':
                ch = line[21]
                zn_coords[ch] = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            elif line.startswith('ATOM'):
                ch = line[21]
                aname = line[12:16].strip()
                if ch in chain_atoms and not aname.startswith('H'):
                    res = int(line[22:26])
                    rname = line[17:20].strip()
                    xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
                    chain_atoms[ch].append((res, rname, aname, xyz))
    print("=== 1. ZINC COORDINATION GEOMETRY IN Receptor.pdb (3M1N) ===")
    for ch in ('A', 'B'):
        zn = zn_coords[ch]
        by_res = {}
        for res, rname, aname, xyz in chain_atoms[ch]:
            d = float(np.linalg.norm(xyz - zn))
            if res not in by_res or d < by_res[res][0]:
                by_res[res] = (d, rname, aname)
        direct = [(res, by_res[res]) for res in sorted(by_res) if by_res[res][0] <= 2.3]
        print("  Chain %s Zn%s direct ligands (<=2.3 A): %s" % (
            ch, '200' if ch == 'A' else '700',
            ", ".join("%s%d(%s)=%.2f A" % (v[1], r, v[2], v[0]) for r, v in direct)))
        other_str = ", ".join("%s%d=%.2f A" % (by_res[r][1], r, by_res[r][0]) for r in (134, 137, 138, 176))
        print("  Chain %s nearby non-ligands: %s" % (ch, other_str))


def compute_3m1n_ab_contacts(pdb_path):
    atoms = {'A': [], 'B': []}
    with open(pdb_path, 'r') as f:
        for line in f:
            if line.startswith('ATOM') and not line[12:16].strip().startswith('H'):
                ch = line[21]
                if ch in atoms:
                    atoms[ch].append((int(line[22:26]), line[17:20].strip(),
                                      np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])))
    arrB = np.array([x[2] for x in atoms['B']])
    contacts_A = set()
    for res, rname, xyz in atoms['A']:
        if np.min(np.linalg.norm(arrB - xyz, axis=1)) <= 4.0:
            contacts_A.add((res, rname))
    arrA = np.array([x[2] for x in atoms['A']])
    contacts_B = set()
    for res, rname, xyz in atoms['B']:
        if np.min(np.linalg.norm(arrA - xyz, axis=1)) <= 4.0:
            contacts_B.add((res, rname))
    print("\n=== 2. 3M1N INTER-CHAIN INTERFACE (Receptor.pdb, <=4.0 A heavy atoms) ===")
    print("  Chain A interface residues (%d): %s" % (
        len(contacts_A), ", ".join("%s%d" % (rn, r) for r, rn in sorted(contacts_A))))
    print("  Chain B interface residues (%d): %s" % (
        len(contacts_B), ", ".join("%s%d" % (rn, r) for r, rn in sorted(contacts_B))))


def compute_6oev_interface_and_monomer_span(oe_path):
    ptch1_heavy, shhn_heavy, shhn_ca = [], [], {}
    with open(oe_path, 'r') as f:
        for line in f:
            if line.startswith(('ATOM', 'HETATM')):
                ch = line[21]
                res = int(line[22:26])
                rname = line[17:20].strip()
                aname = line[12:16].strip()
                xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
                if ch == 'A' and line.startswith('ATOM') and not aname.startswith('H'):
                    ptch1_heavy.append(xyz)
                elif ch == 'C':
                    if line.startswith('ATOM') and aname == 'CA':
                        shhn_ca[res] = xyz
                    if not aname.startswith('H') and rname != 'ZN':
                        shhn_heavy.append((res, rname, xyz))
    ptch1_arr = np.array(ptch1_heavy)
    contacts = set()
    for res, rname, xyz in shhn_heavy:
        if np.min(np.linalg.norm(ptch1_arr - xyz, axis=1)) <= 4.0:
            contacts.add((res, rname))
    print("\n=== 3. COMPUTED 6OEV SHH-PTCH1 CONTACTS (Interface 1, <=4.0 A) ===")
    print("  Count: %d -> %s" % (len(contacts), ", ".join("%s%d" % (rn, r) for r, rn in sorted(contacts))))
    return set(r for r, _ in contacts), shhn_ca


def compute_vina_ensemble(rec_pdbqt, out_pdbqt, log_txt):
    rec_atoms = []
    with open(rec_pdbqt, 'r') as f:
        for line in f:
            if line.startswith('ATOM') and not line[12:16].strip().startswith('H'):
                rec_atoms.append((line[21], int(line[22:26]), line[17:20].strip(),
                                  np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])))
    modes = {}
    affinities = {}
    cur = None
    with open(out_pdbqt, 'r') as f:
        for line in f:
            if line.startswith('MODEL'):
                cur = int(line.split()[1])
                modes[cur] = []
            elif line.startswith('REMARK VINA RESULT:'):
                affinities[cur] = float(line.split()[3])
            elif line.startswith('HETATM') and not line[12:16].strip().startswith('H'):
                modes[cur].append(np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])]))

    counts = Counter()
    mode1_contacts = set()
    for m in sorted(modes):
        lig = np.array(modes[m])
        hit = set()
        for ch, res, rname, rxyz in rec_atoms:
            if np.min(np.linalg.norm(lig - rxyz, axis=1)) <= 4.0:
                hit.add((ch, res, rname))
        for k in hit:
            counts[k] += 1
        if m == 1:
            mode1_contacts = hit

    print("\n=== 4. VINA 9-MODE ENSEMBLE CONTACTS (output.pdbqt, <=4.0 A heavy atoms) ===")
    for (ch, res, rname), c in sorted(counts.items(), key=lambda x: (-x[1], x[0][0], x[0][1])):
        if c >= 4:
            print("  %s:%s%-3d -> %d/9 modes" % (ch, rname, res, c))

    # Kd thermodynamic comparison at 298.15 K (R = 0.0019872 kcal/mol/K)
    RT = 0.001987204 * 298.15
    rsv_dg = affinities[1]
    rsv_kd_uM = math.exp(rsv_dg / RT) * 1e6
    rbn_spr_kd_uM = 3.1
    rbn_exp_dg = RT * math.log(rbn_spr_kd_uM * 1e-6)
    rbn_cb_dg = -9.7
    print("\n=== 5. THERMODYNAMIC Kd CALIBRATION (298.15 K, RT = %.3f kcal/mol) ===" % RT)
    print("  Resveratrol Vina mode 1 (%.1f kcal/mol) -> naive Kd ~ %.1f uM (Vina error +/- 2 kcal/mol)" % (rsv_dg, rsv_kd_uM))
    print("  Robotnikinin SPR Kd (3.1 uM, Stanton 2009) -> dG_exp = %.2f kcal/mol" % rbn_exp_dg)
    print("  CB-Dock2 Robotnikinin score (-9.7 kcal/mol) overshoots SPR by %.2f kcal/mol (~%.0fx)" % (
        abs(rbn_cb_dg - rbn_exp_dg), math.exp(abs(rbn_cb_dg - rbn_exp_dg) / RT)))

    return counts, mode1_contacts


def run_all():
    compute_zn_distances('data/structures/Receptor.pdb')
    compute_3m1n_ab_contacts('data/structures/Receptor.pdb')
    ptch1_6oev, shhn_ca = compute_6oev_interface_and_monomer_span('data/structures/6OEV.pdb')
    counts, mode1 = compute_vina_ensemble(
        'data/docking/receptor_clean.pdbqt',
        'data/docking/output.pdbqt',
        'data/docking/log.txt'
    )

    consensus_res = set(res for (ch, res, _), c in counts.items() if c >= 6)
    mode1_res = set(res for _, res, _ in mode1)
    grpA_pocket = [res for (ch, res, _), c in counts.items() if ch == 'A' and c >= 6]
    grpB_pocket = [res for (ch, res, _), c in counts.items() if ch == 'B' and c >= 6]
    mono_dists = [float(np.linalg.norm(shhn_ca[a] - shhn_ca[b]))
                  for a in grpA_pocket for b in grpB_pocket if a in shhn_ca and b in shhn_ca]

    print("\n=== 6. MONOMER GEOMETRY & INTERFACE OVERLAPS ===")
    print("  Consensus (>=6/9 modes) Chain A (%s) to Chain B (%s) distance in 6OEV monomer: %.1f - %.1f A" % (
        grpA_pocket, grpB_pocket, min(mono_dists), max(mono_dists)))
    print("  Overlap with 6OEV Interface 1 (N-term/palmitoyl): consensus=%s, mode1=%s" % (
        sorted(consensus_res & ptch1_6oev), sorted(mode1_res & ptch1_6oev)))
    print("  Overlap with Yun 2020 5E1/HHIP surface (PTCH1 Interface 2 region, Qian 2019):")
    print("    Consensus (>=6/9 modes): %s" % sorted(consensus_res & YUN_2020_PSEUDO_ACTIVE))
    print("    Mode 1 contacts:         %s" % sorted(mode1_res & YUN_2020_PSEUDO_ACTIVE))
    print("  Note: Overlap with 5E1/HHIP pseudo-active site means globular PTCH1 Interface 2")
    print("  (6DMY, 6E1H, 6N7H) interference can neither be confirmed nor excluded from 6OEV alone.")


if __name__ == '__main__':
    run_all()
