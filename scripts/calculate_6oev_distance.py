# -*- coding: utf-8 -*-
"""
Performs Kabsch/SVD globular-core (residues 40-188) structural superposition of
6OEV ShhN (Chain C) onto both chains of the 3M1N complex at t=0 ns (complex.gro)
and t=10 ns (md_end_10ns.gro), and computes:
  1. Superposition RMSD (C-alpha)
  2. Minimum heavy-atom distance from resveratrol (UNL) to superposed 6OEV PTCH1 (Chain A)
  3. Inter-chain (Chain A - Chain B) C-alpha center-of-mass distance at t=0 vs t=10 ns
  4. Distance from UNL centroid to Chain B N-terminal residues (23-38) in final.pdb
"""

import os
import numpy as np


def kabsch(P, Q):
    cP = np.mean(P, axis=0)
    cQ = np.mean(Q, axis=0)
    H = np.dot((P - cP).T, (Q - cQ))
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(np.dot(Vt.T, U.T)))
    R = np.dot(Vt.T, np.dot(np.diag([1.0, 1.0, d]), U.T))
    return cP, cQ, R


def load_6oev(path):
    ptch1_heavy, shhn_ca = [], {}
    with open(path, 'r') as f:
        for line in f:
            if line.startswith('ATOM'):
                ch = line[21]
                res = int(line[22:26])
                aname = line[12:16].strip()
                xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
                if ch == 'A' and not aname.startswith('H'):
                    ptch1_heavy.append(xyz)
                elif ch == 'C' and aname == 'CA':
                    shhn_ca[res] = xyz
    return np.array(ptch1_heavy), shhn_ca


def load_gro_frame(path):
    with open(path, 'r') as f:
        lines = f.readlines()
    ca_A, ca_B, unl = {}, {}, []
    for i, line in enumerate(lines[2:5302]):
        rname = line[5:10].strip()
        aname = line[10:15].strip()
        xyz = np.array([float(line[20:28]) * 10.0, float(line[28:36]) * 10.0, float(line[36:44]) * 10.0])
        if rname == 'UNL' or 'UNL' in line[0:10]:
            if not aname.startswith('H'):
                unl.append(xyz)
        elif aname == 'CA':
            res = int(line[0:5])
            if i < 2604:
                ca_A[res] = xyz
            else:
                ca_B[res] = xyz
    return ca_A, ca_B, np.array(unl)


def check_final_pdb_nterm(pdb_path):
    unl_pts, b_nterm = [], {}
    with open(pdb_path, 'r') as f:
        for line in f:
            if line.startswith('HETATM') and line[17:20].strip() == 'UNL':
                unl_pts.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            elif line.startswith('ATOM') and line[21] == 'B' and line[12:16].strip() == 'CA':
                res = int(line[22:26])
                if 23 <= res <= 38:
                    b_nterm[res] = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    cent = np.mean(unl_pts, axis=0)
    dists = [float(np.linalg.norm(b_nterm[r] - cent)) for r in sorted(b_nterm)]
    return min(dists), max(dists)


def run():
    ptch1_arr, shhn_6oev_ca = load_6oev('data/structures/6OEV.pdb')
    print("=== 6OEV SHHN-PTCH1 SUPERPOSITION ONTO MD ENDPOINTS ===")

    frames = [
        ('t=0 ns (complex.gro)', 'data/structures/complex.gro'),
        ('t=10 ns (md_end_10ns.gro)', 'data/structures/md_end_10ns.gro'),
    ]
    for label, path in frames:
        caA, caB, unl = load_gro_frame(path)
        comA = np.mean([caA[r] for r in caA], axis=0)
        comB = np.mean([caB[r] for r in caB], axis=0)
        ab_com = float(np.linalg.norm(comA - comB))
        print("\n[%s] Chain A - Chain B C-alpha COM distance: %.2f A" % (label, ab_com))

        for ch_name, ca_map in [('Chain B', caB), ('Chain A', caA)]:
            core = sorted(r for r in (set(shhn_6oev_ca) & set(ca_map)) if 40 <= r <= 188)
            P = np.array([shhn_6oev_ca[r] for r in core])
            Q = np.array([ca_map[r] for r in core])
            cP, cQ, R = kabsch(P, Q)
            P_fit = np.dot(P - cP, R.T) + cQ
            rmsd = float(np.sqrt(np.mean(np.sum((P_fit - Q) ** 2, axis=1))))
            ptch_fit = np.dot(ptch1_arr - cP, R.T) + cQ
            d_mat = np.linalg.norm(ptch_fit[:, None, :] - unl[None, :, :], axis=2)
            dmin = float(np.min(d_mat))
            clashes = int(np.sum(np.min(d_mat, axis=0) <= 4.0))
            print("  6OEV superposed on %s (%d core CA, RMSD=%.2f A): min UNL-PTCH1(6OEV) = %.2f A (<=4A atoms: %d)" % (
                ch_name, len(core), rmsd, dmin, clashes))

    nmin, nmax = check_final_pdb_nterm('data/structures/final.pdb')
    print("\n[final.pdb] UNL centroid to Chain B N-terminus (residues 23-38 CA): %.2f - %.2f A" % (nmin, nmax))


if __name__ == '__main__':
    run()
