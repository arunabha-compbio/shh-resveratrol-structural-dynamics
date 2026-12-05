# -*- coding: utf-8 -*-
"""
Generates reproducible trajectory, RMSF (mapped to real residue numbers),
interaction energy, Vina 9-mode contact ensemble, and C-alpha PCA figures.
"""

from collections import Counter
import os
import sys

os.environ['MPLCONFIGDIR'] = os.path.abspath('.matplotlib')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


def resolve_path(subdir, filename):
    candidate = os.path.join('data', subdir, filename)
    if os.path.exists(candidate):
        return candidate
    if os.path.exists(filename):
        return filename
    return None


def parse_xvg(filepath):
    data = []
    if not filepath or not os.path.exists(filepath):
        return np.array([])
    with open(filepath, 'r') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith(('@', '#')):
                continue
            parts = line.split()
            try:
                data.append([float(x) for x in parts])
            except ValueError:
                continue
    return np.array(data)


def map_atom_to_residue(gro_path):
    """Map GROMACS atom index (1-based) to (chain, res_seq) from complex.gro."""
    atom_map = {}
    with open(gro_path, 'r') as f:
        lines = f.readlines()
    for i, line in enumerate(lines[2:5302]):
        rname = line[5:10].strip()
        if rname == 'UNL' or 'UNL' in line[0:10]:
            continue
        res = int(line[0:5])
        atom_idx = int(line[15:20])
        ch = 'A' if i < 2604 else 'B'
        atom_map[atom_idx] = (ch, res)
    return atom_map


def compute_vina_mode_counts(rec_pdbqt, out_pdbqt):
    rec_atoms = []
    with open(rec_pdbqt, 'r') as f:
        for line in f:
            if line.startswith('ATOM') and not line[12:16].strip().startswith('H'):
                rec_atoms.append((line[21], int(line[22:26]), line[17:20].strip(),
                                  np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])))
    modes = {}
    cur = None
    with open(out_pdbqt, 'r') as f:
        for line in f:
            if line.startswith('MODEL'):
                cur = int(line.split()[1])
                modes[cur] = []
            elif line.startswith('HETATM') and not line[12:16].strip().startswith('H'):
                modes[cur].append(np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])]))
    counts = Counter()
    for m in sorted(modes):
        lig = np.array(modes[m])
        hit = set()
        for ch, res, rname, rxyz in rec_atoms:
            if np.min(np.linalg.norm(lig - rxyz, axis=1)) <= 4.0:
                hit.add((ch, res, rname))
        for k in hit:
            counts[k] += 1
    return counts


def generate_publication_plots():
    if not os.path.exists('figures'):
        os.makedirs('figures')

    plt.rcParams['font.family'] = 'sans-serif'
    plt.rcParams['font.size'] = 10

    # 1. Multi-panel trajectory overview with 0-5 ns vs 5-10 ns splits
    fig, axes = plt.subplots(2, 2, figsize=(12.5, 9), dpi=300)

    rmsd_data = parse_xvg(resolve_path('md_xvg', 'rmsd_lig.xvg'))
    if len(rmsd_data) > 0:
        ax = axes[0, 0]
        t, y = rmsd_data[:, 0], rmsd_data[:, 1]
        h1, h2 = y[t <= 5.0], y[t > 5.0]
        ax.plot(t, y, color='#1f77b4', lw=1.1, label='UNL_&_!H* (fit to Backbone)')
        ax.axvline(5.0, color='#666666', linestyle=':', lw=1.0)
        ax.axhline(float(np.mean(y)), color='#d62728', linestyle='--', lw=1.0,
                   label='Mean: %.2f nm (0-5: %.2f | 5-10: %.2f)' % (np.mean(y), np.mean(h1), np.mean(h2)))
        ax.set_title('(A) Ligand Heavy-Atom RMSD over Time', fontweight='bold', fontsize=11)
        ax.set_xlabel('Time (ns)')
        ax.set_ylabel('RMSD (nm)')
        ax.set_xlim(0, 10)
        ax.legend(loc='upper left', fontsize=8.5)
        ax.grid(True)

    rg_data = parse_xvg(resolve_path('md_xvg', 'rg_complex.xvg'))
    if len(rg_data) > 0:
        ax = axes[0, 1]
        t, y = rg_data[:, 0] / 1000.0, rg_data[:, 1]
        h1, h2 = y[t <= 5.0], y[t > 5.0]
        ax.plot(t, y, color='#2ca02c', lw=1.1,
                label='Total Rg (0-5 ns: %.2f | 5-10 ns: %.2f nm)' % (np.mean(h1), np.mean(h2)))
        ax.axvline(5.0, color='#666666', linestyle=':', lw=1.0)
        ax.set_title('(B) Radius of Gyration (Includes Chain A-B Motion)', fontweight='bold', fontsize=11)
        ax.set_xlabel('Time (ns)')
        ax.set_ylabel('Radius of Gyration (nm)')
        ax.set_xlim(0, 10)
        ax.legend(loc='upper right', fontsize=8.5)
        ax.grid(True)

    sasa_data = parse_xvg(resolve_path('md_xvg', 'sasa.xvg'))
    if len(sasa_data) > 0:
        ax = axes[1, 0]
        t, y = sasa_data[:, 0] / 1000.0, sasa_data[:, 1]
        h1, h2 = y[t <= 5.0], y[t > 5.0]
        ax.plot(t, y, color='#ff7f0e', lw=1.1,
                label='Total SASA (0-5 ns: %.1f | 5-10 ns: %.1f nm^2)' % (np.mean(h1), np.mean(h2)))
        ax.axvline(5.0, color='#666666', linestyle=':', lw=1.0)
        ax.set_title('(C) Total Solvent-Accessible Surface Area (SASA)', fontweight='bold', fontsize=11)
        ax.set_xlabel('Time (ns)')
        ax.set_ylabel('Area (nm^2)')
        ax.set_xlim(0, 10)
        ax.legend(loc='upper right', fontsize=8.5)
        ax.grid(True)

    hb_data = parse_xvg(resolve_path('md_xvg', 'hbnum.xvg'))
    if len(hb_data) > 0:
        ax = axes[1, 1]
        t, y = hb_data[:, 0] / 1000.0, hb_data[:, 1]
        h1, h2 = y[t <= 5.0], y[t > 5.0]
        ax.plot(t, y, color='#9467bd', lw=0.9, alpha=0.85,
                label='H-bonds (0-5 ns: %.2f | 5-10 ns: %.2f)' % (np.mean(h1), np.mean(h2)))
        ax.axvline(5.0, color='#666666', linestyle=':', lw=1.0)
        ax.set_title('(D) Protein-UNL Hydrogen Bond Count', fontweight='bold', fontsize=11)
        ax.set_xlabel('Time (ns)')
        ax.set_ylabel('Number of H-Bonds')
        ax.set_xlim(0, 10)
        ax.set_ylim(-0.2, 5)
        ax.legend(loc='upper right', fontsize=8.5)
        ax.grid(True)

    plt.subplots_adjust(hspace=0.32, wspace=0.28)
    plt.savefig('figures/figure1_trajectory_overview.png')
    plt.close()
    print("Generated figures/figure1_trajectory_overview.png")

    # 2. Corrected RMSF Profile (mapping atom index -> real Chain A & B PDB residue numbers)
    rmsf_data = parse_xvg(resolve_path('md_xvg', 'rmsf.xvg'))
    atom_map = map_atom_to_residue(resolve_path('structures', 'complex.gro'))
    if len(rmsf_data) > 0 and atom_map:
        res_A, val_A, res_B, val_B = [], [], [], []
        for atom_id, val in rmsf_data:
            ch, res = atom_map[int(round(atom_id))]
            if ch == 'A':
                res_A.append(res)
                val_A.append(val)
            else:
                res_B.append(res)
                val_B.append(val)

        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4.8), dpi=300, sharey=True)
        # Vina consensus (>=6/9 modes) pocket residues
        pocket_A = [68, 73, 74, 76]
        pocket_B = [45, 47]
        for r in pocket_A:
            ax1.axvline(r, color='#e67e22', alpha=0.4, lw=2.0)
        ax1.plot(res_A, val_A, color='#1f77b4', lw=1.3, label='Chain A C-alpha RMSF')
        ax1.axvspan(25, 37, color='#d62728', alpha=0.12, label='N-terminus (25-37)')
        ax1.set_title('(A) Chain A (Gly25-Glu188)', fontweight='bold')
        ax1.set_xlabel('PDB Residue Number (Chain A)')
        ax1.set_ylabel('RMSF (nm)')
        ax1.set_xlim(22, 192)
        ax1.set_ylim(0, 2.0)
        ax1.legend(loc='upper right', fontsize=8.5)
        ax1.grid(True)

        for idx, r in enumerate(pocket_B):
            if idx == 0:
                ax2.axvline(r, color='#e67e22', alpha=0.4, lw=2.0, label='Vina >=6/9 contact')
            else:
                ax2.axvline(r, color='#e67e22', alpha=0.4, lw=2.0)
        ax2.plot(res_B, val_B, color='#2ca02c', lw=1.3, label='Chain B C-alpha RMSF')
        ax2.axvspan(23, 36, color='#d62728', alpha=0.12, label='N-terminus (23-36)')
        ax2.set_title('(B) Chain B (Ile23-Ser190)', fontweight='bold')
        ax2.set_xlabel('PDB Residue Number (Chain B)')
        ax2.set_xlim(22, 192)
        ax2.legend(loc='upper right', fontsize=8.5)
        ax2.grid(True)

        plt.subplots_adjust(wspace=0.12)
        plt.savefig('figures/figure2_rmsf_profile.png', bbox_inches='tight')
        plt.close()
        print("Generated figures/figure2_rmsf_profile.png")

    # 3. Interaction Energy Decomposition
    ie_data = parse_xvg(resolve_path('md_xvg', 'interaction_energy.xvg'))
    if len(ie_data) > 0:
        plt.figure(figsize=(10, 5), dpi=300)
        t = ie_data[:, 0] / 1000.0
        coul, lj = ie_data[:, 1], ie_data[:, 2]
        total = coul + lj
        plt.plot(t, coul, color='#1f77b4', lw=0.9, alpha=0.75,
                 label='Coul-SR (Mean: %.1f kJ/mol)' % np.mean(coul))
        plt.plot(t, lj, color='#d62728', lw=1.1, alpha=0.85,
                 label='LJ-SR (Mean: %.1f kJ/mol)' % np.mean(lj))
        plt.plot(t, total, color='#2ca02c', lw=1.3,
                 label='Total Short-Range (Mean: %.1f kJ/mol)' % np.mean(total))
        plt.axvline(5.0, color='#666666', linestyle=':', lw=1.0)
        plt.title('Protein-Resveratrol Short-Range Interaction Energies (Non-Free-Energy)', fontweight='bold')
        plt.xlabel('Time (ns)')
        plt.ylabel('Energy (kJ/mol)')
        plt.xlim(0, 10)
        plt.legend(loc='lower left')
        plt.grid(True)
        plt.savefig('figures/figure3_interaction_energy.png', bbox_inches='tight')
        plt.close()
        print("Generated figures/figure3_interaction_energy.png")

    # 4. Data-driven Vina 9-mode Ensemble & C-alpha PCA Figure
    counts = compute_vina_mode_counts(
        resolve_path('docking', 'receptor_clean.pdbqt'),
        resolve_path('docking', 'output.pdbqt')
    )
    pca = np.loadtxt(resolve_path('md_xvg', 'PCA.csv'))
    evals = parse_xvg(resolve_path('md_xvg', 'eigenval.xvg'))[:, 1]
    pc1_var = 100.0 * evals[0] / np.sum(evals)
    pc2_var = 100.0 * evals[1] / np.sum(evals)
    r_pc1_rg = float(np.corrcoef(pca[:, 0], rg_data[:, 1])[0, 1])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5.2), dpi=300)

    # Panel A: Vina 9-mode contact frequency
    top_items = [(k, v) for k, v in sorted(counts.items(), key=lambda x: (-x[1], x[0][0], x[0][1])) if v >= 4]
    labels = ["%s:%s%d" % (ch, rn, r) for (ch, r, rn), _ in top_items][::-1]
    vals = [v for _, v in top_items][::-1]
    colors = ['#1f77b4' if lb.startswith('A:') else '#2ca02c' for lb in labels]
    y_pos = np.arange(len(labels))
    ax1.barh(y_pos, vals, height=0.75, color=colors, edgecolor='#333333', alpha=0.85)
    ax1.set_yticks(y_pos + 0.375)
    ax1.set_yticklabels(labels, fontsize=9)
    ax1.set_ylim(-0.2, len(labels) + 0.1)
    ax1.set_xlabel('Number of Vina Modes in Contact (<= 4.0 A, out of 9)')
    ax1.set_xlim(0, 9.8)
    ax1.axvline(6, color='#d62728', linestyle='--', lw=1.1, label='>=6/9 consensus threshold')
    ax1.set_title('(A) AutoDock Vina 9-Mode Contact Ensemble', fontweight='bold')
    ax1.legend(loc='lower right', fontsize=8.5)
    ax1.grid(True, axis='x')

    # Panel B: C-alpha PCA
    time_ns = np.linspace(0, 10, len(pca))
    sc = ax2.scatter(pca[:, 0], pca[:, 1], c=time_ns, cmap='coolwarm', s=18, edgecolor='none', alpha=0.85)
    cbar = plt.colorbar(sc, ax=ax2)
    cbar.set_label('Simulation Time (ns)')
    ax2.set_xlabel('PC1 (%.1f%% of C-alpha variance)' % pc1_var)
    ax2.set_ylabel('PC2 (%.1f%% of C-alpha variance)' % pc2_var)
    ax2.set_title('(B) Protein C-alpha PCA (Corr(PC1, Rg) = %.2f)' % r_pc1_rg, fontweight='bold')
    ax2.grid(True)

    plt.subplots_adjust(wspace=0.28)
    plt.savefig('figures/figure4_vina_ensemble_and_pca.png', bbox_inches='tight')
    plt.close()
    print("Generated figures/figure4_vina_ensemble_and_pca.png")


if __name__ == '__main__':
    generate_publication_plots()
