# -*- coding: utf-8 -*-
import os
import sys

# Configure matplotlib backend and cache
os.environ['MPLCONFIGDIR'] = os.path.abspath('.matplotlib')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

def resolve_path(filename):
    """Find file in data/md_xvg/ or current working directory."""
    candidate1 = os.path.join('data', 'md_xvg', filename)
    if os.path.exists(candidate1):
        return candidate1
    if os.path.exists(filename):
        return filename
    return None

def parse_xvg(filepath):
    """Parse GROMACS XVG output into a numpy array."""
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

def generate_publication_plots():
    if not os.path.exists('figures'):
        os.makedirs('figures')
        
    plt.rcParams['font.family'] = 'sans-serif'
    plt.rcParams['font.size'] = 10
    
    # 1. Multi-panel trajectory overview
    fig, axes = plt.subplots(2, 2, figsize=(12, 9), dpi=300)
    
    # RMSD
    rmsd_file = resolve_path('rmsd_lig.xvg')
    rmsd_data = parse_xvg(rmsd_file)
    if len(rmsd_data) > 0:
        ax = axes[0, 0]
        mean_val = float(np.mean(rmsd_data[:, 1]))
        ax.plot(rmsd_data[:, 0], rmsd_data[:, 1], color='#1f77b4', lw=1.2, label='Resveratrol (fit to C-alpha)')
        ax.axhline(mean_val, color='#d62728', linestyle='--', lw=1.0, label='Mean: %.2f nm' % mean_val)
        ax.set_title('(A) Ligand Positional RMSD over Time', fontweight='bold', fontsize=11)
        ax.set_xlabel('Time (ns)')
        ax.set_ylabel('RMSD (nm)')
        ax.set_xlim(0, 10)
        ax.legend(loc='upper left')
        ax.grid(True)
        
    # Radius of Gyration
    rg_file = resolve_path('rg_complex.xvg')
    rg_data = parse_xvg(rg_file)
    if len(rg_data) > 0:
        ax = axes[0, 1]
        time_ns = rg_data[:, 0] / 1000.0
        ax.plot(time_ns, rg_data[:, 1], color='#2ca02c', lw=1.2, label='Total Rg')
        ax.set_title('(B) Complex Compactness (Radius of Gyration)', fontweight='bold', fontsize=11)
        ax.set_xlabel('Time (ns)')
        ax.set_ylabel('Radius of Gyration (nm)')
        ax.set_xlim(0, 10)
        ax.legend(loc='upper right')
        ax.grid(True)

    # SASA
    sasa_file = resolve_path('sasa.xvg')
    sasa_data = parse_xvg(sasa_file)
    if len(sasa_data) > 0:
        ax = axes[1, 0]
        time_ns = sasa_data[:, 0] / 1000.0
        ax.plot(time_ns, sasa_data[:, 1], color='#ff7f0e', lw=1.2, label='Total SASA')
        ax.set_title('(C) Solvent-Accessible Surface Area (SASA)', fontweight='bold', fontsize=11)
        ax.set_xlabel('Time (ns)')
        ax.set_ylabel('Area (nm^2)')
        ax.set_xlim(0, 10)
        ax.legend(loc='upper right')
        ax.grid(True)

    # Hydrogen Bonds
    hb_file = resolve_path('hbnum.xvg')
    hb_data = parse_xvg(hb_file)
    if len(hb_data) > 0:
        ax = axes[1, 1]
        time_ns = hb_data[:, 0] / 1000.0
        ax.plot(time_ns, hb_data[:, 1], color='#9467bd', lw=1.0, alpha=0.8, label='Intermolecular H-bonds')
        ax.set_title('(D) Resveratrol-SHH Hydrogen Bond Count', fontweight='bold', fontsize=11)
        ax.set_xlabel('Time (ns)')
        ax.set_ylabel('Number of H-Bonds')
        ax.set_xlim(0, 10)
        ax.set_ylim(-0.2, 5)
        ax.legend(loc='upper right')
        ax.grid(True)

    plt.subplots_adjust(hspace=0.3, wspace=0.3)
    plt.savefig('figures/figure1_trajectory_overview.png')
    plt.close()
    print("Generated figures/figure1_trajectory_overview.png")

    # 2. RMSF Profile
    rmsf_file = resolve_path('rmsf.xvg')
    rmsf_data = parse_xvg(rmsf_file)
    if len(rmsf_data) > 0:
        plt.figure(figsize=(10, 5), dpi=300)
        plt.plot(rmsf_data[:, 0], rmsf_data[:, 1], color='#333333', lw=1.2, label='C-alpha RMSF')
        plt.axvspan(1, 164, color='#e377c2', alpha=0.15, label='Chain A (Gly25-Glu188)')
        plt.axvspan(165, 332, color='#17becf', alpha=0.15, label='Chain B (Ile23-Ser190)')
        
        plt.title('Residue-Level Backbone Flexibility (C-alpha RMSF)', fontweight='bold')
        plt.xlabel('Residue Index (Chain A: 1-164 | Chain B: 165-332)')
        plt.ylabel('RMSF (nm)')
        plt.ylim(0, 2.0)
        plt.legend(loc='upper right')
        plt.grid(True)
        plt.savefig('figures/figure2_rmsf_profile.png')
        plt.close()
        print("Generated figures/figure2_rmsf_profile.png")

    # 3. Interaction Energy Decomposition
    ie_file = resolve_path('interaction_energy.xvg')
    ie_data = parse_xvg(ie_file)
    if len(ie_data) > 0:
        plt.figure(figsize=(10, 5), dpi=300)
        time_ns = ie_data[:, 0] / 1000.0
        coul = ie_data[:, 1]
        lj = ie_data[:, 2]
        total = coul + lj
        
        coul_mean = float(np.mean(coul))
        lj_mean = float(np.mean(lj))
        tot_mean = float(np.mean(total))
        
        plt.plot(time_ns, coul, color='#1f77b4', lw=1.0, alpha=0.7, label='Coulombic (Coul-SR, Mean: %.1f kJ/mol)' % coul_mean)
        plt.plot(time_ns, lj, color='#d62728', lw=1.2, alpha=0.85, label='van der Waals (LJ-SR, Mean: %.1f kJ/mol)' % lj_mean)
        plt.plot(time_ns, total, color='#2ca02c', lw=1.4, label='Total Short-Range (Mean: %.1f kJ/mol)' % tot_mean)
        
        plt.title('Resveratrol-SHH Short-Range Interaction Energies', fontweight='bold')
        plt.xlabel('Time (ns)')
        plt.ylabel('Energy (kJ/mol)')
        plt.xlim(0, 10)
        plt.legend(loc='lower left')
        plt.grid(True)
        plt.savefig('figures/figure3_interaction_energy.png')
        plt.close()
        print("Generated figures/figure3_interaction_energy.png")

if __name__ == '__main__':
    generate_publication_plots()
