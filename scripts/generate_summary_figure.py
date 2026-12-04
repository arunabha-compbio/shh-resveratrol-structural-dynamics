# -*- coding: utf-8 -*-
"""
Generates the comprehensive structural summary schematic for the SHH-Resveratrol project.
Visualizes the ShhN protein topology, C2 pocket, regulatory epitope, native PTCH1 interface,
and comparative ligand engagement (Resveratrol vs. Robotnikinin vs. PTCH1).
"""

import os
import matplotlib
os.environ['MPLCONFIGDIR'] = os.path.abspath('.matplotlib')
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import matplotlib.gridspec as gridspec
import numpy as np

def create_summary_figure():
    fig = plt.figure(figsize=(16, 11), dpi=300)
    plt.rcParams['font.family'] = 'sans-serif'
    plt.rcParams['font.size'] = 9.5
    
    # Outer layout: 2 rows
    # Top: Schematic of SHH structural regions and interface comparison
    # Bottom: Comparative ligand profiles and conceptual biological model
    
    # GridSpec
    gs = gridspec.GridSpec(2, 2, height_ratios=[1.1, 1.0], hspace=0.28, wspace=0.22)
    
    # -------------------------------------------------------------
    # PANEL A: SHH Topography & Functional Epitopes
    # -------------------------------------------------------------
    ax1 = fig.add_subplot(gs[0, 0])
    ax1.set_xlim(0, 100)
    ax1.set_ylim(0, 100)
    ax1.axis('off')
    ax1.set_title('(A) Human Sonic Hedgehog (ShhN) Structural Topography & Functional Epitopes', 
                  fontweight='bold', fontsize=11)
    
    # Background card
    card1 = patches.FancyBboxPatch((2, 2), 96, 94, boxstyle="round,pad=1", ec="#cccccc", fc="#fafafa", lw=1.5)
    ax1.add_patch(card1)
    
    # Protein cartoon schematic (Chain B: core globular domain, Chain A: adjacent protomer)
    prot_b = patches.FancyBboxPatch((18, 22), 58, 62, boxstyle="round,pad=3", ec="#336699", fc="#d9e6f2", lw=2.5, alpha=0.9)
    ax1.add_patch(prot_b)
    ax1.text(47, 76, "ShhN Core Globular Domain (Chain B)\n[PDB 3M1N / 6OEV]", 
             ha='center', va='center', fontweight='bold', color="#1a365d", fontsize=10)
    
    # Palmitoylated N-terminal tail (6OEV PTCH1 pincer grasp site)
    tail = patches.FancyBboxPatch((5, 68), 24, 14, boxstyle="round,pad=1.5", ec="#d9534f", fc="#fdf2f2", lw=2, linestyle='dashed')
    ax1.add_patch(tail)
    ax1.text(17, 75, "Lipidated N-Terminus\n(Cys24-Lys38)\n[PTCH1 Pincer]", ha='center', va='center', 
             fontweight='bold', color="#a94442", fontsize=8.5)
    
    # Globular PTCH1 contact patch (6OEV)
    ptch_patch = patches.FancyBboxPatch((24, 28), 22, 22, boxstyle="round,pad=1.5", ec="#c9302c", fc="#f2dede", lw=1.8)
    ax1.add_patch(ptch_patch)
    ax1.text(35, 39, "Globular PTCH1 Face\n(6OEV cryo-EM)\nAsp83, Ala108,\nIle111, Glu167", 
             ha='center', va='center', fontweight='bold', color="#a94442", fontsize=8)
    
    # Zinc catalytic/pseudo-active site
    zn_box = patches.FancyBboxPatch((50, 48), 22, 18, boxstyle="round,pad=1.5", ec="#2e7d32", fc="#e8f5e9", lw=2)
    ax1.add_patch(zn_box)
    ax1.text(61, 57, "Structural Zn Site\nHis140, Asp147,\nGlu176, His182", 
             ha='center', va='center', fontweight='bold', color="#1b5e20", fontsize=8)
    
    # Chain A adjacent protomer (capping interface)
    prot_a = patches.FancyBboxPatch((72, 12), 22, 42, boxstyle="round,pad=2", ec="#8e44ad", fc="#f4ecf7", lw=2, alpha=0.85)
    ax1.add_patch(prot_a)
    ax1.text(83, 46, "Chain A\nProtomer\n(Phe73-Tyr80)", ha='center', va='center', 
             fontweight='bold', color="#6c3483", fontsize=8.5)
    
    # C2 Binding Pocket (Inter-chain cleft spanning Chain B and A)
    c2_pocket = patches.Ellipse((62, 33), 26, 17, angle=-20, ec="#f39c12", fc="#fef9e7", lw=2.5, linestyle='solid')
    ax1.add_patch(c2_pocket)
    ax1.text(62, 33, "C2 Pocket\nLys45, Glu53, Phe47\nTyr174 (B) + Tyr80 (A)\n[Score: -6.9 kcal/mol]", 
             ha='center', va='center', fontweight='bold', color="#b9770e", fontsize=8.5)
    
    # Arrows / highlights
    ax1.annotate("ZERO overlap with 6OEV", xy=(46, 38), xytext=(22, 10),
                 arrowprops=dict(facecolor='#c9302c', shrink=0.08, width=1.2, headwidth=6),
                 fontweight='bold', color="#c9302c", fontsize=9, bbox=dict(boxstyle="square,pad=0.2", fc="white", ec="#c9302c"))
    
    # -------------------------------------------------------------
    # PANEL B: Venn Diagram & Residue Overlap Analysis
    # -------------------------------------------------------------
    ax2 = fig.add_subplot(gs[0, 1])
    ax2.set_xlim(0, 100)
    ax2.set_ylim(0, 100)
    ax2.axis('off')
    ax2.set_title('(B) Epitope Overlap: Native Receptor vs. Regulatory PPI vs. C2 Pocket', 
                  fontweight='bold', fontsize=11)
    
    card2 = patches.FancyBboxPatch((2, 2), 96, 94, boxstyle="round,pad=1", ec="#cccccc", fc="#fafafa", lw=1.5)
    ax2.add_patch(card2)
    
    # Venn Circles
    # 1. Native PTCH1 Interface (6OEV)
    circ1 = patches.Circle((28, 62), 22, ec='#c9302c', fc='#f9d6d5', lw=2.2, alpha=0.7)
    ax2.add_patch(circ1)
    ax2.text(20, 72, "Native PTCH1\n(6OEV cryo-EM)", fontweight='bold', color='#990000', fontsize=9.5)
    ax2.text(18, 55, "Cys24-Pro36\nLys38, Asp83\nAla108, Ile111\nSer112, Met114\nAsn115, Glu167", fontsize=7.5, color='#444444')
    
    # 2. Regulatory PPI Epitope (Yun et al. / 5E1 / HHIP)
    circ2 = patches.Circle((72, 62), 22, ec='#2e7d32', fc='#d5f9d6', lw=2.2, alpha=0.7)
    ax2.add_patch(circ2)
    ax2.text(72, 74, "Regulatory PPI\n(Yun et al. 2020)", fontweight='bold', color='#1b5e20', fontsize=9.5, ha='center')
    ax2.text(78, 56, "Leu42, Ala43\nLys87, Glu89\nArg123, His133\nHis140, Asp147\nArg153, Ser177", fontsize=7.5, color='#444444')
    
    # 3. CB-Dock2 C2 Pocket (Resveratrol & Robotnikinin Target)
    circ3 = patches.Circle((55, 32), 23, ec='#e67e22', fc='#fdebd0', lw=2.2, alpha=0.75)
    ax2.add_patch(circ3)
    ax2.text(55, 18, "C2 Pocket (RSV & Robotnikinin)", fontweight='bold', color='#b9770e', fontsize=9.5, ha='center')
    ax2.text(48, 27, "Gln46, Asn50\nVal51, Ala52\nGlu53, Lys54\nPhe73-Tyr80", fontsize=7.5, color='#444444')
    
    # Overlap regions
    # Circ1 & Circ3 overlap: ZERO
    ax2.text(38, 45, "ZERO\nOVERLAP\n(0 residues)", fontweight='bold', color='#c9302c', fontsize=8, ha='center',
             bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#c9302c"))
    
    # Circ2 & Circ3 overlap: 5 residues!
    ax2.text(68, 43, "5 RESIDUES:\nTyr44, Lys45,\nTyr174, Glu176,\nHis182", fontweight='bold', color='#1b5e20', fontsize=8, ha='center',
             bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="#2e7d32"))
    
    # Annotate direct contacts
    ax2.text(50, 91, "Direct RSV contacts Lys45 & Tyr174 sit on the regulatory epitope!", 
             ha='center', fontweight='bold', color='#2c3e50', fontsize=8.5,
             bbox=dict(boxstyle="round,pad=0.3", fc="#ebf5fb", ec="#2980b9"))
    
    # -------------------------------------------------------------
    # PANEL C: Comparative Ligand Profiles
    # -------------------------------------------------------------
    ax3 = fig.add_subplot(gs[1, 0])
    ax3.set_xlim(0, 100)
    ax3.set_ylim(0, 100)
    ax3.axis('off')
    ax3.set_title('(C) Ligand Engagement: Resveratrol vs. Robotnikinin Benchmark', 
                  fontweight='bold', fontsize=11)
    
    card3 = patches.FancyBboxPatch((2, 2), 96, 94, boxstyle="round,pad=1", ec="#cccccc", fc="#fafafa", lw=1.5)
    ax3.add_patch(card3)
    
    # Resveratrol box
    rsv_box = patches.FancyBboxPatch((6, 12), 41, 76, boxstyle="round,pad=1.5", ec="#2980b9", fc="#ebf5fb", lw=2)
    ax3.add_patch(rsv_box)
    ax3.text(26.5, 81, "Resveratrol (RSV)", fontweight='bold', color="#1b4f72", fontsize=10, ha='center')
    ax3.text(26.5, 73, "- Docking Affinity: -6.9 kcal/mol\n- Mean LJ-SR Energy: -106.4 kJ/mol\n- Mean Coul-SR: -64.0 kJ/mol\n- Dynamic H-bonds: 1-3 sustained\n- RMSD: 0.20-0.64 nm (dynamic)\n- Pocket: Rigid (RMSF 0.15-0.25 nm)\n- Binding Mode: Dynamic Surface-\n  Scanning with net compaction", 
             fontsize=8, color="#2c3e50", va='top', ha='center', linespacing=1.35)
    
    # Robotnikinin box
    rbn_box = patches.FancyBboxPatch((53, 12), 41, 76, boxstyle="round,pad=1.5", ec="#27ae60", fc="#eafaf1", lw=2)
    ax3.add_patch(rbn_box)
    ax3.text(73.5, 81, "Robotnikinin (Benchmark)", fontweight='bold', color="#145a32", fontsize=10, ha='center')
    ax3.text(73.5, 73, "- Docking Affinity: -9.7 kcal/mol\n- Target: Cavity 1 / C2 (identical!)\n- Shares: All 26 peripheral residues\n- Unique deep contacts: His134,\n  Glu137, Ser138, Glu176, His182\n- Spans into Catalytic Zn Triad\n- Validated in vitro: IC50 ~ 3.1 uM\n- Mode: High-affinity pseudo-active\n  groove inhibitor", 
             fontsize=8, color="#2c3e50", va='top', ha='center', linespacing=1.35)
    
    # -------------------------------------------------------------
    # PANEL D: Conceptual Biological Model & Conclusions
    # -------------------------------------------------------------
    ax4 = fig.add_subplot(gs[1, 1])
    ax4.set_xlim(0, 100)
    ax4.set_ylim(0, 100)
    ax4.axis('off')
    ax4.set_title('(D) Biological Mechanism: Proposed Mode of Action', 
                  fontweight='bold', fontsize=11)
    
    card4 = patches.FancyBboxPatch((2, 2), 96, 94, boxstyle="round,pad=1", ec="#cccccc", fc="#fafafa", lw=1.5)
    ax4.add_patch(card4)
    
    # Box 1: Disproven Hypothesis
    m1 = patches.FancyBboxPatch((6, 56), 88, 32, boxstyle="round,pad=1.2", ec="#c0392b", fc="#fadbd8", lw=1.8)
    ax4.add_patch(m1)
    ax4.text(50, 81, "[X] Direct Competitive PTCH1 Receptor Inhibition (Disproven)", 
             fontweight='bold', color="#922b21", fontsize=9, ha='center')
    ax4.text(50, 64, "6OEV cryo-EM structure shows PTCH1 interacts with N-terminal lipid tail\nand distinct globular residues (0 overlap). Resveratrol cannot sterically\nblock native PTCH1 recognition.", 
             fontsize=8, color="#641e16", ha='center', linespacing=1.3)
    
    # Box 2: Supported Model
    m2 = patches.FancyBboxPatch((6, 10), 88, 38, boxstyle="round,pad=1.2", ec="#27ae60", fc="#d5f5e3", lw=1.8)
    ax4.add_patch(m2)
    ax4.text(50, 41, "[OK] Supported Biological Model: Allosteric / Indirect Regulation", 
             fontweight='bold', color="#196f3d", fontsize=9, ha='center')
    ax4.text(50, 24, "1. Allosteric Modulation: Resveratrol engages the 5E1/HHIP regulatory\n   epitope and induces local compaction, potentially modulating co-receptor\n   recognition or multimer stability.\n2. Indirect Pathway Suppression: Cellular Hh downregulation is primarily\n   driven by upstream/epigenetic mechanisms rather than direct receptor blockade.", 
             fontsize=8, color="#145a32", ha='center', linespacing=1.3)
    
    output_path = 'figures/figure4_structural_summary.png'
    plt.savefig(output_path, bbox_inches='tight')
    plt.close()
    print("Generated %s successfully!" % output_path)

if __name__ == '__main__':
    create_summary_figure()
