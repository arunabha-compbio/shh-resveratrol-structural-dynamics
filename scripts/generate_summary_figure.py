# -*- coding: utf-8 -*-
"""
Generates a clean, non-overlapping 4-panel structural summary schematic
for the SHH-Resveratrol project (figures/figure4_structural_summary.png).
"""

import os
import matplotlib
os.environ['MPLCONFIGDIR'] = os.path.abspath('.matplotlib')
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import matplotlib.gridspec as gridspec


def create_summary_figure():
    fig = plt.figure(figsize=(16, 11.5), dpi=300)
    plt.rcParams['font.family'] = 'sans-serif'
    plt.rcParams['font.size'] = 9.5

    gs = gridspec.GridSpec(2, 2, height_ratios=[1.12, 0.96], hspace=0.26, wspace=0.16)

    # -------------------------------------------------------------
    # PANEL A: SHH Structural Topography & Spatial Separation
    # -------------------------------------------------------------
    ax1 = fig.add_subplot(gs[0, 0])
    ax1.set_xlim(0, 100)
    ax1.set_ylim(0, 100)
    ax1.axis('off')
    ax1.set_title('(A) Human Sonic Hedgehog (ShhN) Topography & Binding Sites',
                  fontweight='bold', fontsize=11.5)

    ax1.add_patch(patches.FancyBboxPatch(
        (1.5, 2), 97, 94, boxstyle="round,pad=1", ec="#cccccc", fc="#fafafa", lw=1.4))

    # Lipidated N-terminal tail (left, separate from Chain B box)
    ax1.add_patch(patches.FancyBboxPatch(
        (4, 62), 21, 24, boxstyle="round,pad=1.2", ec="#d9534f", fc="#fdf2f2", lw=2, linestyle='dashed'))
    ax1.text(14.5, 74, "Lipidated\nN-Terminus\n(Cys24-Lys38)\n[PTCH1 Pincer]",
             ha='center', va='center', fontweight='bold', color="#a94442", fontsize=8.2)

    # Connector from N-terminus to Chain B
    ax1.plot([25.5, 29], [74, 74], color="#d9534f", lw=2.2, linestyle='solid')

    # Chain B: Core Globular Domain
    ax1.add_patch(patches.FancyBboxPatch(
        (28.5, 20), 47, 70, boxstyle="round,pad=1.5", ec="#336699", fc="#e3eef8", lw=2.2))
    ax1.text(52, 84.5, "ShhN Core Globular Domain (Chain B)\n[PDB 3M1N / 6OEV]",
             ha='center', va='center', fontweight='bold', color="#1a365d", fontsize=8.8)

    # Globular PTCH1 contact patch (6OEV) - left inside Chain B
    ax1.add_patch(patches.FancyBboxPatch(
        (31, 26), 21, 26, boxstyle="round,pad=1", ec="#c9302c", fc="#f7dede", lw=1.8))
    ax1.text(41.5, 39, "Globular PTCH1\nInterface (6OEV)\nAsp83, Ala108,\nIle111, Met160,\nGlu167",
             ha='center', va='center', fontweight='bold', color="#8c1d18", fontsize=7.6)

    # Structural Zn site - upper right inside Chain B
    ax1.add_patch(patches.FancyBboxPatch(
        (54.5, 56), 19, 20, boxstyle="round,pad=1", ec="#2e7d32", fc="#e8f5e9", lw=1.8))
    ax1.text(64, 66, "Structural Zn Site\nHis140, Asp147,\nGlu176, His182",
             ha='center', va='center', fontweight='bold', color="#1b5e20", fontsize=7.6)

    # Chain A adjacent protomer (right side)
    ax1.add_patch(patches.FancyBboxPatch(
        (78, 20), 18, 50, boxstyle="round,pad=1.2", ec="#8e44ad", fc="#f4ecf7", lw=2))
    ax1.text(87, 58, "Chain A\nProtomer\n(Phe73-Tyr80)",
             ha='center', va='center', fontweight='bold', color="#6c3483", fontsize=8.0)

    # C2 Binding Pocket (Cleanly bridging bottom-right of Chain B and bottom-left of Chain A)
    ax1.add_patch(patches.FancyBboxPatch(
        (54.5, 22), 36, 21, boxstyle="round,pad=1.2", ec="#e67e22", fc="#fff8e6", lw=2.3, zorder=4))
    ax1.text(72.5, 32.5, "C2 Binding Pocket (-6.9 kcal/mol)\nLys45, Glu53, Phe47, Tyr174 (B)\n+ Phe73-Tyr80 (A)",
             ha='center', va='center', fontweight='bold', color="#a05a00", fontsize=7.6, zorder=5)

    # Bottom spatial separation callout bar
    ax1.annotate("", xy=(55, 11.5), xytext=(41.75, 11.5),
                 arrowprops=dict(arrowstyle='<->', color='#c9302c', lw=1.8))
    ax1.plot([41.75, 41.75], [11.5, 25], color='#c9302c', lw=1.0, linestyle='dotted')
    ax1.plot([55, 55], [11.5, 21], color='#c9302c', lw=1.0, linestyle='dotted')
    ax1.text(48.4, 6.2, ">= 18.57 A separation (0 shared residues with 6OEV)",
             ha='center', va='center', fontweight='bold', color="#a94442", fontsize=8.3,
             bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="#c9302c", lw=1.2))

    # -------------------------------------------------------------
    # PANEL B: True Set-Theoretic Euler Diagram (Non-contradictory)
    # -------------------------------------------------------------
    ax2 = fig.add_subplot(gs[0, 1])
    ax2.set_xlim(0, 100)
    ax2.set_ylim(0, 100)
    ax2.axis('off')
    ax2.set_title('(B) Epitope Comparison: Native PTCH1 vs. Regulatory PPI vs. C2',
                  fontweight='bold', fontsize=11.5)

    ax2.add_patch(patches.FancyBboxPatch(
        (1.5, 2), 97, 94, boxstyle="round,pad=1", ec="#cccccc", fc="#fafafa", lw=1.4))

    # Top takeaway banner
    ax2.text(50, 90, "Direct RSV contacts Lys45 & Tyr174 sit directly on the 5E1/HHIP regulatory surface",
             ha='center', va='center', fontweight='bold', color='#1b4f72', fontsize=8.4,
             bbox=dict(boxstyle="round,pad=0.4", fc="#ebf5fb", ec="#2980b9", lw=1.2))

    # 1. Native PTCH1 (6OEV) - Left, completely disjoint from C2 and Regulatory PPI
    ax2.add_patch(patches.Circle((22.5, 54), 17.5, ec='#c9302c', fc='#f9d6d5', lw=2.2, alpha=0.8))
    ax2.text(22.5, 65.5, "Native PTCH1\n(6OEV cryo-EM)", ha='center', va='center',
             fontweight='bold', color='#990000', fontsize=9.2)
    ax2.text(22.5, 48.5, "Cys24-Pro36\nLys38, Asp83\nAla108, Ile111\nSer112, Met114\nAsn115, Met160, Glu167",
             ha='center', va='center', fontsize=7.6, color='#333333', linespacing=1.28)

    # 2. Regulatory PPI Epitope (Yun et al. 2020) - Upper Right
    ax2.add_patch(patches.Circle((70, 63), 19.5, ec='#2e7d32', fc='#d5f9d6', lw=2.2, alpha=0.72))
    ax2.text(70, 74.5, "Regulatory PPI\n(3MXW & 3HO5)", ha='center', va='center',
             fontweight='bold', color='#1b5e20', fontsize=8.4)
    ax2.text(70, 61.5, "Leu42, Ala43, Lys87, Glu89\nArg123, His133, His140\nAsp147, Arg153, Ser177",
             ha='center', va='center', fontsize=7.5, color='#333333', linespacing=1.3)

    # 3. C2 Pocket - Lower Right (overlaps Regulatory PPI ONLY, disjoint from Native PTCH1)
    ax2.add_patch(patches.Circle((68, 30), 20.5, ec='#e67e22', fc='#fdebd0', lw=2.2, alpha=0.75))
    ax2.text(68, 31.5, "Gln46, Phe47, Asn50, Val51\nAla52, Glu53, Lys54, Trp172\nChain A: Phe73-Tyr80",
             ha='center', va='center', fontsize=7.5, color='#333333', linespacing=1.3)
    ax2.text(68, 17.5, "C2 Pocket\n(RSV & Robotnikinin)", ha='center', va='center',
             fontweight='bold', color='#a05a00', fontsize=8.3)

    # Overlap lens between Regulatory PPI (y >= 43.5) and C2 Pocket (y <= 50.5)
    ax2.text(69, 46.5, "5 Shared: Tyr44, Lys45, Tyr174, Glu176, His182",
             ha='center', va='center', fontweight='bold', color='#145a32', fontsize=7.8,
             bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="#2e7d32", lw=1.4), zorder=6)

    # Disjoint separation callout between Left circle and C2 circle
    ax2.annotate("", xy=(48, 34), xytext=(37.5, 44),
                 arrowprops=dict(arrowstyle='<->', color='#c9302c', lw=1.6, linestyle='dashed'))
    ax2.text(24.5, 22.5, "ZERO OVERLAP\n(0 shared residues;\n>= 18.57 A apart)",
             ha='center', va='center', fontweight='bold', color='#a94442', fontsize=8.0,
             bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="#c9302c", lw=1.2))

    # -------------------------------------------------------------
    # PANEL C: Comparative Ligand Profiles
    # -------------------------------------------------------------
    ax3 = fig.add_subplot(gs[1, 0])
    ax3.set_xlim(0, 100)
    ax3.set_ylim(0, 100)
    ax3.axis('off')
    ax3.set_title('(C) Ligand Engagement: Resveratrol vs. Robotnikinin Benchmark',
                  fontweight='bold', fontsize=11.5)

    ax3.add_patch(patches.FancyBboxPatch(
        (1.5, 2), 97, 94, boxstyle="round,pad=1", ec="#cccccc", fc="#fafafa", lw=1.4))

    # Resveratrol Card
    ax3.add_patch(patches.FancyBboxPatch(
        (5, 8), 42.5, 82, boxstyle="round,pad=1.2", ec="#2980b9", fc="#ebf5fb", lw=2))
    ax3.text(26.25, 84, "Resveratrol (RSV)", fontweight='bold', color="#1b4f72", fontsize=10.5, ha='center', va='center')
    ax3.plot([7, 45.5], [78.5, 78.5], color="#85c1e9", lw=1.2)
    rsv_bullets = (
        "- Vina / CB-Dock2 Score: -6.9 kcal/mol\n"
        "- Mean LJ-SR: -106.4 | Coul-SR: -64.0 kJ/mol\n"
        "- H-Bonds: 1-3 sustained (Lys45, Glu53)\n"
        "- Ligand RMSD: 0.20-0.64 nm (dynamic)\n"
        "- Pocket RMSF: 0.15-0.25 nm (rigid)\n"
        "- Rg: 2.53->2.30 nm (compaction)\n"
        "- SASA: 212->193 nm2\n"
        "  (less water-accessible surface)\n"
        "- Mode: Dynamic surface-scanning across\n"
        "  shallow basins (dG <= 8.43 kJ/mol)"
    )
    ax3.text(7.0, 74, rsv_bullets, fontsize=7.9, color="#1f2d3d", va='top', ha='left', linespacing=1.55)

    # Robotnikinin Card
    ax3.add_patch(patches.FancyBboxPatch(
        (52.5, 8), 42.5, 82, boxstyle="round,pad=1.2", ec="#27ae60", fc="#eafaf1", lw=2))
    ax3.text(73.75, 84, "Robotnikinin (Benchmark)", fontweight='bold', color="#145a32", fontsize=10.5, ha='center', va='center')
    ax3.plot([54.5, 93], [78.5, 78.5], color="#82e0aa", lw=1.2)
    rbn_bullets = (
        "- CB-Dock2 Score: -9.7 kcal/mol\n"
        "- Binding Site: Cavity 1 / C2 (identical)\n"
        "- Shared Contacts: All 26 C2 residues\n"
        "- Deep Groove: His134, Glu137,\n"
        "  Ser138, Glu176, His182\n"
        "- Reaches directly into Zn triad\n"
        "- Experimental Potency: IC50 ~ 3.1 uM\n"
        "- Mode: High-affinity pseudo-active\n"
        "  groove inhibitor"
    )
    ax3.text(54.5, 74, rbn_bullets, fontsize=7.9, color="#1f2d3d", va='top', ha='left', linespacing=1.55)

    # -------------------------------------------------------------
    # PANEL D: Conceptual Biological Model & Conclusions
    # -------------------------------------------------------------
    ax4 = fig.add_subplot(gs[1, 1])
    ax4.set_xlim(0, 100)
    ax4.set_ylim(0, 100)
    ax4.axis('off')
    ax4.set_title('(D) Biological Mechanism: Proposed Mode of Action',
                  fontweight='bold', fontsize=11.5)

    ax4.add_patch(patches.FancyBboxPatch(
        (1.5, 2), 97, 94, boxstyle="round,pad=1", ec="#cccccc", fc="#fafafa", lw=1.4))

    # Box 1: Disproven Hypothesis
    ax4.add_patch(patches.FancyBboxPatch(
        (5.5, 55), 89, 34, boxstyle="round,pad=1.2", ec="#c0392b", fc="#fadbd8", lw=1.8))
    ax4.text(50, 83, "[X] Direct Competitive PTCH1 Blockade (Ruled Out)",
             fontweight='bold', color="#922b21", fontsize=9.8, ha='center', va='center')
    ax4.plot([8, 92], [78, 78], color="#e6b0aa", lw=1.0)
    ax4.text(50, 66.5,
             "The native 6OEV cryo-EM complex binds PTCH1 via the palmitoylated N-terminus\n"
             "and an isolated globular patch (>= 18.57 A from C2; 0 shared residues).\n"
             "Resveratrol cannot sterically outcompete native PTCH1 recognition.",
             fontsize=8.3, color="#641e16", ha='center', va='center', linespacing=1.45)

    # Box 2: Supported Model
    ax4.add_patch(patches.FancyBboxPatch(
        (5.5, 8), 89, 41, boxstyle="round,pad=1.2", ec="#27ae60", fc="#d5f5e3", lw=1.8))
    ax4.text(50, 43.5, "[OK] Supported Model: Allosteric & Indirect Regulation",
             fontweight='bold', color="#196f3d", fontsize=9.8, ha='center', va='center')
    ax4.plot([8, 92], [38.5, 38.5], color="#a9dfbf", lw=1.0)
    ax4.text(8, 34.5,
             "1. Allosteric / Regulatory Surface Engagement: Resveratrol binds the 5E1/HHIP\n"
             "   regulatory hotspot (Lys45, Tyr174) and induces local complex compaction.\n"
             "2. Indirect Pathway Modulation: In cancer cells, Hh downregulation likely stems\n"
             "   from upstream transcriptional/epigenetic effects plus subtle allostery.",
             fontsize=8.3, color="#145a32", ha='left', va='top', linespacing=1.48)

    output_path = 'figures/figure4_structural_summary.png'
    plt.savefig(output_path, bbox_inches='tight')
    plt.close()
    print("Generated %s successfully!" % output_path)


if __name__ == '__main__':
    create_summary_figure()
