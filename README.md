# Resveratrol–Sonic Hedgehog (ShhN) Structural & Molecular Dynamics Investigation

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![GROMACS 2023.3](https://img.shields.io/badge/GROMACS-2023.3-green.svg)](https://www.gromacs.org/)
[![Force Field: CHARMM36](https://img.shields.io/badge/Force%20Field-CHARMM36-orange.svg)](https://www.charmm.org/)
[![PDB: 3M1N | 6OEV](https://img.shields.io/badge/PDB-3M1N%20%7C%206OEV-purple.svg)](https://www.rcsb.org/)

**Author:** Arunabha Pal (B.Sc. Research in Microbiology, St. Xavier's College (Autonomous), Kolkata)  
**Internship Supervision:** Dr. Pritha Bhattacharjee & Team, Environmental Epigenomics Lab, University of Calcutta  

---

## Biological Relevance: Why This Study Matters

### The Clinical Problem: Upstream vs. Downstream Hedgehog Targeting
The Hedgehog (Hh) signaling pathway is a master developmental regulator of embryonic patterning, neural tube formation, and stem cell maintenance. In adults, aberrant reactivation of **Sonic Hedgehog (SHH)** signaling drives basal cell carcinoma, medulloblastoma, and progression/stemness in colorectal, gastric, cervical, and pancreatic cancers.

While most clinical Hh inhibitors (e.g., vismodegib, sonidegib) target the downstream transducer **Smoothened (SMO)**, tumors rapidly acquire drug-resistant *SMO* mutations. Directly targeting the extracellular **SHH N-terminal signaling domain (ShhN)** upstream of receptor activation offers an orthogonal therapeutic strategy.

### The Mechanistic Paradox of Resveratrol
Cell-based cancer studies repeatedly report that **resveratrol** (*trans*-3,5,4′-trihydroxystilbene) downregulates *SHH*, *PTCH1*, *SMO*, and *GLI1* expression and suppresses cancer stem cell phenotypes. However, a critical mechanistic gap remained:

> **Does resveratrol physically bind human SHH to block its receptor Patched-1 (PTCH1), or does it engage an alternative allosteric/regulatory surface—or act purely through indirect transcriptional regulation?**

Rather than making an unverified claim that a docking score equals pathway inhibition, this project integrates **AutoDock Vina docking**, **CB-Dock2 pocket detection**, **10-ns all-atom GROMACS MD simulation**, and **comparative structural topology** against the native cryo-EM **SHH–PTCH1 complex (PDB: 6OEV)**, the **antibody 5E1 / HHIP regulatory epitope (PDB: 3MXW, 3HO5)**, and the **validated synthetic inhibitor Robotnikinin** to resolve resveratrol's structural mode of action.

![Structural Summary of Resveratrol-SHH Project](figures/figure4_structural_summary.png)

---

## Key Biological Findings

### 1. Resveratrol Does Not Directly Block the Native PTCH1 Interface (PDB: 6OEV)
* Cross-referencing the resveratrol contact residues (`Lys45, Gln46, Phe47, Ala52, Glu53, Lys54, Trp172, Tyr174` on Chain B; `Phe73, Lys74, Leu76, Thr77, Pro78, Tyr80` on Chain A) and the full CB-Dock2 **C2 pocket** against the native cryo-EM PTCH1 interface (**PDB: 6OEV**, 4.0 Å cutoff) yields **zero residue overlap**.
* **Quantitative 3D Separation:** Cartesian distance mapping (`scripts/calculate_6oev_distance.py`) places the simulated resveratrol centroid **18.57 Å** from the nearest globular PTCH1 contact residue (`Met160`), **29.52–30.04 Å** from distal globular contacts (`Asn115`, `Asp83`), and **>35 Å** from the palmitoylated N-terminal pincer-grasp tail (`Cys24–Lys38`).
* **Biological Implication:** Resveratrol cannot sterically outcompete the native SHH–PTCH1 receptor engagement. Cellular suppression of Hedgehog markers by resveratrol must therefore involve either allosteric/co-receptor modulation or indirect upstream/epigenetic pathways.

### 2. Convergence on a Validated Allosteric Regulatory Epitope & Robotnikinin Pocket
* Although distinct from the primary 6OEV PTCH1 interface, the predicted **C2 pocket** shares **5 exact residues** (`Tyr44, Lys45, Tyr174, Glu176, His182`) with the regulatory protein–protein interaction (PPI) surface mapped from neutralizing antibody **5E1 (PDB: 3MXW)** and endogenous antagonist **HHIP (PDB: 3HO5)** (Yun et al., 2020).
* Resveratrol forms direct contacts with **`Lys45` (conventional H-bond)** and **`Tyr174` (π–π T-shaped stacking)** on this regulatory surface.
* **Benchmarking with Robotnikinin:** Blind CB-Dock2 docking of **Robotnikinin** (a known ShhN small-molecule inhibitor, $\text{IC}_{50} \approx 3.1\ \mu\text{M}$) against `3M1N` converges on the **exact same Cavity 1 / C2 locus** (**−9.7 kcal/mol**), sharing all 26 peripheral C2 residues while extending deeper into the structural zinc-coordination triad (`His134, Glu137, Ser138, Glu176, His182`).

### 3. Dynamic Surface-Scanning vs. Rigid Lock-and-Key Binding (10-ns MD)
| Metric | Observed Value / Behavior | Biophysical Interpretation |
| :--- | :--- | :--- |
| **Vina / CB-Dock2 Score** | **−6.9 kcal/mol** (top 3 modes converged) | Moderate, reproducible predicted affinity at the C2 cleft |
| **Pocket Backbone RMSF** | **0.15–0.25 nm** (binding residues) | Binding pocket sits in a rigid structural core (mobile regions are restricted to free N-termini: `1.36–1.81 nm`) |
| **Ligand Positional RMSD** | **0.20–0.64 nm** (mean `0.33 nm`, no plateau) | Resveratrol dynamically samples multiple orientations rather than locking into a single rigid pose |
| **Compactness ($R_g$ & SASA)** | $R_g$: `2.53 → 2.30 nm`; SASA: `212 → 193 nm²` | Net complex compaction over the 10-ns trajectory |
| **Short-Range Energies** | **LJ-SR: −106.4 kJ/mol** \| **Coul-SR: −64.0 kJ/mol** | Persistently favorable, van der Waals-dominated interaction (`~−170.4 kJ/mol` combined) |
| **Hydrogen Bonds** | **1–3 sustained** (range 0–4) | Dynamic H-bond switching anchored around `Lys45` and `Glu53` |
| **PCA & Free Energy Landscape** | Multiple shallow basins ($\Delta G \le 8.43\text{ kJ/mol}$) | Entropically driven multi-state conformational sampling |

### 4. Crystallographic Interface vs. Latent Multimerization Pocket
* In PDB `3M1N`, ShhN crystallizes as a homodimer; Chain B contributes the core pseudo-active groove while Chain A (`Phe73–Tyr80`) forms a flanking hydrophobic wall.
* Rather than ignoring this two-chain contact, this project explicitly frames it as a testable structural hypothesis: *while the isolated monomer presents a shallower groove, physiological SHH multimerization on lipoprotein particles and heparan sulfate proteoglycans (HSPGs) may stabilize inter-protomer clefts accessible to amphiphilic polyphenols.*

---

## Trajectory & Energetic Diagnostics

### Multi-Panel MD Overview (RMSD, $R_g$, SASA, H-Bonds)
![Trajectory Overview](figures/figure1_trajectory_overview.png)

### Backbone Flexibility (RMSF) & Interaction Energy Decomposition
| Residue-Level Backbone Flexibility | Short-Range Interaction Energies |
| :---: | :---: |
| ![RMSF Profile](figures/figure2_rmsf_profile.png) | ![Interaction Energy](figures/figure3_interaction_energy.png) |

### Essential Dynamics (Cartesian PCA)
![PCA Projection](figures/PCA_plot.png)

---

## Repository Structure

```text
shh-resveratrol-structural-dynamics/
├── README.md                              # Project overview, biological relevance, and findings
├── LICENSE                                # MIT License
├── CITATION.cff                           # Citation metadata
├── .gitignore                             # Excludes multi-GB .xtc/.trr/.gro water trajectories
├── docs/
│   ├── RESEARCH_GAPS.md                   # Detailed analysis of the 4 biological research gaps
│   └── INTERNSHIP_REPORT_FINAL.md         # Complete technical report with verified parameters
├── scripts/
│   ├── analyze_interface_overlap.py       # Set-theoretic residue overlap (6OEV vs 3MXW vs Robotnikinin)
│   ├── calculate_6oev_distance.py         # 3D Cartesian distance from RSV centroid to 6OEV PTCH1 contacts
│   ├── plot_md_metrics.py                 # Generates publication-quality MD trajectory figures
│   ├── generate_summary_figure.py         # Generates the 4-panel structural summary schematic
│   ├── visualize_complex.pml              # PyMOL script highlighting chains, C2 pocket, Zn triad, and PPI overlap
│   └── pca.py                             # Original PCA scatter plotting script
├── figures/
│   ├── figure1_trajectory_overview.png    # RMSD, Rg, SASA, and H-bonds
│   ├── figure2_rmsf_profile.png           # C-alpha RMSF across Chains A & B
│   ├── figure3_interaction_energy.png     # Coul-SR vs. LJ-SR energy decomposition
│   ├── figure4_structural_summary.png     # Comprehensive biological & structural summary schematic
│   ├── PCA_plot.png                       # 2D projection onto PC1 and PC2
│   └── original/                          # Original XmGrace, Discovery Studio, and PyMOL exports
└── data/
    ├── docking/                           # AutoDock Vina config, PDBQTs, log.txt, CGenFF parameters (unl.itp/prm)
    ├── md_xvg/                            # Raw GROMACS analysis outputs (.xvg, PCA.csv, .xpm)
    ├── mdp/                               # GROMACS MD parameter files (em, nvt, npt, md, ie)
    └── structures/                        # 3M1N receptor, simulated final.pdb, average.pdb, topologies
```

---

## Reproducing the Analyses

All structural comparisons, distance calculations, and trajectory plots can be reproduced directly from the included scripts and raw `.xvg`/`.pdb` files (Python with `numpy` and `matplotlib`):

```bash
# 1. Verify residue overlaps across 6OEV, Yun et al. (3MXW/3HO5), Zn site, and Robotnikinin
python scripts/analyze_interface_overlap.py

# 2. Compute 3D Cartesian distances between simulated resveratrol and 6OEV PTCH1 contacts
python scripts/calculate_6oev_distance.py

# 3. Regenerate publication MD plots and the structural summary schematic
python scripts/plot_md_metrics.py
python scripts/generate_summary_figure.py
```

To inspect the 3D simulated complex (`final.pdb`) in **PyMOL**:
```text
pymol scripts/visualize_complex.pml
```

---

## Recommended Next Steps (Experimental & Computational Roadmap)
1. **Monomer Control:** Re-run CB-Dock2/Vina on isolated Chain A (`3M1N`) with the structural $\text{Zn}^{2+}$ ion retained to quantify how much Chain B–Chain A packing stabilizes the C2 cavity.
2. **Extended Sampling:** Extend production MD to 50–100 ns in triplicate (including an *apo* ShhN control) and compute MM/PBSA binding free energies (`gmx_MMPBSA`) to test whether resveratrol induces long-range allosteric shifts at the PTCH1 or HHIP/5E1 face.
3. **Biophysical Validation:** Perform Surface Plasmon Resonance (SPR) or Microscale Thermophoresis (MST) with purified recombinant ShhN ± resveratrol, alongside a GLI1-luciferase reporter assay to distinguish direct ShhN binding from downstream epigenetic effects.

---

## References
1. **Qi X et al.** (2018). *Structures of human Patched and its complex with native palmitoylated sonic hedgehog.* Nature, 560(7716), 128–132. (PDB: `6OEV`)
2. **Pepinsky RB et al.** (2000). *Mapping Sonic Hedgehog-Receptor Interactions by Steric Interference.* J Biol Chem, 275(15), 10995–11001. (PDB: `3M1N`)
3. **Yun J et al.** (2020). *Structure-based identification of potential inhibitors targeting Sonic Hedgehog protein–protein interactions.* Frontiers in Chemistry, 8, 415. (PDB: `3MXW`, `3HO5`)
4. **Stanton BZ et al.** (2009). *A small molecule that binds Hedgehog and inhibits its signaling.* Nature Chemical Biology, 5(3), 154–156. (Robotnikinin)
5. **Trott O & Olson AJ** (2010). *AutoDock Vina: improving the speed and accuracy of docking.* J Comput Chem, 31(2), 455–461.
6. **Abraham MJ et al.** (2015). *GROMACS: High performance molecular simulations.* SoftwareX, 1–2, 19–25.
