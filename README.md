# Resveratrol–Sonic Hedgehog (ShhN) Structural & Molecular Dynamics Investigation

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![GROMACS 2023.3](https://img.shields.io/badge/GROMACS-2023.3-green.svg)](https://www.gromacs.org/)
[![Force Field: CHARMM36](https://img.shields.io/badge/Force%20Field-CHARMM36-orange.svg)](https://www.charmm.org/)
[![PDB: 3M1N | 6OEV](https://img.shields.io/badge/PDB-3M1N%20%7C%206OEV-purple.svg)](https://www.rcsb.org/)

**Author:** Arunabha Pal (B.Sc. Research in Microbiology, St. Xavier's College (Autonomous), Kolkata)  
**Internship Supervision:** Dr. Pritha Bhattacharjee & Team, Environmental Epigenomics Lab, University of Calcutta  

---

## 1. Biological Relevance: Why This Study Matters

### The Clinical Problem: Upstream vs. Downstream Hedgehog Targeting
The Hedgehog (Hh) signaling pathway is an evolutionarily conserved developmental pathway that governs embryonic patterning, neural tube formation, and adult stem cell maintenance. In adults, aberrant reactivation of **Sonic Hedgehog (SHH)** signaling drives basal cell carcinoma, medulloblastoma, and progression, epithelial–mesenchymal transition (EMT), and cancer stem cell survival in pancreatic, colorectal, gastric, cervical, and renal malignancies.

Current clinical Hh inhibitors (e.g., vismodegib, sonidegib) target the downstream G-protein-coupled-receptor-like transducer **Smoothened (SMO)**, where tumors frequently acquire drug-resistant *SMO* mutations. Engaging the extracellular **SHH N-terminal signaling domain (ShhN)** upstream of receptor activation offers an orthogonal therapeutic strategy—exemplified by the small-molecule ShhN inhibitor **Robotnikinin** ($K_d \approx 3.1\ \mu\text{M}$, Stanton et al., 2009) and pyrimidine-based ShhN protein–protein interaction (PPI) inhibitors (Yun et al., 2020).

### The Mechanistic Paradox of Resveratrol
Multiple cancer studies demonstrate that the dietary polyphenol **resveratrol** (*trans*-3,5,4′-trihydroxystilbene) downregulates *SHH*, *PTCH1*, *SMO*, and *GLI1* expression and suppresses tumor proliferation and hypoxia-driven invasion. Yet non-cancerous/fibroblast models also show context-dependent Hh modulation via **SIRT1**, leaving a fundamental structural question unanswered:

> **Does resveratrol directly bind human SHH to sterically block its primary receptor Patched-1 (PTCH1), or does it engage an alternative allosteric/regulatory surface—or act predominantly through indirect transcriptional mechanisms?**

Rather than overclaiming that a docking score proves direct pathway inhibition, this project combines **PDB structure preparation and chain curation**, **blind pocket detection (CB-Dock2)**, **targeted molecular docking & 2D interaction profiling (AutoDock Vina & BIOVIA Discovery Studio)**, **10-ns all-atom MD simulation (GROMACS/CHARMM36)**, and **quantitative topological comparison** against:
1. The native cryo-EM **SHH–PTCH1 receptor complex** (`PDB: 6OEV`, Qi et al., *Nature* 2018),
2. The **antibody 5E1 / HHIP regulatory PPI surface** (`PDB: 3MXW`, `3HO5`; Yun et al., *Front. Chem.* 2020), and
3. The benchmark small-molecule ShhN inhibitor **Robotnikinin**.

![Structural Summary of Resveratrol-SHH Project](figures/figure4_structural_summary.png)

---

## 2. Structure Preparation, PDB Processing & Chain Editing

Careful curation of crystal and cryo-EM coordinates was essential before docking, MD, and interface mapping:

### 2.1 Docking & MD Receptor Preparation (`PDB: 3M1N`)
* **Raw Crystal Structure (`data/structures/Receptor.pdb`):** Human ShhN at 1.85 Å resolution containing two crystallographic protomers: **Chain A** (residues `25–188`) and **Chain B** (residues `23–190`). The asymmetric unit also contains crystallographic water molecules (`HOH`), crystallization sulfate ions (`SO4`), and structural zinc ions (`ZN`) coordinated on both chains (`His140`, `Asp147`, `Glu176`, `His182`).
* **Cleaning & Chain Retention (`receptor_clean.pdb` → `receptor_clean.pdbqt`):** Using AutoDock Tools 1.5.6, all non-protein heteroatoms (`HOH`, `SO4`, and `ZN`) were removed for standard rigid-receptor docking, polar hydrogens were added, and Kollman partial charges were assigned. **Both Chain A and Chain B were retained** rather than deleting Chain B, preserving the inter-protomer cleft (`C2`) so its interfacial binding geometry could be evaluated explicitly.
* **MD Topology Construction:** In GROMACS 2023.3 (`gmx pdb2gmx`), `Chain A` and `Chain B` were parameterized separately under **CHARMM36 (July 2022)** (`topol_Protein_chain_A.itp`, `topol_Protein_chain_B.itp`), while resveratrol (`UNL`) was parameterized with **CGenFF** (`unl.itp`, `unl.prm`). Missing terminal residues outside the resolved crystal construct were not modeled.

| PyMOL View of Processed `3M1N` Receptor (Chains A & B) |
| :---: |
| ![PyMOL Visual of 3M1N Receptor](figures/pymol%20visual%20of%20receptor.png) |

### 2.2 Cryo-EM Interface Chain Mapping (`PDB: 6OEV`)
* **Why Chain Editing/Filtering Was Required:** In the loaded cryo-EM `6OEV` structure (native palmitoylated human ShhN bound to human PTCH1), the file's chain labels differed from author chain labels in text descriptions and included additional complex components. Inspecting the structure in PyMOL established the exact mapping:
  * **Chain A:** Human **PTCH1** receptor
  * **Chain C:** Native lipidated **ShhN** ligand (including `PLM 23` N-terminal palmitoyl modification)
  * **Chains B & D:** Other complex components
* **Targeted Interface Extraction:** To isolate only the direct physiological receptor contacts without interference from chains B and D, selection was restricted to `select SHH_PTCH_interface, byres (chain C within 4.0 of chain A)`, extracting the **23 PTCH1-contacting ShhN residues** (`PLM23, Cys24–Pro36, Lys38, Asp83, Ala108, Ile111, Ser112, Met114, Asn115, Met160, Glu167`). Because mature ShhN sequence numbering is identical between `3M1N` and `6OEV`, residue-to-residue mapping and 3D Cartesian distance checks could be performed directly.

---

## 3. Pocket Identification & Molecular Docking (Pre-MD Rationale)

Before committing computational resources to MD simulation, **blind cavity detection** and **targeted docking** were used to identify and justify the **C2 pocket** as the candidate binding locus.

### 3.1 Why Pocket C2 Was Selected
1. **Consensus Cavity Detection:** DogSiteScorer, CASTp, and **CB-Dock2** independently detected the **C2 pocket** (`676 Å³` volume, `16 × 12 × 10 Å` cavity size, centered at `(3, 3, 21) Å`), returning a CB-Dock2 Vina score of **−6.9 kcal/mol**.
2. **Targeted AutoDock Vina Grid:** A `24 × 17 × 25 Å` search box centered at `(5.191, 1.523, 20.517) Å` (only **2.7 Å** from the CB-Dock2 C2 centroid, exhaustiveness = `8`, energy range = `4`) produced **9 converging poses** (`data/docking/log.txt`):

| Vina Mode | Affinity (kcal/mol) | RMSD l.b. (Å) | RMSD u.b. (Å) |
| :---: | :---: | :---: | :---: |
| **1 (Selected for MD)** | **−6.9** | 0.000 | 0.000 |
| 2 | −6.9 | 5.020 | 5.739 |
| 3 | −6.9 | 0.135 | 2.322 |
| 4 | −6.8 | 4.958 | 6.035 |
| 5 | −6.7 | 4.284 | 8.906 |
| 6–9 | −6.6 | 4.284–5.098 | 7.913–8.811 |

### 3.2 2D Intermolecular Interaction Profile (BIOVIA Discovery Studio)
Visualizing Mode 1 (`-6.9 kcal/mol`) in BIOVIA Discovery Studio (`figures/final.png`) confirmed multi-modal stabilization across both protomers, justifying this complex as the starting structure (`complex.gro`) for the 10-ns MD simulation:

| Interaction Type | Chain B Residues | Chain A Residues | Structural Role |
| :--- | :--- | :--- | :--- |
| **Conventional H-Bonds** | `Lys45`, `Glu53` | — | Anchor the 3,5-dihydroxy and 4′-hydroxy phenolic groups |
| **π–π T-Shaped Stacking** | `Phe47`, `Tyr174` | — | Aromatic sandwiching of resveratrol's phenolic ring |
| **π-Alkyl Contacts** | `Ala52`, `Lys45` | `Tyr80` | Hydrophobic ring stabilization across the inter-chain cleft |
| **van der Waals Contacts** | `Gln46`, `Lys54`, `Trp172` | `Phe73`, `Lys74`, `Leu76`, `Thr77`, `Pro78` | Shape complementarity within the C2 wall |

![Discovery Studio 2D Interaction Diagram of Resveratrol in ShhN C2 Pocket](figures/final.png)

### 3.3 Benchmarking Against Robotnikinin (CB-Dock2)
Blind CB-Dock2 docking of the validated ShhN inhibitor **Robotnikinin** against `3M1N` identified five cavities (`-9.7`, `-8.8`, `-7.7`, `-6.7`, and `-5.9 kcal/mol`). Its top-ranked pose (**Cavity 1: −9.7 kcal/mol, volume 716 Å³, center `(2.815, 3.464, 21.189) Å`**) targets the **exact same C2 pocket**, sharing all **26/26** peripheral C2 residues while extending deeper into the pseudo-active zinc groove (`His134`, `Glu137`, `Ser138`, `Glu176`, `His182`).

---

## 4. Key Biological Findings & Quantitative Structural Comparisons

### 4.1 Zero Overlap & ≥18.57 Å Separation from Native PTCH1 (`PDB: 6OEV`)
* Cross-referencing both the 14 direct resveratrol contacts and the 26-residue C2 pocket against the 23 PTCH1-contacting residues in `6OEV` yields **zero residue overlap** ($\mathcal{R}_{\text{RSV}} \cap \mathcal{R}_{\text{PTCH1, 6OEV}} = \varnothing$).
* **Quantitative Distance Mapping (`scripts/calculate_6oev_distance.py`):** In the simulated complex (`data/structures/final.pdb`), the resveratrol centroid `(5.669, 3.801, 25.044) Å` is physically separated from every globular PTCH1 recognition residue on Chain B:
  * **Nearest globular contact (`Met160`):** **18.57 Å** (`Glu167`: **20.41 Å**; `Ala108`: **25.38 Å**; `Ser112`: **25.85 Å**; `Ile111`: **27.86 Å**; `Met114`: **28.55 Å**; `Asn115`: **29.52 Å**; `Asp83`: **30.04 Å**).
  * **N-terminal palmitoylation anchor (`Cys24–Lys38`):** **>35 Å** away.

### 4.2 Overlap with the Regulatory 5E1/HHIP Epitope (`3MXW` / `3HO5`)
* Although spatially separated from the direct `6OEV` PTCH1 contact zone, the C2 pocket shares **5 exact residues** (`Tyr44`, `Lys45`, `Tyr174`, `Glu176`, `His182`) with the regulatory PPI surface mapped from neutralizing antibody **5E1 (`3MXW`)** and **HHIP (`3HO5`)** (Yun et al., 2020).
* Resveratrol directly contacts **`Lys45`** and **`Tyr174`** on this regulatory epitope, while the surrounding C2 wall includes zinc-coordinating residues **`Glu176`** and **`His182`**.

### 4.3 Biophysical & Dynamic Behavior Across the 10-ns MD Simulation

| Metric | Observed Value / Behavior | Biophysical Interpretation |
| :--- | :--- | :--- |
| **Vina / CB-Dock2 Score** | **−6.9 kcal/mol** (top 3 modes converged) | Reproducible moderate affinity at the inter-chain C2 pocket |
| **Pocket Backbone RMSF** | **0.15–0.25 nm** (binding residues) | Binding pocket sits in a rigid structural core (high mobility is confined to free N-termini: `1.36–1.81 nm`) |
| **Ligand Positional RMSD** | **0.20–0.64 nm** (mean `0.33 nm`, no plateau) | Resveratrol dynamically samples multiple orientations rather than locking into one rigid pose |
| **Radius of Gyration ($R_g$)** | **2.53 → 2.30 nm** (min at ~7.5 ns; final `2.49 nm`) | Net structural compaction of the complex during the trajectory |
| **SASA (Solvent-Accessible Surface Area)** | **200 → 212 → 193 nm²** (overall decline) | **SASA reduction indicates tighter protein–ligand interaction:** as the complex compacts, less surface area remains exposed to bulk water action, reflecting productive hydrophobic burial rather than dissociation |
| **Short-Range Energies** | **LJ-SR: −106.4 kJ/mol** \| **Coul-SR: −64.0 kJ/mol** | Persistently favorable, van der Waals-dominated short-range interaction (`~−170.4 kJ/mol` combined) |
| **Hydrogen Bonds** | **1–3 sustained** (range `0–4`) | Dynamic H-bond switching anchored around `Lys45` and `Glu53` |
| **PCA & Free Energy Landscape** | Multiple shallow basins ($\Delta G \le 8.43\text{ kJ/mol}$) | Entropically driven multi-state conformational sampling across a compact manifold |

### 4.4 Crystallographic Interface vs. Latent Multimerization Pocket
Because `3M1N` is a crystallographic homodimer, `Chain B` supplies the core pseudo-active groove while `Chain A` (`Phe73–Tyr80`) forms a capping wall. While isolated monomeric ShhN would present a shallower groove (a testable control for future work), physiological SHH forms multimeric complexes on lipoprotein particles and heparan sulfate proteoglycans (HSPGs) during morphogen transport—raising the hypothesis that quaternary SHH assemblies expose inter-protomer pockets accessible to amphiphilic polyphenols.

---

## 5. Trajectory & Energetic Diagnostics

### Multi-Panel MD Overview (RMSD, $R_g$, SASA, H-Bonds)
![Trajectory Overview](figures/figure1_trajectory_overview.png)

### Backbone Flexibility (RMSF) & Interaction Energy Decomposition
| Residue-Level Backbone Flexibility | Short-Range Interaction Energies |
| :---: | :---: |
| ![RMSF Profile](figures/figure2_rmsf_profile.png) | ![Interaction Energy](figures/figure3_interaction_energy.png) |

### Essential Dynamics (Cartesian PCA)
![PCA Projection](figures/PCA_plot.png)

---

## 6. Conclusion & Literature Feasibility

### Synthesis of Findings
This project began with a straightforward biological hypothesis: given cell-based reports that resveratrol suppresses Hedgehog pathway markers (*SHH*, *PTCH1*, *SMO*, *GLI1*), we first tested whether resveratrol could bind directly to human ShhN and sterically obstruct the **native SHH–PTCH1 receptor interface (`PDB: 6OEV`)**.

Cross-referencing our blind pocket detection (`CB-Dock2`), targeted docking (`AutoDock Vina`: `-6.9 kcal/mol`), and 2D interaction profiling (`BIOVIA Discovery Studio`) against the `6OEV` cryo-EM structure **ruled out direct competitive PTCH1 blockade**: resveratrol's C2 binding cleft shares **0 residues** with `6OEV` and sits **18.57 Å** from the nearest globular PTCH1 contact (`Met160`) and **>35 Å** from the palmitoylated N-terminal pincer-grasp tail.

Instead, integrating three additional structural datasets connected the dots:
1. **Convergence with Regulatory Epitopes (`3MXW` / `3HO5`):** The C2 pocket shares **5 residues** (`Tyr44`, `Lys45`, `Tyr174`, `Glu176`, `His182`) with the 5E1 antibody / HHIP regulatory surface targeted by Yun et al. (2020), with resveratrol directly engaging **`Lys45`** and **`Tyr174`**.
2. **Convergence with Robotnikinin:** Blind docking of the validated ShhN inhibitor **Robotnikinin** (`-9.7 kcal/mol`, Stanton et al., 2009) landed in the **identical Cavity 1 / C2 cleft**, extending deeper into the zinc-coordinating triad (`His134`, `Glu137`, `Ser138`, `Glu176`, `His182`).
3. **Dynamic Surface-Scanning & Solvent Burial (10-ns MD):** MD confirmed that the protein pocket is structurally rigid (`RMSF 0.15–0.25 nm`) while resveratrol dynamically samples shallow energy minima (`RMSD 0.20–0.64 nm`, $\Delta G \le 8.43\text{ kJ/mol}$), driving **net compaction ($R_g: 2.53 \rightarrow 2.30\text{ nm}$)** and **SASA reduction ($212 \rightarrow 193\text{ nm}^2$)**—reflecting reduced water-accessible surface area and sustained van der Waals burial (`LJ-SR: -106.4 kJ/mol`).

### Literature Verification & Scientific Feasibility
Published biochemical and structural studies support the feasibility and novelty of this framing:
* **Why `3M1N` vs. `6OEV` Matters:** Qi et al. (*Nature*, 2018) proved that native PTCH1 binding is dominated by the N-terminal palmitate insertion, whereas pre-cryo-EM virtual screens (Yun et al., *Front. Chem.*, 2020) targeted the globular 5E1/HHIP pseudo-active groove (`3MXW`/`3HO5`) and still yielded active cellular inhibitors (e.g., `7_3d3`, $\text{IC}_{50} = 0.4\ \mu\text{M}$). Reconciling these two structural regimes is a real, publishable distinction.
* **Why Resveratrol's Mechanism Needs Nuance:** While cancer studies show resveratrol suppresses `SHH`, `PTCH1`, `SMO`, and `GLI1` expression, fibroblast studies also implicate indirect `SIRT1`-dependent regulation. Demonstrating that resveratrol cannot directly block `6OEV` PTCH1 binding—but can weakly/dynamically engage the `5E1/HHIP/Robotnikinin` regulatory cleft—provides an honest, experimentally testable mechanistic bridge between docking and cellular phenotypes.

---

## 7. Repository Structure & Reproducibility

```text
shh-resveratrol-structural-dynamics/
├── README.md                              # Project overview, docking-to-MD pipeline, and conclusions
├── LICENSE                                # MIT License
├── CITATION.cff                           # Citation metadata
├── .gitignore                             # Excludes multi-GB .xtc/.trr/.tpr/.gro water trajectories
├── docs/
│   ├── RESEARCH_GAPS.md                   # Detailed analysis of the 4 biological research gaps
│   └── INTERNSHIP_REPORT_FINAL.md         # Complete technical report with verified parameters
├── scripts/
│   ├── analyze_interface_overlap.py       # Set-theoretic residue overlap (6OEV vs 3MXW vs Robotnikinin)
│   ├── calculate_6oev_distance.py         # 3D Cartesian distance from RSV centroid to 6OEV PTCH1 contacts
│   ├── plot_md_metrics.py                 # Generates publication-quality MD trajectory figures
│   ├── generate_summary_figure.py         # Generates the 4-panel structural summary schematic
│   ├── visualize_complex.pml              # PyMOL script highlighting chains, C2 pocket, Zn triad, and PPI overlap
│   └── pca.py                             # PCA scatter plotting script
├── figures/
│   ├── final.png                          # BIOVIA Discovery Studio 2D interaction diagram (Mode 1)
│   ├── pymol visual of receptor.png       # PyMOL visualization of the 3M1N receptor dimer
│   ├── figure1_trajectory_overview.png    # RMSD, Rg, SASA, and H-bonds
│   ├── figure2_rmsf_profile.png           # C-alpha RMSF across Chains A & B
│   ├── figure3_interaction_energy.png     # Coul-SR vs. LJ-SR energy decomposition
│   ├── figure4_structural_summary.png     # Comprehensive biological & structural summary schematic
│   ├── PCA_plot.png                       # 2D projection onto PC1 and PC2
│   └── original/                          # Original XmGrace, Discovery Studio, and PyMOL exports
└── data/
    ├── docking/                           # AutoDock Vina config, PDBQTs, log.txt, CGenFF parameters (unl.itp/prm)
    ├── md_xvg/                            # Raw GROMACS analysis outputs (.xvg, PCA.csv, .xpm, free_energy.pdf)
    ├── mdp/                               # GROMACS MD parameter files (em, nvt, npt, md, ie)
    └── structures/                        # 3M1N receptor, simulated final.pdb, average.pdb, topologies
```

### Reproduce Structural & Trajectory Analyses
```bash
python scripts/analyze_interface_overlap.py
python scripts/calculate_6oev_distance.py
python scripts/plot_md_metrics.py
python scripts/generate_summary_figure.py
```

---

## 8. Recommended Next Steps
1. **Monomer + Zinc Control:** Re-docking of resveratrol should be done onto isolated `Chain A` (`3M1N`) with the structural $\text{Zn}^{2+}$ ion preserved to quantify how much the `Chain A–B` crystal interface stabilizes C2.
2. **Extended Sampling & MM/PBSA:** Extension of MD to 50–100 ns in triplicate can be done alongside an *apo* ShhN control and then `gmx_MMPBSA` can be run to quantify binding free energy ($\Delta G_{\text{bind}}$).
3. **Biophysical & Cellular Validation:** Testing direct ShhN binding by SPR or MST (analogous to Stanton et al., 2009) along with decoupling extracellular ShhN engagement from downstream `SIRT1`/transcriptional effects using a `GLI1`-luciferase assay ± purmorphamine/SAG rescue are valid future modifications of the project.

---

## 9. References
1. **Qi X, Schmiege P, Coutavas E, Wang J, Li X** (2018). *Structures of human Patched and its complex with native palmitoylated sonic hedgehog.* Nature, 560(7716), 128–132. (PDB: `6OEV`)
2. **Pepinsky RB et al.** (2000). *Mapping Sonic Hedgehog-Receptor Interactions by Steric Interference.* J Biol Chem, 275(15), 10995–11001. (PDB: `3M1N`)
3. **Yun T, Wang J, Yang J, Huang W, Lai L, Tan W, Liu Y** (2020). *Discovery of Small Molecule Inhibitors Targeting the Sonic Hedgehog.* Frontiers in Chemistry, 8, 415. (PDB: `3MXW`, `3HO5`)
4. **Stanton BZ, Peng LF, Maloof N, et al.** (2009). *A small molecule that binds Hedgehog and inhibits its signaling.* Nature Chemical Biology, 5(3), 154–156. (Robotnikinin)
5. **Hitzenberger M et al.** (2017). *Molecular Dynamics Simulations of Sonic Hedgehog Complexes.* (Structural modeling of ShhN pseudo-active site & Robotnikinin interactions).
6. **Trott O & Olson AJ** (2010). *AutoDock Vina: improving the speed and accuracy of docking.* J Comput Chem, 31(2), 455–461.
7. **Abraham MJ et al.** (2015). *GROMACS: High performance molecular simulations.* SoftwareX, 1–2, 19–25.
