# Analysis of Binding Interactions of Resveratrol with Human Sonic Hedgehog (SHH) Protein Using Molecular Dynamics Simulation

**Internship Research Project Report**  
**Author**: Arunabha Pal  
**Degree / Institution**: B.Sc. Research in Microbiology, St. Xavier's College (Autonomous), Kolkata  
**Internship Supervision**: Dr. Pritha Bhattacharjee & Team, Environmental Epigenomics Lab, University of Calcutta

---

## Abstract
Sonic Hedgehog (SHH) is a morphogenetic signaling protein essential for embryonic development and tissue patterning, whose aberrant reactivation drives tumorigenesis across multiple human cancers. Although the dietary polyphenol resveratrol has been widely documented to suppress Hedgehog pathway activity in cancer models, its capacity to directly engage the SHH signaling domain (ShhN) has remained structurally unresolved. In this study, we investigated the binding affinity, dynamic stability, and epitope topology of the resveratrol–ShhN complex using structure curation and chain mapping, blind pocket prediction (CB-Dock2), molecular docking (AutoDock Vina), 2D interaction profiling (BIOVIA Discovery Studio), and a 10-ns all-atom molecular dynamics (MD) simulation in GROMACS 2023.3 with the CHARMM36 force field. AutoDock Vina and CB-Dock2 independently converged on an inter-chain cleft (`C2`) on the ShhN dimer (PDB ID: `3M1N`, both chains A and B retained) with an affinity of $-6.9\text{ kcal/mol}$, stabilized by hydrogen bonds to Lys45(B) and Glu53(B), $\pi\text{–}\pi$ T-shaped stacking with Phe47(B) and Tyr174(B), and extensive van der Waals contacts. Over the 10-ns trajectory, the complex maintained a persistently favorable short-range interaction energy (mean $-170.4\text{ kJ/mol}$, dominated by Lennard-Jones van der Waals terms of $-106.4\text{ kJ/mol}$) and sustained 1–3 dynamic hydrogen bonds, accompanied by net structural compaction ($R_g$ reduced from 2.53 to 2.30 nm) and reduced solvent-accessible surface area (SASA declining from 212 to 193 nm²), indicating reduced surface availability for bulk water interaction and tighter complex burial. Residue-level RMSF profiling demonstrated that the binding site sits within a rigid structural core (RMSF 0.15–0.25 nm), while the ligand explores multiple metastable orientations (RMSD 0.20–0.64 nm; Gibbs landscape $\Delta G \le 8.43\text{ kJ/mol}$). Crucially, structural cross-referencing against the native cryo-EM SHH–PTCH1 complex (PDB: `6OEV`, Chain C vs. Chain A) revealed zero residue overlap with the primary receptor interface and a spatial separation of 18.57–30.04 Å from globular PTCH1 contacts. Conversely, the C2 pocket shares five residues (Tyr44, Lys45, Tyr174, Glu176, His182) with the antibody 5E1/HHIP-defined regulatory surface (Yun et al., 2020) and aligns with the binding pocket of the synthetic inhibitor Robotnikinin ($-9.7\text{ kcal/mol}$). These results demonstrate that resveratrol does not directly block the canonical PTCH1 receptor pincer grasp, but rather acts as an entropically dynamic surface-scanner targeting an allosteric/regulatory pseudo-active site groove.

---

## 1. Introduction
The Hedgehog (Hh) signaling cascade is an evolutionarily conserved developmental pathway governing cell proliferation, fate specification, and adult tissue homeostasis. Sonic Hedgehog (SHH) is the principal morphogen among mammalian homologs (SHH, IHH, DHH), responsible for patterning the central nervous system, limb buds, and craniofacial structures.

The active signaling moiety is the 19-kDa N-terminal domain (ShhN), produced by autoproteolytic cleavage and dual lipidation (N-palmitoylation and C-cholesteroylation). ShhN binds the twelve-pass transmembrane receptor Patched-1 (PTCH1), relieving PTCH1-mediated inhibition of the GPCR-like transducer Smoothened (SMO). Derepressed SMO initiates intracellular signaling that activates GLI zinc-finger transcription factors (GLI1/2/3), inducing downstream target genes such as *PTCH1*, *GLI1*, and *CCND1*. Aberrant activation of Hedgehog signaling is a validated hallmark of basal cell carcinoma, medulloblastoma, and cancers of the colon, stomach, cervix, and pancreas.

Resveratrol (*trans*-3,5,4′-trihydroxystilbene) is a natural phytoalexin known for antioxidant, antiproliferative, and anti-inflammatory activities. Cell-based cancer studies report that resveratrol downregulates *SHH*, *PTCH1*, *SMO*, and *GLI1* expression, reversing proliferative, migratory, and cancer-stem-cell phenotypes. However, fibroblast studies also point to indirect SIRT1-mediated pathway modulation, leaving open whether resveratrol physically binds SHH to block PTCH1 engagement. This study evaluates the physical resveratrol–ShhN interaction via docking, MD simulation, and comparative structural mapping against `6OEV` (SHH–PTCH1), `3MXW`/`3HO5` (SHH–5E1/HHIP), and Robotnikinin.

---

## 2. Materials and Methods

### 2.1 Receptor Preparation, PDB Processing & Chain Editing
* **3M1N Crystal Structure (`Receptor.pdb` → `receptor_clean.pdb` → `receptor_clean.pdbqt`):** The human ShhN crystal structure (PDB ID: **3M1N**, resolution $1.85\ \text{\AA}$) was retrieved from RCSB PDB. The asymmetric unit contains two copies of ShhN: **Chain A** (residues 25–188) and **Chain B** (residues 23–190), alongside crystallographic waters (`HOH`), crystallization sulfate ions (`SO4`), and structural zinc ions (`ZN`) on both chains. During AutoDock Tools 1.5.6 preparation, all `HOH`, `SO4`, and `ZN` heteroatoms were stripped, polar hydrogens were added, and Kollman charges were assigned. Crucially, **both Chain A and Chain B were retained** in `receptor_clean.pdb` and `receptor_clean.pdbqt` so that the inter-protomer cleft (`C2`) remained intact for docking and MD evaluation. Missing terminal residues outside the crystal construct were not modeled.
* **Ligand Preparation:** The 3D coordinates of resveratrol (PubChem CID: 445154; $\text{C}_{14}\text{H}_{12}\text{O}_3$, 29 atoms) were obtained in SDF format, converted and energy-minimized in Avogadro, assigned Gasteiger charges, and saved in PDBQT format with five active torsions (`ligand_minimized.pdbqt`).
* **6OEV Cryo-EM Chain Mapping in PyMOL:** In the loaded `6OEV` cryo-EM structure (native palmitoylated human ShhN bound to human PTCH1), file chain IDs differed from text descriptions and contained additional chains. Visual and coordinate inspection in PyMOL established the exact chain assignment: **Chain A = PTCH1**, **Chain C = native lipidated ShhN** (including `PLM 23` palmitoyl group), and **Chains B & D = auxiliary complex components**. Interface extraction was therefore explicitly restricted via `select SHH_PTCH_interface, byres (chain C within 4.0 of chain A)`, isolating the 23 PTCH1-contacting ShhN residues without interference from Chains B/D.

### 2.2 Pocket Prediction, Molecular Docking & 2D Interaction Analysis
Blind pocket prediction was performed using DogSiteScorer, CASTp, and **CB-Dock2**, which identified **Pocket C2** (`676 Å³` volume, `16 × 12 × 10 Å` size, centered at `(3, 3, 21) Å`, score `−6.9 kcal/mol`). Targeted docking in **AutoDock Vina** used a `24 × 17 × 25 Å` grid box centered at `(5.191, 1.523, 20.517) Å` (`2.7 Å` from the C2 center), exhaustiveness `8`, and energy range `4`. All nine binding modes were evaluated, and Mode 1 (`−6.9 kcal/mol`) was profiled in **BIOVIA Discovery Studio Visualizer** (`figures/final.png`) and selected as the input complex for MD. For benchmarking, **Robotnikinin** was blindly docked against `3M1N` via CB-Dock2.

### 2.3 Molecular Dynamics Simulation
All-atom MD simulation was performed using **GROMACS 2023.3** with the **CHARMM36 (July 2022)** force field. Chains A and B were parameterized separately (`topol_Protein_chain_A.itp`, `topol_Protein_chain_B.itp`), and resveratrol (`UNL`) was parameterized with CGenFF (`unl.itp`, `unl.prm`). The complex was solvated in a cubic TIP3P water box (`1.2 nm` solute-to-box margin) under periodic boundary conditions and neutralized with $208\ \text{Na}^+$ and $214\ \text{Cl}^-$ ions.

Energy minimization via steepest descent ($F_{\text{max}} < 1000\ \text{kJ/mol/nm}$) converged in 793 steps ($E_{\text{pot}} = -3.6089 \times 10^6\ \text{kJ/mol}$). Two-step equilibration under heavy-atom position restraints followed:
1. **NVT:** 100 ps (50,000 steps, 2 fs) at $300\ \text{K}$ using the V-rescale thermostat ($\tau_t = 0.1\ \text{ps}$).
2. **NPT:** 100 ps (50,000 steps, 2 fs) at $300\ \text{K}$ and $1.0\ \text{bar}$ using V-rescale thermostat and Berendsen barostat ($\tau_p = 2.0\ \text{ps}$, compressibility $4.5 \times 10^{-5}\ \text{bar}^{-1}$).

Production MD ran for **10 ns** (5,000,000 steps, $\Delta t = 2\ \text{fs}$) at $300\ \text{K}$ (V-rescale) and $1.0\ \text{bar}$ (Parrinello-Rahman). Long-range electrostatics used PME (order 4, $0.16\ \text{nm}$ grid, $1.2\ \text{nm}$ cutoff), van der Waals used a force-switch modifier ($1.0\text{–}1.2\ \text{nm}$), and H-bonds were constrained with LINCS.

### 2.4 Trajectory & Essential Dynamics Analysis
PBC-corrected trajectories were analyzed using `gmx rms`, `gmx rmsf`, `gmx gyrate`, `gmx sasa`, `gmx hbond`, `gmx energy` (Coul-SR and LJ-SR), `gmx covar`, `gmx anaeig`, and `gmx sham` ($\Delta G(X) = -k_B T \ln P(X)$).

---

## 3. Results

### 3.1 Pre-MD Docking & 2D Interaction Architecture
AutoDock Vina produced nine binding modes from `−6.6` to `−6.9 kcal/mol`, with the top three poses converging at `−6.9 kcal/mol`. BIOVIA Discovery Studio analysis of Mode 1 revealed:
* **Conventional Hydrogen Bonds:** `Lys45(B)`, `Glu53(B)`
* **$\pi$–$\pi$ T-Shaped Stacking:** `Phe47(B)`, `Tyr174(B)`
* **$\pi$-Alkyl Contacts:** `Ala52(B)`, `Lys45(B)`, `Tyr80(A)`
* **van der Waals Contacts:** `Gln46(B)`, `Lys54(B)`, `Trp172(B)`, `Phe73(A)`, `Lys74(A)`, `Leu76(A)`, `Thr77(A)`, `Pro78(A)`

Blind CB-Dock2 docking of **Robotnikinin** produced five cavities (`−9.7`, `−8.8`, `−7.7`, `−6.7`, and `−5.9 kcal/mol`), with Cavity 1 (`−9.7 kcal/mol`, `716 Å³`, centered at `(2.815, 3.464, 21.189) Å`) coinciding directly with the C2 cleft (`26/26` shared C2 residues) while reaching deeper into the catalytic zinc triad (`His134`, `Glu137`, `Ser138`, `Glu176`, `His182`).

### 3.2 Dynamic Stability, Compaction & SASA Reduction
* **Ligand Positional RMSD:** Rose from `0.15 nm` to `0.35–0.45 nm` within 2 ns and fluctuated between `0.20` and `0.64 nm` (mean `0.33 nm`) without plateauing, indicating dynamic pose sampling within the cleft.
* **Radius of Gyration ($R_g$) and SASA Reduction:** $R_g$ compacted from `2.53 nm` to a minimum of `2.30 nm` near `7.5 ns` (ending at `2.49 nm`). Concurrently, **SASA declined from `200 nm²` (peaking at `212 nm²` around 3 ns) down to `193 nm²` by 10 ns**. Biophysical interpretation: SASA reduction signifies tighter complex packing and reduced surface area accessible for bulk water action, consistent with favorable hydrophobic burial rather than ligand dissociation.
* **Backbone RMSF Rigidity:** All binding-site residues remained stable (`0.15–0.25 nm`), whereas high flexibility (`1.36–1.81 nm`) was restricted strictly to the unconstrained N-termini (`Gly25–Lys37` in Chain A; `Ile23–Pro36` in Chain B).
* **Energetics & H-Bonds:** Short-range interaction energy remained persistently favorable (mean `−170.4 kJ/mol`: `LJ-SR = −106.4 kJ/mol`, `Coul-SR = −64.0 kJ/mol`), supported by `1–3` dynamic hydrogen bonds throughout the run.

### 3.3 Principal Component Analysis & Free Energy Landscape
Cartesian PCA onto PC1/PC2 revealed a transition from an initial conformational cluster (frames `0–200`) to a secondary populated region (frames `400–1000`), with a Gibbs free-energy landscape ($\Delta G \le 8.43\text{ kJ/mol}$) displaying multiple shallow metastable minima.

---

## 4. Discussion & Structural Cross-Referencing

### 4.1 Quantitative Spatial Separation from `6OEV` Native PTCH1
In `PDB: 6OEV` (Qi et al., 2018), PTCH1 recognition is dominated by the N-terminal palmitoyl tail (`PLM23, Cys24–Lys38`) and globular residues `Asp83, Ala108, Ile111, Ser112, Met114, Asn115, Met160, Glu167`. Both our 14 resveratrol contacts and the full 26-residue C2 pocket show **zero residue overlap** with `6OEV`. Furthermore, 3D Cartesian distance measurement from the simulated resveratrol centroid `(5.669, 3.801, 25.044) Å` to Chain B globular PTCH1 contacts confirms physical isolation: `Met160` (`18.57 Å`), `Glu167` (`20.41 Å`), `Ala108` (`25.38 Å`), `Ser112` (`25.85 Å`), `Ile111` (`27.86 Å`), `Met114` (`28.55 Å`), `Asn115` (`29.52 Å`), and `Asp83` (`30.04 Å`).

### 4.2 Convergence on the `3MXW`/`3HO5` Regulatory Surface & Robotnikinin Pocket
Despite zero overlap with `6OEV`, C2 shares five residues (`Tyr44, Lys45, Tyr174, Glu176, His182`) with the 5E1/HHIP regulatory surface (Yun et al., 2020), with resveratrol directly engaging `Lys45` and `Tyr174`, and Robotnikinin occupying the exact same cleft (`−9.7 kcal/mol`). Together with the two-chain `3M1N` cleft geometry and dynamic MD surface scanning, this positions resveratrol as an allosteric/regulatory surface binder rather than a direct PTCH1 steric blocker.

---

## 5. Conclusion
This study establishes a rigorous structural framework for evaluating resveratrol's interaction with human Sonic Hedgehog (`ShhN`). Starting from the clinical hypothesis that resveratrol might directly block `SHH–PTCH1` binding, quantitative comparison with the native cryo-EM complex (`6OEV`) demonstrates zero residue overlap and at least `18.57 Å` separation from the nearest globular PTCH1 contact, ruling out direct steric competition. Instead, pre-MD cavity/docking convergence (`-6.9 kcal/mol`), 5-residue overlap with the `3MXW`/`3HO5` regulatory PPI epitope, co-localization with the benchmark inhibitor Robotnikinin (`-9.7 kcal/mol`), and 10-ns MD evidence of pocket rigidity, complex compaction, SASA reduction (decreased water-accessible surface), and van der Waals-driven association support a model in which resveratrol dynamically scans an allosteric/regulatory cleft while cellular Hedgehog suppression likely reflects combined upstream/epigenetic mechanisms.

---

## 6. References
1. Qi X, Schmiege P, Coutavas E, Wang J, Li X. Structures of human Patched and its complex with native palmitoylated sonic hedgehog. *Nature*. 2018;560(7716):128–132. (PDB: `6OEV`)
2. Pepinsky RB, Rayhorn P, Day ES, et al. Mapping Sonic Hedgehog-Receptor Interactions by Steric Interference. *J Biol Chem*. 2000;275(15):10995–11001. (PDB: `3M1N`)
3. Yun T, Wang J, Yang J, Huang W, Lai L, Tan W, Liu Y. Discovery of Small Molecule Inhibitors Targeting the Sonic Hedgehog. *Front Chem*. 2020;8:415. (PDB: `3MXW`, `3HO5`)
4. Stanton BZ, Peng LF, Maloof N, et al. A small molecule that binds Hedgehog and inhibits its signaling. *Nat Chem Biol*. 2009;5(3):154–156. (Robotnikinin)
5. Hitzenberger M, et al. Molecular Dynamics Simulations of Sonic Hedgehog Complexes. 2017.
6. Trott O, Olson AJ. AutoDock Vina: improving the speed and accuracy of docking with a new scoring function, efficient optimization, and multithreading. *J Comput Chem*. 2010;31(2):455–461.
7. Abraham MJ, Murtola T, Schulz R, et al. GROMACS: High performance molecular simulations through multi-level parallelism from laptops to supercomputers. *SoftwareX*. 2015;1–2:19–25.
8. Huang J, MacKerell AD Jr. CHARMM36 all-atom additive protein force field: validation based on comparison to NMR data. *J Comput Chem*. 2013;34(25):2135–2145.
