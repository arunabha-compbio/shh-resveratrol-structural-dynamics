# Analysis of Binding Interactions of Resveratrol with Human Sonic Hedgehog (SHH) Protein Using Molecular Dynamics Simulation

**Internship Research Project Report**  
**Author**: Arunabha  
**Affiliation**: Environmental Epigenomics Lab, Department of Environmental Science, University of Calcutta  
**Supervision**: Dr. Pritha Bhattacharjee & Team  

---

## Abstract
Sonic Hedgehog (SHH) is a morphogenetic signaling protein essential for embryonic development and tissue patterning, whose aberrant reactivation drives tumorigenesis across multiple human cancers. Although the dietary polyphenol resveratrol has been widely documented to suppress Hedgehog pathway activity in cancer models, its capacity to directly engage the SHH signaling domain (ShhN) has remained structurally unresolved. In this study, we investigated the binding affinity, dynamic stability, and epitope topology of the resveratrol–ShhN complex using molecular docking (AutoDock Vina, CB-Dock2) and a 10-ns all-atom molecular dynamics (MD) simulation in GROMACS with the CHARMM36 force field. AutoDock Vina and CB-Dock2 independently converged on an inter-chain cleft on the ShhN dimer (PDB ID: 3M1N) with an affinity of $-6.9\text{ kcal/mol}$, stabilized by hydrogen bonds to Lys45(B) and Glu53(B), $\pi\text{–}\pi$ stacking with Phe47(B) and Tyr174(B), and extensive van der Waals contacts. Over the 10-ns trajectory, the complex maintained a persistently favorable short-range interaction energy (mean $-170.4\text{ kJ/mol}$, dominated by Lennard-Jones van der Waals terms of $-106.4\text{ kJ/mol}$) and sustained 1–3 dynamic hydrogen bonds, accompanied by net structural compaction (Rg reduced from 2.53 to 2.30 nm; SASA reduced from 212 to 193 nm²). Residue-level RMSF profiling demonstrated that the binding site sits within a rigid structural core (RMSF 0.15–0.25 nm), while the ligand explores multiple metastable orientations (RMSD 0.20–0.64 nm; Gibbs landscape $\Delta G \le 8.43\text{ kJ/mol}$). Crucially, structural cross-referencing against the native cryo-EM SHH–PTCH1 complex (PDB: 6OEV) revealed zero residue overlap with the primary receptor interface. Conversely, the binding pocket shares five residues (Tyr44, Lys45, Tyr174, Glu176, His182) with the antibody 5E1/HHIP-defined regulatory surface (Yun et al., 2020) and aligns with the binding site of the synthetic inhibitor Robotnikinin ($-9.7\text{ kcal/mol}$). These results demonstrate that resveratrol does not directly block the canonical PTCH1 receptor pincer grasp, but rather acts as an entropically dynamic surface-scanner targeting an allosteric/regulatory pseudo-active site groove.

---

## 1. Introduction
The Hedgehog (Hh) signaling cascade is an evolutionarily conserved developmental pathway governing cell proliferation, fate specification, and adult tissue homeostasis. Sonic Hedgehog (SHH) is the principal morphogen among mammalian homologs (SHH, IHH, DHH), responsible for patterning the central nervous system, limb buds, and craniofacial structures.

The active signaling moiety is the 19-kDa N-terminal domain (ShhN), produced by autoproteolytic cleavage and dual lipidation (N-palmitoylation and C-cholesteroylation). ShhN binds the twelve-pass transmembrane receptor Patched-1 (PTCH1), relieving PTCH1-mediated inhibition of the GPCR-like transducer Smoothened (SMO). Derepressed SMO initiates intracellular signaling that activates GLI zinc-finger transcription factors (GLI1/2/3), inducing downstream target genes such as *PTCH1*, *GLI1*, and *CCND1*. Aberrant, ligand-dependent and independent activation of Hedgehog signaling is a validated hallmark of basal cell carcinoma, medulloblastoma, and cancers of the colon, stomach, cervix, and pancreas.

Resveratrol (*trans*-3,5,4'-trihydroxystilbene) is a natural phytoalexin known for antioxidant, antiproliferative, and anti-inflammatory activities. Cellular studies have established that resveratrol downregulates SHH, SMO, and GLI1 expression, arresting tumor growth and cancer-stem-cell phenotypes in various malignancies. However, it has remained unknown whether resveratrol's pathway-suppressive actions stem solely from indirect transcriptional modulation or whether resveratrol directly engages the SHH protein.

This study was designed to evaluate the physical interaction between resveratrol and human ShhN using molecular docking, residue contact mapping, all-atom MD simulation, and comparative structural topology against native receptor and surrogate PPI interfaces.

---

## 2. Materials and Methods

### 2.1 Receptor and Ligand Preparation
The crystal structure of the human Sonic Hedgehog N-terminal signaling domain (PDB ID: **3M1N**, resolution $1.85\ \text{\AA}$) was obtained from the RCSB Protein Data Bank. 3M1N comprises two crystallographic chains: Chain A (residues 25–188) and Chain B (residues 23–190). Crystallographic water molecules and heteroatoms (crystallization sulfate and zinc ions) were stripped. Polar hydrogens and Kollman charges were added in AutoDock Tools 1.5.6, and the structure was saved in PDBQT format.

The 3D coordinates of resveratrol (PubChem CID: 445154; formula $\text{C}_{14}\text{H}_{12}\text{O}_3$, 29 atoms) were retrieved from PubChem, energy-minimized in Avogadro, assigned Gasteiger charges, and converted into PDBQT format with five rotatable torsions.

### 2.2 Cavity Prediction and Molecular Docking
Pocket detection was conducted using CB-Dock2, DogSiteScorer, and CASTp. CB-Dock2 predicted a primary cavity (C2) with a volume of $676\ \text{\AA}^3$ centered at $(3.0, 3.0, 21.0)\ \text{\AA}$. Targeted docking in AutoDock Vina was executed using a grid box of dimensions $24 \times 17 \times 25\ \text{\AA}$ centered at $(X = 5.191, Y = 1.523, Z = 20.517)\ \text{\AA}$, with an exhaustiveness of 8 and energy range of 4. Intermolecular interactions were mapped using BIOVIA Discovery Studio Visualizer.

### 2.3 Molecular Dynamics Simulation
All-atom MD simulation was performed using GROMACS 2023.3 with the CHARMM36 force field (July 2022 release). Ligand parameters were generated via CGenFF (`unl.itp`, `unl.prm`). The complex was centered in a cubic box with a 1.2 nm minimum distance to the box boundary and solvated with TIP3P water molecules. The system was neutralized by adding $208\ \text{Na}^+$ and $214\ \text{Cl}^-$ ions ($0.15\ \text{M}\ \text{NaCl}$).

Energy minimization was conducted via steepest-descent until maximum force $F_{\text{max}} < 1000\ \text{kJ/mol/nm}$ (converged in 793 steps; $E_{\text{pot}} = -3.6089 \times 10^6\ \text{kJ/mol}$). Two-phase equilibration was carried out with position restraints on heavy atoms ($1000\ \text{kJ/mol/nm}^2$):
1. **NVT ensemble**: 100 ps at $300\ \text{K}$ using the V-rescale thermostat ($\tau_t = 0.1\ \text{ps}$) with separate coupling groups (`Protein_UNL` and `Water_and_ions`).
2. **NPT ensemble**: 100 ps at $300\ \text{K}$ and $1.0\ \text{bar}$ using the Berendsen barostat ($\tau_p = 2.0\ \text{ps}$, isothermal compressibility $4.5 \times 10^{-5}\ \text{bar}^{-1}$).

Production MD was executed for 10 ns (5,000,000 steps, timestep $\Delta t = 2\ \text{fs}$) under NPT conditions at $300\ \text{K}$ with V-rescale temperature coupling and Parrinello-Rahman pressure coupling ($1.0\ \text{bar}$, isotropic, $\tau_p = 2.0\ \text{ps}$). Electrostatics were calculated via Particle Mesh Ewald (PME; order 4, grid spacing $0.16\ \text{nm}$, cutoff $1.2\ \text{nm}$). Van der Waals interactions were treated with a force-switch modifier ($r_{\text{vdw-switch}} = 1.0\ \text{nm}$, $r_{\text{vdw}} = 1.2\ \text{nm}$). All covalent bonds involving hydrogen atoms were constrained using LINCS.

### 2.4 Trajectory Diagnostics and Essential Dynamics
Periodic boundary conditions (PBC) were corrected using `gmx trjconv`. Positional root-mean-square deviation (RMSD), root-mean-square fluctuation (RMSF), radius of gyration (Rg), solvent-accessible surface area (SASA), and intermolecular hydrogen bonds were calculated using standard GROMACS modules. Short-range Coulombic and Lennard-Jones interaction energies were extracted via `gmx energy`. Essential dynamics (PCA) was performed by constructing the C$\alpha$ covariance matrix (`gmx covar`) and projecting the trajectory onto eigenvectors 1 and 2 (`gmx anaeig`). The 2D Gibbs free energy landscape was computed via $\Delta G(X) = -k_B T \ln P(X)$.

---

## 3. Results

### 3.1 Molecular Docking and Contact Architecture
AutoDock Vina identified nine conformational modes with binding energies ranging from $-6.6\text{ to }-6.9\text{ kcal/mol}$. The top three poses converged at $-6.9\text{ kcal/mol}$. The binding cleft spans the crystallographic interface between Chain A and Chain B:
* **Chain B contacts**: Lys45 (H-bond, donor), Glu53 (H-bond, acceptor), Phe47 ($\pi\text{–}\pi$ T-shaped), Tyr174 ($\pi\text{–}\pi$ T-shaped), Ala52 ($\pi$-alkyl), Gln46, Lys54, Trp172 (van der Waals).
* **Chain A contacts**: Tyr80 ($\pi$-alkyl), Phe73, Lys74, Leu76, Thr77, Pro78 (van der Waals).

### 3.2 Dynamic Stability and Pocket Compactness
* **Ligand RMSD**: Risen from $0.15\ \text{nm}$ to $0.35\text{–}0.45\ \text{nm}$ within the first 2 ns, fluctuating between $0.20\ \text{nm}$ and $0.64\ \text{nm}$ (mean $0.33\ \text{nm}$) without plateauing. This reflects continuous conformational sampling within the pocket.
* **Structural Compaction**: The Radius of Gyration ($R_g$) underwent a pronounced net decline from $2.53\ \text{nm}$ to a minimum of $2.30\ \text{nm}$ at $\sim 7.5\ \text{ns}$, ending at $2.49\ \text{nm}$. This was mirrored by a parallel reduction in SASA from $212\ \text{nm}^2$ (at 3 ns) to $193\ \text{nm}^2$ by 10 ns, indicating induced-fit compaction.
* **RMSF Rigidity**: Pocket-lining residues exhibited low backbone mobility ($0.15\text{–}0.25\ \text{nm}$). Elevated fluctuations were confined strictly to the unconstrained N-termini (Chain A: Gly25–Lys37 up to $1.36\ \text{nm}$; Chain B: Ile23–Pro36 up to $1.81\ \text{nm}$).
* **Energetics and Hydrogen Bonding**: Resveratrol sustained $1\text{–}3$ dynamic hydrogen bonds throughout the trajectory. The average short-range interaction energy was $-170.4\ \text{kJ/mol}$, dominated by Lennard-Jones van der Waals interactions (mean $-106.4\ \text{kJ/mol}$) over electrostatic Coulombic contributions (mean $-64.0\ \text{kJ/mol}$).

### 3.3 Principal Component Analysis and Free Energy Landscape
Cartesian PCA projection onto PC1 and PC2 revealed a transition from an initial conformational cluster (frames 0–200) into a secondary populated manifold (frames 400–1000). The corresponding Gibbs free-energy landscape ($\Delta G \le 8.43\ \text{kJ/mol}$) contained multiple shallow, closely spaced minima, confirming that resveratrol samples metastable conformational sub-states within the pocket rather than locking into a single rigid energy well.

---

## 4. Discussion & Structural Cross-Referencing

### 4.1 Absence of Direct Overlap with the Native Cryo-EM PTCH1 Interface
Comparison with the native human SHH–PTCH1 cryo-EM complex (**PDB 6OEV**) demonstrated that PTCH1 recognition is mediated by the palmitoylated N-terminal tail (Cys24–Lys38) and globular residues Asp83, Ala108, Ile111, Ser112, Met114, Asn115, Met160, and Glu167. 
Resveratrol contacts have **zero overlap** with these residues ($\mathcal{R}_{\text{RSV}} \cap \mathcal{R}_{\text{PTCH1, 6OEV}} = \varnothing$). Therefore, resveratrol cannot act as a direct steric competitor of the primary PTCH1 binding interface.

### 4.2 Overlap with the Allosteric/Surrogate PPI Epitope (Yun et al., 2020)
Conversely, the C2 pocket shares five residues (Tyr44, Lys45, Tyr174, Glu176, His182) with the regulatory PPI surface defined from antibody 5E1 (**PDB 3MXW**) and HHIP (**PDB 3HO5**). Resveratrol directly engages **Lys45** and **Tyr174**, which are known critical determinants of this regulatory hotspot.

### 4.3 Benchmarking Against Robotnikinin
Docking of the synthetic ShhN inhibitor Robotnikinin into 3M1N converged on the exact same cleft (Cavity 1 / C2, Vina score $-9.7\text{ kcal/mol}$). Robotnikinin engages all peripheral residues shared with resveratrol while inserting its macrocycle into the catalytic zinc triad (His134, Glu176, His182). This demonstrates that the C2 pocket represents a genuine, druggable allosteric groove on ShhN.

### 4.4 Biophysical Nature of Polyphenol Binding
Rather than acting as a rigid high-affinity blocker, resveratrol displays the hallmarks of polyphenolic surface-scanning: favorable van der Waals-driven interaction energies ($-170.4\text{ kJ/mol}$) accompanied by conformational entropy, localized complex compaction, and multi-state sampling.

---

## 5. Conclusion
This study provides the first dynamic and topological dissection of the resveratrol–ShhN interaction. Our results refute the hypothesis that resveratrol directly blocks the native PTCH1 pincer interface, but demonstrate that it stably engages an allosteric/regulatory pseudo-active site groove previously targeted by antibody 5E1 and Robotnikinin. These insights reconcile cell-based findings with structural reality and position natural polyphenols as scaffolds for allosteric modulation of Hedgehog signaling.

---

## 6. References
1. Qi X, Schmiege P, Coutavas E, Wang J, Li X. Structures of human Patched and its complex with native palmitoylated sonic hedgehog. *Nature*. 2018;560(7716):128-132.
2. Pepinsky RB, Rayhorn P, Day ES, et al. Mapping Sonic Hedgehog-Receptor Interactions by Steric Interference. *J Biol Chem*. 2000;275(15):10995-11001. (PDB: 3M1N)
3. Yun J, Park Y, Park J, et al. Structure-based identification of potential inhibitors targeting Sonic Hedgehog protein-protein interactions. *Front Chem*. 2020;8:415.
4. Stanton BZ, Peng LF, Maloof N, et al. A small molecule that binds Hedgehog and inhibits its signaling. *Nat Chem Biol*. 2009;5(3):154-156.
5. Trott O, Olson AJ. AutoDock Vina: improving the speed and accuracy of docking. *J Comput Chem*. 2010;31(2):455-461.
6. Abraham MJ, Murtola T, Schulz R, et al. GROMACS: High performance molecular simulations. *SoftwareX*. 2015;1-2:19-25.
7. Huang J, MacKerell AD Jr. CHARMM36 all-atom additive protein force field. *J Comput Chem*. 2013;34(25):2135-2145.
