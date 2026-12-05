# Resveratrol–Sonic Hedgehog (ShhN): Hypothesis-Generating Structural Screen & 10-ns MD Analysis

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![GROMACS 2023.3](https://img.shields.io/badge/GROMACS-2023.3-green.svg)](https://www.gromacs.org/)
[![Force Field: CHARMM36](https://img.shields.io/badge/Force%20Field-CHARMM36-orange.svg)](https://www.charmm.org/)
[![PDB: 3M1N | 6OEV](https://img.shields.io/badge/PDB-3M1N%20%7C%206OEV-purple.svg)](https://www.rcsb.org/)

**Author:** Arunabha Pal (B.Sc. Research in Microbiology, St. Xavier's College (Autonomous), Kolkata)  
**Internship Supervision:** Dr. Pritha Bhattacharjee & Team, Environmental Epigenomics Lab, University of Calcutta  

> **Scope & Framing:** This repository is a **hypothesis-generating structural screen**, not proof of physiological binding or inhibition. Resveratrol docks into a cleft at the `3M1N` crystallographic A/B interface and remains in contact over a single 10-ns MD simulation, while the cavity itself may not exist in monomeric ShhN. Its relation to PTCH1 was tested directly against `6OEV` only, which predominantly captures the palmitoyl/N-terminal interface (**Interface 1**); the second, $\text{Ca}^{2+}$-mediated globular PTCH1 interface (**Interface 2**: `6DMY`, `6E1H`, `6N7H`; Qian et al., 2019) remains untested by superposition here, so PTCH1 interference can neither be confirmed nor excluded.

---

## 1. Biological Context & Question

Aberrant Sonic Hedgehog (SHH) pathway activation drives basal cell carcinoma, medulloblastoma, and progression across several solid tumors. While clinical Smoothened (SMO) inhibitors face acquired resistance mutations, targeting the extracellular N-terminal signaling domain (**ShhN**) upstream of receptor engagement is an alternative strategy explored with small molecules such as **robotnikinin** (Stanton et al., 2009) and pyrimidine PPI leads (Yun et al., 2020).

Cell-based cancer studies report that **resveratrol** (*trans*-3,5,4′-trihydroxystilbene) downregulates Hedgehog pathway transcripts (*SHH*, *PTCH1*, *SMO*, *GLI1*). However, because *PTCH1* and *GLI1* are themselves downstream GLI target genes, reduced expression can reflect any upstream or indirect cause (including SIRT1 signaling reported in fibroblast models). This screen asks:

1. **Where does resveratrol dock on the `3M1N` crystal structure, and how sensitive is that pose across the Vina ensemble and thermodynamic $K_d$ calibration?**
2. **Does the `3M1N` pocket survive in monomeric ShhN, and how does it map onto the two asymmetric ShhN–PTCH1 interfaces (`6OEV` vs. `6DMY`/`6E1H`/`6N7H`) and the `5E1`/`HHIP` pseudo-active surface (`3MXW`/`3HO5`)?**
3. **Across a single 10-ns MD run, does the ligand stay in contact while pocket C$\alpha$ atoms remain ordered, and does the global $R_g$/SASA shift reflect inter-chain motion rather than ligand-induced compaction?**

---

## 2. Structure Preparation, Chain Curation & Missing Metals

All structural coordinates used in this work are stored in `data/structures/`:

### 2.1 `PDB: 3M1N` Crystal Structure (`Receptor.pdb` → `receptor_clean.pdbqt`)
* **Biological Assembly Caveat:** RCSB PDB, NCBI, and JenaLib list `3M1N`'s biological assembly as a **monomer (`A1`)**. The asymmetric unit contains two copies of ShhN—**Chain A** (`Gly25–Glu188`) and **Chain B** (`Ile23–Ser190`)—making only a small crystal-packing contact (`Glu71`, `Lys74` on Chain A within 4.0 Å of `Tyr44` on Chain B; estimated ~100 Å² buried per interface).
* **Chain Retention & Stripped Heteroatoms:** During AutoDock Tools 1.5.6 preparation (`Receptor.pdb` → `receptor_clean.pdb` → `receptor_clean.pdbqt`), all water (`HOH`), crystallization sulfate (`SO4`), and structural zinc ions (`ZN A 200`, `ZN B 700`) were removed, and **both Chain A and Chain B were retained** for docking and CHARMM36 MD (`topol_Protein_chain_A.itp`, `topol_Protein_chain_B.itp`).
* **Exact $\text{Zn}^{2+}$ Coordination Geometry in `Receptor.pdb`:** Direct $\text{Zn}^{2+}$ ligands ($\le 2.15\ \text{\AA}$) are **`His140` (2.06 Å), `Asp147` (1.88–1.94 Å), and `His182` (2.13–2.14 Å)**. Neighboring residues are **not** direct Zn ligands (`Glu176`: 3.65–3.88 Å; `His134`: 4.19–4.41 Å; `Ser138`: 5.86–5.99 Å; `Glu137`: 9.51–9.78 Å). Furthermore, `3M1N` contains **no $\text{Ca}^{2+}$ ions**, which organize the pseudo-active groove in `3HO5`, `6DMY`, `6E1H`, and `6N7H`. Because $\text{Zn}^{2+}$ was stripped and $\text{Ca}^{2+}$ is absent, metal-mediated electrostatics are omitted from both docking and MD.

### 2.2 `PDB: 6OEV` Cryo-EM Mapping (`6OEV.pdb`)
* **Chain Editing in PyMOL:** In the loaded `6OEV` coordinate file, **Chain A** is human **PTCH1**, **Chain C** is native palmitoylated **ShhN** (`PLM 23`, `Cys24–Glu188`, `ZN 200`), and Chains B/D are glycan/auxiliary components. Running `byres (chain C within 4.0 of chain A)` (reproduced directly by `scripts/analyze_interface_overlap.py`) yields **23 ShhN contact residues**: `PLM23, Cys24–Pro36, Lys38, Asp83, Ala108, Ile111, Ser112, Met114, Asn115, Met160, Glu167`.

![PyMOL View of 3M1N Receptor](figures/pymol%20visual%20of%20receptor.png)

---

## 3. Pre-MD Docking Ensemble, 2D Contacts & $K_d$ Calibration

### 3.1 Pocket Selection (`CB-Dock2` & `AutoDock Vina`)
* **Cavity Prediction:** CB-Dock2 identified cavity **C2** (`676 Å³`, centered at `(3, 3, 21) Å`, Vina score `−6.9 kcal/mol`) at the `3M1N` Chain A/B cleft.
* **Vina Search Box:** `24 × 17 × 25 Å` centered at `(5.191, 1.523, 20.517) Å` (2.7 Å from the C2 center), `exhaustiveness = 8`, `energy_range = 4`.
* **Ensemble Spread (Not Single-Pose Convergence):** While modes 1–3 score `−6.9 kcal/mol` and modes 4–9 score `−6.8` to `−6.6 kcal/mol` (`data/docking/log.txt`), only mode 3 (`0.135 Å` `rmsd l.b.` / `2.322 Å` `u.b.`) sits near mode 1; **modes 2 and 4–9 are `4.28–5.10 Å` (`rmsd l.b.`) / `5.74–8.91 Å` (`u.b.`) displaced**.

### 3.2 Vina 9-Mode Contact Consensus vs. Mode-1 Contacts
Computing heavy-atom contacts ($\le 4.0\ \text{\AA}$) across all 9 models in `data/docking/output.pdbqt` (`scripts/analyze_interface_overlap.py`) shows:
* **Ensemble Consensus ($\ge 6/9$ modes):** `A:Phe73` (9/9), `A:Lys74` (9/9), `B:Lys45` (9/9), `B:Phe47` (9/9), `A:Arg68` (7/9), `A:Leu76` (7/9).
* **Moderate Frequency (4–5/9 modes):** `B:Ala43`, `B:Tyr44`, `B:Gln46`, `B:Tyr174` (5/9 each); `A:Pro78`, `A:Tyr80`, `A:Thr92`, `A:Leu97` (4/9 each).
* **Mode-1-Specific (Discovery Studio `figures/final.png`):** `B:Lys45` and `B:Glu53` (H-bonds), `B:Phe47` and `B:Tyr174` ($\pi$–$\pi$ T-shaped), `B:Ala52` and `A:Tyr80` ($\pi$-alkyl). `Glu53`, `Ala52`, and `Tyr174` are not conserved across the full 9-mode ensemble.

![Discovery Studio 2D Interaction Diagram of Vina Mode 1](figures/final.png)

### 3.3 Thermodynamic $K_d$ Calibration & Robotnikinin Benchmark Caveats
Using $\Delta G = RT \ln K_d$ at $298.15\ \text{K}$ ($RT = 0.592\ \text{kcal/mol}$):
* **Resveratrol (`−6.9 kcal/mol`):** Corresponds to $K_d \approx 8.8\ \mu\text{M}$, subject to AutoDock Vina's typical $\pm 2\ \text{kcal/mol}$ scoring uncertainty (~30-fold range).
* **Robotnikinin Calibration:** Stanton et al. (2009) measured SPR $K_d = 3.1\ \mu\text{M}$ ($\Delta G_{\text{exp}} = -7.52\ \text{kcal/mol}$). CB-Dock2's `−9.7 kcal/mol` score for robotnikinin in Cavity 1 therefore **overshoots experimental affinity by `2.18 kcal/mol` (~40-fold)**. On relative CB-Dock2 scores alone (`−6.9` vs. `−9.7`, $\Delta\Delta G = 2.8\ \text{kcal/mol}$), resveratrol would be ~100× weaker than robotnikinin (naive few-hundred $\mu\text{M}$ estimate, well within Vina's $\pm 2\ \text{kcal/mol}$ error).
* **Robotnikinin Site Caveats:** Robotnikinin is **not** an experimentally solved crystal-structure site marker—its binding mode was predicted by docking + QM/MM MD (Hitzenberger et al., 2017), and in Yun et al. (2020, Fig. 2) robotnikinin ($\text{IC}_{50} = 4.4\ \mu\text{M}$ reported elsewhere in the screen) did not lower *Gli1* mRNA in their medulloblastoma cell assay.

---

## 4. Two-Interface PTCH1 Context & Monomer Reality Check

### 4.1 Why `6OEV` Alone Cannot Rule Out PTCH1 Blockade
Qian et al. (2019, *Nature Communications*) demonstrated that tetrameric PTCH1 engages native ShhN through **two asymmetric interfaces**:
1. **Interface 1 (Palmitoyl / N-terminal peptide):** Predominantly captured by `6OEV` (Qi et al., 2018), where globular ShhN contacts are minimal.
2. **Interface 2 ($\text{Ca}^{2+}$-mediated globular pseudo-active groove):** Predominantly captured in `6DMY`, `6E1H`, and `6N7H`—the same globular region targeted by antibody `5E1` (`3MXW`) and the `HHIP` L2 loop (`3HO5`, which competes with PTCH1; Yun et al., 2020).

Therefore:
* **Static `6OEV` Kabsch Superposition (`scripts/calculate_6oev_distance.py`):** Superposing `6OEV` ShhN (`Chain C`, residues `40–188`, 149 C$\alpha$, RMSD `1.20–1.77 Å`) onto `complex.gro` ($t=0$) and `md_end_10ns.gro` ($t=10\ \text{ns}$) places resveratrol (`UNL`) **`20.42 Å` ($t=0$) and `20.29 Å` ($t=10\ \text{ns}$)** from `6OEV` PTCH1 when aligned to Chain B, and **`18.93 Å` ($t=0$) and `10.58 Å` ($t=10\ \text{ns}$)** when aligned to Chain A (`0` clashes $\le 4.0\ \text{\AA}$). In `final.pdb`, the `UNL` centroid is **`25.45–47.94 Å`** from Chain B N-terminal residues `23–38`.
* **Interface 2 Ambiguity:** Because consensus contact `B:Lys45` (9/9 modes) and mode-1 contact `B:Tyr174` (5/9 modes) overlap the `5E1`/`HHIP` pseudo-active surface (`Yun et al., 2020`), **resveratrol's overlap points toward PTCH1 Interface 2 rather than ruling out PTCH1 interference**. Testing against `6DMY`, `6E1H`, and `6N7H` is required to settle steric overlap with Interface 2.

### 4.2 Does the `C2` Cavity Exist in Monomeric ShhN?
Mapping the consensus Vina residues onto a single monomer (`6OEV` Chain C) shows that the `3M1N` Chain A pocket residues (`68, 73, 74, 76`) and Chain B pocket residues (`45, 47`) are **`25.7–32.9 Å` apart** (`scripts/analyze_interface_overlap.py`). Thus, the `C2` cleft is largely formed by the `3M1N` crystallographic A/B juxtaposition and may not exist in monomeric ShhN (lipoprotein/HSPG multimers in vivo do not adopt `3M1N` crystal-packing geometry).

---

## 5. Descriptive 10-ns Molecular Dynamics Analysis

The single 10-ns CHARMM36/TIP3P simulation (`data/mdp/md.mdp`: 5,000,000 steps $\times$ 2 fs = 10 ns; `data/mdp/nvt.mdp`: 50,000 steps = 100 ps) provides **descriptive evidence only** (no *apo* control, no replicates, no ligand-level SASA/cluster trajectory post-processing):

| Metric (`index.ndx` Group) | Full 10 ns (Mean ± SD) | 0–5 ns | 5–10 ns | Descriptive Observation |
| :--- | :---: | :---: | :---: | :--- |
| **Ligand RMSD** (`UNL_&_!H*` fit `Backbone`) | `0.328 ± 0.079 nm` | `0.315 ± 0.087 nm` | `0.341 ± 0.067 nm` | Fluctuates `0.20–0.64 nm` without plateau; remains in cleft at $t=10\ \text{ns}$ (`md_end_10ns.gro`) |
| **Total $R_g$** (`Protein_UNL` / complex) | `2.472 ± 0.069 nm` | `2.524 ± 0.044 nm` | `2.419 ± 0.045 nm` | Drops from `~2.53` to `2.30 nm` (~7.5 ns); **Chain A–B COM drops `38.22 → 36.89 Å`** |
| **Total SASA** (`gmx sasa`) | `202.87 ± 4.26 nm²` | `205.78 ± 2.84 nm²` | `199.95 ± 3.33 nm²` | Peaks `~212 nm²` (~3 ns), ends `~193 nm²`; tracks $R_g$ (`r = 0.56`) |
| **Protein–UNL H-Bonds** | `1.81 ± 0.66` | `1.82 ± 0.70` | `1.80 ± 0.62` | `0–4` H-bonds (typically `1–3`) maintained across both halves |
| **Coul-SR** (`Protein–UNL`) | `−64.0 ± 16.2 kJ/mol` | `−62.2 ± 18.0 kJ/mol` | `−65.8 ± 13.9 kJ/mol` | Short-range electrostatic energy (not $\Delta G_{\text{bind}}$) |
| **LJ-SR** (`Protein–UNL`) | `−106.4 ± 10.3 kJ/mol` | `−105.2 ± 10.1 kJ/mol` | `−107.5 ± 10.4 kJ/mol` | Short-range van der Waals energy (not $\Delta G_{\text{bind}}$) |

* **Corrected Backbone RMSF (`figure2_rmsf_profile.png`):** Mapping `rmsf.xvg` atom indices (`5–5262`) back to `complex.gro` residues confirms that Chain A (`Gly25–Glu188`) and Chain B (`Ile23–Ser190`) pocket-lining residues stay within `0.15–0.30 nm`, while high mobility (`1.36–1.81 nm`) is confined to the free N-termini.
* **C$\alpha$ PCA & Free-Energy Landscape Caveats (`figure4_vina_ensemble_and_pca.png`):** `gmx covar` was run on **protein C$\alpha$ atoms only** (**PC1 = 48.83%**, **PC2 = 16.20%**, top 2 = **65.03%**), so it reports protein backbone motion rather than ligand sampling. Crucially, **`Corr(PC1, Rg) = -0.867`**, confirming that the dominant PC1 transition reflects the two crystallographic chains closing slightly together (`38.22 → 36.89 Å`), not proven ligand-induced monomer folding. The `gmx sham` output (`shamlog.log`) lists `54` local minima (`0.00–7.43 kJ/mol`) across `1,001` frames, mostly single- or few-frame histogram bins.

![Trajectory Overview](figures/figure1_trajectory_overview.png)

| Corrected Residue-Level Backbone RMSF | Short-Range Interaction Energies |
| :---: | :---: |
| ![RMSF Profile](figures/figure2_rmsf_profile.png) | ![Interaction Energy](figures/figure3_interaction_energy.png) |

![Vina 9-Mode Ensemble and C-alpha PCA](figures/figure4_vina_ensemble_and_pca.png)

---

## 6. Conclusion, Limitations & Future Work

### Conclusion
This exploratory study evaluates whether resveratrol's reported suppression of Hedgehog target genes in cancer cells could involve direct binding to human ShhN (`3M1N`). Resveratrol docks at an inter-protomer cleft (`−6.9 kcal/mol`, `Lys45`/`Phe47`/`Phe73`/`Lys74` consensus across 9/9 Vina modes) and remains in contact with both chains across a 10-ns MD simulation while pocket C$\alpha$ atoms stay ordered (`0.15–0.30 nm`). Static superposition against `6OEV` shows resveratrol sits `18.9–20.4 Å` ($t=0$) / `10.6–20.3 Å` ($t=10\ \text{ns}$) away from `6OEV`'s Interface 1 PTCH1 contacts (`0` clashes). However, because `Lys45` and `Tyr174` belong to the `5E1`/`HHIP` pseudo-active surface—and Qian et al. (2019) established that PTCH1 also engages that globular groove via Interface 2 (`6DMY`, `6E1H`, `6N7H`)—**PTCH1 blockade is neither confirmed nor excluded**. Moreover, the `C2` pocket depends on `3M1N`'s crystallographic A/B contact (which are `25.7–32.9 Å` apart in a monomer) and omits $\text{Zn}^{2+}$ and $\text{Ca}^{2+}$.

### Stated Limitations & Recommended Next Steps
1. **Test PTCH1 Interface 2:** Superpose `6DMY`, `6E1H`, and `6N7H` onto `complex.gro` and `md_end_10ns.gro` to quantify distance/clashes with the globular $\text{Ca}^{2+}$-mediated PTCH1 interface.
2. **Monomer + Metal Controls:** Re-run pocket detection and docking on isolated monomeric ShhN (`Chain A` or `6OEV Chain C`) with structural $\text{Zn}^{2+}$ and $\text{Ca}^{2+}$ retained.
3. **Trajectory Post-Processing (`gmx` on local `.xtc`):** Note that multi-GB `.xtc` trajectories and `index.ndx` (7.1 MB) are excluded from git; therefore, time-resolved Chain A–B COM distance, per-residue ligand contact occupancy, ligand SASA, and ligand pose clustering could not be run without `gmx` on Windows and remain key post-processing checks.
4. **Sampling & Rigor:** Perform replicate 50–100 ns runs alongside an *apo* ShhN control and MM/PBSA or FEP calculations before experimental testing (e.g., SPR/MST).

---

## 7. Reproducibility & GROMACS Command Log

### Reproducing Repo Scripts
```bash
pip install -r requirements.txt
python scripts/analyze_interface_overlap.py
python scripts/calculate_6oev_distance.py
python scripts/plot_md_metrics.py
```

### Recorded GROMACS Analysis Commands (from `.xvg` Headers)
* `gmx rms -s md.tpr -f md_pbc_corrected_fit.xtc -n index.ndx -tu ns -o rmsd_lig.xvg` (group: `UNL_&_!H*` fit to `Backbone`)
* `gmx rmsf -s md.tpr -f md_pbc_corrected_fit.xtc -o rmsf.xvg` (group: `C-alpha`)
* `gmx gyrate -s md.tpr -f md_pbc_corrected_fit.xtc -o rg_complex.xvg -n index.ndx`
* `gmx sasa -f md_pbc_corrected_fit.xtc -s md.tpr -n index.ndx -o sasa.xvg`
* `gmx hbond -f md_pbc_corrected.xtc -s md.tpr -n index.ndx -num hbnum.xvg`
* `gmx energy -f ie.edr -o interaction_energy.xvg` (`Coul-SR:Protein-UNL`, `LJ-SR:Protein-UNL`)
* `gmx covar -s md.tpr -f md_pbc_corrected_fit.xtc -n index.ndx -o eigenval.xvg -v eigenvec.trr -av average.pdb`
* `gmx anaeig -v eigenvec.trr -s md.tpr -f md_pbc_corrected_fit.xtc -n index.ndx -eig eigenval.xvg -rmsf eigrmsf.xvg -comp eigcomp.xvg -2d 2d.xvg -tu ns -first 1 -last 2`

---

## 8. References
1. **Qi X, Schmiege P, Coutavas E, Wang J, Li X** (2018). *Structures of human Patched and its complex with native palmitoylated sonic hedgehog.* Nature, 560(7716), 128–132. (PDB: `6OEV`)
2. **Qian H, Cao P, Hu M, Gao S, Yan N, Gong X** (2019). *Inhibition of tetrameric Patched1 by Sonic Hedgehog through an asymmetric paradigm.* Nature Communications, 10, 2320. (PDB: `6DMY`, `6E1H`, `6N7H`)
3. **Pepinsky RB et al.** (2000). *Mapping Sonic Hedgehog-Receptor Interactions by Steric Interference.* J Biol Chem, 275(15), 10995–11001. (PDB: `3M1N`)
4. **Yun T, Wang J, Yang J, Huang W, Lai L, Tan W, Liu Y** (2020). *Discovery of Small Molecule Inhibitors Targeting the Sonic Hedgehog.* Frontiers in Chemistry, 8, 498. (PDB: `3MXW`, `3HO5`)
5. **Stanton BZ, Peng LF, Maloof N, et al.** (2009). *A small molecule that binds Hedgehog and blocks its signaling in human cells.* Nature Chemical Biology, 5(3), 154–156.
6. **Hitzenberger M, Schuster D, Hofer TS** (2017). *The Binding Mode of the Sonic Hedgehog Inhibitor Robotnikinin, a Combined Docking and QM/MM MD Study.* Frontiers in Chemistry, 5, 76.
7. **Trott O & Olson AJ** (2010). *AutoDock Vina: improving the speed and accuracy of docking.* J Comput Chem, 31(2), 455–461.
8. **Abraham MJ et al.** (2015). *GROMACS: High performance molecular simulations.* SoftwareX, 1–2, 19–25.
