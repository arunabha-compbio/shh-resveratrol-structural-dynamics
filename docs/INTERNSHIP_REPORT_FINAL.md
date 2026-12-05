# Exploratory Structural Screen of Resveratrol Docking and 10-ns Molecular Dynamics with Human Sonic Hedgehog (3M1N)

**Internship Research Project Report (Revised)**  
**Author**: Arunabha Pal  
**Degree / Institution**: B.Sc. Research in Microbiology, St. Xavier's College (Autonomous), Kolkata  
**Internship Supervision**: Dr. Pritha Bhattacharjee & Team, Environmental Epigenomics Lab, University of Calcutta  

---

## Abstract
Cell-based studies report that resveratrol suppresses Hedgehog pathway transcripts (*SHH*, *PTCH1*, *SMO*, *GLI1*), though *PTCH1* and *GLI1* reflect downstream pathway output from any upstream cause. Here, we performed a hypothesis-generating computational screen of resveratrol against the human Sonic Hedgehog N-terminal domain crystal structure (PDB ID: `3M1N`, biological assembly: monomer, asymmetric unit: Chains A and B) using CB-Dock2, AutoDock Vina, BIOVIA Discovery Studio, and a single 10-ns GROMACS 2023.3 / CHARMM36 MD simulation. Across the 9 Vina poses (`−6.6` to `−6.9 kcal/mol`), modes 2 and 4–9 diverge by `4.28–5.10 Å` (`rmsd l.b.`) from mode 1, with consensus contacts ($\ge 6/9$ modes) at `A:Arg68`, `A:Phe73`, `A:Lys74`, `A:Leu76`, `B:Lys45`, and `B:Phe47`. In a `6OEV` monomer, these Chain A and Chain B pocket walls are `25.7–32.9 Å` apart, indicating the `C2` pocket depends on `3M1N` crystal packing; additionally, $\text{Zn}^{2+}$ (`His140`, `Asp147`, `His182` $\le 2.15\ \text{\AA}$) was stripped and $\text{Ca}^{2+}$ is absent. Over 10 ns, resveratrol remained in contact with both chains (`0.328 ± 0.079 nm` ligand RMSD; `1.81 ± 0.66` H-bonds; `LJ-SR = −106.4 kJ/mol`, `Coul-SR = −64.0 kJ/mol`), while pocket C$\alpha$ RMSF remained `0.15–0.30 nm`. Global $R_g$ (`2.524 → 2.419 nm`) and SASA (`205.78 → 199.95 nm²`) decreased between the first and second 5-ns halves, accompanied by Chain A–B COM closure (`38.22 → 36.89 Å`) and strong anti-correlation between C$\alpha$ PC1 (48.83% variance) and $R_g$ (`r = −0.867`). Static Kabsch superposition against `6OEV` (`Chain C` globular core, RMSD `1.20–1.77 Å`) places resveratrol `18.9–20.4 Å` ($t=0$) and `10.6–20.3 Å` ($t=10\ \text{ns}$) from PTCH1 Interface 1 (`0` clashes). However, `B:Lys45` and `B:Tyr174` overlap the `5E1`/`HHIP` pseudo-active surface corresponding to PTCH1 Interface 2 (`6DMY`, `6E1H`, `6N7H`; Qian et al., 2019), so PTCH1 interference can neither be confirmed nor excluded without Interface 2 superposition.

---

## 1. Introduction & Biological Rationale
Sonic Hedgehog (SHH) signals through its dually lipidated N-terminal domain (ShhN) by engaging Patched-1 (PTCH1), relieving SMO inhibition and activating GLI transcription factors. Qian et al. (2019) established that tetrameric PTCH1 binds native ShhN via two asymmetric interfaces: **Interface 1** (the palmitoylated N-terminal peptide, predominant in `6OEV`) and **Interface 2** (the $\text{Ca}^{2+}$-mediated globular pseudo-active groove, captured in `6DMY`, `6E1H`, and `6N7H`, overlapping the `5E1` antibody and `HHIP` L2 competition site).

Although resveratrol suppresses *SHH*, *PTCH1*, *SMO*, and *GLI1* expression in cancer models, downstream target gene reduction cannot distinguish direct ShhN binding from indirect transcriptional or SIRT1-mediated pathways. This exploratory study documents resveratrol docking at `3M1N`, calibrates its Vina score against robotnikinin (`Stanton et al., 2009`; `Hitzenberger et al., 2017`; `Yun et al., 2020`), reports descriptive 10-ns MD metrics, and evaluates static proximity to `6OEV`.

---

## 2. Materials and Methods

### 2.1 Structure Preparation & Chain Editing
* **3M1N (`Receptor.pdb` → `receptor_clean.pdbqt`):** `3M1N` (1.85 Å) is annotated as a biological monomer (`A1`) but contains Chains A (`25–188`) and B (`23–190`) in the asymmetric unit. Crystallographic `HOH`, `SO4`, and `ZN` (`ZN A 200`, `ZN B 700`) were removed in AutoDock Tools 1.5.6 while retaining both Chains A and B. In `Receptor.pdb`, direct $\text{Zn}^{2+}$ ligands ($\le 2.15\ \text{\AA}$) are `His140` (`2.06 Å`), `Asp147` (`1.88–1.94 Å`), and `His182` (`2.13–2.14 Å`), whereas `Glu176` (`3.65–3.88 Å`), `His134` (`4.19–4.41 Å`), `Ser138` (`5.86–5.99 Å`), and `Glu137` (`9.51–9.78 Å`) lie farther away. `3M1N` contains no $\text{Ca}^{2+}$.
* **6OEV (`6OEV.pdb`):** PyMOL inspection confirmed Chain A = PTCH1, Chain C = ShhN (`PLM 23`, `24–188`), and Chains B/D = auxiliary components. Direct heavy-atom contact calculation ($\le 4.0\ \text{\AA}$) recovered 23 ShhN contacts (`PLM23, Cys24–Pro36, Lys38, Asp83, Ala108, Ile111, Ser112, Met114, Asn115, Met160, Glu167`).

### 2.2 Docking & Thermodynamic Calibration
CB-Dock2 identified cavity `C2` (`676 Å³`, center `(3, 3, 21) Å`, `−6.9 kcal/mol`). AutoDock Vina docked minimized trans-resveratrol (`ligand_minimized.pdbqt`) using a `24 × 17 × 25 Å` box at `(5.191, 1.523, 20.517) Å` (`exhaustiveness = 8`, `energy_range = 4`). Contact frequencies across all 9 models (`output.pdbqt`) and $\Delta G = RT \ln K_d$ conversions ($298.15\ \text{K}$) were computed with `scripts/analyze_interface_overlap.py`.

### 2.3 Molecular Dynamics & Superposition
GROMACS 2023.3 (CHARMM36 July 2022, TIP3P, CGenFF `UNL`, 208 $\text{Na}^+$, 214 $\text{Cl}^-$) ran steepest-descent minimization (793 steps, $E_{\text{pot}} = -3.6089 \times 10^6\ \text{kJ/mol}$), 100 ps NVT (`50,000 × 2 fs`, V-rescale, 300 K), 100 ps NPT (`50,000 × 2 fs`, Berendsen, 1 bar), and **10 ns** production (`5,000,000 × 2 fs`, V-rescale / Parrinello-Rahman). Trajectory `.xvg` outputs (`0–5 ns` vs. `5–10 ns`) and atom-to-residue mapped RMSF (`complex.gro`) were analyzed via `scripts/plot_md_metrics.py`. Globular-core (`40–188`) Kabsch superposition of `6OEV` onto `complex.gro` and `md_end_10ns.gro` was executed via `scripts/calculate_6oev_distance.py`.

---

## 3. Results & Discussion

### 3.1 Docking Ensemble, $K_d$ Calibration & Monomer Reality Check
* **Vina Ensemble:** Modes 2 and 4–9 differ by `4.28–5.10 Å` (`rmsd l.b.`) from mode 1 (`log.txt`). Across all 9 modes, consensus contacts ($\ge 6/9$) are `A:Phe73` (9/9), `A:Lys74` (9/9), `B:Lys45` (9/9), `B:Phe47` (9/9), `A:Arg68` (7/9), and `A:Leu76` (7/9), whereas `B:Glu53`, `B:Ala52`, and `B:Tyr174` (`5/9`) are mode-1-specific.
* **$K_d$ Arithmetic:** `−6.9 kcal/mol` corresponds to $K_d \approx 8.8\ \mu\text{M}$ ($\pm 2\ \text{kcal/mol}$ Vina error). For robotnikinin, Stanton et al.'s (2009) SPR $K_d = 3.1\ \mu\text{M}$ equals `−7.52 kcal/mol`, showing CB-Dock2's `−9.7 kcal/mol` overshoots by `2.18 kcal/mol` (~40×).
* **Monomer Check:** In `6OEV` Chain C, the `3M1N` Chain A (`68, 73, 74, 76`) and Chain B (`45, 47`) consensus walls sit `25.7–32.9 Å` apart, showing the `C2` pocket relies on `3M1N` crystal packing.

### 3.2 Descriptive 10-ns MD & PCA Correlation
Resveratrol remained bound in the cleft from `complex.gro` ($t=0$) to `md_end_10ns.gro` ($t=10\ \text{ns}$), with mean ligand RMSD `0.328 ± 0.079 nm` (`0–5 ns: 0.315`, `5–10 ns: 0.341`), `1.81 ± 0.66` H-bonds, `LJ-SR = −106.4 ± 10.3 kJ/mol`, and `Coul-SR = −64.0 ± 16.2 kJ/mol` (short-range energies, not $\Delta G_{\text{bind}}$). Mapped backbone RMSF confirmed low pocket mobility (`0.15–0.30 nm`), while N-termini reached `1.36–1.81 nm`. C$\alpha$ PCA (`PC1 = 48.83%`, `PC2 = 16.20%`) reports protein backbone motion only and strongly anti-correlates with $R_g$ (`r = −0.867`), consistent with Chain A–B COM distance closing from `38.22 Å` ($t=0$) to `36.89 Å` ($t=10\ \text{ns}$). `shamlog.log` lists `54` local minima across 1,001 frames, mostly 1–3 frame bins.

### 3.3 Static `6OEV` Superposition vs. Untested Interface 2
Globular-core superposition of `6OEV` onto `complex.gro` and `md_end_10ns.gro` yields minimum `UNL`-to-PTCH1 distances of `20.42 Å` ($t=0$) / `20.29 Å` ($t=10\ \text{ns}$) on Chain B and `18.93 Å` ($t=0$) / `10.58 Å` ($t=10\ \text{ns}$) on Chain A (`0` clashes). However, because `B:Lys45` and `B:Tyr174` overlap the `5E1`/`HHIP` pseudo-active surface (Interface 2), PTCH1 interference remains unresolved without `6DMY`/`6E1H`/`6N7H` superposition.

---

## 4. Conclusion & Limitations
Resveratrol docks at the `3M1N` A/B interface (`−6.9 kcal/mol`) and stays in contact over 10 ns with ordered pocket C$\alpha$ atoms (`0.15–0.30 nm`), yet the cavity may not exist in monomeric ShhN and lacks $\text{Zn}^{2+}$/$\text{Ca}^{2+}$. While static superposition shows no steric overlap with `6OEV` Interface 1, overlap with the `5E1`/`HHIP` surface leaves PTCH1 Interface 2 untested. Future work requires superposing `6DMY`/`6E1H`/`6N7H`, monomeric metal-bound docking, trajectory-level chain/ligand SASA post-processing (`gmx`), and *apo*/replicate runs.

---

## 5. References
1. Qi X, Schmiege P, Coutavas E, Wang J, Li X. Structures of human Patched and its complex with native palmitoylated sonic hedgehog. *Nature*. 2018;560(7716):128–132.
2. Qian H, Cao P, Hu M, Gao S, Yan N, Gong X. Inhibition of tetrameric Patched1 by Sonic Hedgehog through an asymmetric paradigm. *Nat Commun*. 2019;10:2320.
3. Pepinsky RB et al. Mapping Sonic Hedgehog-Receptor Interactions by Steric Interference. *J Biol Chem*. 2000;275(15):10995–11001.
4. Yun T, Wang J, Yang J, Huang W, Lai L, Tan W, Liu Y. Discovery of Small Molecule Inhibitors Targeting the Sonic Hedgehog. *Front Chem*. 2020;8:498.
5. Stanton BZ, Peng LF, Maloof N, et al. A small molecule that binds Hedgehog and blocks its signaling in human cells. *Nat Chem Biol*. 2009;5(3):154–156.
6. Hitzenberger M, Schuster D, Hofer TS. The Binding Mode of the Sonic Hedgehog Inhibitor Robotnikinin, a Combined Docking and QM/MM MD Study. *Front Chem*. 2017;5:76.
7. Trott O, Olson AJ. AutoDock Vina. *J Comput Chem*. 2010;31(2):455–461.
8. Abraham MJ et al. GROMACS. *SoftwareX*. 2015;1–2:19–25.
