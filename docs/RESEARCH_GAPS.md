# Research Questions & Scientific Caveats

This note summarizes the open structural questions addressed by this exploratory screen without overstating what a single 10-ns dimer simulation can establish.

---

## 1. PTCH1 Interface 1 (`6OEV`) vs. Interface 2 (`6DMY`, `6E1H`, `6N7H`)
* **Qian et al. (2019, *Nat. Commun.*)** showed that tetrameric PTCH1 engages native ShhN through two asymmetric interfaces: **Interface 1** (the palmitoylated N-terminal peptide, predominant in `6OEV`) and **Interface 2** (the $\text{Ca}^{2+}$-mediated globular pseudo-active groove, captured in `6DMY`, `6E1H`, and `6N7H`).
* Static Kabsch superposition of `6OEV` onto `complex.gro` ($t=0$) and `md_end_10ns.gro` ($t=10\ \text{ns}$) places resveratrol (`UNL`) `18.9–20.4 Å` ($t=0$) and `10.6–20.3 Å` ($t=10\ \text{ns}$) away from `6OEV` PTCH1 (`0` clashes).
* However, consensus contact `B:Lys45` (9/9 Vina modes) and mode-1 contact `B:Tyr174` (5/9 modes) belong to the `5E1`/`HHIP` pseudo-active surface (Yun et al., 2020), which coincides with **PTCH1 Interface 2**. Therefore, PTCH1 interference **can neither be confirmed nor excluded** without superposing `6DMY`, `6E1H`, and `6N7H`.

## 2. Crystallographic Dimer Dependency (`3M1N` A/B Interface)
* RCSB PDB assigns `3M1N` a **monomeric (`A1`)** biological assembly. Chains A and B in the asymmetric unit share a minimal contact (`Glu71`, `Lys74` on A within 4.0 Å of `Tyr44` on B).
* On a single `6OEV` Chain C monomer, the consensus Chain A (`68, 73, 74, 76`) and Chain B (`45, 47`) pocket walls are **`25.7–32.9 Å` apart**. Thus, the `C2` pocket depends directly on `3M1N` crystal packing and may not form on monomeric ShhN in solution.

## 3. Omitted Metals & Robotnikinin Benchmark Limitations
* In `Receptor.pdb`, direct $\text{Zn}^{2+}$ ligands ($\le 2.15\ \text{\AA}$) are `His140`, `Asp147`, and `His182` (`Glu176` is 3.65–3.88 Å away); both $\text{Zn}^{2+}$ ions were stripped for docking/MD, and `3M1N` lacks the structural $\text{Ca}^{2+}$ ions present in `3HO5`/`6N7H`.
* Robotnikinin has no experimental co-crystal structure (its pose is predicted by docking + QM/MM MD; Hitzenberger et al., 2017) and failed to reduce *Gli1* mRNA in Yun et al.'s (2020) medulloblastoma assay. Furthermore, CB-Dock2's `−9.7 kcal/mol` score overshoots Stanton et al.'s (2009) SPR $K_d = 3.1\ \mu\text{M}$ (`−7.52 kcal/mol`) by `2.18 kcal/mol` (~40-fold).

## 4. Interpreting the 10-ns MD Trajectory Descriptively
* Over 10 ns, resveratrol remained within the cleft (`md_end_10ns.gro`) while pocket C$\alpha$ RMSF stayed `0.15–0.30 nm`.
* Because C$\alpha$ `PC1` (48.83% variance) strongly anti-correlates with $R_g$ (`r = -0.867`) and Chain A–B COM distance decreases from `38.22 Å` ($t=0$) to `36.89 Å` ($t=10\ \text{ns}$), the observed $R_g$/SASA decline reflects global inter-chain closure rather than proven ligand-induced compaction.
