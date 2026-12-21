# PINK1 (`Q9BXM7`) 2nd-Generation `CID 5396150` Analog Screen & Dynamics Report

**Date:** 2026-12-16

> **Superseded by 5-Seed Consensus & Normalized NMA:** Single-seed docking scores (`arb. units`) and unnormalized heavy-atom ANM/GNM tables in this Stage 06 exploratory screen are moved to the Appendix below and superseded by [`PINK1_Consensus_5Seed_Report.md`](PINK1_Consensus_5Seed_Report.md), [`PINK1_Isosteres_And_Mutant_Rescue_Report.md`](PINK1_Isosteres_And_Mutant_Rescue_Report.md), and [`nma_normalized_summary.csv`](../data/docking/dynamics/nma_normalized_summary.csv).

## 1. Covalent Warhead Reach & `MMFF94s` Local Pocket Relaxation

- **Covalent Warhead Reach:** None of the three electrophilic analogs (`BC_CA_06` `6.519 Å`, `BC_Chl_08` `7.161 Å`, `BC_Acr_07` `9.407 Å`, measured as `Warhead C↔CYS377:SG`) place their electrophilic carbon within the `3.2–3.8 Å` `CYS377:SG` attack window in the docked CTE pose (and all three prefer the ATP site).
- **`MMFF94s` Local Pocket Relaxation (Top 3 Hits):** Executed via [fix_post_bc_2ndgen.py](../scripts/fix_post_bc_2ndgen.py) (`6.0 Å` pocket + latch residues `337, 375, 377, 512, 551`, backbone constrained).

| Hit | Lig RMSD (Å) | Clashes (<2.2 Å) Before→After | `ARG337` Polar Min (Å) | `GLU551` Polar Min (Å) | `CYS377:SG`–Lig C Min (Å) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **`BC_CA_06`** | 0.180 | 0 → **1** | **3.085** | 4.700 | 3.901 |
| **`BC_Ind_iPr_04`** | 0.044 | 0 → **3** | 7.081 | **2.401** | 2.597 |
| **`BC_Ind_03`** | 0.006 | 0 → **0** | 7.513 | 4.789 | 3.127 |

- **`BC_Ind_03`** relaxes with **`0` clashes** (`RMSD = 0.006 Å`), whereas `BC_CA_06` (`1` clash, retains `ARG337` at `3.085 Å` but loses `GLU551`) and `BC_Ind_iPr_04` (`3` clashes, locks `GLU551` at `2.401 Å` but sits `7.081 Å` from `ARG337`) cannot simultaneously bridge `ARG337` and `GLU551` without steric strain.

---

## 2. Saved Outputs
- Docking CSV: [bc_2ndgen_docking.csv](../data/docking/bc_2ndgen/bc_2ndgen_docking.csv)
- Relaxation CSV: [bc_2ndgen_relaxation.csv](../data/docking/bc_2ndgen/bc_2ndgen_relaxation.csv)
- NMA CSVs: [bc_2ndgen_nma_msf.csv](../data/docking/bc_2ndgen/bc_2ndgen_nma_msf.csv), [bc_2ndgen_nma_dccm.csv](../data/docking/bc_2ndgen/bc_2ndgen_nma_dccm.csv)

---

## Appendix: Legacy / Superseded Calculations

> **Superseded Single-Seed Docking & Unnormalized ANM/GNM:** All docking scores below are empirical RDKit/Powell scores (`arb. units`, not calibrated `kcal/mol`); unnormalized heavy-atom ANM damping (`18.36%–24.41%`) and unreduced composite-Hessian DCCM shifts are superseded by Schur-complement-normalized NMA in Report 05 (`1.39%–1.59%`, within noise of decoy).

### A1. Single-Seed Dual-Pocket Docking (`screen_bc_2ndgen.py`)
Protocol: `ETKDGv3` (`8` conformers) + `MMFF94s` + Powell optimization in [AF-Q9BXM7-F1-model_v6.cif](../data/structures/AF-Q9BXM7-F1-model_v6.cif) (`CTE`: `[5.86, 10.66, 20.55]`; `ATP`: `[15.58, 0.69, -3.36]`).

| Compound | MW | cLogP | TPSA | HBD/HBA | CTE Score (`arb. units`) | ATP Score (`arb. units`) | $\Delta\Delta G$ (CTE−ATP, `arb. units`) | CTE Clashes | `ARG337` HB | `GLU551` HB | Warhead C↔`CYS377:SG` (Å) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`BC_Acr_07`** | 297.27 | 2.48 | 99.77 | 3/5 | -6.199 | -6.342 | +0.143 | 2 | True | True | 9.407 |
| **`BC_CA_06`** | 336.30 | 2.01 | 123.56 | 3/6 | -5.985 | -6.782 | +0.797 | 0 | True | False | 6.519 |
| **`BC_Ind_iPr_04`** | 278.31 | 3.95 | 58.89 | 1/3 | -5.830 | -5.989 | +0.159 | 0 | False | True | — |
| **`BC_Ind_03`** | 236.23 | 2.82 | 58.89 | 1/3 | -5.815 | -5.658 | **-0.157** | 1 | False | True | — |
| **`BC_tBu_02`** | 284.31 | 3.65 | 70.67 | 2/4 | -5.746 | -5.839 | +0.094 | 1 | False | True | — |
| **`CID_5396150_Ref`** | 228.20 | 2.36 | 70.67 | 2/4 | -5.380 | -4.665 | **-0.715** | 0 | False | True | — |
| **`BC_Chl_08`** | 319.70 | 2.53 | 99.77 | 3/5 | -4.970 | -5.625 | +0.655 | 2 | True | True | 7.161 |
| **`BC_iPr_01`** | 270.28 | 3.48 | 70.67 | 2/4 | -4.840 | -4.839 | -0.001 | 0 | False | False | — |
| **`BC_FPyr_05`** | 260.22 | 2.80 | 59.67 | 1/4 | -4.390 | -4.873 | +0.483 | 0 | False | True | — |

- *Single-seed selectivity note:* `CID_5396150_Ref` (`ΔΔG = -0.715 arb. units`, `0` clashes), `BC_Ind_03` (`ΔΔG = -0.157 arb. units`, `MW=236.23`, `cLogP=2.82`, `TPSA=58.89 Å²`), and `BC_iPr_01` (`ΔΔG = -0.001 arb. units`, `0` clashes) were the only compounds with negative single-seed `ΔΔG`, while `BC_Ind_iPr_04` (`-5.830`) and `BC_CA_06` (`-5.985`) favored the ATP site (`ΔΔG = +0.159` and `+0.797 arb. units`).

### A2. Unnormalized Trimmed ANM/GNM (`115–581`, `467` Structured Residues)

| System | Nodes | CTE GNM MSF (Top 10) | GNM Damping vs Apo | CTE ANM MSF (Top 20) | ANM Damping vs Apo | Core ANM MSF (Top 20) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Apo** | 467 | 0.020871 | — | 0.091415 | — | 0.847034 |
| **`BC_CA_06`** | 492 | 0.017770 | **14.86%** | 0.069105 | **24.41%** | 0.824441 |
| **`BC_Ind_iPr_04`** | 488 | 0.017548 | **15.92%** | 0.071800 | **21.46%** | 0.844592 |
| **`BC_Ind_03`** | 485 | 0.018337 | **12.14%** | 0.074633 | **18.36%** | 0.830267 |

- *Unreduced Composite-Hessian Cross-Correlation (ANM top 20 modes):* `TRP512 ↔ ASP362` (`-0.3536 → -0.3990` to `-0.4318`), `TRP512 ↔ ASP384` (`-0.0048 → -0.0624` to `-0.0899`), `TRP512 ↔ SER402` (`-0.6472 → -0.6678` to `-0.6900`), and `ASP375/CYS377 ↔ SER228` (`+0.021` to `+0.037`).
