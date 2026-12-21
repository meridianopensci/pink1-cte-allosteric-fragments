# PINK1 (`Q9BXM7`) `BC_Ind_N9` N-Methylation (`N1-Me` / `N2-Me`) Report

**Date:** 2026-12-16

> **Superseded by 5-Seed Consensus & Normalized NMA:** Single-seed `BC_Ind_N9` scores (`+0.674` / `-0.447`) and unnormalized heavy-atom ANM/GNM tables in this Stage 08 screen are moved to the Appendix below and superseded by [`PINK1_Consensus_5Seed_Report.md`](PINK1_Consensus_5Seed_Report.md) (`BC_Ind_N9` CTE `= -5.708 ± 0.162`, ATP `= -5.993 ± 0.060`, `ΔΔG = +0.285 ± 0.108 arb. units`) and [`nma_normalized_summary.csv`](../data/docking/dynamics/nma_normalized_summary.csv).

## 1. `MMFF94s` Pocket Relaxation & Exclusion Verdict
Pipeline: [screen_bc_n9_nme.py](../scripts/screen_bc_n9_nme.py).

| Compound | Lig RMSD (Å) | Clashes (<2.2 Å) Before→After | `ARG337` Polar Min (Å) | `GLU551` Polar Min (Å) | `CYS377:SG`–Lig C Min (Å) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **`BC_Ind_N9`** | 0.003 | 0 → **0** | 3.567 | 3.626 | 3.148 |
| **`BC_Ind_N9_N1Me`** | 0.010 | 0 → **8** | 3.551 | 3.116 | 3.595 |
| **`BC_Ind_N9_N2Me`** | 0.012 | 0 → **8** | 3.007 | 4.146 | 3.381 |

- **Exclude `N1-Me`/`N2-Me`:** Both `N1-Me` and `N2-Me` fail the `0`-clash criterion under `MMFF94s` relaxation (**`8` short contacts `< 2.2 Å`** each), and neither reaches `ΔΔG < -1.0 arb. units`. Unmethylated **`BC_Ind_N9`** remains the clash-free lead (standardized on the 5-seed consensus-medoid pose [`BC_Ind_N9_cte.pdb`](../data/structures/poses/BC_Ind_N9_cte.pdb) in downstream OpenMM `GBn2` and MD runs).

---

## 2. Saved Outputs
- CSVs: [n9_nme_docking.csv](../data/docking/bc_nwalk_nme/n9_nme_docking.csv), [n9_nme_relaxation.csv](../data/docking/bc_nwalk_nme/n9_nme_relaxation.csv), [n9_nme_nma_msf.csv](../data/docking/bc_nwalk_nme/n9_nme_nma_msf.csv), [n9_nme_nma_dccm.csv](../data/docking/bc_nwalk_nme/n9_nme_nma_dccm.csv)

---

## Appendix: Legacy / Superseded Calculations

> **Superseded Single-Seed Docking & Unnormalized ANM/GNM:** Retained for historical provenance only.

### A1. Single-Seed Dual-Pocket Docking (`arb. units`)
| Compound | HBD | cLogP | TPSA | CTE Score (`arb. units`) | ATP Score (`arb. units`) | $\Delta\Delta G$ (CTE−ATP, `arb. units`) | CTE Clashes | `ARG337` | `GLU551` | `ASP375` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`BC_Ind_N9_N2Me`** | 0 | 2.23 | 60.92 | **-6.194** | -5.563 | **-0.630** | **1** | True | False | True |
| **`BC_Ind_N9_N1Me`** | 0 | 2.23 | 60.92 | -5.928 | -5.693 | -0.235 | **2** | True | True | True |
| **`BC_Ind_N9`** | 1 | 2.22 | 71.78 | -5.435 | -6.109 | +0.674* | **0** | True | True | False |

*\*Stochastic ETKDGv3/Powell sampling; in the prior N-walk run `BC_Ind_N9` scored `CTE = -6.062`, `ATP = -5.615` (`ΔΔG = -0.447 arb. units`). `BC_Ind_N9_N2Me` reached `ΔΔG = -0.630 arb. units` (`CTE = -6.194`) with `1` docking clash.*

### A2. Unnormalized Trimmed ANM/GNM (`115–581`, `467` Nodes)
| System | Nodes | CTE GNM MSF (Top 10) | GNM Damping | CTE ANM MSF (Top 20) | ANM Damping | `TRP512 ↔ ASP362` | `TRP512 ↔ SER402` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Apo** | 467 | 0.020871 | — | 0.091415 | — | -0.3536 | -0.6472 |
| **`BC_Ind_N9`** | 485 | 0.018829 | 9.79% | 0.074072 | **18.97%** | -0.4012 | -0.6836 |
| **`BC_Ind_N9_N1Me`** | 486 | 0.018562 | 11.07% | 0.073260 | **19.86%** | -0.4244 | -0.6726 |
| **`BC_Ind_N9_N2Me`** | 486 | 0.018292 | 12.36% | 0.074420 | **18.59%** | -0.4072 | -0.6749 |
