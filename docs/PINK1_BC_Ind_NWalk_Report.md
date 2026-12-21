# PINK1 (`Q9BXM7`) Strategy A Nitrogen Walk on `BC_Ind_03` Report

**Date:** 2026-12-16

## 1. Dual-Pocket Docking (`CTE-latch` vs. `ATP-site`) & ADME
Pipeline: [screen_bc_ind_nwalk.py](../scripts/screen_bc_ind_nwalk.py) (`ETKDGv3` + `MMFF94s` + Powell optimization on [AF-Q9BXM7-F1-model_v6.cif](../data/structures/AF-Q9BXM7-F1-model_v6.cif)). All docking scores are empirical RDKit/Powell scores (`arb. units`).

| Compound | MW | cLogP | TPSA | HBD/HBA | CTE Score (`arb. units`) | ATP Score (`arb. units`) | $\Delta\Delta G$ (CTE−ATP, `arb. units`) | CTE Clashes | `ARG337` | `GLU551` | `THR552` | `ASP375` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`BC_Ind_N9`** | 237.22 | 2.22 | 71.78 | 1/4 | **-6.062** | -5.615 | **-0.447** | 0 | False | True | False | True |
| **`BC_Ind_03_Base`** | 236.23 | 2.82 | 58.89 | 1/3 | -5.320 | -5.160 | -0.160 | 0 | True | True | False | False |
| **`BC_Ind_N7`** | 237.22 | 2.22 | 71.78 | 1/4 | -5.481 | -5.623 | +0.141 | 0 | True | True | False | True |
| **`BC_Ind_N10`** | 237.22 | 2.22 | 71.78 | 1/4 | -5.795 | -5.975 | +0.180 | 0 | True | True | False | False |
| **`BC_Ind_Pyr`** | 238.21 | 1.61 | 84.67 | 1/5 | -5.415 | -5.930 | +0.515 | 0 | True | True | False | True |
| **`BC_Ind_N8`** | 237.22 | 2.22 | 71.78 | 1/4 | -5.185 | -6.121 | +0.936 | 0 | True | True | False | True |

- **`BC_Ind_N9`** is the only Nitrogen-Walk analog to improve both CTE affinity (`-6.062` vs `-5.320 arb. units`) and CTE selectivity ($\Delta\Delta G = -0.447$ vs `-0.160 arb. units`, `0` clashes), while keeping favorable CNS/mitochondrial ADME (`MW=237.22`, `cLogP=2.22`, `TPSA=71.78 Å²`). It does not reach the `< -1.0 arb. units` threshold (`ATP_Score = -5.615`).
- `BC_Ind_N7`, `N10`, `Pyr`, and `N8` all shift toward ATP-site preference ($\Delta\Delta G = +0.141$ to `+0.936 arb. units`) due to stronger ATP-hinge polar contacts.
- *5-Seed Update:* Single-seed `BC_Ind_N9` selectivity ($\Delta\Delta G = -0.447$) was later superseded by 5-seed deterministic consensus docking ($\Delta\Delta G = +0.285 \pm 0.108\text{ arb. units}$; see [PINK1_Consensus_5Seed_Report.md](PINK1_Consensus_5Seed_Report.md)), motivating the hinge-deactivated `BC_ImPy_N9` isostere in [PINK1_Isosteres_And_Mutant_Rescue_Report.md](PINK1_Isosteres_And_Mutant_Rescue_Report.md).

---

## 2. `MMFF94s` Pocket Relaxation & Normalized NMA Note

| Hit | Lig RMSD (Å) | Clashes (<2.2 Å) Before→After | `ARG337` Polar Min (Å) | `GLU551` Polar Min (Å) | `CYS377:SG`–Lig C Min (Å) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **`BC_Ind_N9`** | 0.004 | 0 → **0** | 6.641 | 4.962 | 3.196 |
| **`BC_Ind_N7`** | 0.009 | 0 → **6** | 4.532 | 2.334 | 3.852 |

- **`BC_Ind_N9`** remains **0 clashes** after relaxation (`RMSD = 0.004 Å`), though `GLU551` and `ARG337` side chains drift outward (`4.962 Å` and `6.641 Å`) without simultaneous bridging; **`BC_Ind_N7`** forms `6` short contacts (`<2.2 Å`) when `GLU551` pulls to `2.334 Å`. *(Geometry Reconciliation: Stage 08 single-seed `MMFF94s` gave `3.567 Å` / `3.626 Å`; all downstream comparisons standardize on the 5-seed consensus-medoid pose [`BC_Ind_N9_cte.pdb`](../data/structures/poses/BC_Ind_N9_cte.pdb), which relaxes in OpenMM `GBn2` (`115–581`) to `ARG337 = 6.015 Å`, `GLU551 = 4.940 Å`, `0` clashes.)*
- **Normalized NMA Note:** Unnormalized heavy-atom WT damping (`18.93%`, moved to the Appendix below) reflects node-density inflation and is superseded by Schur-complement-reduced [`run_nma_normalized.py`](../scripts/run_nma_normalized.py) (`1.39%` WT `1bead_COM` and `1.59%` `Norm_Heavy` ANM20 damping vs. `1.57%` / `1.62%` `Shuffled_Decoy`; `1.41%` `1bead_COM` / `1.63%` `Norm_Heavy` in `Leu539Phe` vs. `1.57%` / `1.62%` decoy).

---

## 3. Saved Outputs
- Docking CSV: [nwalk_docking.csv](../data/docking/bc_nwalk/nwalk_docking.csv)
- Relaxation CSV: [nwalk_relaxation.csv](../data/docking/bc_nwalk/nwalk_relaxation.csv)
- NMA CSVs: [nwalk_nma_msf.csv](../data/docking/bc_nwalk/nwalk_nma_msf.csv), [nwalk_nma_dccm.csv](../data/docking/bc_nwalk/nwalk_nma_dccm.csv)
- Lead Pose: [BC_Ind_N9_cte.pdb](../data/structures/poses/BC_Ind_N9_cte.pdb)

---

## Appendix: Legacy / Superseded Calculations

> **Unnormalized Trimmed ANM/GNM (`115–581`, `467` Structured Nodes):** Retained for historical provenance only; superseded by Schur-complement-normalized NMA in [`nma_normalized_summary.csv`](../data/docking/dynamics/nma_normalized_summary.csv).

| System | Nodes | CTE GNM MSF (Top 10) | GNM Damping | CTE ANM MSF (Top 20) | ANM Damping | Core ANM MSF (Top 20) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Apo** | 467 | 0.020871 | — | 0.091415 | — | 0.847034 |
| **`BC_Ind_N9`** | 485 | 0.018466 | **11.52%** | 0.074106 | **18.93%** | 0.821922 |
| **`BC_Ind_N7`** | 485 | 0.018812 | **9.87%** | 0.074203 | **18.83%** | 0.823404 |
