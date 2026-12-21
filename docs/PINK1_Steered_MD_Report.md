# PINK1 (`Q9BXM7`, `115–581`) Explicit-Water OpenMM Steered MD Report

**Date:** 2026-12-17 | **Notebook:** [`02_PINK1_OpenMM_Steered_MD.ipynb`](../notebooks/02_PINK1_OpenMM_Steered_MD.ipynb)

---

![Steered MD Rupture Plots](../results/figures/pink1_smd_rupture_plots.png)

## 1. Simulation Protocol

All-atom explicit-water (`TIP3P-FB` + `0.15 M NaCl`, `Amber14` + `OpenFF Sage 2.1.0`) constant-velocity Steered MD (`n = 1` replica per ligand) on a Colab L4 GPU (`5,000` steps / `10 ps` NPT equilibration at `2.0 fs`, followed by `20 ps` center-of-mass pulling at `k_pull = 500 kJ/mol/nm²`, `v_pull = 0.15 nm/ps`). Mechanical unbinding work (`unbinding_work_kcal_mol`) is integrated over ligand displacement $\int F \, d(\text{COM}_{\text{dist}})$ (excluding residual spring energy $\Delta U_{\text{spring}}$ at `20 ps`).

---

## 2. 5-Ligand Comparative Unbinding Summary

| Ligand | Peak Rupture Force (`pN`) | Unbinding Work (`kcal/mol`) | Bound at `t0` (`< 3.5 Å`, `GLU551 / ARG337`)? | `GLU551` Break (`ps`, `3.5 Å`) | `ARG337` Break (`ps`, `3.5 Å`) | Breaking Order |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **`BC_Ind_N9`** | `1086.2` | **`268.09`** (`91.6%` post-peak) | `No / No` (`5.49 / 7.18 Å`) | `N/A (starts > 3.5 Å)` | `N/A (starts > 3.5 Å)` | `N/A (starts > 3.5 Å)` |
| **`BC_ImPy_N9`** | `1060.9` | **`256.34`** (`75.1%` post-peak) | `No / Yes` (`4.70 / 3.29 Å`) | `N/A (starts > 3.5 Å)` | **11** | `N/A (starts > 3.5 Å)` |
| **`CID_5396150`** | **`1088.5`** | `244.20` (`84.3%` post-peak) | `No / Yes` (`5.73 / 2.91 Å`) | `N/A (starts > 3.5 Å)` | 9 | `N/A (starts > 3.5 Å)` |
| **`CID_13698516`** | `944.3` | `223.80` (`10.8%` post-peak, `19 ps` boundary) | `Yes / Yes` (`2.99 / 3.04 Å`) | 4 | 2 | `ARG337_first` |
| **`Urolithin_A`** | `907.6` | `203.87` (`93.4%` post-peak) | `Yes / Yes` (`2.45 / 2.66 Å`) | 10 | 6 | `ARG337_first` |

---

## 3. Key Findings & Fast-Pull Caveat

- **Lead vs. Control Separation:** The three lead scaffolds (`BC_Ind_N9`, `BC_ImPy_N9`, `CID_5396150`) show higher numeric fast-pull peak force (`1060.9–1088.5 pN`) and unbinding work (`244.20–268.09 kcal/mol`, `n = 1` replica/ligand) than the `CID_13698516` comparator (`944.3 pN`, `223.80 kcal/mol`) and `Urolithin_A` (`3,8-di-OH` regioisomer comparator, `907.6 pN`, `203.87 kcal/mol`).
- **Mechanism & Starting-Distance Notes:** In `results/smd/pink1_smd_summary.csv`, `GLU551_break_ps` (and `BC_Ind_N9` `ARG337_break_ps`) are marked `NA` because they start `> 3.5 Å` (`bound_t0 = False`) after NPT relaxation (`CID_5396150 = 5.73 Å`, `BC_Ind_N9 = 5.49 Å`, `BC_ImPy_N9 = 4.70 Å` at `t = 1 ps`; `BC_Ind_N9` `ARG337` also starts at `7.18 Å`), rather than undergoing a mid-pull bond rupture. `CID_13698516` and `CID_5396150` `break_ps` values reflect first `3.5 Å` threshold crossings at `1 ps` sampling resolution. Across the four mid-window peaks, **`75.1%–93.4%` of `unbinding_work_kcal_mol`** (`91.6%` `BC_Ind_N9` after `t = 10 ps`, `93.4%` `Urolithin_A`, `84.3%` `CID_5396150`, `75.1%` `BC_ImPy_N9`) accrues post-peak, dominated by viscous drag × pull path length at `v = 0.15 nm/ps`, and total work partly tracks total pull displacement (`ΔCOM = 2.401 nm`, final `COM = 2.910 nm` for `BC_Ind_N9` vs. `ΔCOM = 2.054 / 1.998 nm`, final `2.482 / 2.487 nm` for `CID_5396150` / `Urolithin_A`). Normalized by pull displacement, `BC_Ind_N9` ranks **4th of 5** (`111.7 kcal/mol/nm`), behind `CID_5396150` (`118.9 kcal/mol/nm`), `CID_13698516` (`117.4 kcal/mol/nm`), and `BC_ImPy_N9` (`112.7 kcal/mol/nm`), and ahead of `Urolithin_A` (`102.0 kcal/mol/nm`). `CID_13698516` peaks at the `19 ps` boundary (`944.3 pN`, `10.8%` post-peak) without a clear rupture event, while `BC_ImPy_N9` retains `ARG337` longest under pull (`11 ps`).
- **Fast-Pull Drag, Boundary & Single-Replica Caveat:** Pulling at `v = 0.15 nm/ps` after `10 ps` equilibration (`n = 1` replica per ligand; `tip3p`/`TIP3P-FB` water, all-atom COM pulling with unrestrained pocket `Cα` atoms vs. heavy-atom COM analysis) introduces viscous drag that inflates absolute rupture forces (`~908–1,089 pN`) and creates substantial `k × (d_target − d_cur)` spring lag (`~1.3 nm` at `1,086 pN`); values represent **relative kinetic unbinding rankings** under identical conditions rather than equilibrium affinities or multi-replica statistics. Furthermore, forces do not return to baseline at `t = 20 ps` (`500.0–918.8 pN` remaining), `d_target` was stepped discontinuously every `1 ps` (`0.15 nm`/step), and pulling `2.48–2.91 nm` inside a `1.2 nm`-padded box risks periodic-image proximity near `t = 20 ps`.

---

## 4. Saved Outputs
- Summary CSV: [pink1_smd_summary.csv](../results/smd/pink1_smd_summary.csv)
- Trajectories CSV: [pink1_smd_trajectories.csv](../results/smd/pink1_smd_trajectories.csv)
- Figure: [pink1_smd_rupture_plots.png](../results/figures/pink1_smd_rupture_plots.png)
