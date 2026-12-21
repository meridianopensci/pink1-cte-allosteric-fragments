# PINK1 (`Q9BXM7`, `115–581`) 1.0 ns Unrestrained Explicit-Water NPT MD Report

**Date:** 2026-12-17 | **Notebook:** [`03_PINK1_OpenMM_Unbiased_MD.ipynb`](../notebooks/03_PINK1_OpenMM_Unbiased_MD.ipynb)

---

![1.0 ns Unbiased NPT MD Stability](../results/figures/pink1_unbiased_1ns_stability.png)

## 1. Simulation Protocol

100% unrestrained protein (`PINK1 115–581`) in explicit water (`TIP3P-FB`, `1.0 nm` dodecahedron padding, `0.15 M NaCl`, `Amber14` + `OpenFF Sage 2.1.0`) with Hydrogen Mass Repartitioning (`hydrogenMass = 3.0 amu`, `4.0 fs` timestep, `250,000` steps = `1.0 ns` total, `n = 1` replica per ligand, `100` frames at `10 ps` intervals, `300 K`, `1 bar`). Note that `4.0 fs` HMR production started directly after minimization and `300 K` velocity assignment (zero `2.0 fs` NVT/NPT warm-up), and neither `BC_ImPy_N9` nor `Leu539Phe` was simulated in unbiased MD.

---

## 2. 1.0 ns Trajectory Summary (`100` Frames per Ligand)

| Ligand | Lig Heavy RMSD (Å) | Pocket-Aligned Lig RMSD (Å) | Lig COM RMSD (Å) | CTE Cα RMSD (Å) | Pocket COM Dist (Å) | Retained (`< 8.0 Å`) | `ARG337` Mean (Å) / `< 3.5 Å` | `GLU551` Mean (Å) / `< 3.5 Å` / Within `5.5 Å` (`< 5.5 Å`)* | `CYS377:SG` Mean (Å) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`BC_Ind_N9`** | 2.02 | 1.61 | 1.62 | 1.43 | 5.55 | **100.0%** | 6.23 / 0.0% | 4.82 / 0.0% / **94.0%** | **4.70** |
| **`CID_5396150`** | **1.26** | **1.16** | 0.90 | 1.22 | **3.72** | **100.0%** | **3.27** / 69.0% | 5.11 / 1.0% / 60.0% | **4.20** |
| **`Urolithin_A`** | 1.44 | 1.55 | **0.82** | **1.14** | 4.11 | **100.0%** | 3.29 / **81.0%** | **4.72** / 7.0% / **94.0%** | **3.74** |

*\*Water-bridge-compatible heavy-atom distance (`< 5.5 Å`); no explicit water-mediated bridging was computed.*

---

## 3. Key Findings

- **Complete Pocket Retention:** All three ligands remain `100.0%` retained inside the CTE–C-lobe groove (`COM < 8.0 Å`) over `1.0 ns` (`TIP3P-FB` water, unrestrained pocket `Cα` atoms, heavy-atom COM metrics) with low pocket-aligned ligand RMSD (`1.16–1.61 Å`) and stable CTE backbone (`CTE Cα RMSD = 1.14–1.43 Å`). Because no `Apo` MD control was simulated, `CTE` `Cα` stability cannot be attributed to ligand binding.
- **Binding Modes, Pre-Equilibrium Drift & Non-Covalent Geometry:** `CID_5396150` (`Pocket COM = 3.72 Å`, `ARG337 < 3.5 Å = 69.0%`, `GLU551` within `5.5 Å` [water-bridge-compatible heavy-atom distance; no explicit water mediation computed] = `60.0%`, `1.0% < 3.5 Å`) and `Urolithin_A` (`ARG337 < 3.5 Å = 81.0%`, `GLU551` within `5.5 Å` = `94.0%`) maintain `ARG337` contacts within `3.5 Å` (distance-only cutoff, no donor/angle check). By contrast, `BC_Ind_N9` relies on **`94.0%` `GLU551` within `5.5 Å`** (`4.82 Å`; water-bridge-compatible heavy-atom distance, no explicit water mediation computed) and deeper hydrophobic channel packing (`ARG337 = 6.23 Å`, `0.0% < 3.5 Å`). `CID_5396150`'s `ARG337 < 3.5 Å` contact is `41/41` (`100%`) for `t ≤ 0.41 ns` and drops to `28/59` (`47.5%`) for `t > 0.41 ns` (so `69.0%` averages two regimes), alongside a transient `pocket_aligned_lig_rmsd_A` shift to `2.13 Å` at `0.46 ns` (`GLU551` settling from `5.59 Å` in `0–0.4 ns` to `4.34 Å` in `0.6–1.0 ns`). Meanwhile, `BC_Ind_N9` `lig_com_rmsd_A` rises steadily across 250-ps quartiles (`0.91 → 1.50 → 1.80 → 2.29 Å`; `0.91 → 2.40 Å` first-20 vs. last-20 frames). Over the final `0.81–1.00 ns` window (`CID_5396150`: `lig_heavy_rmsd = 0.88 Å`, `pkt_rmsd = 0.95 Å`, `com_rmsd = 0.64 Å`, `ARG337 = 3.54 Å`, `GLU551 = 4.45 Å`; `Urolithin_A`: `lig_heavy_rmsd = 1.53 Å`, `pkt_rmsd = 1.63 Å`, `com_rmsd = 0.87 Å`, `ARG337 = 3.41 Å`; `BC_Ind_N9`: `lig_heavy_rmsd = 2.64 Å`, `pkt_rmsd = 1.63 Å`, `com_rmsd = 2.40 Å`, `ARG337 = 6.27 Å`), **`CID_5396150` (and even `Urolithin_A` by `com_rmsd`) outperforms `BC_Ind_N9` in `1.0 ns` unbiased pocket retention**. `BC_Ind_N9`'s prioritization rests instead on non-significant Boltz-2 counts (`p = 0.303`) and drag-dominated SMD work. All three remain strictly non-covalent relative to `CYS377:SG` (`3.74–4.70 Å`). These drifts, together with starting `4.0 fs` HMR production directly after minimization and `300 K` velocity assignment (zero `2.0 fs` NVT/NPT warm-up, and without `BC_ImPy_N9` or `Leu539Phe` simulated), indicate that `1.0 ns` (`n = 1` replica per ligand) represents pre-equilibrium cavity retention rather than equilibrated binding, requiring multi-replica `100+ ns` explicit-solvent MD follow-up.

---

## 4. Saved Outputs
- Summary CSV: [pink1_unbiased_1ns_summary.csv](../results/md/pink1_unbiased_1ns_summary.csv)
- Trajectories CSV: [pink1_unbiased_1ns_trajectories.csv](../results/md/pink1_unbiased_1ns_trajectories.csv)
- Figure: [pink1_unbiased_1ns_stability.png](../results/figures/pink1_unbiased_1ns_stability.png)
