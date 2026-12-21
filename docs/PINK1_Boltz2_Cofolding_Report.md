# PINK1 (`Q9BXM7`, `115–581`) Blind Boltz-2 Induced-Fit Co-Folding Report

**Date:** 2026-12-17 | **Notebook:** [`01_PINK1_Boltz2_Chai1_Cofolding.ipynb`](../notebooks/01_PINK1_Boltz2_Chai1_Cofolding.ipynb) | **Analysis Script:** [`analyze_colab_boltz2.py`](../scripts/analyze_colab_boltz2.py)

---

![Boltz-2 Localization Summary](../results/figures/pink1_boltz2_localization.png)

## 1. Protocol & Localization Criteria

Blind Boltz-2 co-folding (`30` diffusion samples total: `5` models per condition across `BC_Ind_N9`, `BC_ImPy_N9`, and `CID_5396150`, each tested in **Apo** and **`+ ATP + Mg²⁺`** states on human PINK1 residues `115–581`). Predicted `.cif` structures and confidence JSONs are stored in [`results/boltz2/predictions/`](../results/boltz2/predictions/) and parsed in [`boltz2_30models_analyzed.csv`](../results/boltz2/boltz2_30models_analyzed.csv) and [`boltz2_condition_summary.csv`](../results/boltz2/boltz2_condition_summary.csv).

- **Site Classification Rule:** `CTE_Groove` requires `d_CTE_min_A < 6.0 Å` and `d_CTE_COM_A < d_ATP_COM_A`; `ATP_Cleft` requires `d_ATP_min_A < 6.0 Å` and `d_ATP_COM_A < d_CTE_COM_A`; all remaining surface poses are classified as `Other`.

---

## 2. Per-Condition Summary (`30` Models)

| Condition | Ligand | State | `n` | `CTE_Groove` | `ATP_Cleft` | `Other` | `d_CTE_COM` Mean (Å) | `d_ATP_COM` Mean (Å) | `CYS377:SG` Min / Mean (Å) | `lig_pLDDT` Mean / Max | `ipTM` Mean / Max |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`BC_ImPy_N9_apo`** | `BC_ImPy_N9` | Apo | 5 | **2** | 0 | 3 | 16.31 | 14.55 | 13.11 / 18.13 | 20.77 / 22.15 | 0.610 / 0.643 |
| **`BC_ImPy_N9_ATP_Mg`** | `BC_ImPy_N9` | `ATP+Mg` | 5 | 1 | 1 | 3 | 12.84 | 9.80 | 6.56 / 12.32 | 21.73 / 24.51 | 0.638 / **0.663** |
| **`BC_Ind_N9_apo`** | `BC_Ind_N9` | Apo | 5 | **2** | 1 | 2 | 13.38 | 9.77 | 3.76* / 12.21 | 22.15 / 23.42 | 0.611 / 0.626 |
| **`BC_Ind_N9_ATP_Mg`** | `BC_Ind_N9` | `ATP+Mg` | 5 | **2** | **0** | 3 | **10.68** | 12.47 | 8.71 / 14.16 | 22.31 / 23.28 | 0.636 / 0.653 |
| **`CID_5396150_apo`** | `CID_5396150` | Apo | 5 | 1 | 1 | 3 | 14.93 | 19.24 | 3.97 / 15.74 | **24.24 / 25.60** | 0.585 / 0.606 |
| **`CID_5396150_ATP_Mg`** | `CID_5396150` | `ATP+Mg` | 5 | 0 | **2** | 3 | 16.05 | 10.38 | 8.41 / 12.23 | 22.72 / 23.14 | 0.630 / 0.657 |

*\*Note: In `BC_Ind_N9_apo`, `3.76 Å` belongs to an `ATP_Cleft` pose (`d_ATP_COM = 1.51 Å`); the closest `BC_Ind_N9` `CTE_Groove` pose to `CYS377:SG` is `6.73 Å`.*

---

## 3. Key Findings & Fragment-Mobility Caveat

- **CTE-Groove Localization (`BC_Ind_N9` & `BC_ImPy_N9`):** Across all 10 samples per ligand, rim-contact `CTE_Groove` counts were **`4/10`** for `BC_Ind_N9` (`1/10` `ATP_Cleft`; `0/5` ATP-cleft displacement with `ATP + Mg²⁺`), **`3/10`** for `BC_ImPy_N9` (`1/10` `ATP_Cleft`), and **`1/10`** for `CID_5396150` (`3/10` `ATP_Cleft`, including `2/5` in `ATP + Mg²⁺`). Restricting to the strict cavity-interior subset (`CTE_Groove` models with `d_CTE_COM < 8.0 Å`) yields **`3/10`** (`BC_Ind_N9`), **`0/10`** (`BC_ImPy_N9`), and **`1/10`** (`CID_5396150`). Because the 5 diffusion samples per condition share a single trunk/seed, two-sided Fisher's exact `p = 0.303` (`4/10` vs. `1/10`) is descriptive only rather than a test of independent replicates; moreover, pocket definitions compare asymmetric residue sets (`6` CTE residues vs. `3` ATP-cleft residues: `K219`, `D362`, `D384`, omitting P-loop `162–170` and hinge `M318`, which can inflate `Other` counts).
- **Low Fold/Ligand Confidence, `ipTM == lig_ipTM` Confounding & No Dual Bridging:** Condition-mean `complex_pLDDT` (`0.30–0.33`, `~0.31` overall) and `pTM` (`0.50–0.59`) reflect low overall fold confidence, and `ATP`/`Mg²⁺` cleft occupancy in `+ ATP + Mg²⁺` models was not separately verified by `analyze_colab_boltz2.py`. With `--use_potentials` disabled, local steric clashes also appear in predicted models (`1.17 Å` / `2.04 Å` minimum interatomic distances). `analyze_colab_boltz2.py` reads `iptm` and `ligand_iptm` separately, but Boltz-2 emitted identical values (`max |ipTM - lig_ipTM| = 0.0`) across all 30 models (`ipTM == ligand_iptm` holds by definition in a 1-protein-chain complex; isolating the test ligand in `ATP_Mg` requires `pair_chains_iptm` for A–B), so the `~0.59–0.61 → ~0.63–0.66` `ipTM` increase in `ATP + Mg²⁺` conditions reflects overall complex/nucleotide interface confidence rather than improved test-ligand binding. Finally, `0/8` `CTE_Groove` models simultaneously contact both `ARG337` and `GLU551` (so dual `ARG337`–`GLU551` bridging is not observed, leaving `BC_Ind_N9` as a **candidate CTE-groove fragment** rather than a confirmed molecular glue), condition-mean `lig_pLDDT` spans `20.77–24.24` (10-model compound means `21.25–23.48`, single-sample range `18.07–25.60`), and `17/30` (`57%`) of blind samples fall into `Other` non-pocket surface sites (`5/10` for `BC_Ind_N9`), indicating that sub-250 Da tricyclic cores retain conformational mobility in the `1,954 Å³` groove and motivating fragment growing toward `TRP512`.

---

## 4. Saved Outputs
- Per-model CSV: [boltz2_30models_analyzed.csv](../results/boltz2/boltz2_30models_analyzed.csv)
- Summary CSV: [boltz2_condition_summary.csv](../results/boltz2/boltz2_condition_summary.csv)
- Figure: [pink1_boltz2_localization.png](../results/figures/pink1_boltz2_localization.png)
