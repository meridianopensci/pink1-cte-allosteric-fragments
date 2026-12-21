# PINK1 (`Q9BXM7`) 5-Seed Deterministic Consensus Docking Report

**Date:** 2026-12-16

Protocol: [run_consensus_5seed.py](../scripts/run_consensus_5seed.py) (`ETKDGv3` with `randomSeed ∈ {42, 101, 202, 303, 404}`, `numConfs=6`, `MMFF94s`, Powell optimization in `CTE` and `ATP` pockets of [AF-Q9BXM7-F1-model_v6.cif](../data/structures/AF-Q9BXM7-F1-model_v6.cif)).

## 1. 5-Seed Consensus Summary (Mean ± SD, [Min, Max])

| Compound | `CTE_Score` (arb. units) | `ATP_Score` (arb. units) | `ΔΔG = CTE − ATP` (arb. units) | CTE Clashes (Mean / Max) | `ARG337` Polar* | `GLU551` Polar* |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`CID_5396150`** | `-5.134 ± 0.525` `[-5.620, -4.510]` | `-4.686 ± 0.216` `[-4.843, -4.420]` | **`-0.448 ± 0.554`** `[-1.139, +0.333]` | 0.4 / 2 | **4/5** | **5/5** |
| **`CID_13698516`** | `-4.533 ± 0.238` `[-4.820, -4.313]` | `-4.404 ± 0.702` `[-5.614, -3.778]` | `-0.129 ± 0.624` `[-0.698, +0.871]` | 1.6 / 3 | 2/5 | 4/5 |
| **`Urolithin_A`** | `-5.034 ± 0.353` `[-5.320, -4.626]` | `-5.093 ± 0.306` `[-5.321, -4.575]` | `+0.059 ± 0.246` `[-0.202, +0.457]` | 0.8 / 2 | **5/5** | 4/5 |
| **`BC_Ind_N9`** | **`-5.708 ± 0.162`** `[-5.808, -5.435]` | `-5.993 ± 0.060` `[-6.020, -5.885]` | `+0.285 ± 0.108` `[+0.212, +0.450]` | 0.8 / 1 | **5/5** | **5/5** |

*\*Polar contact counts (`screen_bc_2ndgen.py`, imported as `sb` by `run_consensus_5seed.py` and `run_isosteres_and_rescue.py`; calls `sb.dock_pocket()` with `N/O`–`N/O` cutoff `2.45–3.55 Å`) match any receptor `N`/`O` atom of the residue (including backbone) without donor/acceptor filtering, whereas `GBn2` and `MMFF94s` measure sidechain-only `ARG337` (`NH1/NH2/NE/CZ`) and `GLU551` (`OE1/OE2`) atoms (`BC_ImPy_N9`'s docking `5/5` `GLU551` count is therefore undetermined and could include backbone `N–H` H-bonding, whereas its sidechain `GLU551` distances `3.493`/`3.530 Å` represent acceptor–acceptor proximity).*

## 2. Key Conclusions & Calibration Caveats
1. **Empirical Score Calibration (`|ΔΔG| ≤ 1.0` Iso-Energetic) & Clash Cutoffs:** The empirical RDKit/Powell score (`-0.70·n_hb - 0.045·n_hy + 0.30·rotb + penalties`, arbitrary units) approximates contact/packing counts rather than calibrated binding free energy, so `|ΔΔG| ≤ 1.0` (~1.4 H-bond equivalents) compares packing density across two differently shaped pockets (`1,954 Å³` CTE vs. ATP cleft) and is treated as iso-energetic; **`CID_5396150`'s `ΔΔG = -0.448 ± 0.554` crosses zero and is not statistically significant at `n = 5`**. Rigid docking flags clashes at `< 2.35 Å`, whereas `MMFF94s`/`GBn2` relaxation reports clashes at `< 2.2 Å` (and prior single-seed runs lack an explicit `ETKDGv3` `randomSeed`, unlike `run_consensus_5seed.py`).
2. **`BC_Ind_N9` Consensus-Medoid Lead:** `BC_Ind_N9` shows the lowest-variance CTE score (`-5.708 ± 0.162`) and `5/5` `ARG337` + `5/5` `GLU551` polar contacts (`2.45–3.55 Å`) in rigid docking, though `ΔΔG` is positive in all 5 seeds (`+0.212` to `+0.450`, iso-energetic) and seeds `101`/`202`/`404` converge to identical outcomes (`-5.808`, `-6.020`, `ΔΔG = +0.212`; `2–3` distinct outcomes total). Its standardized consensus-medoid pose (`data/structures/poses/BC_Ind_N9_cte.pdb`) lacks sidechain contacts (`ARG337 = 6.73 Å` pre-`GBn2`, `7.18 Å` pre-SMD, `5.1 Å` pre-MD) and relaxes in OpenMM `GBn2` (`115–581`, `ε = 78.5`) with **`0` clashes (`< 2.2 Å`)** at `ARG337 = 6.015 Å` and `GLU551 = 4.940 Å` (reconciling prior single-seed pose variance of `6.641 Å` vs. `3.567 Å`).
3. **`CID_13698516` & `Urolithin_A`:** `CID_13698516` has the weakest absolute CTE score (`-4.533 ± 0.238`, partly penalized by the `+0.30·rotb` term across `4` rotatable bonds = `+1.20` units, which cancels in `ΔΔG`) and highest clash rate (`1.6` mean, max `3`), while `Urolithin_A` is iso-energetic (`ΔΔG = +0.059 ± 0.246`).

## 3. Saved Outputs
- Per-seed CSV: [consensus_5seed_per_seed.csv](../data/docking/consensus/consensus_5seed_per_seed.csv)
- Summary CSV: [consensus_5seed_summary.csv](../data/docking/consensus/consensus_5seed_summary.csv)
