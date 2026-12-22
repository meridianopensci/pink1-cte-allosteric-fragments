# PINK1 (`Q9BXM7`) `BC_Ind_N9` Isosteres & Mutant Rescue Report

**Date:** 2026-12-16

Pipeline: [run_isosteres_and_rescue.py](../scripts/run_isosteres_and_rescue.py).

## 1. 5-Seed Consensus Docking (`seeds = [42, 101, 202, 303, 404]`) & `MMFF94s` Relaxation

| Compound | TPSA | `CTE_Mean ± SD` (arb. units) | `ATP_Mean ± SD` (arb. units) | `ΔΔG (CTE − ATP)` (arb. units) | CTE Clashes (Mean) | `ARG337` Polar* | `GLU551` Polar* | `MMFF94s` Clashes |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`CID_5396150` (Ref)** | 70.67 | `-5.134 ± 0.525` | `-4.686 ± 0.216` | **`-0.448 ± 0.554`** | **0.4** | 4/5 | 5/5 | **0** |
| **`BC_ImPy_N9`** | 60.40 | `-5.010 ± 0.172` | `-5.141 ± 0.143` | `+0.132 ± 0.097` | 0.8 | 3/5 | 5/5 | **0** |
| **`BC_Ind_N9` (Ref)** | 71.78 | `-5.708 ± 0.162` | `-5.993 ± 0.060` | `+0.285 ± 0.108` | 0.8 | 5/5 | 5/5 | **0** |
| **`BC_Bzt_N9`** | 84.67 | **`-5.846 ± 0.461`** | `-6.341 ± 0.140` | `+0.495 ± 0.373` | 1.6 | 3/5 | 5/5 | **0** |
| **`BC_Ind_N9_C3F`** | 71.78 | `-5.339 ± 0.562` | `-6.086 ± 0.129` | `+0.747 ± 0.437` | 1.2 | 3/5 | 3/5 | 1 |

*\*Polar contact counts (`screen_bc_2ndgen.py`, imported as `sb` by `run_consensus_5seed.py` and `run_isosteres_and_rescue.py`; calls `sb.dock_pocket()` with `N/O`–`N/O` cutoff `2.45–3.55 Å`) match any receptor `N`/`O` atom of the residue (including backbone) without donor/acceptor filtering, whereas `GBn2` and `MMFF94s` measure sidechain-only `ARG337` (`NH1/NH2/NE/CZ`) and `GLU551` (`OE1/OE2`) atoms. `BC_ImPy_N9`'s docking `5/5` `GLU551` count is therefore undetermined (could include backbone `N–H` H-bonding), whereas its `GBn2`/`MMFF94s` sidechain `GLU551` distances (`3.493`/`3.530 Å`) represent acceptor–acceptor proximity.*

In this 5-seed consensus panel (empirical RDKit/Powell contact/packing score `-0.70·n_hb - 0.045·n_hy + 0.30·rotb + penalties` in arbitrary units rather than calibrated binding free energy, so `|ΔΔG| ≤ 1.0` [~1.4 H-bond equivalents] compares packing density across two differently shaped pockets [`1,954 Å³` CTE vs. ATP cleft] and is treated as iso-energetic; rigid docking flags clashes at `< 2.35 Å` vs. `< 2.2 Å` in `MMFF94s`/`GBn2`, and single-seed runs lack an explicit `ETKDGv3` `randomSeed`), `BC_ImPy_N9` (`ΔΔG = +0.132 ± 0.097`) and `BC_Ind_N9` (`+0.285 ± 0.108`) are iso-energetic, while `CID_5396150` (`-0.448 ± 0.554`) crosses zero (not statistically significant at `n=5`). `BC_ImPy_N9` maintains `0` clashes in `MMFF94s` (`GLU551 = 3.493 Å`) and OpenMM `GBn2` (`115–581`, `0` clashes, `GLU551 = 3.530 Å`) with the lowest TPSA (`60.40 Å²`); because `BC_ImPy_N9` carries `0 HBD`, these `GLU551` distances represent polar acceptor–acceptor proximity rather than a directional H-bond.

---

## 2. Normalized Mutant Rescue NMA (`WT` vs. `Leu539Phe` & `Arg492Gln`, `115–581`, `gamma_mut = 0.25`)

Local spring attenuation (`gamma = 0.25`) at `539` (`Leu539Phe`, the primary destabilizing PARK6 CTE–C-lobe mutant) destabilizes CTE MSF (`+0.48%` ANM, `+2.93%` GNM in Apo), whereas `Arg492Gln` (`+0.10%` ANM) is a flanking ClinVar VUS. **Normalized NMA Update ([`nma_normalized_summary.csv`](../data/docking/dynamics/nma_normalized_summary.csv), [`pink1_nma_normalization_comparison.png`](../results/figures/pink1_nma_normalization_comparison.png)):** Applying Schur-complement reduction (`H_eff`, `L_eff`) with single-residue mutant attenuation (`gamma_mut = 0.25` on `mut_res` only) collapses `Leu539Phe` `ANM20` damping to decoy-level `1.41%–1.58%` (`1bead_COM`) and `1.47%–1.63%` (`Norm_Heavy` vs. `Shuffled_Decoy` `1.57%` / `1.62%`). In `Arg492Gln`, `ANM20` damping (`1.42%–1.52%` `1bead_COM`, `1.45%–1.60%` `Norm_Heavy`) is likewise decoy-level (`1.65%` / `1.70%`). By contrast, `BC_ImPy_N9` sits above decoy in `GNM10` (`Norm_Heavy`: `2.12%` `WT`, `2.30%` `Leu539Phe`, `2.12%` `Arg492Gln` vs. `0.52%–0.54%` decoy). The unnormalized `17.6%–19.0%` heavy-atom table is moved to the Appendix below.

---

## 3. Saved Outputs
- Isostere Docking CSVs: [isosteres_5seed_summary.csv](../data/docking/isosteres_rescue/isosteres_5seed_summary.csv), [isosteres_5seed_per_seed.csv](../data/docking/isosteres_rescue/isosteres_5seed_per_seed.csv)
- Relaxation CSV: [isosteres_relaxation.csv](../data/docking/isosteres_rescue/isosteres_relaxation.csv)
- Mutant Rescue NMA CSV: [mutant_rescue_nma.csv](../data/docking/isosteres_rescue/mutant_rescue_nma.csv)

---

## Appendix: Legacy / Superseded Calculations

> **Unnormalized Mutant Rescue NMA (`17–18` heavy-atom ligand nodes at `gamma = 1.0`, unreduced composite Hessian):** Retained for historical provenance only; Schur-reduced `Unnorm_Heavy_Artifact = ~9.1–9.3%` pure node-density inflation, and true normalized damping collapses to decoy baseline (`1.4%–1.6%`, Section 2). The legacy inflated `anm_rescue_pct` column (`> 3,700%` ratio caused by heavy-atom node-density inflation) was removed from `scripts/run_isosteres_and_rescue.py` and `mutant_rescue_nma.csv`.

| Background | Ligand | CTE GNM MSF (Top 10) | CTE ANM MSF (Top 20) | ANM vs. WT Apo (%) |
| :--- | :--- | :---: | :---: | :---: |
| **WT** | Apo | 0.020871 | 0.091415 | 0.00% |
| **`Leu539Phe`** | Apo | 0.021483 | 0.091850 | **+0.48%** |
| **`Leu539Phe`** | `CID_5396150` | 0.019056 | 0.075352 | **-17.57%** |
| **`Leu539Phe`** | `BC_Ind_N9` | 0.019245 | 0.074425 | **-18.59%** |
| **`Leu539Phe`** | `BC_ImPy_N9` | 0.018409 | 0.074228 | **-18.80%** |
| **`Arg492Gln`** | Apo | 0.020835 | 0.091510 | **+0.10%** |
| **`Arg492Gln`** | `CID_5396150` | 0.018640 | 0.075082 | **-17.87%** |
| **`Arg492Gln`** | `BC_Ind_N9` | 0.018806 | 0.074455 | **-18.55%** |
| **`Arg492Gln`** | `BC_ImPy_N9` | 0.018110 | 0.074072 | **-18.97%** |
