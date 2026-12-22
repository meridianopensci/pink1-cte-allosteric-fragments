# PINK1 (`Q9BXM7`, `115–581`) Orthogonal AutoDock Vina 1.2.5 Benchmark & `TRP512`-Vector Analog Screen

**Date:** 2026-12-18 | **Scripts:** [`run_vina_benchmark.py`](../scripts/run_vina_benchmark.py), [`enumerate_trp512_analogs.py`](../scripts/enumerate_trp512_analogs.py), [`relax_trp512_gbn2.py`](../scripts/relax_trp512_gbn2.py)

> **Supersession Note (v1.1.0):** Legacy `v1.0.1` tables and CSVs below are preserved unchanged for historical reproducibility. [Report 16](PINK1_Ensemble_Docking_Strain_HBond_Report.md) partially supersedes two findings here: `BC_Ind_N9` (`9EII_B = -6.040 kcal/mol`) escapes onto the exterior `SER510` shelf in `8/8` cryo-EM Mode-1 runs (`0/8` upper latch), and single-conformer twist-boat `BC_ImPy_Lac_C2_THP` (`-6.946 kcal/mol`, `Vina_ddG = +1.625`) is replaced by its aqueous equatorial THP chair (`-6.731 kcal/mol`, `ddG_apo = +2.863`, `9EII_B` `-6.372`).

---

## 1. Orthogonal Vina 1.2.5 Benchmark (6-Ligand Panel)

Receptors were prepared with `PDBFixer` (missing sidechain repair + pH 7.4 protonation) and `Meeko` (`mk_prepare_receptor`), and docked with `AutoDock Vina v1.2.5` (`exhaustiveness = 16`, `22 × 22 × 22 Å` boxes, `seed = 42`) into `AF-Q9BXM7-F1` (`115–581`, `CTE` and `ATP` boxes) and superposed cryo-EM `9EII` Chain B (`2.75 Å` open monomer, `CTE` box).

| Compound | `Vina_CTE_kcal` | `Vina_ATP_kcal` | `Vina_ddG_kcal` (`CTE − ATP`) | `Vina_9EII_CTE_kcal` |
| :--- | :---: | :---: | :---: | :---: |
| **`Urolithin_A`** | `-6.167` | `-8.609` | `+2.442` | `-5.449` |
| **`BC_Ind_N9`** | `-6.116` | `-8.959` | `+2.843` | **`-6.040`** |
| **`BC_Bzt_N9`** | `-6.091` | `-8.781` | `+2.690` | `-5.989` |
| **`CID_5396150`** | `-6.051` | `-7.987` | `+1.936` | `-5.412` |
| **`BC_ImPy_N9`** | `-5.913` | `-8.086` | `+2.173` | `-5.762` |
| **`CID_13698516`** | `-4.989` | `-6.839` | `+1.850` | `-5.680` |

* **Key Observation:** Calibrated Vina scores the deep apo `ATP` cleft markedly stronger than the open `CTE` groove for every compound (`Vina_ddG_kcal = +1.850 to +2.843 kcal/mol`), overturning `CID_5396150`'s uncalibrated RDKit/Powell `CTE` preference (`-0.448 arb. units` → `+1.936 kcal/mol` ATP-cleft preference); because Vina docked into an apo receptor and blind Boltz-2 showed no CTE-hit gain with `ATP + Mg²⁺`, this apo-cleft bias indicates that CTE engagement must be tested experimentally both with and without physiological `ATP + Mg²⁺`.

---

## 2. `TRP512`-Vector `sp³`-Rich & Lactam/Chromone Analogs (12 Compounds)

Twelve pH 7.4-neutral analogs (`MW = 240.26–375.43 Da < 380`, `TPSA = 58.89–83.88 Å² < 85`, `Fsp³ = 0.188–0.357`, `PAINS = 0`, zero `cumarine` alerts) were enumerated in [`trp512_nextgen_analogs.csv`](../data/ligands/trp512_nextgen_analogs.csv), docked with Vina 1.2.5 ([`vina_trp512_analogs.csv`](../data/docking/vina/vina_trp512_analogs.csv)), and checked with coarse `GBn2` geometry-QC relaxation on `PINK1(115–581)` ([`gbn2_trp512_analogs.csv`](../data/docking/dynamics/gbn2_trp512_analogs.csv) and [`gbn2_vina_parents.csv`](../data/docking/dynamics/gbn2_vina_parents.csv) are strictly clash-free pose-screening / geometry-QC tables, not thermodynamic binding energies).

| Analog | `Vina_CTE` (`kcal/mol`) | `Vina_ddG` (`kcal/mol`) | `9EII_CTE` (`kcal/mol`) | `LE` (`CTE`) | `GBn2` Clashes | `ARG337` (Å) | `GLU551` (Å) | `CYS377:SG` (Å) | `TRP512` (Å) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`BC_Ind_NMeLac_C3_AcPip`** | `-7.160` | `+2.659` | `-6.588` | `0.256` | `0` | `5.057` | `4.715` | `4.455` | `7.842` |
| **`BC_Ind_Lac_C3_THP`** | `-7.076` | `+1.761` | `-6.553` | `0.295` | `0` | `3.830` | `4.596` | `4.410` | `7.698` |
| **`BC_ImPy_Lac_C2_THP`** | `-6.946` | **`+1.625`** | `-6.173` | `0.289` | `0` | `2.897` | `3.822` | `4.453` | `5.917` |
| **`CID5396150_Lac_C8_THP`** | `-6.938` | `+2.067` | `-6.041` | `0.302` | `0` | `4.266` | `3.253` | `4.829` | `6.640` |
| **`BC_Ind_NMeLac_C3_THP`** | `-6.882` | `+1.685` | `-6.361` | `0.275` | `0` | `2.890` | `4.246` | `4.826` | `6.048` |
| **`BC_Ind_Lac_C3_Oxet`** | `-6.688` | `+2.132` | `-6.036` | `0.304` | `0` | `4.311` | `4.463` | `3.830` | `7.331` |
| **`BC_Ind_Lac_C3_CH2cPr`** | `-6.544` | `+2.048` | `-6.115` | `0.297` | `0` | `4.371` | `5.524` | `3.928` | `7.323` |
| **`BC_Ind_Lac_C3_cPr`** | `-6.408` | `+2.136` | `-5.861` | `0.305` | `0` | `4.190` | `4.328` | `3.972` | `6.593` |
| **`BC_ImPy_NMeLac_C3_MorphCO`** | `-6.295` | `+2.827` | `-6.038` | `0.233` | `0` | `3.639` | `4.430` | `4.623` | `7.422` |
| **`BC_ImPy_Lac_C2_cPr`** | `-6.266` | `+2.080` | `-5.840` | `0.298` | `0` | `2.863` | `3.787` | `4.413` | `5.890` |
| **`BC_Ind_Chr_CH2cPr`** | `-5.662` | `+2.364` | `-5.498` | `0.315` | `0` | `4.401` | `6.590` | `3.864` | `7.642` |
| **`CID5396150_Chr_THP`** | `-5.643` | `+2.188` | `-5.668` | `0.297` | `0` | `3.525` | `3.305` | `4.941` | `5.940` |

### Like-for-Like Parent Vina `GBn2` Geometry-QC Baseline (`gbn2_vina_parents.csv`)

| Parent | `RMSD` (Å) | `GBn2` Clashes | `ARG337` (Å) | `GLU551` (Å) | `CYS377:SG` (Å) | `TRP512` (Å) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`BC_Ind_N9`** | `0.942` | `0` | `3.947` | `3.214` | `4.644` | `6.927` |
| **`BC_ImPy_N9`** | `0.611` | `0` | `2.931` | `3.748` | `4.616` | `5.781` |
| **`BC_Bzt_N9`** | `0.801` | `0` | `4.094` | `3.074` | `4.567` | `6.749` |
| **`CID_5396150`** | `0.726` | `0` | `4.907` | `7.835` | `4.235` | `7.005` |
| **`Urolithin_A`** | `0.537` | `0` | `3.315` | `3.370` | `4.691` | `5.472` |
| **`CID_13698516`** | `0.561` | `0` | `4.351` | `4.856` | `4.095` | `7.355` |

---

## 3. Tautomer & pH 7.4 Protonation (`TautomerEnumerator` + `dimorphite_dl`)

1. **RDKit `TautomerEnumerator`:**
   - `BC_ImPy_N9`: `1` tautomer (canonical lactone, score `406.0`).
   - `BC_Ind_N9`: `4` tautomers; indazole `N1H`/`N2H` tautomers tie at score `556.0` (`N1H` canonical) above the ring/enol tautomer (`554.0`).
   - `BC_ImPy_Lac_C2_cPr`: `3` tautomers; the lactam (`O=c1[nH]c2...`, score `402.0`) is favored over the lactim (`400.0`).
   - `BC_Ind_Lac_C3_cPr`: `9` tautomers; `N1H`/`N2H` lactams tie (`552.0`) over lactims (`550.0`).
2. **`dimorphite_dl` (`pH 6.4–8.4`):** Flags `N1`-protonated `[nH+]` microstates for both `BC_ImPy_N9` and `BC_ImPy_Lac_C2_cPr` (alongside broad-bin pyridine `[nH+]` and lactam `[n-]` variants).
3. **`[nH+]` vs. Neutral Vina Comparison:** Protonating `N1` yields nearly unchanged `AF_CTE` scores (`-6.197` / `-6.378 kcal/mol` vs. neutral `-6.266` / `-6.390 kcal/mol`), slightly stronger `9EII_CTE` (`-6.011` / `-6.132` vs. neutral `-5.840` / `-5.953 kcal/mol`), and mixed `Vina_ddG` shifts (slightly larger for `BC_ImPy_Lac_C2_cPr_Hp` at `+2.206` vs. neutral `+2.080 kcal/mol`, and smaller for `BC_ImPy_Lac_C2_CH2cPr_Hp` at `+2.138` vs. neutral `+2.576 kcal/mol`).

---

## 4. Extended `C2`/`C3`/`C8` Vina `LE` & Coarse `GBn2` (`115–581`) Follow-Up

Seven compact extended `C2`/`C3`/`C8` analogs (`HA = 21–23`, `MW = 281.31–306.35 Da`, `TPSA = 63.05–83.66 Å²`, `Fsp³ = 0.235–0.278`, `PAINS = 0`) plus two `N1`-protonated `BC_ImPy_Lac` `[nH+]` microstates (`HA = 21–22`, `Fsp³ = 0.188–0.235`, `PAINS = 0`) were docked with Vina 1.2.5 ([`vina_trp512_extended_analogs.csv`](../data/docking/vina/vina_trp512_extended_analogs.csv)) and checked with coarse `GBn2` geometry-QC relaxation ([`gbn2_trp512_extended_analogs.csv`](../data/docking/dynamics/gbn2_trp512_extended_analogs.csv)):

| Compound | `HA` | `AF_CTE` | `AF_ATP` | `ddG` | `9EII_CTE` | `LE` | `GBn2` `RMSD` | `ARG337` | `GLU551` | `CYS377:SG` | `TRP512` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`BC_ImPy_Lac_C2_CH2cPr`** | `22` | `-6.390` | `-8.966` | `+2.576` | `-5.953` | `0.290` | `0.671` | `5.481` | `6.221` | `4.032` | `7.446` |
| **`BC_ImPy_Lac_C2_CH2CH2cPr`** | `23` | `-6.179` | `-8.825` | `+2.646` | `-6.098` | `0.269` | `0.486` | `4.564` | `4.726` | `5.282` | `8.044` |
| **`BC_ImPy_Lac_C2_OCH2cPr`** | `23` | `-6.095` | `-8.834` | `+2.739` | `-5.832` | `0.265` | `0.579` | `2.887` | `3.895` | `4.376` | `5.939` |
| **`BC_ImPy_Lac_C2_CH2Oxet`** | `23` | `-6.307` | `-9.081` | `+2.774` | `-5.977` | `0.274` | `0.791` | `5.343` | `4.890` | `4.011` | `7.273` |
| **`BC_Ind_Lac_C3_CH2CH2cPr`** | `23` | `-6.280` | `-8.444` | `+2.164` | `-5.884` | `0.273` | `0.863` | `9.703` | `12.018` | `5.101` | `11.081` |
| **`BC_Ind_Lac_C3_CH2Oxet`** | `23` | `-6.541` | `-8.582` | `+2.041` | `-6.503` | `0.284` | `1.111` | `2.927` | `4.101` | `4.295` | `6.369` |
| **`CID5396150_Lac_C8_CH2cPr`** | `21` | `-6.142` | `-8.622` | `+2.480` | `-5.844` | `0.292` | `0.612` | `3.989` | `3.342` | `4.523` | `5.610` |
| **`BC_ImPy_Lac_C2_cPr_Hp`** | `21` | `-6.197` | `-8.403` | `+2.206` | `-6.011` | `0.295` | `0.562` | `2.866` | `3.848` | `4.290` | `6.025` |
| **`BC_ImPy_Lac_C2_CH2cPr_Hp`** | `22` | `-6.378` | `-8.516` | `+2.138` | `-6.132` | `0.290` | `0.728` | `5.707` | `6.251` | `4.129` | `7.544` |

*(Vina scores in `kcal/mol`; `LE = -AF_CTE / HA`; `GBn2` `RMSD` and distances in `Å`.)*

* **Key Findings:** All `9` species relax with `0` `GBn2` clashes (`< 2.2 Å`), but **`0/9` reach `TRP512 < 4.0 Å`** (`5.610–11.081 Å`) and **`0/9` achieve `LE ≥ 0.30`** (`0.265–0.295`). Adding 2–3-atom flexible linkers lets poses flip or drift within the `1,954 Å³` groove (`BC_Ind_Lac_C3_CH2CH2cPr` drifts to `ARG337 = 9.703 Å`, `GLU551 = 12.018 Å`, `TRP512 = 11.081 Å`), whereas `CID5396150_Lac_C8_CH2cPr` (`TRP512 = 5.610 Å`, `LE = 0.292`) and `BC_ImPy_Lac_C2_OCH2cPr` (`ARG337 = 2.887 Å`, `TRP512 = 5.939 Å`) remain closest without crossing the `4.0 Å` threshold.

---

## 5. Limitations & Methodological Caveats

1. **Ligand Efficiency (`LE`) Drop:** All 10 lactams (`LE = 0.233–0.305 kcal/mol/heavy atom`, spanning `BC_ImPy_NMeLac_C3_MorphCO` `0.233` to `BC_Ind_Lac_C3_cPr` `0.305`) sit below parent `BC_Ind_N9` (`LE = 0.340` for `18` heavy atoms), meaning added `sp³` mass improves raw Vina score without proportional per-atom efficiency gain.
2. **`TRP512` Reach (`0/12 < 4.0 Å`):** Post-`GBn2` `TRP512` indole distances remain `5.890–7.842 Å` (comparable to `5.472–7.355 Å` in the like-for-like parent Vina `GBn2` baseline); flexible 2–3-atom `C2`/`C3`/`C8` linkers tested in Section 4 flipped or drifted in the groove (`0/9 < 4.0 Å`, `5.610–11.081 Å`), pointing to rigidified directional vectors rather than flexible spacers to engage the `TRP512` sub-pocket.
3. **Persistent Apo `ATP`-Cleft Bias:** Every analog retains a positive `Vina_ddG_kcal` (`+1.625 to +2.827 kcal/mol`), so `ATP + Mg²⁺` competition remains essential.
4. **`BC_ImPy` Weak Basicity:** The `imidazo[1,2-a]pyridine` core (`BC_ImPy_N9` and its 3 lactams) carries weak basicity (`pKa ~6–7`; not quantitatively pKa-computed here, though `dimorphite_dl` flags `N1` `[nH+]` microstates in Section 3), which could affect partial protonation near `GLU551` at physiological pH.
5. **Coarse `GBn2` Geometry-QC Model Only:** `gbn2_trp512_analogs.csv`, `gbn2_vina_parents.csv`, and `gbn2_trp512_extended_analogs.csv` are strictly coarse clash-free pose-screening / geometry-QC tables, not thermodynamic binding energies. `relax_trp512_gbn2.py` omits explicit ligand torsion/angle terms (retaining only 1-2/1-3 bonds plus a weak `k = 50 kJ/mol/nm²` `Cα` restraint), uses ad hoc MMFF94s partial charges, generic element LJ parameters, and cloned protein `GBn2` parameters, runs `500`-iteration minimization without a convergence check, includes `ARG337:CZ` in `arg337_polar_min_A`, and reports uncalibrated, non-comparable `GBn2_PE_kJ_mol_UNCALIBRATED` values.
6. **Unshipped Prototype Generators:** The 9-species extended `C2`/`C3`/`C8` CSVs (`vina_trp512_extended_analogs.csv`, `gbn2_trp512_extended_analogs.csv`), the `TautomerEnumerator`/`dimorphite_dl` protonation checks (Section 3), the 4 `matplotlib` summary figures (`pink1_ligand_panel_2d.png`, `pink1_cryoem_pocket_conservation.png`, `pink1_nma_normalization_comparison.png`, `pink1_boltz2_localization.png`), and the RDKit descriptor/InChI annotations in `compounds.csv` were generated by unshipped prototype scripts rather than standalone scripts in `scripts/`.
