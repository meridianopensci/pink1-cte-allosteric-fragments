# PINK1 CTE–C-Lobe Allosteric Latch Screening & Selectivity Report

> **Superseded by 5-Seed Consensus:** Single-seed docking scores in this Stage 04 exploratory report are superseded by the 5-seed consensus benchmark in [`PINK1_Consensus_5Seed_Report.md`](PINK1_Consensus_5Seed_Report.md) (`CID_5396150` `ΔΔG = -0.448 ± 0.554`, `CID_13698516` `ΔΔG = -0.129 ± 0.624`, both crossing zero / iso-energetic within `±1.0` empirical score units).

**Date:** 2026-12-15

---

## 1. Dual-Pocket Screening Design (`screen_cte_vs_atp.py`)

To identify phytonutrients and natural-product analogs that stabilize the **CTE–C-lobe allosteric latch (`~1,954 Å³`, centered at `5.86, 10.66, 20.55`)** without competing at the **ATP-catalytic pocket (`15.58, 0.69, -3.36`)**, we screened **17 ADME-filtered compounds** from [screened_analogs.csv](../data/docking/adme/screened_analogs.csv) and **4 natural triterpenoids/alkaloids** (`Tomatidine`, `Celastrol`, `Ursolic acid`, `Berberine`). All 21 ligands were docked into both pockets using RDKit `ETKDGv3` conformer ensembles (`8` conformers, `MMFF94s`-minimized) and Powell rigid-body optimization ([screen_cte_vs_atp.py](../scripts/screen_cte_vs_atp.py)).

**Selectivity Metric:**
$$\Delta\Delta G_{\text{selectivity}} = \text{CTE\_Score} - \text{ATP\_Score}$$
*(More negative values indicate stronger preference for the CTE allosteric latch over the ATP catalytic site.)*

---

## 2. Selectivity Screening Summary (`21` Compounds)

Full dataset saved in [cte_vs_atp_screen.csv](../data/docking/cte_screen/cte_vs_atp_screen.csv). All docking scores in this stage are empirical RDKit/Powell scores (`arb. units`, not calibrated `kcal/mol`); single-seed rankings are superseded by the 5-seed consensus benchmark in [`PINK1_Consensus_5Seed_Report.md`](PINK1_Consensus_5Seed_Report.md) (where both `CID_5396150` and `CID_13698516` are iso-energetic within `±1.0` units).

- **`ARG337` vs. `TRP512` Geometry:** Across all 21 docked poses, **`ARG337`** (`2.58–5.26 Å` ring distance) is the primary aromatic/cation-π and polar-contact anchor inside the CTE latch, whereas **`TRP512`** (`6.56–10.33 Å` ring distance) sits along the outer rim of the pocket rather than directly π-stacking with the docked ligands.
- **Triterpenoids/Alkaloids (`Ursolic acid`, `Celastrol`, `Berberine`, `Tomatidine`):** All 4 natural triterpenoids/alkaloids score higher in the ATP pocket than the CTE pocket (`ΔΔG = +0.32` to `+2.05 arb. units`).

---

## 3. PyMOL Overlay (`Urolithin A` vs. `#1 Selective N9-Isopropyl Kinetin`)

- **PyMOL Script:** [render_cte_selective_overlay.py](../pymol/render_cte_selective_overlay.py)
- **PyMOL Session:** [PINK1_CTE_Selective_Overlay.pse](../pymol/PINK1_CTE_Selective_Overlay.pse)
- **High-Res Render:** [PINK1_CTE_Selective_Overlay.png](../results/figures/PINK1_CTE_Selective_Overlay.png)

---

## Appendix: Legacy / Superseded Calculations

> **Superseded Single-Seed Docking Table:** Retained for historical provenance only. See [`PINK1_Consensus_5Seed_Report.md`](PINK1_Consensus_5Seed_Report.md) for the canonical 5-seed consensus scores (`CID_5396150` `ΔΔG = -0.448 ± 0.554`, `CID_13698516` `ΔΔG = -0.129 ± 0.624`).

| Rank | Compound (`CID`) | Group | CTE Score (`arb. units`) | CTE Clashes / HB | ATP Score (`arb. units`) | Selectivity $\Delta\Delta G$ (`arb. units`) | `ARG337` / `TRP512` Ring Dist (`Å`) | CTE H-Bond Residues |
|---|---|---|---|---|---|---|---|---|
| **1** | **Furan-2-ylmethyl-(9-isopropyl-9H-purin-6-yl)-amine** (`13698516`) | ADME_Library (`Kinetin` analog) | **`-5.43`** | 1 / 2 | `-4.05` | **`-1.38`** | `4.40` / `7.89` | `ARG337; GLU551` |
| **2** | **1,3-dihydroxy-6H-benzo[c]chromen-6-one** (`5396150`) | ADME_Library (`Urolithin A` isomer) | **`-5.41`** | **0** / 5 | `-4.66` | **`-0.75`** | `5.26` / `9.03` | `ARG337; ASP373; ASP375; CYS377; GLU551` |
| **3** | **Kinetin** (`3830`) | ADME_Library | **`-5.19`** | **0** / 3 | `-4.62` | **`-0.56`** | `4.93` / `8.00` | `ASP375; GLU551; THR552` |
| **4** | **2-chloro-N-((furan-2-yl)methyl)-7H-purin-6-amine** (`5037694`) | ADME_Library | `-4.56` | 2 / 3 | `-4.39` | `-0.17` | `3.11` / `6.56` | `ARG337; ASP375; GLU551` |
| **5** | **Benzylaminopurine** (`62389`) | ADME_Library | `-4.58` | 1 / 1 | `-4.51` | `-0.07` | `3.13` / `7.79` | `ARG337` |
| **6** | **Urolithin B** (`5380406`) | ADME_Library | `-4.84` | **0** / 4 | `-4.80` | `-0.05` | `5.06` / `8.85` | `ARG337; ASP373; ASP375; GLU551` |
| *Ref* | **Urolithin A** (`5488186`) | ADME_Library | `-5.05` | **0** / 3 | `-5.34` | `+0.29` | `5.11` / `8.34` | `ASP375; CYS377; LEU338` |
| *Nat* | **(+)-Ursolic Acid** (`64945`) | Triterpenoid | `-5.58` | **0** / 3 | `-5.89` | `+0.32` | `3.72` / `7.70` | `ASP375; LEU338; SER335` |
| *Nat* | **Berberine** (`2353`) | Alkaloid | `-5.28` | 3 / 4 | `-5.61` | `+0.33` | `4.84` / `8.74` | `ARG337; ASP375; LEU338; THR552` |
| *Nat* | **Celastrol** (`122724`) | Triterpenoid | `-5.42` | 1 / 4 | `-6.98` | `+1.57` | `2.95` / `7.27` | `ARG337; LEU338; SER335; THR552` |
| *Nat* | **Tomatidine** (`65576`) | Alkaloid | `-4.80` | 2 / 3 | `-6.85` | `+2.05` | `2.58` / `7.54` | `ASP375; GLU551; SER335` |

- *Legacy Single-Seed Notes:* `CID 13698516` (`CTE = -5.43`, `ATP = -4.05`, `ΔΔG = -1.38 arb. units`) formed H-bonds with `ARG337` and `GLU551` alongside a `4.40 Å` cation-π contact with `ARG337`; `CID 5396150` (`ΔΔG = -0.75 arb. units`, `0` clashes) bridged via `ARG337`, `ASP373`, `ASP375`, `CYS377`, and `GLU551`.
