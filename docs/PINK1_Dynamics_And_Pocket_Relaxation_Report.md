# PINK1 (`Q9BXM7`, `115–581`) CTE–C-Lobe Dynamics & Local Pocket Relaxation Report

**Date:** 2026-12-16

## 1. Scope & Hardware Notes
- **Hardware:** Local CPU execution (2 threads, no CUDA).
- **Normal Mode Analysis (ANM & GNM):** Exact ProDy-equivalent **GNM** ($R_c = 10.0\text{ \AA}$, $\gamma = 1.0$) and **ANM** ($R_c = 15.0\text{ \AA}$, $\gamma = 1.0$) eigendecompositions in SciPy ([run_nma_anm_gnm.py](../scripts/run_nma_anm_gnm.py)), restricted to structured residues **`115–581`** (`467` $\text{C}\alpha$ nodes, removing the disordered N-terminus `1–114`).
- **Local Pocket Relaxation:** **RDKit `MMFF94s`** ([relax_pocket_mmff94s.py](../scripts/relax_pocket_mmff94s.py)) with backbone (`N, CA, C, O`) position-constrained and all pocket side chains (within `6.5 Å` + latch residues `337, 375, 377, 512, 551`) plus ligand fully flexible (`maxIts=500`).

---

## 2. Normal Mode Analysis (ANM & GNM, `115–581`): Apo vs. Holo CTE–C-Lobe

Models: **Apo** (`467` $\text{C}\alpha$ nodes), **`CID 13698516`** (`486` nodes = `467 + 19` ligand heavy atoms), and **`CID 5396150`** (`484` nodes = `467 + 17` ligand heavy atoms). Unnormalized heavy-atom ANM damping (`17.89%–21.36%`) and unreduced composite-Hessian DCCM shifts are moved to the Appendix below; see **Section 5** for Schur-complement-normalized NMA benchmarks (`1.39%–1.59%`, within noise of decoy).

### 2.1 GNM Mode-1 Hinge Recruitment (`300–581`)
*(Qualitative analysis derived from the unreduced composite heavy-atom network: `486` nodes for `CID 13698516` and `484` nodes for `CID 5396150`.)*
- **Apo:** Has **zero** Mode-1 hinges across `449–542` (`..., 446, 448, 543, 547, 549, 553`).
- **`CID 13698516` & `CID 5396150`:** Both holo complexes recruit **`451, 475, 477, 500, 504, 511, 538, 545, 557`** (plus `541` in `13698516`; `482, 486, 542` in `5396150`) directly across the CTE hinge (`500–511`) into GNM Mode 1, and shift the C-lobe latch hinge `377 → 376, 379`.

---

## 3. Fast RDKit `MMFF94s` Local Pocket Relaxation

| Ligand | Elapsed (s) | Lig Heavy RMSD (Å) | MMFF94s Energy (kcal/mol) | Clashes (<2.2 Å) | Min Heavy Dist (Å) | `ARG337` Polar Min (Å) | `GLU551` Polar Min (Å) | `CYS377 SG`–Lig C Min (Å) | Hydrophobic Contacts (≤4.2 Å) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **CID 13698516 (Before)** | — | — | 688.96 | 0 | 2.343 | 2.732 | 2.891 | 5.305 | 41 (`337,338,341,549,551,552`) |
| **CID 13698516 (After)** | 5.80 | 0.268 | 453.52 | **1** | **2.064** | **3.479** | **2.511** | 5.152 | 39 (`337,338,341,549,551,552`) |
| **CID 5396150 (Before)** | — | — | 514.89 | 0 | 2.803 | 2.803 | 3.438 | 3.531 | 37 (`337,338,341,375,377,551`) |
| **CID 5396150 (After)** | 3.63 | 0.227 | 323.45 | **0** | **2.861** | **2.863** | **3.188** | **3.426** | 30 (`337,338,375,377,551`) |

*Note: `scripts/relax_pocket_mmff94s.py` measures `ARG337 Polar Min (Å)` (`arg337_polar_min_A`) between `ARG337` (`NH1/NH2/NE/CZ`) and **all** ligand heavy atoms, whereas `relax_pocket_gbn2.py` and `fix_post_bc_2ndgen.py` restrict to ligand `N`/`O` atoms. Historical CSV values are unchanged.*

- **`CID 13698516`:** Pulls tightly into **`GLU551`** (`2.891 → 2.511 Å`), displacing the purine away from **`ARG337`** (`2.732 → 3.479 Å`) and introducing `1` short heavy-atom contact (`2.064 Å`).
- **`CID 5396150`:** Relaxes with **0 steric clashes** (`2.861 Å`), retains **`ARG337`** (`2.803 → 2.863 Å`), tightens **`GLU551`** (`3.438 → 3.188 Å`), and keeps benzocoumarin C **`3.426 Å` from `CYS377 SG`**.

---

## 4. Saved Outputs
- [nma_summary.json](../data/docking/dynamics/nma_summary.json)
- [nma_eigenvalues.csv](../data/docking/dynamics/nma_eigenvalues.csv)
- [nma_cte_msf_summary.csv](../data/docking/dynamics/nma_cte_msf_summary.csv)
- [nma_gnm_hinges.csv](../data/docking/dynamics/nma_gnm_hinges.csv)
- [nma_dccm_latch_vs_core.csv](../data/docking/dynamics/nma_dccm_latch_vs_core.csv)
- [mmff94s_pocket_relaxation.csv](../data/docking/dynamics/mmff94s_pocket_relaxation.csv)
- [mmff94s_pocket_relaxation.json](../data/docking/dynamics/mmff94s_pocket_relaxation.json)

---

## 5. Methodological Calibration Updates (Normalized NMA & OpenMM `GBn2`)

![NMA Normalization and Schur-Complement Baseline Collapse](../results/figures/pink1_nma_normalization_comparison.png)

- **Normalized ANM/GNM ([`run_nma_normalized.py`](../scripts/run_nma_normalized.py), [`nma_normalized_summary.csv`](../data/docking/dynamics/nma_normalized_summary.csv)):** Removing heavy-atom node-density inflation (`1bead_COM` / `2bead_PCA` / `gamma = 1/N_heavy`) and eliminating ligand-localized soft modes via Schur-complement reduction (`H_eff`, `L_eff`) collapses WT CTE `ANM20` damping from `17.89%–21.36%` (unreduced composite Hessian; `~9.1–9.3%` in Schur-reduced `Unnorm_Heavy_Artifact`, pure node-density inflation) down to decoy-level `1.39%–1.59%` (`1bead_COM` `1.39%–1.57%`, `Norm_Heavy` `1.45%–1.59%` vs. `Shuffled_Decoy` `1.57%` / `1.62%`). With single-residue mutant attenuation (`gamma_mut = 0.25` on `mut_res` only), `Leu539Phe` `ANM20` damping is likewise decoy-level (`1.41%–1.58%` `1bead_COM`, `1.47%–1.63%` `Norm_Heavy` vs. `1.57%` / `1.62%` decoy). In `GNM10` (`Norm_Heavy`), all 4 ligands sit above `Shuffled_Decoy` (`0.83%–2.12%` vs. `0.54%` in `WT`; `0.82%–2.30%` vs. `0.52%` in `Leu539Phe`, led by `BC_ImPy_N9` at `2.12%` `WT`, `2.30%` `Leu539Phe`, `2.12%` `Arg492Gln`), whereas `ANM20` (`gamma = 1/N_heavy` and `1bead_COM`) collapses ligand coupling to decoy noise (`1.39%–1.59%` vs. `1.62%` in `WT`; `1.41%–1.63%` vs. `1.57%`/`1.62%` in `Leu539Phe`) and cannot resolve the `+0.48%` `Leu539Phe` apo shift. Note that `make_shuffled_decoy` places the decoy at `BC_Ind_N9 + [2.5, -2.5, 2.5]` (`4.33 Å` offset) inside the same groove (seeing nearly the same `10/15 Å` `Cα` neighbors), and `1bead_COM`/`Norm_Heavy` cap ligand coupling at ~1 residue before Schur reduction while `GNM10` reflects local `10 Å` `Cα` neighbor count.
- **OpenMM `GBn2` Implicit-Solvent Relaxation ([`relax_pocket_gbn2.py`](../scripts/relax_pocket_gbn2.py), [`gbn2_pocket_relaxation.csv`](../data/docking/dynamics/gbn2_pocket_relaxation.csv)):** Re-relaxing the 5-ligand panel on the **full `115–581` PINK1 domain** (`7,189` atoms) in `amber14-all` + `GBn2` (`ε = 78.5`, `maxIterations=500`, `tolerance=10.0 kJ/mol/nm`) yields **`0/5` heavy–heavy clashes (`< 2.2 Å`)** across all ligands (`before_clashes` was already `0` for all 5 ligands: `0 → 0`). Note that `relax_pocket_gbn2.py` includes `ARG337:CZ` (`NH1`/`NH2`/`NE`/`CZ`) whereas SMD/MD/Boltz use `NE`/`NH1`/`NH2`. Final relaxed `ARG337` / `GLU551` / `TRP512` indole distances (`CID_5396150`: `2.842 Å` / `3.576 Å` / `5.532 Å`; `BC_Ind_N9`: `6.015 Å` / `4.940 Å` / `7.026 Å`; `BC_ImPy_N9`: `5.183 Å` / `3.530 Å` / `6.980 Å`; `Urolithin_A`: `2.888 Å` / `4.078 Å` / `4.402 Å`; `CID_13698516`: `4.058 Å` / `3.686 Å` / `6.683 Å`) eliminate the Stage 05 `CID_13698516` vacuum `ε = 1` clash artifact.

---

## Appendix: Legacy / Superseded Calculations

> **Unnormalized Heavy-Atom ANM/GNM & Composite-Hessian DCCM:** Retained for historical provenance only; superseded by Schur-complement-normalized NMA in Section 5.

| System | Nodes | CTE GNM MSF (Top 10) | GNM Damping vs Apo | CTE ANM MSF (Top 20) | ANM Damping vs Apo | Core ANM MSF (Top 20) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Apo** | 467 | 0.020871 | — | 0.091415 | — | 0.847034 |
| **CID 13698516** | 486 | 0.017989 | **13.81%** | 0.071890 | **21.36%** | 0.848434 |
| **CID 5396150** | 484 | 0.018661 | **10.59%** | 0.075059 | **17.89%** | 0.829767 |

- *Unreduced Composite-Hessian DCCM Shifts ($\Delta C_{ij} = C_{\text{holo}} - C_{\text{apo}}$, Top 20 ANM Modes):* `TRP512 ↔ SER402` (`-0.6472 → -0.6933` for `13698516`, `-0.6723` for `5396150`); `TRP512 ↔ ASP362` (`-0.3536 → -0.3929` / `-0.4130`); `TRP512 ↔ ASP384` (`-0.0048 → -0.0524` / `-0.0632`); `ASP375 ↔ SER228` (`-0.3152 → -0.2646`); `CYS377 ↔ SER228` (`-0.2600 → -0.2124`); `ARG337 ↔ LYS219` / `ASP384` (`+0.6826` / `+0.5163 → +0.6682` / `+0.4883` in `13698516`, `+0.6701` / `+0.4863` in `5396150`).
