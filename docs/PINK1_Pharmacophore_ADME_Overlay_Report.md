# Human PINK1 (`Q9BXM7`) Core Pharmacophore, ADME Filtering & 3D Pocket Overlay Report

**Date:** 2026-12-15

---

## 1. Core Binding Pharmacophore Extraction (RDKit)

Comparing the top 5 parent phytonutrients (`Kinetin`, `Urolithin A`, `Resveratrol`, `Quercetin`, `Fisetin`) using RDKit (descriptors on [top5_parents.csv](../data/docking/adme/top5_parents.csv)):

| Parent Compound | CID | MW (Da) | cLogP | TPSA (Å²) | HBD | HBA | RotB | Arom. Rings | CNS MPO |
|---|---|---|---|---|---|---|---|---|---|
| **Kinetin** | `3830` | 215.22 | 1.56 | 79.6 | 2 | 5 | 3 | 3 | 5.50 |
| **Urolithin A** | `5488186` | 228.20 | 2.36 | 70.7 | 2 | 4 | 0 | 3 | 5.32 |
| **Resveratrol** | `445154` | 228.25 | 2.97 | 60.7 | 3 | 3 | 2 | 2 | 4.68 |
| **Quercetin** | `5280343` | 302.24 | 1.99 | 131.4 | 5 | 7 | 1 | 3 | 4.00 |
| **Fisetin** | `5281614` | 286.24 | 2.28 | 111.1 | 4 | 6 | 1 | 3 | 4.15 |

### Minimum Binding Pharmacophore for PINK1's ATP-Binding Pocket
- **Planar Aromatic Core (2–3 fused/conjugated rings, 16–22 heavy atoms):** Fits the narrow hydrophobic cleft flanked by `Ile162`, `Val170`, `Ala217`, `Met318`, `Leu369`, and `Ala383` in `AF-Q9BXM7-F1-model_v6.cif`.
- **Hinge/P-loop H-Bond Donor–Acceptor Pair (`2–3 HBD`, `3–5 HBA`):** Forms bidentate/tridentate polar contacts with `Gly163`/`Lys164` (P-loop), `Lys219` (catalytic Lys), and `Asp366`/`Asp384` (catalytic/DFG region).
- **Steric & Polarity Ceiling (`RotB <= 3`, `TPSA < 90 Å²`):** Flavonols (`Quercetin` TPSA `131.4 Å²`, `Fisetin` TPSA `111.1 Å²`) exceed the `90 Å²` passive membrane/mitochondrial permeability threshold and carry an exposed **3',4'-catechol** motif susceptible to rapid Phase II COMT methylation, UGT glucuronidation, and SULT sulfation.

---

## 2. ADME & Metabolic Bioavailability Screening (PubChem, RDKit)

Screened **64 unique compounds** from PubChem 2D similarity searches (`props_kinetin_sim.json`, `props_urolithinA_sim.json`) and 14 named O-methylated/metabolite analogs (upstream `named_*.json` inputs are not redistributed; merged output is preserved in [screened_analogs.csv](../data/docking/adme/screened_analogs.csv)) via [filter_adme_tanimoto.py](../scripts/filter_adme_tanimoto.py).

**Strict Filter Criteria:**
- **Similarity:** RDKit/Morgan Tanimoto `>= 0.70` to a top-5 parent scaffold
- **Lipinski & Veber + Permeability:** `MW < 500 Da`, `1.0 <= cLogP <= 4.0`, `TPSA < 90 Å²`, `HBD <= 5`, `HBA <= 10`, `RotB <= 10`
- **Phase II Metabolic Stability:** Zero exposed catechol SMARTS (`c([OX2H])c([OX2H])` = False) and `<= 2` free phenolic `-OH` groups

**Result:** **17 / 64 compounds** passed all criteria, led by **Chrysin**, **Urolithin B**, **Urolithin B methyl ether (`CID 682195`)**, **Pinostilbene**, **Pterostilbene**, **N9-methyl-kinetin (`CID 221107`)**, **6-Benzylaminopurine (`BAP`)**, **Tangeretin**, and **Nobiletin**.

---

## 3. Comparative Binding vs. Bioavailability Matrix (RDKit ETKDGv3 + MMFF94s)

> **Method Note:** `vina`/`smina` and `openbabel` have no Windows binary wheels on PyPI (at Stage 02, prior to the orthogonal AutoDock Vina 1.2.5 binary benchmark in [Report 15](PINK1_Vina_TRP512_Benchmark_Report.md)). 3D pocket fitting therefore used RDKit `ETKDGv3()` conformer ensembles (`12` conformers/ligand, unseeded, `MMFF94s`-minimized) rigidly optimized via Powell minimization inside the PINK1 ATP-binding pocket ([AF-Q9BXM7-F1-model_v6.cif](../data/structures/AF-Q9BXM7-F1-model_v6.cif), centered at `15.58, 0.69, -3.36`) with empirical H-bond, hydrophobic, steric-clash, and rotational-entropy scoring ([dock_pink1_pocket.py](../scripts/dock_pink1_pocket.py), full table in [pink1_docking_scores.csv](../data/docking/docking/pink1_docking_scores.csv)). Table rows below are ordered by ADME/parent prioritization rather than monotonically by raw `Pocket Score`.

| Rank | Candidate (CID) | Parent Scaffold (RDKit Tanimoto) | Pocket Score (arb. units) | Clashes / HBonds / Hydrophobic | MW / cLogP / TPSA (Å²) | Phase II Stability & Mitochondrial Uptake Profile |
|---|---|---|---|---|---|---|
| **1** | **Chrysin** (`5281607`) | **Quercetin** (`0.758`) | **`-5.35`** | **0** / 3 / 79 | 254.24 / 2.87 / 70.67 | **No catechol** (0 COMT sites); 5,7-di-OH flavone with intramolecular 5-OH···4-C=O H-bond; balanced lipophilicity (`2.87`) & TPSA (`70.7 Å²`) for OMM/IMM permeation. |
| **2** | **Urolithin B** (`5380406`) | **Urolithin A** (`0.911`) | **`-4.57`** | **0** / 3 / 55 | 212.20 / 2.65 / 50.44 | **1 free OH** (50% fewer UGT/SULT conjugation sites than Urolithin A); rigid planar benzocoumarin (`RotB = 0`), low TPSA (`50.4 Å²`) for high passive & mitochondrial uptake. |
| **3** | **Pinostilbene** (`5473050`) | **Resveratrol** (`0.794`) | **`-4.87`** | 1 / 3 / 82 | 242.27 / 3.28 / 49.69 | **3-O-methylated** resveratrol metabolite (2 free OH); reduced glucuronidation vs. resveratrol, TPSA `49.7 Å²`, `cLogP 3.28` favors membrane partitioning. |
| **4** | **Pterostilbene** (`5281727`) | **Resveratrol** (`0.781`) | **`-4.61`** | 7* / 3 / 85 | 256.30 / 3.58 / 38.69 | **3,5-di-O-methylated** (only **1 free OH**); higher oral bioavailability & metabolic half-life vs. resveratrol, lowest TPSA (`38.7 Å²`) for mitochondrial uptake (*minor rigid-pocket contact). |
| **5** | **Urolithin B methyl ether** (`682195`) | **Urolithin A** (`0.828`) | **`-4.23`** | **0** / 3 / 54 | 226.23 / 2.95 / 39.44 | **0 free OH** (fully O-methylated); completely blocks direct Phase II UGT/SULT conjugation, `TPSA 39.4 Å²`, `cLogP 2.95`. |

*(Reference parents for comparison: **Kinetin** `CID 3830` scored `-4.80 arb. units` with 0 clashes, 5 H-bonds; **Urolithin A** `CID 5488186` scored `-5.02 arb. units` with 0 clashes, 3 H-bonds; **Resveratrol** `CID 445154` scored `-4.51 arb. units` with 2 clashes, 3 H-bonds.)*

---

## 4. 3D Pocket Overlay in PyMOL & Interactive Structure Viewer

- **Overlay Pair:** **#1 Bioavailable High-Binding Candidate (`Chrysin`, orange sticks)** overlaid with **Reference Direct PINK1 Phytonutrient (`Kinetin`, cyan sticks)** inside the human PINK1 (`AF-Q9BXM7-F1-model_v6.cif`) ATP-binding pocket.
- **Key Contacts Observed:**
  - **Chrysin:** 3 H-bonds (`HBonds = 3` in `pink1_docking_scores.csv`, distributed across `4` candidate contact residues: `GLY163`, `LYS164`, `VAL170`, `ASP366`) + 79 hydrophobic contacts (`0` steric clashes), stacking its planar chromone core against the P-loop (`Gly163–Val170`) and catalytic `Asp366`.
  - **Kinetin:** 5 H-bonds (`ASN367`, `ASP366`, `GLY163`) + 49 hydrophobic contacts (`0` steric clashes).
- **Files Saved:**
  - PyMOL script: [render_pink1_overlay.py](../pymol/render_pink1_overlay.py)
  - PyMOL session: [PINK1_Chrysin_Kinetin_overlay.pse](../pymol/PINK1_Chrysin_Kinetin_overlay.pse)
  - High-res render: [PINK1_Chrysin_Kinetin_overlay.png](../results/figures/PINK1_Chrysin_Kinetin_overlay.png)
