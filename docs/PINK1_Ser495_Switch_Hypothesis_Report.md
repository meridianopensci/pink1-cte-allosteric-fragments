# PINK1 `Ser495` Intramolecular Switch Hypothesis Test & CTE-Latch Screening

**Date:** 2026-12-15

---

## Summary of Findings

The structural, evolutionary, and clinical evidence **refutes `Ser495` as an obligate *cis*-autophosphorylation switch** in the folded kinase state. Instead, `Ser495` is a **surface-exposed consensus motif (`etd10 = 2.78`, `P = 0.52`) on a rigid α-helix** (`485–505`) that could only be phosphorylated either **in *trans*** (by a dimeric PINK1 partner on the TOM complex) or after local helical melting. However, the **CTE–C-lobe interface** does harbor a **`~1,954 Å³` allosteric latch cavity** where **Urolithin A** (`-4.83 arb. units`, 0 clashes) binds without steric clashes and **Chrysin** (`-4.77 arb. units`, `1` minor clash; `1 / 3 / 66` in Section 4) shows secondary CTE affinity.

---

## 1. Intramolecular Geometry & Conformational Sampling (`AF-Q9BXM7-F1-model_v6.cif`)

Computed via [analyze_ser495_geometry.py](../scripts/analyze_ser495_geometry.py):

- **Native Active-Site Distances:**
  - `CA(Ser495) – CA(Asp362)`: **`21.27 Å`** (`OG–OD1 = 24.84 Å`, `OG–OD2 = 26.44 Å`)
  - `CA(Ser495) – NZ(Lys219)`: **`31.34 Å`** | `CA(Ser495) – CA(Asp384)`: **`27.54 Å`**
  - *(Comparison: `Ser228–Asp362 = 27.27 Å` with `PAE = 7.00 Å`; `Ser402–Asp362 = 20.56 Å` with `PAE = 3.00 Å`.)*
- **Local Flexibility (`residues 485–510`):**
  - **Mean pLDDT = `97.17`** (`min = 93.56` at `Ser510`, `max = 98.50` at `Leu489`; `Ser495 = 96.4`).
  - **Mean PAE vs. kinase core (`156–484`) = `4.74 Å`** (`PAE(Ser495 vs Asp362) = 3.00 Å / 2.00 Å`).
- **Cis-Reach & Rigid-Hinge Sampling:**
  - Although `CA(485) – CA(Asp362) = 21.33 Å` is within a fully unfolded 10-residue contour (`38.00 Å`), **3,000 rigid-body rotations** of the CTE (`488–581`) pivoted at `487` produced **zero clash-free (`<= 5` core clashes) poses** bringing `Ser495 OG` near `Asp362 OD1`. Because `485–505` is a rigid, high-pLDDT α-helix packed onto the C-lobe, *cis*-autophosphorylation of `Ser495` cannot occur without unfolding/melting that helix.

---

## 2. Phosphomimetic (`pSer495`) Electrostatic Modeling

In the native CTE-docked state, a modeled phosphate on `Ser495` (`2.1 Å` past `OG` along `CB→OG`) sits closest to:
1. **`Lys496` (CTE/C-lobe, `i+1`)**: `d(pSer_P) = 3.79 Å` (`d(Ser_OG) = 5.87 Å`): immediate intra-helical salt-bridge partner.
2. **`Lys433` (C-lobe)**: `d(pSer_P) = 8.14 Å` (`d(Ser_OG) = 6.50 Å`): C-lobe basic anchor across the CTE–C-lobe interface.
3. **`Arg497` (`9.27 Å`)** and **`Arg492` (`10.56 Å`)**: flanking basic cluster on the `492–501` helix.

---

## 3. Evolutionary Conservation, ClinVar & AlphaGenome

- **Ortholog Alignment ([align_orthologs.py](../scripts/align_orthologs.py)):**
  - `PINK1_HUMAN (Q9BXM7)`: `LVRALLQREASKRPSARVAANVLHLS` (`S495=S`, `K496=K`)
  - `PINK1_MOUSE (Q99MQ3)`: `LVRSLLQREASKRPSARLAANVLHLS` (`S495=S`, `K496=K`)
  - **`PINK1_RAT (B5DFG1)`**: `LVRSLLQREANKRPSARIAANVLHLS` (**`S495=N` (Asn)**; Ser495 is **not conserved** even in rat, whereas `K496-R497-P498-S499-A-R501` is conserved!)
  - `PINK1_DROME (Q0KHV6)`: `LVYNILNPNPSKRVSPDIAANVVQLF` (`S495=S`, `K496=K`)
- **ClinVar (`PINK1` variants near `495`; non-redistributed summary `clinvar_495_summary.json`; the 500 ClinVar variant IDs are archived in [`clinvar_pink1.json`](../data/docking/ser495/clinvar_pink1.json)):**
  - **No pathogenic missense variants at `Ser495` itself.**
  - Truncations of the CTE cause early-onset Parkinson's disease (`PARK6`): **`p.Arg492Ter`** (`431963`, **Pathogenic**) and **`p.Arg501Ter`** (`2042776`, **Pathogenic/Likely pathogenic**).
  - Flanking missense: `p.Arg492Gln` (`1432306`, **VUS**), `p.Ala494Val` (`706953`, **Conflicting**), `p.Lys496=` (`534247`, **VUS**), `p.Arg501Gln` (`703805`, **Benign/Likely benign**).
- **AlphaGenome Exon 8 Scan (`chr1:20650420-20650560`, 423 SNVs; non-redistributed upstream query output `alphagenome_exon8.tsv`):**
  - Top SNVs are protein-terminating/splice-acceptor disruptions (`chr1:20650542:C>T` AVI Phred `45.67`, `chr1:20650434:A>T` Phred `43.99`, `chr1:20650433:G>T` Phred `37.26` splicing, `chr1:20650435:G>T` Phred `36.15` `AlphaMissense`), driven by strong `Cactus` (`+0.57`) and `PhastCons 470` (`+0.21`) constraint on Exon 8 CTE integrity.

---

## 4. Allosteric Pocket & Phytonutrient Screening at the CTE Latch

Using [dock_cte_latch.py](../scripts/dock_cte_latch.py) ([cte_latch_scores.csv](../data/docking/ser495/cte_latch_scores.csv)):
- **Cavity Detected:** `579` grid points (`~1,954 Å³ = 579 × 1.5³ Å³`; interfacial grid-point estimate without a buriedness filter, not directly comparable to `fpocket`/`CASTp`), centered at `(5.86, 10.66, 20.55)`, lined by C-lobe (`ARG337`, `MET341`, `ASP375`, `GLY376`, `CYS377`) and CTE (`TRP512`, `CYS549`, `VAL550`, `GLU551`), using unseeded `ETKDGv3()` conformer generation.
- **CTE-Latch vs. ATP-Pocket Comparison:**

| Compound (`CID`) | CTE-Latch Score (`arb. units`) | CTE Clashes / HBonds / HyPhob | ATP-Pocket Score (`arb. units`) | Preferred Site |
|---|---|---|---|---|
| **Urolithin A** (`5488186`) | **`-4.83`** | **0** / 3 / 66 | `-5.02` | **Dual (strongest clash-free CTE-latch binder)** |
| **Kinetin** (`3830`) | `-4.80` | 2 / 5 / 49 | `-4.80` | ATP pocket (0 clashes) |
| **Chrysin** (`5281607`) | `-4.77` | 1 / 3 / 66 | **`-5.35`** | **ATP pocket** (secondary CTE affinity) |
| **Pinostilbene** (`5473050`) | `-4.50` | 1 / 2 / 89 | `-4.87` | ATP pocket / CTE |
| **Urolithin B** (`5380406`) | `-4.44` | 3 / 3 / 52 | `-4.57` | ATP pocket |
| **Urolithin B Me** (`682195`) | `-3.60` | **0** / 3 / 40 | `-4.23` | ATP pocket |
| **Pterostilbene** (`5281727`) | `-3.43` | 5 / 2 / 87 | `-4.61` | Sterically hindered in rigid CTE cleft |

- **PyMOL Render:** [render_ser495_cte_latch.py](../pymol/render_ser495_cte_latch.py) | [PINK1_Ser495_CTE_Latch.pse](../pymol/PINK1_Ser495_CTE_Latch.pse) | [PINK1_Ser495_CTE_Latch.png](../results/figures/PINK1_Ser495_CTE_Latch.png)

> **Upstream Licensing Note:** Derived AlphaGenome Exon 8 summary values in Section 3 remain governed by AlphaGenome's non-commercial research terms (prohibiting commercial use, training other ML models, and clinical/diagnostic use) rather than `CC-BY-4.0` or `MIT` (see [`../NOTICE`](../NOTICE)).
