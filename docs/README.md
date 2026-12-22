# Technical Reports & Documentation Index

Sequential technical reports covering target characterization, allosteric pocket discovery, analog optimization, normal mode dynamics, and mutant rescue for human PINK1 (`Q9BXM7`).

| # | Report | Focus |
| :---: | :--- | :--- |
| **01** | [PINK1_Phytonutrient_Analysis_Report.md](PINK1_Phytonutrient_Analysis_Report.md) | PINK1 (`Q9BXM7`) structure, kinome context, initial phytonutrient ranking, and AlphaGenome promoter check |
| **02** | [PINK1_Pharmacophore_ADME_Overlay_Report.md](PINK1_Pharmacophore_ADME_Overlay_Report.md) | ATP-pocket pharmacophore extraction, 64-compound ADME/catechol filtering (`17` passing), and Chrysin/Kinetin overlay |
| **03** | [PINK1_Ser495_Switch_Hypothesis_Report.md](PINK1_Ser495_Switch_Hypothesis_Report.md) | Refutation of *cis*-`Ser495` autophosphorylation and discovery of the `1,954 Å³` CTE–C-lobe allosteric cavity |
| **04** | [PINK1_CTE_Allosteric_Selectivity_Report.md](PINK1_CTE_Allosteric_Selectivity_Report.md) | Dual-pocket (`CTE` vs. `ATP`) selectivity screening of `21` compounds (`CID 13698516`, `CID 5396150`, triterpenoids) |
| **05** | [PINK1_Dynamics_And_Pocket_Relaxation_Report.md](PINK1_Dynamics_And_Pocket_Relaxation_Report.md) | Trimmed (`115–581`) ANM/GNM slow-mode damping, `MMFF94s`, and OpenMM `GBn2` / normalized NMA updates |
| **06** | [PINK1_BC_Analogs_2ndGen_Report.md](PINK1_BC_Analogs_2ndGen_Report.md) | 2nd-generation `CID 5396150` analog & covalent-warhead screen (`BC_Ind_03`, `BC_CA_06`, `BC_Ind_iPr_04`) |
| **07** | [PINK1_BC_Ind_NWalk_Report.md](PINK1_BC_Ind_NWalk_Report.md) | Strategy A nitrogen walk on `BC_Ind_03` D-ring identifying `BC_Ind_N9` (consensus-medoid & normalized NMA reconciled) |
| **08** | [PINK1_BC_Ind_N9_NMe_Report.md](PINK1_BC_Ind_N9_NMe_Report.md) | `N1-Me` / `N2-Me` indazole methylation test (`8` steric clashes on `MMFF94s` relaxation; unmethylated lead retained) |
| **09** | [PINK1_Consensus_5Seed_Report.md](PINK1_Consensus_5Seed_Report.md) | 5-seed deterministic consensus docking (`CID_5396150`, `BC_Ind_N9`, `CID_13698516`, `Urolithin_A`) |
| **10** | [PINK1_Isosteres_And_Mutant_Rescue_Report.md](PINK1_Isosteres_And_Mutant_Rescue_Report.md) | Hinge-deactivated isosteres (`BC_ImPy_N9`, `BC_Bzt_N9`, `BC_Ind_N9_C3F`) & `Leu539Phe` (primary) / `Arg492Gln` (VUS) ANM rescue |
| **11** | [PINK1_CryoEM_Pocket_Conservation_Report.md](PINK1_CryoEM_Pocket_Conservation_Report.md) | Experimental cryo-EM superposition (`9EIH`, `9EII`, `9EIJ`, `9KMR`, `9KOX`, `9KQN`) & CTE-groove accessibility |
| **12** | [PINK1_Boltz2_Cofolding_Report.md](PINK1_Boltz2_Cofolding_Report.md) | 30-model blind Boltz-2 co-folding (`Apo` vs. `ATP+Mg²⁺`) localization & fragment-mobility analysis |
| **13** | [PINK1_Steered_MD_Report.md](PINK1_Steered_MD_Report.md) | 5-ligand explicit-water OpenMM Steered MD kinetic unbinding rankings & rupture mechanics |
| **14** | [PINK1_Unbiased_MD_1ns_Report.md](PINK1_Unbiased_MD_1ns_Report.md) | 1.0 ns unrestrained explicit-water NPT MD (`BC_Ind_N9`, `CID_5396150`, `Urolithin_A`) pocket retention & H-bond bridging |
| **15** | [PINK1_Vina_TRP512_Benchmark_Report.md](PINK1_Vina_TRP512_Benchmark_Report.md) | Calibrated `PDBFixer + Vina 1.2.5` 6-ligand benchmark (`AF`/`9EII`) & 12-analog `TRP512`-vector Vina/`GBn2` screen (partially superseded by Report 16) |
| **16** | [PINK1_Ensemble_Docking_Strain_HBond_Report.md](PINK1_Ensemble_Docking_Strain_HBond_Report.md) | 4-chain cryo-EM ensemble docking QC (`9EIH_A/B`, `9EII_B`, `9EIJ_B`; `ff14SB` pH 7.4 Hs, 6 archived receptors & 128 poses) with 6-class `Pocket_Zone` localization QC, Mode 1 `AF_ATP_Mg` steric/H-bond blocker (`Mg-P >= 3.05 Å`), self-contained strict pH 7.4 H-bonds (PDBQT ligand `HD` and `ff14SB` receptor Hs preserved), microstate QC, and 200-conformer aqueous/gas-phase `MMFF94s` strain (`128` runs) |

For the GPU notebooks and raw outputs underlying Stages 12–14, see [`../notebooks/`](../notebooks/) and [`../results/`](../results/).

For a suggested experimental DSF and kinase-assay guide on recombinant `hPINK1(115–581)`, see [`WET_LAB_VALIDATION_GUIDE.md`](WET_LAB_VALIDATION_GUIDE.md).

> **Scoring Units Note:** Across reports `02`–`10`, `Pocket Score`, `CTE Score`, `ATP Score`, and `ΔΔG` denote empirical RDKit/Powell scoring units (`arb. units`, not calibrated `kcal/mol`). Calibrated `kcal/mol` values are reserved strictly for AutoDock Vina 1.2.5 affinity estimates (Reports `15–16`), MMFF94s force-field energies, and OpenMM SMD unbinding work (Report `13`). Legacy CSV headers in `consensus_5seed_*.csv` and `isosteres_5seed_*.csv` retain `*_HB` / `*_HB_Count` names (representing any-N/O polar contacts within `2.45–3.55 Å` without donor/acceptor filtering), and `pink1_docking_scores.csv` retains `Pocket_Score_kcal` (empirical contact/packing `arb. units`, not calibrated `kcal/mol`).
>
> **Upstream Licensing Note (Reports 01 & 03):** Derived summary values in [Report 01](PINK1_Phytonutrient_Analysis_Report.md) (Sections 2–4) and [Report 03](PINK1_Ser495_Switch_Hypothesis_Report.md) (Section 3) referencing non-redistributed ChEMBL (`CC-BY-SA-3.0`), AlphaFold Kinome (`CC-BY-NC-4.0`), and AlphaGenome (non-commercial research terms prohibiting commercial use, training other ML models, and clinical/diagnostic use) remain governed by those upstream terms rather than `CC-BY-4.0` or `MIT` (see [`../NOTICE`](../NOTICE)).
>
> **Pocket Geometry & Buriedness Benchmark:** Alongside Report `11`, [`../data/structures/experimental/cte_pocket_druggability.csv`](../data/structures/experimental/cte_pocket_druggability.csv) reports a CPU geometry/buriedness fallback (`Method = Delaunay_AlphaSphere_3-6A+ShrakeRupley_SASA+RayCast92`, `Druggability_Score = NA`, not `fpocket`; generated by an unshipped prototype script).
