# Cryo-EM Pocket Conservation & Experimental Human PINK1 Validation (`9EIH`, `9EII`, `9EIJ`, `9KMR`, `9KOX`, `9KQN`)

**Date:** 2026-12-17

Structural comparison of `data/structures/AF-Q9BXM7-F1-model_v6.cif` (residues `115–581`) against six experimental human PINK1 cryo-EM structures from RCSB PDB (`scripts/validate_experimental_pdbs.py`, output in [`experimental_pink1_validation.csv`](../data/structures/experimental_pink1_validation.csv)). Entries `9EIH`, `9EII`, and `9EIJ` are published in Callegari et al., *Science* (2025), DOI `10.1126/science.adu6445`, [PMID 40080546](https://pubmed.ncbi.nlm.nih.gov/40080546/); `9KMR`, `9KOX`, and `9KQN` are published in Tian et al., *Nature Communications* 16, 10801 (2025), DOI `10.1038/s41467-025-65859-w`. Both complex and monomer Shrake-Rupley SASA values are computed in the same post-superposition coordinate frame.

---

![Cryo-EM vs. AlphaFold CTE-C-Lobe Groove Conservation](../results/figures/pink1_cryoem_pocket_conservation.png)

## 1. Superposition & Pocket Accessibility Summary

AlphaFold `AF-Q9BXM7-F1` baseline pocket SASA across the 6 CTE–C-lobe groove residues (`ARG337`, `MET341`, `ASP375`, `CYS377`, `TRP512`, `GLU551`) is **`378.0 Å²`** (`337: 144.0`, `341: 13.4`, `375: 124.2`, `377: 14.9`, `512: 37.3`, `551: 44.2 Å²`).

| PDB ID | Chain | Method (Res. Å) | Aligned Res (Seq ID) | Pocket Cα RMSD (Å) | Pocket Heavy RMSD (Å) | `ARG337–GLU551` (`CZ–CD`, Å) | Mono SASA (Å²) | Complex SASA (Å²) | Packing Occlusion (%) | Min Partner Dist (Å) | Groove State |
| :--- | :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **`9EIH`** | `A` | Cryo-EM (`3.1`) | `392` (`1.000`) | `0.66` | `1.32` | `5.01` | `337.5` | `337.5` | `0.0%` | `9.02` (`None`) | **OPEN** |
| **`9EIH`** | `B` | Cryo-EM (`3.1`) | `391` (`1.000`) | `0.75` | `1.34` | `5.12` | `332.1` | `332.1` | `0.0%` | `8.97` (`None`) | **OPEN** |
| **`9EII`** | `B` | Cryo-EM (`2.75`) | `391` (`1.000`) | `0.68` | `1.38` | `5.15` | `333.3` | `333.3` | `0.0%` | `9.06` (`None`) | **OPEN** |
| **`9EIJ`** | `B` | Cryo-EM (`3.3`) | `391` (`1.000`) | `0.81` | `1.47` | `5.45` | `341.6` | `341.6` | `0.0%` | `9.02` (`None`) | **OPEN** |
| **`9KMR`** | `C` | Cryo-EM (`2.98`) | `343` (`1.000`) | `8.41` | `8.44` | `13.62` | `327.2` | `261.4` | `20.1%` | `2.73` (`Chain B`) | **OCCLUDED_BY_PACKING** |
| **`9KOX`** | `C` | Cryo-EM (`4.43`) | `343` (`1.000`) | `9.46` | `9.52` | `11.71` | `284.2` | `187.3` | `34.1%` | `3.16` (`Chain B`) | **OCCLUDED_BY_PACKING** |
| **`9KQN`** | `C` | Cryo-EM (`2.84`) | `234` (`1.000`) | `6.95` | `7.12` | `3.91` | `253.9` | `165.2` | `34.9%` | `3.20` (`Chain B`) | **OCCLUDED_BY_PACKING** |

---

## 2. Key Conclusions

1. **Sub-Ångström Conservation in `9EIH`, `9EII`, and `9EIJ`:** Across four experimental chains (`9EIH` A/B, `9EII` B, `9EIJ` B), the global Cα RMSD (`1.36–1.44 Å`), pocket Cα RMSD (`0.66–0.81 Å`), and pocket all-heavy-atom RMSD (`1.32–1.47 Å`) closely match `AF-Q9BXM7-F1`. All six groove residues are present (`6/6`), `ARG337–GLU551` (`CZ–CD`) spans `5.01–5.45 Å`, and complex SASA equals monomer SASA (`332.1–341.6 Å²`, **`0.0%` packing occlusion**; nearest non-self chain `8.97–9.06 Å`). The `1,954 Å³` CTE–C-lobe groove is **open and experimentally conserved**.
2. **State-Dependent Occlusion in `9KMR`, `9KOX`, and `9KQN`:** In these Hsp90/FKBP51/Cdc37 chaperone cryo-EM complexes, human PINK1 (`Chain C`) undergoes large-scale conformational remodeling (`Global Cα RMSD = 9.22–25.67 Å`, `Pocket Cα RMSD = 6.95–9.46 Å`) and direct steric packing against `Chain B` (`2.73–3.20 Å` minimum distance, **`20.1%–34.9%` SASA occlusion**). Consequently, candidate CTE–C-lobe fragments would target the **open kinase–CTE conformation (`9EIH`/`9EII`/`9EIJ`)** rather than the `Chain B`-occluded complex state.

---

## 3. Related Experimental PINK1 Literature

- **Reconstituted Human PINK1 Activation at the TOM Complex:** Raimi et al., *Science Advances* 10(23), eadn7191 (2024), DOI `10.1126/sciadv.adn7191`, [PMID 38848361](https://pubmed.ncbi.nlm.nih.gov/38848361/), characterizes human PINK1 assembly and activation on the TOM complex, consistent with the open kinase-CTE state resolved in `9EIH`/`9EII`/`9EIJ`.
- **`Met318` Gatekeeper Steric Clash & KTP Re-evaluation:** Gan et al., *Science Advances* 10(3), eadj7408 (2024), DOI `10.1126/sciadv.adj7408`, [PMID 38241364](https://pubmed.ncbi.nlm.nih.gov/38241364/), shows that the `Met318` gatekeeper sterically clashes with kinetin triphosphate (`KTP`) in the PINK1 ATP pocket and revises the earlier KTP neosubstrate model, motivating exploration of non-ATP-cleft allosteric pockets.
