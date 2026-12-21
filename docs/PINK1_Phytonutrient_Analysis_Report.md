# Human PINK1 (Q9BXM7) & Mitophagy Phytonutrient Modulator Analysis

**Date:** 2026-12-15

---

## 1. Structure & Active/Regulatory Sites (UniProt, AlphaFold DB)

- **Target:** Human PINK1 (`Q9BXM7`, 581 aa; Ensembl `ENSG00000158828.8`, MANE Select `ENST00000321556.5`).
- **AlphaFold Structure (`AF-Q9BXM7-F1-model_v6.cif`):**
  - Global pLDDT: **77.25** (52.0% very high, 17.0% confident, 11.7% low, 19.3% very low).
  - PAE analysis (`581x581`, mean error 14.79 Å, 29.1% pairs <5 Å): **1 rigid composite domain** spanning residues **268–544** (277 aa).
  - Experimental PDB cross-references in UniProt: `9EIH`, `9EII`, `9EIJ`, `9KMR`, `9KOX`, `9KQN` (6 entries).
- **Functional & Regulatory Boundaries (UniProt `Q9BXM7`):**
  - **Mitochondrial transit peptide:** `1–77`
  - **TOM-complex outer membrane trapping motif:** `111–117` (required for OMM localization upon depolarization)
  - **Protein kinase domain:** `156–511` (disordered insertion `189–208`)
  - **ATP-binding pocket / P-loop:** `162–170`, `186`, and `Lys219` (K219A/D362A/D384A abolishes kinase activity, MFN2 phosphorylation, and PRKN recruitment)
  - **Catalytic active site:** `Asp362` (proton acceptor) & `Asp384` (loss of activity, abolishes Drp1 phosphorylation)
  - **Autophosphorylation sites:** `Ser228` and `Ser402` (phosphoserine by autocatalysis)
  - **C-terminal activation-coupled regulatory sites:** `532`, `539` (mutagenesis severely reduces Ser228 autophosphorylation and kinase activation)

---

## 2. Kinome Network Context (AlphaFold Kinome)

- **PINK1 (`Q9BXM7`, NKF2 family, Other group) Cis-Autophosphorylation Sites:**
  - `S495`: `etd10 = 2.78` (`very high`), `top1 = PINK1` (`P = 0.52`), `top2 = PRKCA` (`P = 0.30`) *(Note: later **refuted** as a cis-autophosphorylation switch in [Report 03](PINK1_Ser495_Switch_Hypothesis_Report.md) due to rigid `485–505` α-helix geometry, `PINK1_RAT` `S495=N` non-conservation, and absence of pathogenic `Ser495` ClinVar variants.)*
  - `S228`: `etd10 = 1.63` (`low`), `top1 = PINK1` (`P = 0.57`), `top2 = CSNK2A1` (`P = 0.38`)
  - `T257`: `etd10 = 1.55` (`low`), `top1 = PINK1` (`P = 0.55`), `top2 = PRKCA` (`P = 0.17`)
  - `S402`: `etd10 = 1.47` (`low`), `top1 = PINK1` (`P = 0.49`), `top2 = PDK3` (`P = 0.14`)
  - `S284`: `etd10 = 1.04` (`very low`), `top1 = PINK1` (`P = 0.57`), `top2 = PDK1` (`P = 0.07`)
- **Downstream Mitophagy & AMPK Cross-Talk:**
  - **Parkin (`O60260`):**
    - `S65`: `etd10 = 2.30` (`high`), `top1 = PINK1` (`P = 0.39`), `top2 = IKBKE` (`P = 0.33`): consistent with canonical PINK1→Parkin Ser65 activation.
    - `S108`: `etd10 = 2.22` (`medium`), `top1 = PLK1` (`P = 0.39`), `top2 = PRKAA1` / AMPKα1 (`P = 0.34`).
    - `S9`: `etd10 = 1.74` (`low`), `top1 = PRKAA2` / AMPKα2 (`P = 0.41`).
  - **AMPKα1 (`Q13131`, CAMKL family):** Top predicted substrates include `O43741` (`PRKAB2`, `S93` `etd10 = 3.68`, `very high`; `T256` `etd10 = 3.21`, `very high`) and `Q9Y478` (`PRKAB1`, `S170` `etd10 = 3.42`, `very high`), reflecting AMPK complex regulation upstream of ULK1/mitophagy.

---

## 3. Phytonutrient & Ligand Screening (PubChem, ChEMBL, Open Targets, PubMed)

- **Target Tractability (Open Targets):** Both `PINK1` (`ENSG00000158828`) and `PRKN` (`ENSG00000185345`) have `SM` tractability **`Structure with Ligand: true`** (no approved or Phase 1–3 small-molecule drugs yet).
- **ChEMBL Target Bioactivities (`CHEMBL3337330`, human PINK1):** Direct assay records exist for **Kinetin (`CHEMBL228792`)** and **Kinetin riboside (`CHEMBL411066`)** (*"Activation of FLAG tagged PINK1 expressed in Flp-In TRex HEK293 cells"*), alongside synthetic kinase-panel inhibitors (`TP-030-1`, `IC50 = 1000 nM`).

### Candidate Ranking (Direct Binding vs. Indirect Pathway Activation)

| Rank | Phytonutrient | PubChem CID | ChEMBL ID (Max Phase) | MW / ALogP / PSA | Mechanism Tier | Evidence Summary (ChEMBL / PubMed) |
|---|---|---|---|---|---|---|
| **1** | **Kinetin** | `3830` | `CHEMBL228792` (`None`) | 215.22 / 1.56 / 79.63 | **Direct ATP-site / neosubstrate kinase activator (prodrug)** | Free nucleobase prodrug; activates PINK1 in ChEMBL (`CHEMBL3337330`) after intracellular metabolic conversion to active kinetin triphosphate (**KTP**), which binds the ATP pocket as a higher-efficiency neosubstrate (not an allosteric modulator; Hertz et al. 2013, *Cell*, [PMID 23953109](https://pubmed.ncbi.nlm.nih.gov/23953109/), DOI `10.1016/j.cell.2013.07.030`). |
| **2** | **Urolithin A** | `5488186` | `CHEMBL1836264` (`None`) | 228.20 / 2.36 / 70.67 | **Indirect mitophagy & NRF2/lysophagy activator** | Strongest clinical/preclinical mitophagy evidence: human RCT muscle strength & mitochondrial biomarkers ([PMID 35584623](https://pubmed.ncbi.nlm.nih.gov/35584623/)), lifespan/muscle function ([PMID 27400265](https://pubmed.ncbi.nlm.nih.gov/27400265/)), AD/mitophagy restoration (Fang et al. 2019, *Nature Neuroscience*, [PMID 30742114](https://pubmed.ncbi.nlm.nih.gov/30742114/)), AD/lysosomal restoration ([PMID 38753870](https://pubmed.ncbi.nlm.nih.gov/38753870/)), NRF2/mitophagy ([PMID 35567884](https://pubmed.ncbi.nlm.nih.gov/35567884/)). |
| **3** | **Resveratrol** | `445154` | `CHEMBL165` (`3.0`) | 228.25 / 2.97 / 60.69 | **Indirect SIRT1 / AMPK / PGC-1α transcriptional activator** | Canonical SIRT1–AMPK–PGC-1α axis activator; promotes mitochondrial biogenesis and PINK1/Parkin-mediated mitophagy ([PMID 35585708](https://pubmed.ncbi.nlm.nih.gov/35585708/)). |
| **4** | **Quercetin** | `5280343` | `CHEMBL50` (`3.0`) | 302.24 / 1.99 / 131.36 | **Indirect SIRT1 / AMPK / NRF2 activator** | Modulates SIRT1 in aging-related diseases ([PMID 35935939](https://pubmed.ncbi.nlm.nih.gov/35935939/)) and supports mitophagy/antioxidant defense. |
| **5** | **Fisetin** | `5281614` | `CHEMBL31574` (`2.0`) | 286.24 / 2.28 / 111.13 | **Indirect SIRT1 / FOXO / senolytic-mitophagy modulator** | Phase 2 flavonol; activates SIRT1/AMPK signaling and mitochondrial quality control. |
| **6** | **Sulforaphane** | `5350` | `CHEMBL48802` (`3.0`) | 177.29 / 1.25 / 35.42 | **Indirect NRF2 / ARE transcriptional activator** | Potent KEAP1/NRF2 activator; drives antioxidant/mitochondrial stress-response transcription. |
| **7** | **EGCG** | `65064` | `CHEMBL297453` (`3.0`) | 458.38 / 2.23 / 197.37 | **Indirect AMPK / PGC-1α / broad polyphenol** | High PSA (197.37 Å²) limits passive membrane permeability; modulates AMPK/redox pathways. |

---

## 4. Genomic & Regulatory Check (AlphaGenome)

- **GENCODE v46 Coordinates:**
  - `PINK1` (`ENST00000321556.5`): `chr1:20633457-20651511` (`+` strand, 8 exons).
  - `PRKN` (`ENST00000366898.6`): `chr6` (`-` strand, TSS near `162727766`, sharing a bidirectional core promoter with `PACRG`).
- **Saturation Mutagenesis (`alphagenome_atlas_avi.py region`):**
  - **`PINK1` 1,000 bp upstream promoter (`chr1:20632455-20633454`, 3,000 SNVs):**
    - Top non-coding regulatory hotspot: **`chr1:20633389:C>G`** (AVI Phred **22.79**, Top 0.53% genome-wide, -68 bp from TSS), driven by `Cactus` (`+0.4053`), `PhastCons 470` (`+0.1130`), `PRO-cap` (`+0.0796`), `ATAC-seq` (`+0.0405`), `CAGE` (`+0.0398`), `DNASE-seq` (`+0.0372`), `ChIP-Histone H3K4me1` (`+0.0291`), and `RNA-seq` (`+0.0174`, strongest in **motor neuron** `CL:0000100`).
  - **`PRKN`/`PACRG` bidirectional core promoter (`chr6:162727767-162728150`):**
    - Top non-coding regulatory hotspot: **`chr6:162727979:G>T`** (AVI Phred **28.30**, Top 0.15%), with strong `RNA-seq` (`+0.1896`), `PRO-cap` (`+0.1829`), `CAGE` (`+0.1019`), and `ChIP-Histone H3K27ac` (`+0.0746`).
- **Tissue Alignment (Brain `UBERON:0000955`, Heart `UBERON:0000948`, Skeletal Muscle `CL:0000188`/`CL:0000515`):**
  - Both promoters are governed by conserved open-chromatin / active-promoter marks (`H3K4me3`, `H3K27ac`, `H3K4me1`, `DNase`/`ATAC-seq`) and TF-binding motifs rather than tissue-restricted distal enhancers alone. This promoter architecture is consistent with reports that **indirect transcriptional phytonutrients** (Urolithin A via NRF2/PGC-1α, Resveratrol/Quercetin via SIRT1/AMPK/PGC-1α, Sulforaphane via NRF2) modulate mitophagy pathways across metabolically active tissues, whereas **Kinetin** acts post-translationally at the PINK1 ATP pocket independent of promoter state.

---

## 5. Visualization (PyMOL)

- **PyMOL Script:** [render_pink1.py](../pymol/render_pink1.py)
- **PyMOL Session:** [PINK1_Q9BXM7_functional_sites.pse](../pymol/PINK1_Q9BXM7_functional_sites.pse)
- **PyMOL Render:** [PINK1_Q9BXM7_functional_sites.png](../results/figures/PINK1_Q9BXM7_functional_sites.png)
- **Structure File:** [AF-Q9BXM7-F1-model_v6.cif](../data/structures/AF-Q9BXM7-F1-model_v6.cif) (annotated across 6 functional regions)

> **Upstream Licensing Note:** Derived AlphaFold Kinome (Section 2), ChEMBL (Section 3), and AlphaGenome (Section 4) summary values remain governed by their respective upstream terms (AlphaFold Kinome: `CC-BY-NC-4.0`; ChEMBL: `CC-BY-SA-3.0`; AlphaGenome: non-commercial research terms prohibiting commercial use, training other ML models, and clinical/diagnostic use) rather than `CC-BY-4.0` or `MIT` (see [`../NOTICE`](../NOTICE)).
