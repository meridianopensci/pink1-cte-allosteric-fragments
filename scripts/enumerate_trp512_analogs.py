# /// script
# requires-python = ">=3.10"
# dependencies = ["rdkit>=2023.9", "pandas>=2.0"]
# ///
"""Enumerate a focused pH 7.4-neutral, sp3-rich lactam & ring-truncated chromone panel targeting the TRP512 sub-pocket."""

from pathlib import Path
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors, Crippen, Lipinski, rdMolDescriptors, FilterCatalog

ROOT = Path(__file__).resolve().parent.parent
OUT_CSV = ROOT / "data" / "ligands" / "trp512_nextgen_analogs.csv"

CANDIDATES = [
    # --- BC_Ind_N9 lactam (aza-phenanthridinone) with indazole C3 long-axis sp3 vectors (N5 = NH or NMe) ---
    {
        "Name": "BC_Ind_Lac_C3_cPr",
        "Parent": "BC_Ind_N9",
        "Core_Type": "Aza-phenanthridinone (lactam)",
        "TRP512_Vector": "Indazole C3-cyclopropyl (N5-NH)",
        "SMILES": "O=c1[nH]c2cc3[nH]nc(C4CC4)c3cc2c2ccncc12",
    },
    {
        "Name": "BC_Ind_Lac_C3_CH2cPr",
        "Parent": "BC_Ind_N9",
        "Core_Type": "Aza-phenanthridinone (lactam)",
        "TRP512_Vector": "Indazole C3-cyclopropylmethyl (N5-NH)",
        "SMILES": "O=c1[nH]c2cc3[nH]nc(CC4CC4)c3cc2c2ccncc12",
    },
    {
        "Name": "BC_Ind_Lac_C3_Oxet",
        "Parent": "BC_Ind_N9",
        "Core_Type": "Aza-phenanthridinone (lactam)",
        "TRP512_Vector": "Indazole C3-(oxetan-3-yl) (N5-NH)",
        "SMILES": "O=c1[nH]c2cc3[nH]nc(C4COC4)c3cc2c2ccncc12",
    },
    {
        "Name": "BC_Ind_Lac_C3_THP",
        "Parent": "BC_Ind_N9",
        "Core_Type": "Aza-phenanthridinone (lactam)",
        "TRP512_Vector": "Indazole C3-(THP-4-yl) (N5-NH)",
        "SMILES": "O=c1[nH]c2cc3[nH]nc(C4CCOCC4)c3cc2c2ccncc12",
    },
    {
        "Name": "BC_Ind_NMeLac_C3_THP",
        "Parent": "BC_Ind_N9",
        "Core_Type": "N5-Me-aza-phenanthridinone (lactam)",
        "TRP512_Vector": "Indazole C3-(THP-4-yl) (N5-Me)",
        "SMILES": "Cn1c(=O)c2cnccc2c2cc3c(C4CCOCC4)n[nH]c3cc21",
    },
    {
        "Name": "BC_Ind_NMeLac_C3_AcPip",
        "Parent": "BC_Ind_N9",
        "Core_Type": "N5-Me-aza-phenanthridinone (lactam)",
        "TRP512_Vector": "Indazole C3-(N-Ac-piperidin-4-yl) (N5-Me)",
        "SMILES": "CC(=O)N1CCC(c2n[nH]c3cc4n(C)c(=O)c5cnccc5c4cc23)CC1",
    },
    # --- BC_ImPy_N9 lactam (ImPy-aza-phenanthridinone) with ImPy C2/C3 long-axis sp3 vectors ---
    {
        "Name": "BC_ImPy_Lac_C2_cPr",
        "Parent": "BC_ImPy_N9",
        "Core_Type": "ImPy-aza-phenanthridinone (lactam)",
        "TRP512_Vector": "ImPy C2-cyclopropyl (N5-NH)",
        "SMILES": "O=c1[nH]c2cc3nc(C4CC4)cn3cc2c2ccncc12",
    },
    {
        "Name": "BC_ImPy_Lac_C2_THP",
        "Parent": "BC_ImPy_N9",
        "Core_Type": "ImPy-aza-phenanthridinone (lactam)",
        "TRP512_Vector": "ImPy C2-(THP-4-yl) (N5-NH)",
        "SMILES": "O=c1[nH]c2cc3nc(C4CCOCC4)cn3cc2c2ccncc12",
    },
    {
        "Name": "BC_ImPy_NMeLac_C3_MorphCO",
        "Parent": "BC_ImPy_N9",
        "Core_Type": "N5-Me-ImPy-aza-phenanthridinone (lactam)",
        "TRP512_Vector": "ImPy C3-(morpholino-4-carbonyl) (N5-Me)",
        "SMILES": "Cn1c(=O)c2cnccc2c2cc3n(cc21)c(C(=O)N1CCOCC1)cn3",
    },
    # --- CID_5396150 lactam (1,3-DiOH-phenanthridinone) with distal C8 long-axis sp3 vector ---
    {
        "Name": "CID5396150_Lac_C8_THP",
        "Parent": "CID_5396150",
        "Core_Type": "1,3-DiOH-phenanthridinone (lactam)",
        "TRP512_Vector": "Distal C8-(THP-4-yl) (N5-NH)",
        "SMILES": "Oc1cc(O)c2c(c1)[nH]c(=O)c1cc(C3CCOCC3)ccc12",
    },
    # --- Ring-truncated chromone hops (neutral sp3 arms, zero Brenk alerts) ---
    {
        "Name": "BC_Ind_Chr_CH2cPr",
        "Parent": "BC_Ind_N9",
        "Core_Type": "Ring-truncated chromone hop",
        "TRP512_Vector": "C2-cyclopropylmethyl",
        "SMILES": "O=c1cc(CC2CC2)oc2cc3[nH]ncc3cc12",
    },
    {
        "Name": "CID5396150_Chr_THP",
        "Parent": "CID_5396150",
        "Core_Type": "Ring-truncated chromone hop",
        "TRP512_Vector": "C2-(THP-4-yl)",
        "SMILES": "Oc1cc(O)c2c(=O)cc(C3CCOCC3)oc2c1",
    },
]


def main():
    pains_params = FilterCatalog.FilterCatalogParams()
    pains_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    pains_cat = FilterCatalog.FilterCatalog(pains_params)

    brenk_params = FilterCatalog.FilterCatalogParams()
    brenk_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
    brenk_cat = FilterCatalog.FilterCatalog(brenk_params)

    rows = []
    for item in CANDIDATES:
        mol = Chem.MolFromSmiles(item["SMILES"])
        if mol is None:
            raise ValueError(f"Invalid SMILES for {item['Name']}: {item['SMILES']}")
        canon = Chem.MolToSmiles(mol, isomericSmiles=True)
        mw = round(Descriptors.MolWt(mol), 2)
        clogp = round(Crippen.MolLogP(mol), 2)
        tpsa = round(rdMolDescriptors.CalcTPSA(mol), 2)
        hbd = Lipinski.NumHDonors(mol)
        hba = Lipinski.NumHAcceptors(mol)
        fsp3 = round(rdMolDescriptors.CalcFractionCSP3(mol), 3)
        pains = len(pains_cat.GetMatches(mol))
        brenk_matches = sorted({m.GetDescription() for m in brenk_cat.GetMatches(mol)})
        brenk_str = "; ".join(brenk_matches) if brenk_matches else "None"

        rows.append(
            {
                "Name": item["Name"],
                "Parent": item["Parent"],
                "Core_Type": item["Core_Type"],
                "TRP512_Vector": item["TRP512_Vector"],
                "SMILES": canon,
                "InChIKey": Chem.MolToInchiKey(mol),
                "MW": mw,
                "cLogP": clogp,
                "TPSA": tpsa,
                "HBD": hbd,
                "HBA": hba,
                "Fsp3": fsp3,
                "PAINS": pains,
                "Brenk_Alerts": brenk_str,
            }
        )

    df = pd.DataFrame(rows)
    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT_CSV, index=False)
    print(f"Saved {len(df)} analogs to {OUT_CSV}")
    print(df[["Name", "Core_Type", "MW", "cLogP", "TPSA", "HBD", "Fsp3", "PAINS", "Brenk_Alerts"]].to_string(index=False))


if __name__ == "__main__":
    main()
