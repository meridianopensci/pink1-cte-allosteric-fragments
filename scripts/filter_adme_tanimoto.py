# /// script
# requires-python = ">=3.10"
# dependencies = ["rdkit>=2023.9", "pandas>=2.0"]
# ///
import glob
import json
from pathlib import Path
import pandas as pd
from rdkit import Chem, DataStructs
from rdkit.Chem import Descriptors, Crippen, rdMolDescriptors, rdFingerprintGenerator


def main():
    ws = Path(__file__).resolve().parent.parent
    parents = {
        "Kinetin": "C1=COC(=C1)CNC2=NC=NC3=C2NC=N3",
        "Urolithin_A": "C1=CC2=C(C=C1O)C(=O)OC3=C2C=CC(=C3)O",
        "Resveratrol": "C1=CC(=CC=C1/C=C/C2=CC(=CC(=C2)O)O)O",
        "Quercetin": "C1=CC(=C(C=C1C2=C(C(=O)C3=C(C=C(C=C3O2)O)O)O)O)O",
        "Fisetin": "C1=CC(=C(C=C1C2=C(C(=O)C3=C(O2)C=C(C=C3)O)O)O)O",
    }

    mfpgen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    rdkgen = rdFingerprintGenerator.GetRDKitFPGenerator(fpSize=2048)
    catechol_pat = Chem.MolFromSmarts("c([OX2H])c([OX2H])")
    phenol_pat = Chem.MolFromSmarts("[OX2H]c")

    parent_fps = {}
    for name, smi in parents.items():
        m = Chem.MolFromSmiles(smi)
        parent_fps[name] = (mfpgen.GetFingerprint(m), rdkgen.GetFingerprint(m))

    records = []
    seen_cid = set()
    adme_dir = ws / "data/docking/adme"
    named_files = sorted(adme_dir.glob("named_*.json"))
    if not named_files:
        raise FileNotFoundError(
            f"Missing named_*.json PubChem analog snapshots in {adme_dir}. "
            "Refusing to overwrite screened_analogs.csv (64 rows) with partial inputs (50 rows)."
        )
    files = [adme_dir / "props_kinetin_sim.json", adme_dir / "props_urolithinA_sim.json"] + named_files

    for fp in files:
        if not fp.exists():
            continue
        data = json.loads(fp.read_text(encoding="utf-8"))
        props = data.get("PropertyTable", {}).get("Properties", [])
        for p in props:
            cid = p.get("CID")
            smi = p.get("CanonicalSMILES") or p.get("ConnectivitySMILES") or p.get("SMILES")
            if not cid or not smi or cid in seen_cid:
                continue
            seen_cid.add(cid)
            mol = Chem.MolFromSmiles(smi)
            if mol is None:
                continue
            mw = Descriptors.MolWt(mol)
            clogp = Crippen.MolLogP(mol)
            tpsa = rdMolDescriptors.CalcTPSA(mol)
            hbd = rdMolDescriptors.CalcNumHBD(mol)
            hba = rdMolDescriptors.CalcNumHBA(mol)
            rotb = rdMolDescriptors.CalcNumRotatableBonds(mol)
            arom = rdMolDescriptors.CalcNumAromaticRings(mol)
            has_catechol = mol.HasSubstructMatch(catechol_pat)
            n_phenol = len(mol.GetSubstructMatches(phenol_pat))

            mfp = mfpgen.GetFingerprint(mol)
            rfp = rdkgen.GetFingerprint(mol)
            best_p, best_morgan, best_rdk = None, 0.0, 0.0
            for pname, (pmfp, prfp) in parent_fps.items():
                sm = DataStructs.TanimotoSimilarity(mfp, pmfp)
                sr = DataStructs.TanimotoSimilarity(rfp, prfp)
                if max(sm, sr) > max(best_morgan, best_rdk):
                    best_p, best_morgan, best_rdk = pname, sm, sr

            lipinski_veber = (mw < 500) and (1.0 <= clogp <= 4.0) and (tpsa < 90.0) and (hbd <= 5) and (hba <= 10) and (rotb <= 10)
            metabolic_ok = (not has_catechol) and (n_phenol <= 2)
            sim_ok = max(best_morgan, best_rdk) >= 0.70

            records.append({
                "CID": cid,
                "Title": p.get("Title", f"CID_{cid}"),
                "Source": "Named" if fp.name.startswith("named_") else fp.stem,
                "SMILES": Chem.MolToSmiles(mol, isomericSmiles=True),
                "Best_Parent": best_p,
                "Tanimoto_Morgan": round(best_morgan, 3),
                "Tanimoto_RDKit": round(best_rdk, 3),
                "MW": round(mw, 2),
                "cLogP": round(clogp, 2),
                "TPSA": round(tpsa, 2),
                "HBD": hbd,
                "HBA": hba,
                "RotB": rotb,
                "AromRings": arom,
                "HasCatechol": has_catechol,
                "PhenolicOH": n_phenol,
                "Pass_ADME": lipinski_veber,
                "Pass_Metabolic": metabolic_ok,
                "Pass_Sim70": sim_ok,
                "Pass_ALL": lipinski_veber and metabolic_ok and sim_ok,
            })

    df = pd.DataFrame(records).sort_values(["Pass_ALL", "Pass_ADME", "Tanimoto_RDKit"], ascending=[False, False, False])
    out_csv = ws / "data/docking/adme/screened_analogs.csv"
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_csv, index=False)
    print(f"Total unique compounds: {len(df)}")
    print(f"Pass ALL (Sim>=0.70 + ADME + Metabolic): {df['Pass_ALL'].sum()}")
    print("\nTop 20 Passing/Near-Passing Candidates:")
    cols = ["CID", "Title", "Best_Parent", "Tanimoto_Morgan", "Tanimoto_RDKit", "MW", "cLogP", "TPSA", "HasCatechol", "PhenolicOH", "Pass_ALL"]
    print(df.head(20)[cols].to_string(index=False))


if __name__ == "__main__":
    main()
