# /// script
# requires-python = ">=3.10"
# dependencies = ["rdkit>=2023.9", "pandas>=2.0", "numpy>=1.24"]
# ///
import time
from pathlib import Path
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolDescriptors
import screen_bc_2ndgen as sb

WS = Path(__file__).resolve().parent.parent
OUT_DIR = WS / "data/docking/consensus"
OUT_DIR.mkdir(parents=True, exist_ok=True)

SEEDS = [42, 101, 202, 303, 404]
COMPOUNDS = [
    ("BC_Ind_N9",   "O=c1oc2cc3[nH]ncc3cc2c2ccncc12"),
    ("CID_5396150", "Oc1cc(O)c2c(c1)oc(=O)c1ccccc12"),
    ("CID_13698516","CC(C)n1cnc2c(NCc3ccco3)ncnc21"),
    ("Urolithin_A", "O=c1oc2cc(O)ccc2c2ccc(O)cc12"),
]


def main():
    t0 = time.time()
    _, all_coords, all_polar, all_hydro, all_labels, _ = sb.parse_receptor()
    pockets = {
        "CTE": sb.make_pocket([5.86, 10.66, 20.55], all_coords, all_polar, all_hydro, all_labels),
        "ATP": sb.make_pocket([15.58, 0.69, -3.36], all_coords, all_polar, all_hydro, all_labels),
    }

    per_seed = []
    for name, smi in COMPOUNDS:
        mol = Chem.MolFromSmiles(smi)
        rotb = int(rdMolDescriptors.CalcNumRotatableBonds(mol))
        for seed in SEEDS:
            mol_h = Chem.AddHs(mol)
            params = AllChem.ETKDGv3()
            params.randomSeed = seed
            cids = AllChem.EmbedMultipleConfs(mol_h, numConfs=6, params=params)
            AllChem.MMFFOptimizeMoleculeConfs(mol_h, maxIters=200)
            mol_no_h = Chem.RemoveHs(mol_h)
            heavy_idx = [a.GetIdx() for a in mol_h.GetAtoms() if a.GetSymbol() != "H"]
            conf_list = []
            for cid_conf in cids:
                conf = mol_h.GetConformer(cid_conf)
                xyz = np.array([list(conf.GetAtomPosition(i)) for i in heavy_idx])
                conf_list.append(xyz - xyz.mean(axis=0))

            lig_elems = [a.GetSymbol().upper() for a in mol_no_h.GetAtoms()]
            lig_polar = np.array([e in ("N", "O") for e in lig_elems])
            lig_hydro = np.array([e in ("C", "S", "CL", "F") for e in lig_elems])

            cte_dg, _, _, cte_cl, _, cte_hb_res = sb.dock_pocket(conf_list, lig_polar, lig_hydro, rotb, pockets["CTE"])
            atp_dg, _, _, atp_cl, _, _ = sb.dock_pocket(conf_list, lig_polar, lig_hydro, rotb, pockets["ATP"])

            per_seed.append({
                "Name": name,
                "Seed": seed,
                "CTE_Score": round(cte_dg, 3),
                "ATP_Score": round(atp_dg, 3),
                "Delta_Delta_G": round(cte_dg - atp_dg, 3),
                "CTE_Clashes": cte_cl,
                "ATP_Clashes": atp_cl,
                "ARG337_HB": any("ARG337" in r for r in cte_hb_res),
                "GLU551_HB": any("GLU551" in r for r in cte_hb_res),
                "CTE_HB_Res": ",".join(cte_hb_res),
            })

    df = pd.DataFrame(per_seed)
    df.to_csv(OUT_DIR / "consensus_5seed_per_seed.csv", index=False)

    summary_rows = []
    for name, _ in COMPOUNDS:
        sub = df[df["Name"] == name]
        summary_rows.append({
            "Name": name,
            "CTE_Mean": round(sub["CTE_Score"].mean(), 3),
            "CTE_SD": round(sub["CTE_Score"].std(ddof=1), 3),
            "CTE_Min": round(sub["CTE_Score"].min(), 3),
            "CTE_Max": round(sub["CTE_Score"].max(), 3),
            "ATP_Mean": round(sub["ATP_Score"].mean(), 3),
            "ATP_SD": round(sub["ATP_Score"].std(ddof=1), 3),
            "ATP_Min": round(sub["ATP_Score"].min(), 3),
            "ATP_Max": round(sub["ATP_Score"].max(), 3),
            "ddG_Mean": round(sub["Delta_Delta_G"].mean(), 3),
            "ddG_SD": round(sub["Delta_Delta_G"].std(ddof=1), 3),
            "ddG_Min": round(sub["Delta_Delta_G"].min(), 3),
            "ddG_Max": round(sub["Delta_Delta_G"].max(), 3),
            "CTE_Clashes_Mean": round(sub["CTE_Clashes"].mean(), 2),
            "CTE_Clashes_Max": int(sub["CTE_Clashes"].max()),
            "ARG337_HB_Count": f"{int(sub['ARG337_HB'].sum())}/5",
            "GLU551_HB_Count": f"{int(sub['GLU551_HB'].sum())}/5",
        })

    sdf = pd.DataFrame(summary_rows).sort_values("ddG_Mean")
    sdf.to_csv(OUT_DIR / "consensus_5seed_summary.csv", index=False)
    print(f"5-seed consensus docking done in {time.time() - t0:.1f}s")
    print(sdf.to_string(index=False))


if __name__ == "__main__":
    main()
