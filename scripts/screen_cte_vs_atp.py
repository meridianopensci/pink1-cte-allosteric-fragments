# /// script
# requires-python = ">=3.10"
# dependencies = ["rdkit>=2023.9", "biopython>=1.81", "scipy>=1.11", "pandas>=2.0", "numpy>=1.24"]
# ///
import json, re
from pathlib import Path
import numpy as np
import pandas as pd
from Bio.PDB import MMCIFParser
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, Crippen, rdMolDescriptors
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation


def main():
    ws = Path(__file__).resolve().parent.parent
    pose_dir = ws / "data/docking/cte_screen/poses"
    pose_dir.mkdir(parents=True, exist_ok=True)

    # 1. Load 17 ADME-filtered compounds
    df_adme = pd.read_csv(ws / "data/docking/adme/screened_analogs.csv")
    df_pass = df_adme[df_adme["Pass_ALL"] == True].copy()
    compounds = []
    for _, r in df_pass.iterrows():
        compounds.append((str(r["Title"]), int(r["CID"]), str(r["SMILES"]), "ADME_Library"))

    # 2. Load 4 natural triterpenoids / alkaloids
    for fp in sorted((ws / "data/docking/cte_screen").glob("nat_*.json")):
        d = json.loads(fp.read_text(encoding="utf-8"))
        for p in d.get("PropertyTable", {}).get("Properties", []):
            smi = p.get("CanonicalSMILES") or p.get("ConnectivitySMILES") or p.get("SMILES")
            if smi:
                compounds.append((str(p.get("Title", fp.stem)), int(p["CID"]), smi, "Triterpenoid_Alkaloid"))

    print(f"Total compounds to screen: {len(compounds)}")

    # 3. Parse PINK1 receptor
    struct = MMCIFParser(QUIET=True).get_structure("pink1", str(ws / "data/structures/AF-Q9BXM7-F1-model_v6.cif"))
    ch = struct[0]["A"]
    all_coords, all_elems, all_labels = [], [], []
    for res in ch:
        rid = res.id[1]
        for a in res:
            el = a.element.strip().upper()
            if el == "H":
                continue
            all_coords.append(a.coord)
            all_elems.append(el)
            all_labels.append(f"{res.resname}{rid}.{a.name}")
    all_coords = np.array(all_coords)
    all_polar = np.array([e in ("N", "O") for e in all_elems])
    all_hydro = np.array([e in ("C", "S", "Cl", "CL", "F") for e in all_elems])

    # TRP512 indole ring centroid & ARG337 CZ for pi-stacking / cation-pi check
    trp512_atoms = [ch[512][n].coord for n in ("CG","CD1","CD2","NE1","CE2","CE3","CZ2","CZ3","CH2") if n in ch[512]]
    trp512_ctr = np.mean(trp512_atoms, axis=0)
    arg337_cz = ch[337]["CZ"].coord

    def make_pocket(center, rmin=1, rmax=581):
        mask = np.linalg.norm(all_coords - center, axis=1) < 12.5
        return (
            np.array(center),
            all_coords[mask],
            all_polar[mask],
            all_hydro[mask],
            [all_labels[i] for i in np.where(mask)[0]],
        )

    pockets = {
        "CTE": make_pocket([5.86, 10.66, 20.55]),
        "ATP": make_pocket([15.58, 0.69, -3.36]),
    }

    def score_pose(lig_coords, lig_polar, lig_hydro, rotb, ctr, rec_coords, rec_polar, rec_hydro):
        dists = np.linalg.norm(lig_coords[:, None, :] - rec_coords[None, :, :], axis=-1)
        clashes = np.maximum(0.0, 2.35 - dists)
        clash_pen = float(np.sum(clashes ** 2) * 8.0)
        hb_mask = (lig_polar[:, None] & rec_polar[None, :]) & (dists >= 2.45) & (dists <= 3.55)
        n_hb = int(np.sum(np.any(hb_mask, axis=1)))
        hy_mask = (lig_hydro[:, None] & rec_hydro[None, :]) & (dists >= 3.2) & (dists <= 4.4)
        n_hy = int(np.sum(hy_mask))
        com_dist = float(np.linalg.norm(lig_coords.mean(axis=0) - ctr))
        com_pen = max(0.0, com_dist - 3.5) * 0.5
        return -0.70 * n_hb - 0.045 * n_hy + 0.30 * rotb + clash_pen + com_pen, n_hb, n_hy, int(np.sum(dists < 2.35))

    def dock_pocket(mol_no_h, conf_list, lig_polar, lig_hydro, rotb, pkt):
        ctr, rec_coords, rec_polar, rec_hydro, rec_labels = pkt
        best = (999.0, 0, 0, 99, None)
        for base_xyz in conf_list:
            for seed in ([0, 0, 0], [1.57, 0, 0], [0, 1.57, 0], [0, 0, 1.57]):
                x0 = np.array([ctr[0], ctr[1], ctr[2], *seed])
                res = minimize(
                    lambda x: score_pose(base_xyz @ Rotation.from_euler("xyz", x[3:6]).as_matrix().T + x[0:3],
                                         lig_polar, lig_hydro, rotb, ctr, rec_coords, rec_polar, rec_hydro)[0],
                    x0, method="Powell", options={"maxiter": 140, "ftol": 1e-2}
                )
                xyz = base_xyz @ Rotation.from_euler("xyz", res.x[3:6]).as_matrix().T + res.x[0:3]
                dg, nhb, nhy, ncl = score_pose(xyz, lig_polar, lig_hydro, rotb, ctr, rec_coords, rec_polar, rec_hydro)
                if dg < best[0]:
                    best = (dg, nhb, nhy, ncl, xyz)
        dg, nhb, nhy, ncl, best_xyz = best
        dists = np.linalg.norm(best_xyz[:, None, :] - rec_coords[None, :, :], axis=-1)
        hb_res = sorted(set(rec_labels[j].split(".")[0] for i in range(len(best_xyz)) for j in range(len(rec_coords))
                            if lig_polar[i] and rec_polar[j] and 2.45 <= dists[i, j] <= 3.55))
        return dg, nhb, nhy, ncl, best_xyz, hb_res

    rows = []
    for name, cid, smi, group in compounds:
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        mw = Descriptors.MolWt(mol)
        clogp = Crippen.MolLogP(mol)
        tpsa = rdMolDescriptors.CalcTPSA(mol)
        rotb = rdMolDescriptors.CalcNumRotatableBonds(mol)

        mol_h = Chem.AddHs(mol)
        cids = AllChem.EmbedMultipleConfs(mol_h, numConfs=8, params=AllChem.ETKDGv3())
        AllChem.MMFFOptimizeMoleculeConfs(mol_h, maxIters=200)
        mol_no_h = Chem.RemoveHs(mol_h)
        heavy_idx = [a.GetIdx() for a in mol_h.GetAtoms() if a.GetSymbol() != "H"]
        conf_list = []
        for cid_conf in cids:
            conf = mol_h.GetConformer(cid_conf)
            xyz = np.array([list(conf.GetAtomPosition(i)) for i in heavy_idx])
            conf_list.append(xyz - xyz.mean(axis=0))

        lig_polar = np.array([mol_no_h.GetAtomWithIdx(i).GetSymbol() in ("N", "O") for i in range(mol_no_h.GetNumAtoms())])
        lig_hydro = np.array([mol_no_h.GetAtomWithIdx(i).GetSymbol() in ("C", "S", "Cl", "F") for i in range(mol_no_h.GetNumAtoms())])

        cte_dg, cte_hb, cte_hy, cte_cl, cte_xyz, cte_hbres = dock_pocket(mol_no_h, conf_list, lig_polar, lig_hydro, rotb, pockets["CTE"])
        atp_dg, atp_hb, atp_hy, atp_cl, atp_xyz, atp_hbres = dock_pocket(mol_no_h, conf_list, lig_polar, lig_hydro, rotb, pockets["ATP"])

        # Check TRP512 pi-stacking & ARG337 cation-pi / H-bond
        ri = mol_no_h.GetRingInfo()
        arom_rings = [r for r in ri.AtomRings() if all(mol_no_h.GetAtomWithIdx(idx).GetIsAromatic() for idx in r)]
        min_trp512 = 99.9
        min_arg337_pi = 99.9
        for ring in arom_rings:
            r_ctr = cte_xyz[list(ring)].mean(axis=0)
            min_trp512 = min(min_trp512, float(np.linalg.norm(r_ctr - trp512_ctr)))
            min_arg337_pi = min(min_arg337_pi, float(np.linalg.norm(r_ctr - arg337_cz)))
        if min_trp512 == 99.9:
            min_trp512 = float(np.linalg.norm(cte_xyz - trp512_ctr, axis=1).min())
            min_arg337_pi = float(np.linalg.norm(cte_xyz - arg337_cz, axis=1).min())

        safe = re.sub(r"[^A-Za-z0-9_]", "_", name)[:24] + f"_{cid}"
        for tag, xyz in [("cte", cte_xyz), ("atp", atp_xyz)]:
            lines = [f"HETATM{i+1:5d} {mol_no_h.GetAtomWithIdx(i).GetSymbol()+str(i+1):<4s} LIG L   1    {xyz[i,0]:8.3f}{xyz[i,1]:8.3f}{xyz[i,2]:8.3f}  1.00  0.00          {mol_no_h.GetAtomWithIdx(i).GetSymbol():>2s}" for i in range(len(xyz))]
            (pose_dir / f"{safe}_{tag}.pdb").write_text("\n".join(lines) + "\nEND\n", encoding="utf-8")

        rows.append({
            "Title": name, "CID": cid, "Group": group, "PoseFile": safe,
            "MW": round(mw, 2), "cLogP": round(clogp, 2), "TPSA": round(tpsa, 2),
            "CTE_Score": round(cte_dg, 2), "CTE_Clashes": cte_cl, "CTE_HB": cte_hb, "CTE_HyPhob": cte_hy,
            "ATP_Score": round(atp_dg, 2), "ATP_Clashes": atp_cl,
            "Selectivity_dG": round(cte_dg - atp_dg, 2),
            "TRP512_RingDist": round(min_trp512, 2), "ARG337_RingDist": round(min_arg337_pi, 2),
            "CTE_HB_Residues": ";".join(cte_hbres[:6]),
        })

    df_out = pd.DataFrame(rows).sort_values(["Selectivity_dG", "CTE_Score"])
    df_out.to_csv(ws / "data/docking/cte_screen/cte_vs_atp_screen.csv", index=False)
    cols = ["Title", "CID", "Group", "CTE_Score", "CTE_Clashes", "ATP_Score", "Selectivity_dG", "TRP512_RingDist", "ARG337_RingDist", "CTE_HB_Residues"]
    print(df_out[cols].to_string(index=False))


if __name__ == "__main__":
    main()
