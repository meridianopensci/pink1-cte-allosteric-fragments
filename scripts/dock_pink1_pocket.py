# /// script
# requires-python = ">=3.10"
# dependencies = ["rdkit>=2023.9", "biopython>=1.81", "scipy>=1.11", "pandas>=2.0", "numpy>=1.24"]
# ///
import json
from pathlib import Path
import numpy as np
import pandas as pd
from Bio.PDB import MMCIFParser
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, Crippen, rdMolDescriptors, rdFingerprintGenerator
from rdkit import DataStructs
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation


def main():
    ws = Path(__file__).resolve().parent.parent
    out_dir = ws / "data/docking/docking/poses"
    out_dir.mkdir(parents=True, exist_ok=True)

    candidates = [
        ("Kinetin", 3830, "C1=COC(=C1)CNC2=NC=NC3=C2NC=N3", "Kinetin", "Direct PINK1 parent"),
        ("Urolithin_A", 5488186, "C1=CC2=C(C=C1O)C(=O)OC3=C2C=CC(=C3)O", "Urolithin_A", "Mitophagy parent"),
        ("Resveratrol", 445154, "C1=CC(=CC=C1/C=C/C2=CC(=CC(=C2)O)O)O", "Resveratrol", "SIRT1/AMPK parent"),
        ("Urolithin_B", 5380406, "C1=CC=C2C(=C1)C(=O)OC3=C2C=CC(=C3)O", "Urolithin_A", "Gut metabolite"),
        ("Urolithin_B_Me", 682195, "COC1=CC2=C(C=C1)C3=CC=CC=C3C(=O)O2", "Urolithin_A", "O-methylated analog"),
        ("Pterostilbene", 5281727, "COC1=CC(=CC(=C1)OC)/C=C/C2=CC=C(C=C2)O", "Resveratrol", "Dimethylated analog"),
        ("Pinostilbene", 5473050, "COC1=CC(=CC(=C1)/C=C/C2=CC=C(C=C2)O)O", "Resveratrol", "Monomethylated metabolite"),
        ("BAP", 62389, "C1=CC=C(C=C1)CNC2=NC=NC3=C2NC=N3", "Kinetin", "Benzyl purine analog"),
        ("N9Me_Kinetin", 221107, "CN1C=NC2=C1N=CN=C2NCC3=CC=CO3", "Kinetin", "N9-methyl kinetin"),
        ("2Cl_Kinetin", 5037694, "C1=COC(=C1)CNC2=NC(=NC3=C2NC=N3)Cl", "Kinetin", "2-chloro kinetin"),
        ("Chrysin", 5281607, "C1=CC=C(C=C1)C2=CC(=O)C3=C(C=C(C=C3O2)O)O", "Quercetin", "Deoxyflavone (no catechol)"),
        ("Tangeretin", 68077, "COC1=CC=C(C=C1)C2=CC(=O)C3=C(O2)C(=C(C(=C3OC)OC)OC)OC", "Quercetin", "Pentamethoxyflavone"),
        ("Nobiletin", 72344, "COC1=C(C=C(C=C1)C2=CC(=O)C3=C(O2)C(=C(C(=C3OC)OC)OC)OC)OC", "Quercetin", "Hexamethoxyflavone"),
    ]

    parents = {
        "Kinetin": "C1=COC(=C1)CNC2=NC=NC3=C2NC=N3",
        "Urolithin_A": "C1=CC2=C(C=C1O)C(=O)OC3=C2C=CC(=C3)O",
        "Resveratrol": "C1=CC(=CC=C1/C=C/C2=CC(=CC(=C2)O)O)O",
        "Quercetin": "C1=CC(=C(C=C1C2=C(C(=O)C3=C(C=C(C=C3O2)O)O)O)O)O",
    }
    rdkgen = rdFingerprintGenerator.GetRDKitFPGenerator(fpSize=2048)
    mfpgen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    pfps = {k: (rdkgen.GetFingerprint(Chem.MolFromSmiles(v)), mfpgen.GetFingerprint(Chem.MolFromSmiles(v))) for k, v in parents.items()}

    # Parse PINK1 pocket atoms
    struct = MMCIFParser(QUIET=True).get_structure("pink1", str(ws / "data/structures/AF-Q9BXM7-F1-model_v6.cif"))
    ctr = np.array([15.58, 0.69, -3.36])
    rec_coords, rec_elems, rec_labels = [], [], []
    for res in struct[0]["A"]:
        rnum = res.id[1]
        if 156 <= rnum <= 511:
            for atom in res:
                c = atom.get_coord()
                if np.linalg.norm(c - ctr) < 12.0:
                    el = atom.element.strip().upper()
                    if el != "H":
                        rec_coords.append(c)
                        rec_elems.append(el)
                        rec_labels.append(f"{res.resname}{rnum}.{atom.name}")
    rec_coords = np.array(rec_coords)
    rec_polar = np.array([e in ("N", "O") for e in rec_elems])
    rec_hydro = np.array([e in ("C", "S") for e in rec_elems])

    def score_pose(lig_coords, lig_polar, lig_hydro, rotb):
        dists = np.linalg.norm(lig_coords[:, None, :] - rec_coords[None, :, :], axis=-1)
        min_d = dists.min()
        # Steric clash (< 2.35 A)
        clashes = np.maximum(0.0, 2.35 - dists)
        clash_pen = float(np.sum(clashes ** 2) * 8.0)
        # H-bonds (polar-polar 2.5 - 3.5 A)
        hb_mask = (lig_polar[:, None] & rec_polar[None, :]) & (dists >= 2.45) & (dists <= 3.55)
        n_hb = int(np.sum(np.any(hb_mask, axis=1)))  # max 1 per polar ligand atom for realism
        # Hydrophobic / vdW contacts (3.2 - 4.4 A)
        hy_mask = (lig_hydro[:, None] & rec_hydro[None, :]) & (dists >= 3.2) & (dists <= 4.4)
        n_hy = int(np.sum(hy_mask))
        # Pocket centering restraint (keep COM within ~4 A of ATP pocket center)
        com_dist = float(np.linalg.norm(lig_coords.mean(axis=0) - ctr))
        com_pen = max(0.0, com_dist - 3.5) * 0.5
        dg = -0.70 * n_hb - 0.045 * n_hy + 0.30 * rotb + clash_pen + com_pen
        return dg, n_hb, n_hy, int(np.sum(dists < 2.35))

    def write_pdb(mol, coords, path, resname="LIG"):
        lines = []
        for i, atom in enumerate(mol.GetAtoms()):
            x, y, z = coords[i]
            el = atom.GetSymbol()
            aname = f"{el}{i+1}"[:4]
            lines.append(f"HETATM{i+1:5d} {aname:<4s} {resname:3s} L   1    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {el:>2s}")
        lines.append("END")
        Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")

    rows = []
    for name, cid, smi, best_p, note in candidates:
        mol = Chem.MolFromSmiles(smi)
        mw = Descriptors.MolWt(mol)
        clogp = Crippen.MolLogP(mol)
        tpsa = rdMolDescriptors.CalcTPSA(mol)
        hbd = rdMolDescriptors.CalcNumHBD(mol)
        hba = rdMolDescriptors.CalcNumHBA(mol)
        rotb = rdMolDescriptors.CalcNumRotatableBonds(mol)
        sim_rdk = DataStructs.TanimotoSimilarity(rdkgen.GetFingerprint(mol), pfps[best_p][0])
        sim_morg = DataStructs.TanimotoSimilarity(mfpgen.GetFingerprint(mol), pfps[best_p][1])

        mol_h = Chem.AddHs(mol)
        cids = AllChem.EmbedMultipleConfs(mol_h, numConfs=12, params=AllChem.ETKDGv3())
        AllChem.MMFFOptimizeMoleculeConfs(mol_h, maxIters=200)
        mol_no_h = Chem.RemoveHs(mol_h)
        heavy_idx = [a.GetIdx() for a in mol_h.GetAtoms() if a.GetSymbol() != "H"]
        lig_polar = np.array([mol_no_h.GetAtomWithIdx(i).GetSymbol() in ("N", "O") for i in range(mol_no_h.GetNumAtoms())])
        lig_hydro = np.array([mol_no_h.GetAtomWithIdx(i).GetSymbol() in ("C", "S", "Cl", "F") for i in range(mol_no_h.GetNumAtoms())])

        best_res = (999.0, 0, 0, 99, None)
        for conf_id in cids:
            conf = mol_h.GetConformer(conf_id)
            base_xyz = np.array([list(conf.GetAtomPosition(i)) for i in heavy_idx])
            base_xyz -= base_xyz.mean(axis=0)
            for seed_ang in ([0, 0, 0], [1.57, 0, 0], [0, 1.57, 0], [0, 0, 1.57]):
                x0 = np.array([ctr[0], ctr[1], ctr[2], *seed_ang])
                def obj(x):
                    rot = Rotation.from_euler("xyz", x[3:6]).as_matrix()
                    xyz = base_xyz @ rot.T + x[0:3]
                    return score_pose(xyz, lig_polar, lig_hydro, rotb)[0]
                res = minimize(obj, x0, method="Powell", options={"maxiter": 180, "ftol": 1e-2})
                rot = Rotation.from_euler("xyz", res.x[3:6]).as_matrix()
                xyz = base_xyz @ rot.T + res.x[0:3]
                dg, nhb, nhy, ncl = score_pose(xyz, lig_polar, lig_hydro, rotb)
                if dg < best_res[0]:
                    best_res = (dg, nhb, nhy, ncl, xyz)

        dg, nhb, nhy, ncl, best_xyz = best_res
        write_pdb(mol_no_h, best_xyz, out_dir / f"{name}_pose.pdb")
        # Identify contacting residues
        dists = np.linalg.norm(best_xyz[:, None, :] - rec_coords[None, :, :], axis=-1)
        hb_res = sorted(set(rec_labels[j].split(".")[0] for i in range(len(best_xyz)) for j in range(len(rec_coords)) if lig_polar[i] and rec_polar[j] and 2.45 <= dists[i, j] <= 3.55))
        hy_res = sorted(set(rec_labels[j].split(".")[0] for i in range(len(best_xyz)) for j in range(len(rec_coords)) if lig_hydro[i] and rec_hydro[j] and 3.2 <= dists[i, j] <= 4.2))
        rows.append({
            "compound_id": name, "CID": cid, "Best_Parent": best_p, "Note": note,
            "Tanimoto_RDKit": round(sim_rdk, 3), "Tanimoto_Morgan": round(sim_morg, 3),
            "MW": round(mw, 2), "cLogP": round(clogp, 2), "TPSA": round(tpsa, 2),
            "HBD": hbd, "HBA": hba, "RotB": rotb,
            "Pocket_Score_kcal": round(dg, 2), "HBonds": nhb, "Hydrophobic_Contacts": nhy, "Clashes": ncl,
            "HBond_Residues": ";".join(hb_res[:6]), "Hydrophobic_Residues": ";".join(hy_res[:6]),
        })

    df = pd.DataFrame(rows).sort_values("Pocket_Score_kcal")
    df.to_csv(ws / "data/docking/docking/pink1_docking_scores.csv", index=False)
    print(df[["compound_id", "Best_Parent", "Tanimoto_RDKit", "cLogP", "TPSA", "Pocket_Score_kcal", "HBonds", "Hydrophobic_Contacts", "Clashes", "HBond_Residues"]].to_string(index=False))


if __name__ == "__main__":
    main()
