# /// script
# requires-python = ">=3.10"
# dependencies = ["rdkit>=2023.9", "biopython>=1.81", "scipy>=1.11", "pandas>=2.0", "numpy>=1.24"]
# ///
from pathlib import Path
import numpy as np
import pandas as pd
from Bio.PDB import MMCIFParser
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolDescriptors
from scipy.optimize import minimize
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation


def main():
    ws = Path(__file__).resolve().parent.parent
    out_dir = ws / "data/docking/ser495/cte_poses"
    out_dir.mkdir(parents=True, exist_ok=True)

    s = MMCIFParser(QUIET=True).get_structure("p", str(ws / "data/structures/AF-Q9BXM7-F1-model_v6.cif"))
    ch = s[0]["A"]

    clobe_coords, clobe_labels = [], []
    cte_coords, cte_labels = [], []
    all_coords, all_elems, all_labels = [], [], []

    for r in ch:
        rid = r.id[1]
        for a in r:
            el = a.element.strip().upper()
            if el == "H":
                continue
            c = a.coord
            lbl = f"{r.resname}{rid}.{a.name}"
            all_coords.append(c); all_elems.append(el); all_labels.append(lbl)
            if 260 <= rid <= 489:
                clobe_coords.append(c); clobe_labels.append(lbl)
            elif 490 <= rid <= 581:
                cte_coords.append(c); cte_labels.append(lbl)

    clobe_coords = np.array(clobe_coords)
    cte_coords = np.array(cte_coords)
    all_coords = np.array(all_coords)
    all_polar = np.array([e in ("N", "O") for e in all_elems])
    all_hydro = np.array([e in ("C", "S") for e in all_elems])

    # Find CTE-C-lobe interface midpoint & cavity grid
    d_cc = np.linalg.norm(cte_coords[:, None, :] - clobe_coords[None, :, :], axis=-1)
    iface_cte = cte_coords[np.any(d_cc < 5.0, axis=1)]
    bmin = iface_cte.min(axis=0) - 6.0
    bmax = iface_cte.max(axis=0) + 6.0
    xs = np.arange(bmin[0], bmax[0], 1.5)
    ys = np.arange(bmin[1], bmax[1], 1.5)
    zs = np.arange(bmin[2], bmax[2], 1.5)
    grid = np.array(np.meshgrid(xs, ys, zs, indexing="ij")).reshape(3, -1).T

    # Filter grid points: no protein clash (>2.8 A from all atoms), near both C-lobe (<5.5 A) and CTE (<5.5 A)
    d_all = cKDTree(all_coords).query(grid)[0]
    d_cl = cKDTree(clobe_coords).query(grid)[0]
    d_ct = cKDTree(cte_coords).query(grid)[0]
    cav = grid[(d_all > 2.8) & (d_cl < 5.5) & (d_ct < 5.5)]
    print(f"CTE-C-lobe interface cavity grid points: {len(cav)} (approx vol ~ {len(cav)*3.375:.0f} A^3)")

    # Pick densest cavity cluster center (highest neighbor count within 4.0 A)
    d_cav = np.linalg.norm(cav[:, None, :] - cav[None, :, :], axis=-1)
    dens = np.sum(d_cav < 4.0, axis=1)
    best_idx = int(np.argmax(dens))
    ctr = cav[cav_mask := (d_cav[best_idx] < 5.0)].mean(axis=0)
    print(f"CTE Allosteric Latch Pocket Center: {ctr[0]:.2f} {ctr[1]:.2f} {ctr[2]:.2f}")

    # List lining residues within 6.5 A of pocket center
    d_lin = np.linalg.norm(all_coords - ctr, axis=1)
    lin_res = sorted(set(all_labels[i].split(".")[0] for i in np.where(d_lin < 6.5)[0]))
    print("CTE-Latch Pocket Lining Residues (<6.5 A):", ", ".join(lin_res))

    # Restrict receptor arrays to 12 A around CTE latch center for fast scoring
    mask = np.linalg.norm(all_coords - ctr, axis=1) < 12.0
    rec_coords = all_coords[mask]
    rec_polar = all_polar[mask]
    rec_hydro = all_hydro[mask]
    rec_labels = [all_labels[i] for i in np.where(mask)[0]]

    def score_pose(lig_coords, lig_polar, lig_hydro, rotb):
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

    ligands = [
        ("Chrysin", 5281607, "C1=CC=C(C=C1)C2=CC(=O)C3=C(C=C(C=C3O2)O)O"),
        ("Urolithin_B", 5380406, "C1=CC=C2C(=C1)C(=O)OC3=C2C=CC(=C3)O"),
        ("Pterostilbene", 5281727, "COC1=CC(=CC(=C1)OC)/C=C/C2=CC=C(C=C2)O"),
        ("Pinostilbene", 5473050, "COC1=CC(=CC(=C1)/C=C/C2=CC=C(C=C2)O)O"),
        ("Urolithin_B_Me", 682195, "COC1=CC2=C(C=C1)C3=CC=CC=C3C(=O)O2"),
        ("Urolithin_A", 5488186, "C1=CC2=C(C=C1O)C(=O)OC3=C2C=CC(=C3)O"),
        ("Kinetin", 3830, "C1=COC(=C1)CNC2=NC=NC3=C2NC=N3"),
    ]

    rows = []
    for name, cid, smi in ligands:
        mol = Chem.MolFromSmiles(smi)
        rotb = rdMolDescriptors.CalcNumRotatableBonds(mol)
        mol_h = Chem.AddHs(mol)
        cids = AllChem.EmbedMultipleConfs(mol_h, numConfs=10, params=AllChem.ETKDGv3())
        AllChem.MMFFOptimizeMoleculeConfs(mol_h, maxIters=200)
        mol_no_h = Chem.RemoveHs(mol_h)
        heavy_idx = [a.GetIdx() for a in mol_h.GetAtoms() if a.GetSymbol() != "H"]
        lig_polar = np.array([mol_no_h.GetAtomWithIdx(i).GetSymbol() in ("N", "O") for i in range(mol_no_h.GetNumAtoms())])
        lig_hydro = np.array([mol_no_h.GetAtomWithIdx(i).GetSymbol() in ("C", "S") for i in range(mol_no_h.GetNumAtoms())])

        best_res = (999.0, 0, 0, 99, None)
        for conf_id in cids:
            conf = mol_h.GetConformer(conf_id)
            base_xyz = np.array([list(conf.GetAtomPosition(i)) for i in heavy_idx])
            base_xyz -= base_xyz.mean(axis=0)
            for seed in ([0,0,0], [1.57,0,0], [0,1.57,0]):
                x0 = np.array([ctr[0], ctr[1], ctr[2], *seed])
                res = minimize(lambda x: score_pose(base_xyz @ Rotation.from_euler("xyz", x[3:6]).as_matrix().T + x[0:3], lig_polar, lig_hydro, rotb)[0],
                               x0, method="Powell", options={"maxiter": 160, "ftol": 1e-2})
                xyz = base_xyz @ Rotation.from_euler("xyz", res.x[3:6]).as_matrix().T + res.x[0:3]
                dg, nhb, nhy, ncl = score_pose(xyz, lig_polar, lig_hydro, rotb)
                if dg < best_res[0]:
                    best_res = (dg, nhb, nhy, ncl, xyz)

        dg, nhb, nhy, ncl, best_xyz = best_res
        dists = np.linalg.norm(best_xyz[:, None, :] - rec_coords[None, :, :], axis=-1)
        hb_res = sorted(set(rec_labels[j].split(".")[0] for i in range(len(best_xyz)) for j in range(len(rec_coords)) if lig_polar[i] and rec_polar[j] and 2.45 <= dists[i, j] <= 3.55))
        lines = [f"HETATM{i+1:5d} {mol_no_h.GetAtomWithIdx(i).GetSymbol()+str(i+1):<4s} CTE L   1    {best_xyz[i,0]:8.3f}{best_xyz[i,1]:8.3f}{best_xyz[i,2]:8.3f}  1.00  0.00          {mol_no_h.GetAtomWithIdx(i).GetSymbol():>2s}" for i in range(len(best_xyz))]
        (out_dir / f"{name}_cte.pdb").write_text("\n".join(lines) + "\nEND\n", encoding="utf-8")
        rows.append({"compound_id": name, "CID": cid, "CTE_Score_kcal": round(dg, 2), "HBonds": nhb, "Hydrophobic": nhy, "Clashes": ncl, "HBond_Residues": ";".join(hb_res[:6])})

    df = pd.DataFrame(rows).sort_values("CTE_Score_kcal")
    df.to_csv(ws / "data/docking/ser495/cte_latch_scores.csv", index=False)
    print("\n" + df.to_string(index=False))


if __name__ == "__main__":
    main()
