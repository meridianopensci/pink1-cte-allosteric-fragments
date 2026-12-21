# /// script
# requires-python = ">=3.10"
# dependencies = ["rdkit>=2023.9", "biopython>=1.81", "scipy>=1.11", "pandas>=2.0", "numpy>=1.24"]
# ///
import io
import time
from pathlib import Path
import numpy as np
import pandas as pd
from Bio.PDB import PDBIO
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, Crippen, rdMolDescriptors, Lipinski
from scipy.linalg import eigh
from scipy.spatial.distance import cdist
import screen_bc_2ndgen as sb

WS = Path(__file__).resolve().parent.parent
OUT_DIR = WS / "data/docking/isosteres_rescue"
POSE_DIR = OUT_DIR / "poses"
POSE_DIR.mkdir(parents=True, exist_ok=True)

SEEDS = [42, 101, 202, 303, 404]
ISOSTERES = [
    ("BC_Ind_N9_C3F", "Fc1n[nH]c2cc3c(cc12)c1ccncc1c(=O)o3"),
    ("BC_Bzt_N9",     "O=c1oc2cc3[nH]nnc3cc2c2ccncc12"),
    ("BC_ImPy_N9",    "O=c1oc2cc3nccn3cc2c2ccncc12"),
]


def load_lig_xyz(pdb_path):
    coords = []
    with open(pdb_path, "r", encoding="utf-8") as f:
        for line in f:
            if line.startswith(("ATOM", "HETATM")) and not line[76:78].strip().startswith("H"):
                coords.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return np.array(coords, dtype=float)


def run_nma_weighted(coords, n_prot, resnums, mut_res=None, gamma_mut=0.25):
    """GNM (Rc=10) & ANM (Rc=15) with local spring attenuation gamma_mut on edges incident to mut_res."""
    n = len(coords)
    mut_idx = int(np.where(resnums == mut_res)[0][0]) if mut_res is not None else None

    # Pairwise spring constants
    gamma_mat = np.ones((n, n), dtype=float)
    if mut_idx is not None:
        gamma_mat[mut_idx, :] = gamma_mut
        gamma_mat[:, mut_idx] = gamma_mut

    # GNM
    dists = cdist(coords, coords)
    adj = ((dists <= 10.0) & (dists > 0)).astype(float) * gamma_mat
    kmat = -adj
    np.fill_diagonal(kmat, -kmat.sum(axis=1))
    ge, gv = eigh(kmat)
    ge, gv = ge[1:], gv[:, 1:]
    g_msf10 = np.sum((gv[:n_prot, :10] ** 2) / ge[:10][None, :], axis=1)

    # ANM
    diff = coords[:, None, :] - coords[None, :, :]
    dist2 = np.sum(diff ** 2, axis=-1)
    hess = np.zeros((3 * n, 3 * n), dtype=float)
    ii, jj = np.where(np.triu((dist2 <= 225.0) & (dist2 > 0), k=1))
    for i, j in zip(ii, jj):
        r = diff[i, j]
        blk = -gamma_mat[i, j] * np.outer(r, r) / dist2[i, j]
        hess[3*i:3*i+3, 3*j:3*j+3] = blk
        hess[3*j:3*j+3, 3*i:3*i+3] = blk
    for i in range(n):
        hess[3*i:3*i+3, 3*i:3*i+3] = -np.sum(hess[3*i:3*i+3, :].reshape(3, n, 3), axis=1)
    ae, av = eigh(hess)
    ae, av = ae[6:], av[:, 6:]
    u20 = av[:3*n_prot, :20]
    w20 = 1.0 / ae[:20]
    a_msf20 = np.sum(np.sum((u20 ** 2) * w20[None, :], axis=1).reshape(n_prot, 3), axis=1)
    return g_msf10, a_msf20


def main():
    t0 = time.time()
    struct, all_coords, all_polar, all_hydro, all_labels, _ = sb.parse_receptor()
    pockets = {
        "CTE": sb.make_pocket([5.86, 10.66, 20.55], all_coords, all_polar, all_hydro, all_labels),
        "ATP": sb.make_pocket([15.58, 0.69, -3.36], all_coords, all_polar, all_hydro, all_labels),
    }

    per_seed = []
    best_poses = {}
    adme_map = {}

    for name, smi in ISOSTERES:
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            raise ValueError(f"Bad SMILES: {name} {smi}")
        adme_map[name] = {
            "MW": round(Descriptors.MolWt(mol), 2),
            "cLogP": round(Crippen.MolLogP(mol), 2),
            "TPSA": round(rdMolDescriptors.CalcTPSA(mol), 2),
            "HBD": int(Lipinski.NumHDonors(mol)),
            "HBA": int(Lipinski.NumHAcceptors(mol)),
        }
        rotb = int(rdMolDescriptors.CalcNumRotatableBonds(mol))
        best_cte = (999.0, None)

        for seed in SEEDS:
            mol_h = Chem.AddHs(mol)
            params = AllChem.ETKDGv3()
            params.randomSeed = seed
            cids = AllChem.EmbedMultipleConfs(mol_h, numConfs=4, params=params)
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

            cte_dg, _, _, cte_cl, cte_xyz, cte_hb_res = sb.dock_pocket(conf_list, lig_polar, lig_hydro, rotb, pockets["CTE"])
            atp_dg, _, _, atp_cl, _, _ = sb.dock_pocket(conf_list, lig_polar, lig_hydro, rotb, pockets["ATP"])

            if cte_dg < best_cte[0]:
                best_cte = (cte_dg, (mol_no_h, cte_xyz))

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

        pfile = POSE_DIR / f"{name}_best_cte.pdb"
        sb.write_ligand_pdb(best_cte[1][0], best_cte[1][1], pfile)
        best_poses[name] = str(pfile)

    df = pd.DataFrame(per_seed)
    df.to_csv(OUT_DIR / "isosteres_5seed_per_seed.csv", index=False)

    summary_rows = []
    for name, _ in ISOSTERES:
        sub = df[df["Name"] == name]
        row = {
            "Name": name,
            **adme_map[name],
            "CTE_Mean": round(sub["CTE_Score"].mean(), 3),
            "CTE_SD": round(sub["CTE_Score"].std(ddof=1), 3),
            "ATP_Mean": round(sub["ATP_Score"].mean(), 3),
            "ATP_SD": round(sub["ATP_Score"].std(ddof=1), 3),
            "ddG_Mean": round(sub["Delta_Delta_G"].mean(), 3),
            "ddG_SD": round(sub["Delta_Delta_G"].std(ddof=1), 3),
            "ddG_Min": round(sub["Delta_Delta_G"].min(), 3),
            "ddG_Max": round(sub["Delta_Delta_G"].max(), 3),
            "CTE_Clashes_Mean": round(sub["CTE_Clashes"].mean(), 2),
            "CTE_Clashes_Max": int(sub["CTE_Clashes"].max()),
            "ARG337_HB_Count": f"{int(sub['ARG337_HB'].sum())}/5",
            "GLU551_HB_Count": f"{int(sub['GLU551_HB'].sum())}/5",
        }
        summary_rows.append(row)

    sdf = pd.DataFrame(summary_rows).sort_values("ddG_Mean")
    sdf.to_csv(OUT_DIR / "isosteres_5seed_summary.csv", index=False)
    print(f"=== 5-Seed Isostere Docking ({time.time()-t0:.1f}s) ===")
    print(sdf[["Name", "CTE_Mean", "CTE_SD", "ATP_Mean", "ATP_SD", "ddG_Mean", "ddG_SD", "CTE_Clashes_Mean", "ARG337_HB_Count", "GLU551_HB_Count", "TPSA"]].to_string(index=False))

    # MMFF94s Relaxation on all 3 isosteres
    smi_map = dict(ISOSTERES)
    rel_rows = []
    for name, _ in ISOSTERES:
        mol_pdb = Chem.MolFromPDBFile(best_poses[name], removeHs=False, sanitize=False)
        mol = AllChem.AssignBondOrdersFromTemplate(Chem.MolFromSmiles(smi_map[name]), mol_pdb)
        Chem.SanitizeMol(mol)
        lig_mol = Chem.AddHs(mol, addCoords=True)
        conf_l = lig_mol.GetConformer()
        lig_coords = np.array([[conf_l.GetAtomPosition(i).x, conf_l.GetAtomPosition(i).y, conf_l.GetAtomPosition(i).z] for i in range(lig_mol.GetNumAtoms())])
        pocket_res = set()
        for res in struct[0]["A"].get_residues():
            for atom in res.get_atoms():
                if np.min(np.linalg.norm(lig_coords - atom.get_coord(), axis=1)) <= 6.0:
                    pocket_res.add(res.id[1])
                    break
        for r in (337, 375, 377, 512, 551):
            pocket_res.add(r)
        pdb_io = PDBIO()
        pdb_io.set_structure(struct)
        buf = io.StringIO()
        pdb_io.save(buf, sb.PocketSelect(sorted(pocket_res)))
        prot_mol = Chem.AddHs(Chem.MolFromPDBBlock(buf.getvalue(), removeHs=False, sanitize=True), addCoords=True)
        prot_info = [
            (a.GetPDBResidueInfo().GetResidueNumber(), a.GetPDBResidueInfo().GetResidueName().strip(),
             a.GetPDBResidueInfo().GetName().strip(), a.GetSymbol())
            if a.GetPDBResidueInfo() else (-1, "UNK", a.GetSymbol(), a.GetSymbol())
            for a in prot_mol.GetAtoms()
        ]

        def measure(pm, lm):
            cp, cl = pm.GetConformer(), lm.GetConformer()
            ph = [(rn, an, el, np.array([cp.GetAtomPosition(i).x, cp.GetAtomPosition(i).y, cp.GetAtomPosition(i).z]))
                  for i, (rn, _, an, el) in enumerate(prot_info) if not el.startswith("H")]
            lh = [(a.GetSymbol(), np.array([cl.GetAtomPosition(a.GetIdx()).x, cl.GetAtomPosition(a.GetIdx()).y, cl.GetAtomPosition(a.GetIdx()).z]))
                  for a in lm.GetAtoms() if a.GetSymbol() != "H"]
            clashes = sum(1 for _, _, _, pc in ph for _, lc in lh if np.linalg.norm(pc - lc) < 2.2)
            arg_pts = [pc for rn, an, _, pc in ph if rn == 337 and an in ("NH1", "NH2", "NE", "CZ")]
            glu_pts = [pc for rn, an, _, pc in ph if rn == 551 and an in ("OE1", "OE2")]
            cys_sg = [pc for rn, an, _, pc in ph if rn == 377 and an == "SG"]
            l_pol = [lc for sym, lc in lh if sym in ("N", "O")]
            return {
                "clashes_lt_2.2A": int(clashes),
                "arg337_polar_min_A": round(min(float(np.linalg.norm(pc - lc)) for pc in arg_pts for lc in l_pol), 3),
                "glu551_polar_min_A": round(min(float(np.linalg.norm(pc - lc)) for pc in glu_pts for lc in l_pol), 3),
                "cys377_sg_to_ligC_min_A": round(min(float(np.linalg.norm(cys_sg[0] - lc)) for sym, lc in lh if sym == "C"), 3),
            }

        before = measure(prot_mol, lig_mol)
        combo = Chem.CombineMols(prot_mol, lig_mol)
        n_prot = prot_mol.GetNumAtoms()
        props = AllChem.MMFFGetMoleculeProperties(combo, mmffVariant="MMFF94s")
        if props is None:
            raise RuntimeError(f"MMFF94s parameterization failed for {name}")
        ff = AllChem.MMFFGetMoleculeForceField(combo, props, nonBondedThresh=10.0)
        for idx in range(n_prot):
            if prot_info[idx][2] in ("N", "CA", "C", "O"):
                ff.MMFFAddPositionConstraint(idx, 0.0, 1000.0)
        ff.Minimize(maxIts=500, forceTol=1e-3, energyTol=1e-4)
        cc, cp, cl = combo.GetConformer(), prot_mol.GetConformer(), lig_mol.GetConformer()
        for i in range(n_prot):
            cp.SetAtomPosition(i, cc.GetAtomPosition(i))
        for j in range(lig_mol.GetNumAtoms()):
            cl.SetAtomPosition(j, cc.GetAtomPosition(n_prot + j))
        after = measure(prot_mol, lig_mol)
        l_after = np.array([[cl.GetAtomPosition(i).x, cl.GetAtomPosition(i).y, cl.GetAtomPosition(i).z]
                            for i in range(lig_mol.GetNumAtoms()) if lig_mol.GetAtomWithIdx(i).GetSymbol() != "H"])
        l_before = np.array([lig_coords[i] for i in range(lig_mol.GetNumAtoms()) if lig_mol.GetAtomWithIdx(i).GetSymbol() != "H"])
        rmsd = round(float(np.sqrt(np.mean(np.sum((l_after - l_before) ** 2, axis=1)))), 3)
        rel_rows.append({"Name": name, "lig_rmsd_A": rmsd, **{f"before_{k}": v for k, v in before.items()}, **{f"after_{k}": v for k, v in after.items()}})

    rdf = pd.DataFrame(rel_rows)
    rdf.to_csv(OUT_DIR / "isosteres_relaxation.csv", index=False)
    print("\n=== MMFF94s Relaxation ===")
    print(rdf[["Name", "lig_rmsd_A", "before_clashes_lt_2.2A", "after_clashes_lt_2.2A", "after_arg337_polar_min_A", "after_glu551_polar_min_A", "after_cys377_sg_to_ligC_min_A"]].to_string(index=False))

    # Part 2: Mutant Rescue NMA (WT vs L539F and R492Q, trimmed 115-581)
    best_iso = sdf.iloc[0]["Name"]
    ca_coords, resnums = [], []
    for res in struct[0]["A"].get_residues():
        if res.id[1] >= 115 and "CA" in res:
            ca_coords.append(res["CA"].get_coord())
            resnums.append(res.id[1])
    ca_coords = np.array(ca_coords, dtype=float)
    resnums = np.array(resnums, dtype=int)
    n_prot = len(ca_coords)
    cte_mask = (resnums >= 512) & (resnums <= 581)

    lig_poses = {
        "Apo": None,
        "CID_5396150": load_lig_xyz(WS / "data/docking/cte_screen/poses/1_3_dihydroxy_6H_benzo_c_5396150_cte.pdb"),
        "BC_Ind_N9": load_lig_xyz(WS / "data/structures/poses/BC_Ind_N9_cte.pdb"),
        best_iso: load_lig_xyz(best_poses[best_iso]),
    }

    # First compute WT_Apo baseline
    wt_g, wt_a = run_nma_weighted(ca_coords, n_prot, resnums, mut_res=None)
    wt_cte_gnm, wt_cte_anm = float(np.mean(wt_g[cte_mask])), float(np.mean(wt_a[cte_mask]))

    rescue_rows = [{
        "Background": "WT", "Ligand": "Apo", "cte_gnm10_msf": round(wt_cte_gnm, 6),
        "cte_anm20_msf": round(wt_cte_anm, 6), "anm_vs_wt_pct": 0.0, "anm_rescue_pct": np.nan,
    }]

    for bg, mres in [("Leu539Phe", 539), ("Arg492Gln", 492)]:
        mut_g_apo, mut_a_apo = run_nma_weighted(ca_coords, n_prot, resnums, mut_res=mres, gamma_mut=0.25)
        apo_cte_g, apo_cte_a = float(np.mean(mut_g_apo[cte_mask])), float(np.mean(mut_a_apo[cte_mask]))
        excess_a = apo_cte_a - wt_cte_anm
        for lname, lxyz in lig_poses.items():
            coords = ca_coords if lxyz is None else np.vstack([ca_coords, lxyz])
            gm, am = run_nma_weighted(coords, n_prot, resnums, mut_res=mres, gamma_mut=0.25)
            cg, ca = float(np.mean(gm[cte_mask])), float(np.mean(am[cte_mask]))
            rescue = np.nan if lname == "Apo" else round(100.0 * (apo_cte_a - ca) / excess_a, 1) if excess_a > 0 else np.nan
            rescue_rows.append({
                "Background": bg,
                "Ligand": lname,
                "cte_gnm10_msf": round(cg, 6),
                "cte_anm20_msf": round(ca, 6),
                "anm_vs_wt_pct": round(100.0 * (ca - wt_cte_anm) / wt_cte_anm, 2),
                "anm_rescue_pct": rescue,
            })

    res_df = pd.DataFrame(rescue_rows)
    res_df.to_csv(OUT_DIR / "mutant_rescue_nma.csv", index=False)
    print(f"\n=== Mutant Rescue NMA (115-581, gamma_mut=0.25, best_iso={best_iso}) ===")
    print(res_df.to_string(index=False))
    print(f"\nTotal elapsed: {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
