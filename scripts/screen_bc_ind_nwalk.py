# /// script
# requires-python = ">=3.10"
# dependencies = ["rdkit>=2023.9", "biopython>=1.81", "pandas>=2.0", "numpy>=1.24"]
# ///
import io
import time
from pathlib import Path
import numpy as np
import pandas as pd
from Bio.PDB import PDBIO
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, Crippen, rdMolDescriptors, Lipinski
import screen_bc_2ndgen as sb

WS = Path(__file__).resolve().parent.parent
OUT_DIR = WS / "data/docking/bc_nwalk"
POSE_DIR = OUT_DIR / "poses"
POSE_DIR.mkdir(parents=True, exist_ok=True)

NWALK = [
    ("BC_Ind_03_Base", "O=c1oc2cc3[nH]ncc3cc2c2ccccc12"),
    ("BC_Ind_N7",      "O=c1oc2cc3[nH]ncc3cc2c2ncccc12"),
    ("BC_Ind_N8",      "O=c1oc2cc3[nH]ncc3cc2c2cnccc12"),
    ("BC_Ind_N9",      "O=c1oc2cc3[nH]ncc3cc2c2ccncc12"),
    ("BC_Ind_N10",     "O=c1oc2cc3[nH]ncc3cc2c2cccnc12"),
    ("BC_Ind_Pyr",     "O=c1oc2cc3[nH]ncc3cc2c2ncncc12"),
]


def main():
    t_start = time.time()
    struct, all_coords, all_polar, all_hydro, all_labels, _ = sb.parse_receptor()
    pockets = {
        "CTE": sb.make_pocket([5.86, 10.66, 20.55], all_coords, all_polar, all_hydro, all_labels),
        "ATP": sb.make_pocket([15.58, 0.69, -3.36], all_coords, all_polar, all_hydro, all_labels),
    }

    rows = []
    pose_paths = {}
    for name, smi in NWALK:
        mol = Chem.MolFromSmiles(smi)
        mw = round(Descriptors.MolWt(mol), 2)
        clogp = round(Crippen.MolLogP(mol), 2)
        tpsa = round(rdMolDescriptors.CalcTPSA(mol), 2)
        hbd = int(Lipinski.NumHDonors(mol))
        hba = int(Lipinski.NumHAcceptors(mol))
        rotb = int(rdMolDescriptors.CalcNumRotatableBonds(mol))

        mol_h = Chem.AddHs(mol)
        cids = AllChem.EmbedMultipleConfs(mol_h, numConfs=6, params=AllChem.ETKDGv3())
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

        pose_file = POSE_DIR / f"{name}_cte.pdb"
        sb.write_ligand_pdb(mol_no_h, cte_xyz, pose_file)
        pose_paths[name] = str(pose_file)

        rows.append({
            "Name": name,
            "SMILES": smi,
            "MW": mw,
            "cLogP": clogp,
            "TPSA": tpsa,
            "HBD": hbd,
            "HBA": hba,
            "CTE_Score": round(cte_dg, 3),
            "ATP_Score": round(atp_dg, 3),
            "Delta_Delta_G": round(cte_dg - atp_dg, 3),
            "CTE_Clashes": cte_cl,
            "ATP_Clashes": atp_cl,
            "CTE_HB_Res": ",".join(cte_hb_res),
            "ARG337_HB": any("ARG337" in r for r in cte_hb_res),
            "GLU551_HB": any("GLU551" in r for r in cte_hb_res),
            "THR552_HB": any("THR552" in r for r in cte_hb_res),
            "ASP375_HB": any("ASP375" in r for r in cte_hb_res),
        })

    df = pd.DataFrame(rows).sort_values(["Delta_Delta_G", "CTE_Score"])
    df.to_csv(OUT_DIR / "nwalk_docking.csv", index=False)
    print(f"Docking done in {time.time() - t_start:.1f}s")
    print(df[["Name", "CTE_Score", "ATP_Score", "Delta_Delta_G", "CTE_Clashes", "ARG337_HB", "GLU551_HB", "THR552_HB", "ASP375_HB", "cLogP", "TPSA"]].to_string(index=False))

    # Top 2 selective hits (excluding baseline if analogs are selective, else top 2 overall)
    analogs = df[df["Name"] != "BC_Ind_03_Base"]
    top2 = analogs.sort_values(["Delta_Delta_G", "CTE_Score"]).head(2)["Name"].tolist()
    print(f"\nTop 2 selective N-walk hits for relaxation + NMA: {top2}")

    # MMFF94s pocket relaxation
    smi_map = dict(NWALK)
    rel_rows = []
    for name in top2:
        mol_pdb = Chem.MolFromPDBFile(pose_paths[name], removeHs=False, sanitize=False)
        mol = AllChem.AssignBondOrdersFromTemplate(Chem.MolFromSmiles(smi_map[name]), mol_pdb)
        Chem.SanitizeMol(mol)
        lig_mol = Chem.AddHs(mol, addCoords=True)
        conf_l = lig_mol.GetConformer()
        lig_coords = np.array([
            [conf_l.GetAtomPosition(i).x, conf_l.GetAtomPosition(i).y, conf_l.GetAtomPosition(i).z]
            for i in range(lig_mol.GetNumAtoms())
        ])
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
            min_d = min(float(np.linalg.norm(pc - lc)) for _, _, _, pc in ph for _, lc in lh)
            arg_pts = [pc for rn, an, _, pc in ph if rn == 337 and an in ("NH1", "NH2", "NE", "CZ")]
            glu_pts = [pc for rn, an, _, pc in ph if rn == 551 and an in ("OE1", "OE2")]
            cys_sg = [pc for rn, an, _, pc in ph if rn == 377 and an == "SG"]
            l_pol = [lc for sym, lc in lh if sym in ("N", "O")]
            return {
                "clashes_lt_2.2A": int(clashes),
                "min_heavy_dist_A": round(min_d, 3),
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
        rel_rows.append({
            "Name": name,
            "lig_rmsd_A": rmsd,
            **{f"before_{k}": v for k, v in before.items()},
            **{f"after_{k}": v for k, v in after.items()},
        })

    rdf = pd.DataFrame(rel_rows)
    rdf.to_csv(OUT_DIR / "nwalk_relaxation.csv", index=False)
    print("\n=== MMFF94s Relaxation ===")
    print(rdf[["Name", "lig_rmsd_A", "before_clashes_lt_2.2A", "after_clashes_lt_2.2A", "after_arg337_polar_min_A", "after_glu551_polar_min_A", "after_cys377_sg_to_ligC_min_A"]].to_string(index=False))

    # Trimmed NMA (115-581) - redirect output to data/docking/bc_nwalk
    sb.OUT_DIR = OUT_DIR
    sb.run_trimmed_nma(struct, top2, pose_paths)
    # Rename NMA outputs cleanly
    for fname in ("bc_2ndgen_nma_msf.csv", "bc_2ndgen_nma_dccm.csv"):
        src = OUT_DIR / fname
        dst = OUT_DIR / fname.replace("bc_2ndgen_", "nwalk_")
        if src.exists():
            src.replace(dst)

    ddf = pd.read_csv(OUT_DIR / "nwalk_nma_dccm.csv")
    piv = ddf.pivot(index="pair", columns="system", values="dccm_top20")
    for c in top2:
        piv["d_" + c] = (piv[c] - piv["Apo"]).round(4)
    print("\n=== Key ANM DCCM Shifts ===")
    print(piv.loc[["TRP512-SER402", "TRP512-ASP362", "TRP512-ASP384", "ASP375-SER228", "CYS377-SER228"]].to_string())
    print(f"\nTotal elapsed: {time.time() - t_start:.1f}s")


if __name__ == "__main__":
    main()
