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
from rdkit.Chem import AllChem
import screen_bc_2ndgen as sb


def main():
    WS = Path(__file__).resolve().parent.parent
    pose_dir = WS / "data/docking/bc_2ndgen/poses"

    for p in pose_dir.glob("*.pdb"):
        lines = p.read_text(encoding="utf-8").splitlines()
        out = []
        for l in lines:
            if l.startswith("ENDMDL"):
                out.append("END")
                break
            if not l.startswith("MODEL"):
                out.append(l)
        p.write_text("\n".join(out) + "\n", encoding="utf-8")

    df = pd.read_csv(WS / "data/docking/bc_2ndgen/bc_2ndgen_docking.csv")
    pose_paths = {r["Name"]: str(pose_dir / f"{r['Name']}_cte.pdb") for _, r in df.iterrows()}
    struct, *_ = sb.parse_receptor()
    top3 = ["BC_CA_06", "BC_Ind_iPr_04", "BC_Ind_03"]

    smi_map = dict(sb.COMPOUNDS)
    results = []
    for name in top3:
        t0 = time.time()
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
        results.append({
            "Name": name,
            "lig_rmsd_A": rmsd,
            **{f"before_{k}": v for k, v in before.items()},
            **{f"after_{k}": v for k, v in after.items()},
        })

    rdf = pd.DataFrame(results)
    (WS / "data/docking/bc_2ndgen").mkdir(parents=True, exist_ok=True)
    rdf.to_csv(WS / "data/docking/bc_2ndgen/bc_2ndgen_relaxation.csv", index=False)
    print(rdf[["Name", "lig_rmsd_A", "before_clashes_lt_2.2A", "after_clashes_lt_2.2A", "after_arg337_polar_min_A", "after_glu551_polar_min_A", "after_cys377_sg_to_ligC_min_A"]].to_string(index=False))
    sb.run_trimmed_nma(struct, top3, pose_paths)


if __name__ == "__main__":
    main()
