# /// script
# requires-python = ">=3.10"
# dependencies = ["rdkit>=2023.9", "biopython>=1.81", "pandas>=2.0", "numpy>=1.24"]
# ///
import os
import json
import time
import io
import numpy as np
import pandas as pd
from Bio.PDB import MMCIFParser, PDBIO, Select
from rdkit import Chem
from rdkit.Chem import AllChem

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CIF_PATH = os.path.join(ROOT, "data", "structures", "AF-Q9BXM7-F1-model_v6.cif")
POSES = {
    "CID_13698516": os.path.join(ROOT, "data", "docking", "cte_screen", "poses", "Furan_2_ylmethyl__9_isop_13698516_cte.pdb"),
    "CID_5396150": os.path.join(ROOT, "data", "docking", "cte_screen", "poses", "1_3_dihydroxy_6H_benzo_c_5396150_cte.pdb"),
}
SMILES = {
    "CID_13698516": "CC(C)n1cnc2c(NCc3ccco3)ncnc21",
    "CID_5396150": "O=c1oc2cc(O)cc(O)c2c2ccccc12",
}
OUT_DIR = os.path.join(ROOT, "data", "docking", "dynamics")
os.makedirs(OUT_DIR, exist_ok=True)


def get_pocket_residues(struct, lig_coords, cutoff=6.5):
    pocket_ids = set()
    for res in struct[0]["A"].get_residues():
        for atom in res.get_atoms():
            d = np.linalg.norm(lig_coords - atom.get_coord(), axis=1)
            if np.min(d) <= cutoff:
                pocket_ids.add(res.id[1])
                break
    return sorted(pocket_ids)


class PocketSelect(Select):
    def __init__(self, res_ids):
        self.res_ids = set(res_ids)

    def accept_residue(self, res):
        return res.id[1] in self.res_ids


def load_ligand_mol(pdb_path, smiles):
    mol_pdb = Chem.MolFromPDBFile(pdb_path, removeHs=False, sanitize=False)
    tmpl = Chem.MolFromSmiles(smiles)
    mol = AllChem.AssignBondOrdersFromTemplate(tmpl, mol_pdb)
    Chem.SanitizeMol(mol)
    mol = Chem.AddHs(mol, addCoords=True)
    return mol


def measure_metrics(mol_prot, mol_lig, prot_info, lig_smiles_name):
    conf_p = mol_prot.GetConformer()
    conf_l = mol_lig.GetConformer()

    p_heavy = []
    for idx, (resnum, resname, aname, elem) in enumerate(prot_info):
        if not elem.startswith("H"):
            pos = conf_p.GetAtomPosition(idx)
            p_heavy.append((idx, resnum, resname, aname, elem, np.array([pos.x, pos.y, pos.z])))

    l_heavy = []
    for a in mol_lig.GetAtoms():
        if a.GetSymbol() != "H":
            pos = conf_l.GetAtomPosition(a.GetIdx())
            l_heavy.append((a.GetIdx(), a.GetSymbol(), np.array([pos.x, pos.y, pos.z])))

    # Clashes (< 2.2 A heavy-heavy)
    clashes = 0
    min_dist = 99.0
    for _, _, _, _, _, pc in p_heavy:
        for _, _, lc in l_heavy:
            d = float(np.linalg.norm(pc - lc))
            if d < min_dist:
                min_dist = d
            if d < 2.2:
                clashes += 1

    # ARG337 distance (CZ / NH1 / NH2 to ligand heavy / ring)
    arg337_pts = [pc for _, rn, _, an, _, pc in p_heavy if rn == 337 and an in ("NH1", "NH2", "NE", "CZ")]
    arg337_min = min(float(np.linalg.norm(pc - lc)) for pc in arg337_pts for _, _, lc in l_heavy) if arg337_pts else np.nan

    # GLU551 OE1/OE2 to ligand O/N (H-bond donors/acceptors)
    glu551_pts = [pc for _, rn, _, an, _, pc in p_heavy if rn == 551 and an in ("OE1", "OE2")]
    lig_polar = [lc for _, sym, lc in l_heavy if sym in ("N", "O")]
    glu551_min = min(float(np.linalg.norm(pc - lc)) for pc in glu551_pts for lc in lig_polar) if (glu551_pts and lig_polar) else np.nan
    glu551_ca = [pc for _, rn, _, an, _, pc in p_heavy if rn == 551 and an == "CA"]
    glu551_cd = [pc for _, rn, _, an, _, pc in p_heavy if rn == 551 and an == "CD"]
    glu551_ca_cd = float(np.linalg.norm(glu551_ca[0] - glu551_cd[0])) if (glu551_ca and glu551_cd) else np.nan

    # CYS377 SG to ligand carbons
    cys377_sg = [pc for _, rn, _, an, _, pc in p_heavy if rn == 377 and an == "SG"]
    lig_carbons = [lc for _, sym, lc in l_heavy if sym == "C"]
    cys377_sg_c_min = min(float(np.linalg.norm(cys377_sg[0] - lc)) for lc in lig_carbons) if (cys377_sg and lig_carbons) else np.nan

    # Hydrophobic contacts (< 4.2 A between ligand C and protein C)
    prot_c = [(rn, pc) for _, rn, _, _, elem, pc in p_heavy if elem == "C"]
    hydrophobic_contacts = sum(
        1 for _, pc in prot_c for lc in lig_carbons if np.linalg.norm(pc - lc) <= 4.2
    )
    hydrophobic_res = sorted({rn for rn, pc in prot_c for lc in lig_carbons if np.linalg.norm(pc - lc) <= 4.2})

    # TRP512 ring/heavy min dist
    trp512_pts = [pc for _, rn, _, _, _, pc in p_heavy if rn == 512]
    trp512_min = min(float(np.linalg.norm(pc - lc)) for pc in trp512_pts for _, _, lc in l_heavy) if trp512_pts else np.nan

    return {
        "clashes_lt_2.2A": int(clashes),
        "min_heavy_dist_A": round(min_dist, 3),
        "arg337_polar_min_A": round(arg337_min, 3),
        "glu551_polar_min_A": round(glu551_min, 3),
        "glu551_ca_cd_A": round(glu551_ca_cd, 3),
        "cys377_sg_to_ligC_min_A": round(cys377_sg_c_min, 3),
        "trp512_min_A": round(trp512_min, 3),
        "hydrophobic_contacts_4.2A": int(hydrophobic_contacts),
        "hydrophobic_res": ",".join(map(str, hydrophobic_res)),
    }


def relax_complex(struct, name, pdb_path, smiles):
    t0 = time.time()
    lig_mol = load_ligand_mol(pdb_path, smiles)
    conf_l = lig_mol.GetConformer()
    lig_coords = np.array([
        [conf_l.GetAtomPosition(i).x, conf_l.GetAtomPosition(i).y, conf_l.GetAtomPosition(i).z]
        for i in range(lig_mol.GetNumAtoms())
    ])
    pocket_res = get_pocket_residues(struct, lig_coords, cutoff=6.5)
    # Always include key latch residues
    for r in (337, 375, 377, 512, 551):
        if r not in pocket_res:
            pocket_res.append(r)
    pocket_res = sorted(pocket_res)

    pdb_io = PDBIO()
    pdb_io.set_structure(struct)
    buf = io.StringIO()
    pdb_io.save(buf, PocketSelect(pocket_res))
    prot_mol = Chem.MolFromPDBBlock(buf.getvalue(), removeHs=False, sanitize=True)
    prot_mol = Chem.AddHs(prot_mol, addCoords=True)

    prot_info = []
    for a in prot_mol.GetAtoms():
        info = a.GetPDBResidueInfo()
        if info:
            prot_info.append((info.GetResidueNumber(), info.GetResidueName().strip(), info.GetName().strip(), a.GetSymbol()))
        else:
            prot_info.append((-1, "UNK", a.GetSymbol(), a.GetSymbol()))

    before = measure_metrics(prot_mol, lig_mol, prot_info, name)

    # Combine protein pocket + ligand for MMFF94s relaxation
    combo = Chem.CombineMols(prot_mol, lig_mol)
    n_prot = prot_mol.GetNumAtoms()
    props = AllChem.MMFFGetMoleculeProperties(combo, mmffVariant="MMFF94s")
    ff = AllChem.MMFFGetMoleculeForceField(combo, props, nonBondedThresh=10.0)

    # Fix backbone heavy atoms (N, CA, C, O) + outer residue CBs? Fix backbone N, CA, C, O so pocket frame stays intact; side-chains + ligand relax freely!
    for idx in range(n_prot):
        _, _, aname, _ = prot_info[idx]
        if aname in ("N", "CA", "C", "O"):
            ff.MMFFAddPositionConstraint(idx, 0.0, 1000.0)

    e_before = ff.CalcEnergy()
    res_code = ff.Minimize(maxIts=500, forceTol=1e-3, energyTol=1e-4)
    e_after = ff.CalcEnergy()

    # Split back
    conf_c = combo.GetConformer()
    conf_p = prot_mol.GetConformer()
    for i in range(n_prot):
        conf_p.SetAtomPosition(i, conf_c.GetAtomPosition(i))
    for j in range(lig_mol.GetNumAtoms()):
        conf_l.SetAtomPosition(j, conf_c.GetAtomPosition(n_prot + j))

    after = measure_metrics(prot_mol, lig_mol, prot_info, name)
    # Ligand RMSD after relaxation
    lig_coords_after = np.array([
        [conf_l.GetAtomPosition(i).x, conf_l.GetAtomPosition(i).y, conf_l.GetAtomPosition(i).z]
        for i in range(lig_mol.GetNumAtoms()) if lig_mol.GetAtomWithIdx(i).GetSymbol() != "H"
    ])
    lig_coords_before = np.array([
        lig_coords[i] for i in range(lig_mol.GetNumAtoms()) if lig_mol.GetAtomWithIdx(i).GetSymbol() != "H"
    ])
    lig_rmsd = float(np.sqrt(np.mean(np.sum((lig_coords_after - lig_coords_before) ** 2, axis=1))))

    Chem.MolToPDBFile(lig_mol, os.path.join(OUT_DIR, f"{name}_relaxed_lig.pdb"))
    elapsed = time.time() - t0

    return {
        "ligand": name,
        "pocket_residues_count": len(pocket_res),
        "pocket_residues": ",".join(map(str, pocket_res)),
        "mmff_energy_before_kcal": round(float(e_before), 2),
        "mmff_energy_after_kcal": round(float(e_after), 2),
        "mmff_converged": (res_code == 0),
        "ligand_heavy_rmsd_A": round(lig_rmsd, 3),
        "elapsed_s": round(elapsed, 2),
        "before": before,
        "after": after,
    }


def main():
    parser = MMCIFParser(QUIET=True)
    struct = parser.get_structure("pink1", CIF_PATH)
    results = []
    for name, pdb_path in POSES.items():
        res = relax_complex(struct, name, pdb_path, SMILES[name])
        results.append(res)
        print(f"=== {name} ({res['elapsed_s']}s, lig RMSD={res['ligand_heavy_rmsd_A']} A) ===")
        print("  Energy:", res["mmff_energy_before_kcal"], "->", res["mmff_energy_after_kcal"])
        print("  Before:", res["before"])
        print("  After :", res["after"])

    with open(os.path.join(OUT_DIR, "mmff94s_pocket_relaxation.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)

    rows = []
    for r in results:
        for stage in ("before", "after"):
            row = {"ligand": r["ligand"], "stage": stage, "ligand_heavy_rmsd_A": r["ligand_heavy_rmsd_A"]}
            row.update(r[stage])
            rows.append(row)
    pd.DataFrame(rows).to_csv(os.path.join(OUT_DIR, "mmff94s_pocket_relaxation.csv"), index=False)


if __name__ == "__main__":
    main()
