# /// script
# requires-python = ">=3.10"
# dependencies = ["rdkit>=2023.9", "biopython>=1.81", "scipy>=1.11", "pandas>=2.0", "numpy>=1.24"]
# ///
import os
import io
import json
import time
from pathlib import Path
import numpy as np
import pandas as pd
from Bio.PDB import MMCIFParser, PDBIO, Select
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, Crippen, rdMolDescriptors, Lipinski
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation
from scipy.linalg import eigh
from scipy.spatial.distance import cdist

WS = Path(__file__).resolve().parent.parent
CIF_PATH = WS / "data/structures/AF-Q9BXM7-F1-model_v6.cif"
OUT_DIR = WS / "data/docking/bc_2ndgen"
POSE_DIR = OUT_DIR / "poses"
POSE_DIR.mkdir(parents=True, exist_ok=True)

COMPOUNDS = [
    ("CID_5396150_Ref", "O=c1oc2cc(O)cc(O)c2c2ccccc12"),
    ("BC_iPr_01", "CC(C)c1ccc2c(c1)c1c(O)cc(O)cc1oc2=O"),
    ("BC_tBu_02", "CC(C)(C)c1ccc2c(c1)c1c(O)cc(O)cc1oc2=O"),
    ("BC_Ind_03", "O=c1oc2cc3[nH]ncc3cc2c2ccccc12"),
    ("BC_Ind_iPr_04", "CC(C)c1ccc2c(c1)c1cc3[nH]ncc3cc1oc2=O"),
    ("BC_FPyr_05", "COc1cc(O)c2c(c1F)oc(=O)c1ccccc12"),
    ("BC_CA_06", "N#CC(=Cc1ccc2c(c1)c1c(O)cc(O)cc1oc2=O)C(=O)NC"),
    ("BC_Acr_07", "C=CC(=O)Nc1ccc2c(c1)c1c(O)cc(O)cc1oc2=O"),
    ("BC_Chl_08", "O=C(CCl)Nc1ccc2c(c1)c1c(O)cc(O)cc1oc2=O"),
]

# SMARTS for electrophilic carbon (0-indexed match atom)
WARHEAD_SMARTS = {
    "BC_CA_06": "[CH]=C(C#N)C(=O)",
    "BC_Acr_07": "[CH2]=CC(=O)N",
    "BC_Chl_08": "[CH2](Cl)C(=O)N",
}


def parse_receptor():
    struct = MMCIFParser(QUIET=True).get_structure("pink1", str(CIF_PATH))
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
    all_hydro = np.array([e in ("C", "S", "CL", "F") for e in all_elems])
    cys377_sg = ch[377]["SG"].coord
    return struct, all_coords, all_polar, all_hydro, all_labels, cys377_sg


def make_pocket(center, all_coords, all_polar, all_hydro, all_labels):
    mask = np.linalg.norm(all_coords - center, axis=1) < 12.5
    return (
        np.array(center),
        all_coords[mask],
        all_polar[mask],
        all_hydro[mask],
        [all_labels[i] for i in np.where(mask)[0]],
    )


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


def dock_pocket(conf_list, lig_polar, lig_hydro, rotb, pkt):
    ctr, rec_coords, rec_polar, rec_hydro, rec_labels = pkt
    best = (999.0, 0, 0, 99, None)
    for base_xyz in conf_list:
        for seed in ([0, 0, 0], [1.57, 0, 0], [0, 1.57, 0], [0, 0, 1.57]):
            x0 = np.array([ctr[0], ctr[1], ctr[2], *seed])
            res = minimize(
                lambda x: score_pose(
                    base_xyz @ Rotation.from_euler("xyz", x[3:6]).as_matrix().T + x[0:3],
                    lig_polar, lig_hydro, rotb, ctr, rec_coords, rec_polar, rec_hydro
                )[0],
                x0, method="Powell", options={"maxiter": 140, "ftol": 1e-2}
            )
            xyz = base_xyz @ Rotation.from_euler("xyz", res.x[3:6]).as_matrix().T + res.x[0:3]
            dg, nhb, nhy, ncl = score_pose(xyz, lig_polar, lig_hydro, rotb, ctr, rec_coords, rec_polar, rec_hydro)
            if dg < best[0]:
                best = (dg, nhb, nhy, ncl, xyz)
    dg, nhb, nhy, ncl, best_xyz = best
    dists = np.linalg.norm(best_xyz[:, None, :] - rec_coords[None, :, :], axis=-1)
    hb_res = sorted(set(
        rec_labels[j].split(".")[0]
        for i in range(len(best_xyz)) for j in range(len(rec_coords))
        if lig_polar[i] and rec_polar[j] and 2.45 <= dists[i, j] <= 3.55
    ))
    return dg, nhb, nhy, ncl, best_xyz, hb_res


# --- Opt-in Strict Donor/Acceptor + H-Bond Angle Filter (v1.0.1) ---
# Legacy dock_pocket() above is intentionally left unchanged for v1.0.0 CSV reproducibility.
def get_hbond_donors_acceptors(mol_h):
    """Identify N/O H-bond donor (donor_idx, h_idx) pairs and acceptor heavy-atom indices.

    Requires an RDKit molecule with explicit hydrogens and 3D coordinates.
    """
    donor_atoms = {
        m[0] for m in mol_h.GetSubstructMatches(Lipinski.HDonorSmarts)
        if mol_h.GetAtomWithIdx(m[0]).GetSymbol().upper() in ("N", "O")
    }
    donor_h_pairs = []
    for d_idx in sorted(donor_atoms):
        atom = mol_h.GetAtomWithIdx(d_idx)
        for nb in atom.GetNeighbors():
            if nb.GetSymbol() == "H":
                donor_h_pairs.append((d_idx, nb.GetIdx()))
    acceptor_indices = sorted({
        m[0] for m in mol_h.GetSubstructMatches(Lipinski.HAcceptorSmarts)
        if mol_h.GetAtomWithIdx(m[0]).GetSymbol().upper() in ("N", "O")
    })
    return donor_h_pairs, acceptor_indices


def _dha_angle_deg(d_xyz, h_xyz, a_xyz):
    v1 = d_xyz - h_xyz
    v2 = a_xyz - h_xyz
    n1, n2 = np.linalg.norm(v1), np.linalg.norm(v2)
    if n1 < 1e-6 or n2 < 1e-6:
        return 0.0
    cos_val = float(np.clip(np.dot(v1, v2) / (n1 * n2), -1.0, 1.0))
    return float(np.degrees(np.arccos(cos_val)))


def _protonate_protein_ph74(prot_raw):
    """Apply physiological pH 7.4 sidechain formal charges before adding explicit hydrogens."""
    prot_mol = Chem.RWMol(prot_raw)
    for atom in prot_mol.GetAtoms():
        info = atom.GetPDBResidueInfo()
        if not info:
            continue
        rname = info.GetResidueName().strip().upper()
        aname = info.GetName().strip().upper()
        # Deprotonated carboxylates: ASP OD1/OD2, GLU OE1/OE2
        if (rname == "ASP" and aname in ("OD1", "OD2")) or (rname == "GLU" and aname in ("OE1", "OE2")):
            if atom.GetDegree() == 1 and atom.GetBonds()[0].GetBondTypeAsDouble() == 1.0:
                atom.SetFormalCharge(-1)
        # Protonated guanidinium: ARG NH1/NH2
        elif rname == "ARG" and aname in ("NH1", "NH2"):
            if atom.GetDegree() == 1 and atom.GetBonds()[0].GetBondTypeAsDouble() == 2.0:
                atom.SetFormalCharge(1)
        # Protonated lysine amine: LYS NZ
        elif rname == "LYS" and aname == "NZ":
            if atom.GetFormalCharge() == 0 and sum(1 for nb in atom.GetNeighbors() if nb.GetSymbol() != "H") == 1:
                atom.SetFormalCharge(1)
    prot_mol = prot_mol.GetMol()
    Chem.SanitizeMol(prot_mol)
    return Chem.AddHs(prot_mol, addCoords=True)


def get_protein_hbond_donors_acceptors(prot_mol_h):
    """Identify protein N/O H-bond donor (donor_idx, h_idx) pairs and acceptor indices under pH 7.4 rules.

    Excludes severed peptide-slice termini by requiring intact adjacent heavy-atom bonds on backbone N/O.
    """
    acceptor_only_sc = {
        ("ASP", "OD1"), ("ASP", "OD2"),
        ("GLU", "OE1"), ("GLU", "OE2"),
        ("ASN", "OD1"), ("GLN", "OE1"),
    }
    donor_only_sc = {
        ("ARG", "NE"), ("ARG", "NH1"), ("ARG", "NH2"),
        ("LYS", "NZ"),
        ("TRP", "NE1"),
        ("ASN", "ND2"), ("GLN", "NE2"),
    }
    dual_oh_sc = {
        ("SER", "OG"), ("THR", "OG1"), ("TYR", "OH"),
    }
    his_res = {"HIS", "HID", "HIE", "HIP"}

    donor_h_pairs = []
    acceptor_indices = []
    for atom in prot_mol_h.GetAtoms():
        if atom.GetSymbol().upper() not in ("N", "O"):
            continue
        info = atom.GetPDBResidueInfo()
        if not info:
            continue
        rname = info.GetResidueName().strip().upper()
        aname = info.GetName().strip().upper()
        if aname == "OXT":
            continue
        h_nbs = [nb.GetIdx() for nb in atom.GetNeighbors() if nb.GetSymbol() == "H"]
        heavy_nbs = [nb for nb in atom.GetNeighbors() if nb.GetSymbol() != "H"]

        # Backbone amide N: donor only if intact peptide bond (C(r-1)-N(r)-CA(r)) and not PRO
        if aname == "N":
            if rname != "PRO" and len(heavy_nbs) >= 2:
                for h_idx in h_nbs:
                    donor_h_pairs.append((atom.GetIdx(), h_idx))
            continue

        # Backbone carbonyl O: acceptor only if bonded carbonyl C has intact peptide bond (>= 2 heavy neighbors)
        if aname == "O":
            if len(heavy_nbs) == 1 and heavy_nbs[0].GetSymbol().upper() == "C":
                c_heavy = sum(1 for nb in heavy_nbs[0].GetNeighbors() if nb.GetSymbol() != "H")
                if c_heavy >= 3:  # CA, O, and N(r+1)
                    acceptor_indices.append(atom.GetIdx())
            continue

        # Sidechain rules at pH 7.4
        key = (rname, aname)
        if key in acceptor_only_sc:
            acceptor_indices.append(atom.GetIdx())
        elif key in donor_only_sc:
            for h_idx in h_nbs:
                donor_h_pairs.append((atom.GetIdx(), h_idx))
        elif key in dual_oh_sc:
            acceptor_indices.append(atom.GetIdx())
            for h_idx in h_nbs:
                donor_h_pairs.append((atom.GetIdx(), h_idx))
        elif rname in his_res and aname in ("ND1", "NE2"):
            if h_nbs:
                for h_idx in h_nbs:
                    donor_h_pairs.append((atom.GetIdx(), h_idx))
            elif atom.GetFormalCharge() <= 0:
                acceptor_indices.append(atom.GetIdx())

    return donor_h_pairs, sorted(set(acceptor_indices))


def find_strict_hbonds(prot_mol_h, lig_mol_h, dist_min=2.45, dist_max=3.55, min_angle_deg=120.0):
    """Evaluate directional donor-H...acceptor H-bonds between protonated protein and ligand (pH 7.4 protein rules)."""
    p_donors, p_acceptors = get_protein_hbond_donors_acceptors(prot_mol_h)
    l_donors, l_acceptors = get_hbond_donors_acceptors(lig_mol_h)
    cp = prot_mol_h.GetConformer()
    cl = lig_mol_h.GetConformer()

    def _pos(conf, idx):
        p = conf.GetAtomPosition(idx)
        return np.array([p.x, p.y, p.z], dtype=float)

    def _prot_label(idx):
        atom = prot_mol_h.GetAtomWithIdx(idx)
        info = atom.GetPDBResidueInfo()
        if info:
            return f"{info.GetResidueName().strip()}{info.GetResidueNumber()}", info.GetName().strip()
        return "UNK", atom.GetSymbol()

    hits = []
    # Protein donor -> Ligand acceptor
    for d_idx, h_idx in p_donors:
        d_xyz, h_xyz = _pos(cp, d_idx), _pos(cp, h_idx)
        for a_idx in l_acceptors:
            a_xyz = _pos(cl, a_idx)
            d_da = float(np.linalg.norm(d_xyz - a_xyz))
            if dist_min <= d_da <= dist_max:
                ang = _dha_angle_deg(d_xyz, h_xyz, a_xyz)
                if ang >= min_angle_deg:
                    res_lbl, p_atom = _prot_label(d_idx)
                    hits.append({
                        "direction": "prot->lig",
                        "res": res_lbl,
                        "prot_atom": p_atom,
                        "lig_atom_idx": int(a_idx),
                        "lig_elem": lig_mol_h.GetAtomWithIdx(a_idx).GetSymbol().upper(),
                        "dist_DA_A": round(d_da, 3),
                        "angle_DHA_deg": round(ang, 1),
                    })
    # Ligand donor -> Protein acceptor
    for d_idx, h_idx in l_donors:
        d_xyz, h_xyz = _pos(cl, d_idx), _pos(cl, h_idx)
        for a_idx in p_acceptors:
            a_xyz = _pos(cp, a_idx)
            d_da = float(np.linalg.norm(d_xyz - a_xyz))
            if dist_min <= d_da <= dist_max:
                ang = _dha_angle_deg(d_xyz, h_xyz, a_xyz)
                if ang >= min_angle_deg:
                    res_lbl, p_atom = _prot_label(a_idx)
                    hits.append({
                        "direction": "lig->prot",
                        "res": res_lbl,
                        "prot_atom": p_atom,
                        "lig_atom_idx": int(d_idx),
                        "lig_elem": lig_mol_h.GetAtomWithIdx(d_idx).GetSymbol().upper(),
                        "dist_DA_A": round(d_da, 3),
                        "angle_DHA_deg": round(ang, 1),
                    })
    hits.sort(key=lambda r: r["dist_DA_A"])
    return hits


def filter_pose_strict_hbonds(struct, mol_no_h, lig_xyz, dist_min=2.45, dist_max=3.55, min_angle_deg=120.0, pocket_radius=6.0):
    """Opt-in post-docking strict H-bond check using local receptor pocket extraction + RDKit AddHs."""
    lig_copy = Chem.Mol(mol_no_h)
    if lig_copy.GetNumConformers() == 0:
        conf = Chem.Conformer(lig_copy.GetNumAtoms())
        lig_copy.AddConformer(conf, assignId=True)
    else:
        conf = lig_copy.GetConformer(0)
    for i, (x, y, z) in enumerate(lig_xyz):
        conf.SetAtomPosition(i, (float(x), float(y), float(z)))
    lig_mol_h = Chem.AddHs(lig_copy, addCoords=True)

    lig_coords = np.asarray(lig_xyz, dtype=float)
    pocket_res = set()
    for res in struct[0]["A"].get_residues():
        for atom in res.get_atoms():
            if np.min(np.linalg.norm(lig_coords - atom.get_coord(), axis=1)) <= pocket_radius:
                pocket_res.add(res.id[1])
                break
    for r in (337, 375, 377, 512, 551):
        pocket_res.add(r)
    # Pad with +/-1 chain neighbors so backbone N/O atoms of pocket residues keep intact peptide bonds
    chain_res = {res.id[1] for res in struct[0]["A"].get_residues()}
    padded_res = set()
    for r in pocket_res:
        for nb in (r - 1, r, r + 1):
            if nb in chain_res:
                padded_res.add(nb)

    pdb_io = PDBIO()
    pdb_io.set_structure(struct)
    buf = io.StringIO()
    pdb_io.save(buf, PocketSelect(sorted(padded_res)))
    prot_raw = Chem.MolFromPDBBlock(buf.getvalue(), removeHs=False, sanitize=True)
    prot_mol_h = _protonate_protein_ph74(prot_raw)

    strict_hb = find_strict_hbonds(
        prot_mol_h, lig_mol_h, dist_min=dist_min, dist_max=dist_max, min_angle_deg=min_angle_deg
    )
    res_names = sorted({h["res"] for h in strict_hb})
    return strict_hb, res_names


def write_ligand_pdb(mol_no_h, xyz, out_path):
    mol_copy = Chem.Mol(mol_no_h)
    conf = mol_copy.GetConformer(0)
    for i, (x, y, z) in enumerate(xyz):
        conf.SetAtomPosition(i, (float(x), float(y), float(z)))
    Chem.MolToPDBFile(mol_copy, str(out_path), confId=0)


def run_docking():
    t0 = time.time()
    struct, all_coords, all_polar, all_hydro, all_labels, cys377_sg = parse_receptor()
    pockets = {
        "CTE": make_pocket([5.86, 10.66, 20.55], all_coords, all_polar, all_hydro, all_labels),
        "ATP": make_pocket([15.58, 0.69, -3.36], all_coords, all_polar, all_hydro, all_labels),
    }

    rows = []
    pose_paths = {}
    for name, smi in COMPOUNDS:
        mol = Chem.MolFromSmiles(smi)
        mw = round(Descriptors.MolWt(mol), 2)
        clogp = round(Crippen.MolLogP(mol), 2)
        tpsa = round(rdMolDescriptors.CalcTPSA(mol), 2)
        hbd = int(Lipinski.NumHDonors(mol))
        hba = int(Lipinski.NumHAcceptors(mol))
        rotb = int(rdMolDescriptors.CalcNumRotatableBonds(mol))

        mol_h = Chem.AddHs(mol)
        cids = AllChem.EmbedMultipleConfs(mol_h, numConfs=8, params=AllChem.ETKDGv3())
        AllChem.MMFFOptimizeMoleculeConfs(mol_h, maxIters=200)
        mol_no_h = Chem.RemoveHs(mol_h)
        heavy_idx = [a.GetIdx() for a in mol_h.GetAtoms() if a.GetSymbol() != "H"]
        conf_list = []
        for cid_conf in cids:
            conf = mol_h.GetConformer(cid_conf)
            xyz = np.array([list(conf.GetAtomPosition(i)) for i in heavy_idx])
            xyz = xyz - xyz.mean(axis=0)
            conf_list.append(xyz)

        lig_elems = [a.GetSymbol().upper() for a in mol_no_h.GetAtoms()]
        lig_polar = np.array([e in ("N", "O") for e in lig_elems])
        lig_hydro = np.array([e in ("C", "S", "CL", "F") for e in lig_elems])

        cte_dg, cte_hb, cte_hy, cte_cl, cte_xyz, cte_hb_res = dock_pocket(conf_list, lig_polar, lig_hydro, rotb, pockets["CTE"])
        atp_dg, atp_hb, atp_hy, atp_cl, atp_xyz, atp_hb_res = dock_pocket(conf_list, lig_polar, lig_hydro, rotb, pockets["ATP"])

        warhead_dist = np.nan
        if name in WARHEAD_SMARTS:
            pat = Chem.MolFromSmarts(WARHEAD_SMARTS[name])
            m = mol_no_h.GetSubstructMatch(pat)
            if m:
                elec_idx = m[0]
                warhead_dist = round(float(np.linalg.norm(cte_xyz[elec_idx] - cys377_sg)), 3)

        pose_file = POSE_DIR / f"{name}_cte.pdb"
        write_ligand_pdb(mol_no_h, cte_xyz, pose_file)
        pose_paths[name] = str(pose_file)

        rows.append({
            "Name": name,
            "SMILES": smi,
            "MW": mw,
            "cLogP": clogp,
            "TPSA": tpsa,
            "HBD": hbd,
            "HBA": hba,
            "RotB": rotb,
            "CTE_Score": round(cte_dg, 3),
            "ATP_Score": round(atp_dg, 3),
            "Delta_Delta_G": round(cte_dg - atp_dg, 3),
            "CTE_Clashes": cte_cl,
            "ATP_Clashes": atp_cl,
            "CTE_HB_Res": ",".join(cte_hb_res),
            "ARG337_HB": any("ARG337" in r for r in cte_hb_res),
            "GLU551_HB": any("GLU551" in r for r in cte_hb_res),
            "CYS377_SG_Warhead_A": warhead_dist,
        })

    df = pd.DataFrame(rows).sort_values(["CTE_Score", "Delta_Delta_G"])
    df.to_csv(OUT_DIR / "bc_2ndgen_docking.csv", index=False)
    print(f"Docking completed in {time.time() - t0:.1f}s")
    print(df[["Name", "CTE_Score", "ATP_Score", "Delta_Delta_G", "CTE_Clashes", "ARG337_HB", "GLU551_HB", "CYS377_SG_Warhead_A", "MW", "cLogP", "TPSA"]].to_string(index=False))
    return struct, df, pose_paths


# --- Step 2: Fast RDKit MMFF94s Pocket Relaxation ---
class PocketSelect(Select):
    def __init__(self, res_ids):
        self.res_ids = set(res_ids)
    def accept_residue(self, res):
        return res.id[1] in self.res_ids


def relax_top_hits(struct, df, pose_paths):
    analogs_only = df[df["Name"] != "CID_5396150_Ref"].copy()
    # Select top 3 by CTE_Score among selective (Delta_Delta_G < 0) or overall best CTE_Score
    top3 = analogs_only.sort_values(["CTE_Clashes", "CTE_Score"]).head(3)["Name"].tolist()
    print(f"\nRunning MMFF94s pocket relaxation on top 3 hits: {top3}")
    smi_map = dict(COMPOUNDS)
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
        pocket_res = sorted(pocket_res)

        pdb_io = PDBIO()
        pdb_io.set_structure(struct)
        buf = io.StringIO()
        pdb_io.save(buf, PocketSelect(pocket_res))
        prot_mol = Chem.AddHs(Chem.MolFromPDBBlock(buf.getvalue(), removeHs=False, sanitize=True), addCoords=True)

        prot_info = []
        for a in prot_mol.GetAtoms():
            info = a.GetPDBResidueInfo()
            prot_info.append((info.GetResidueNumber(), info.GetResidueName().strip(), info.GetName().strip(), a.GetSymbol()) if info else (-1, "UNK", a.GetSymbol(), a.GetSymbol()))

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
            arg_min = min(float(np.linalg.norm(pc - lc)) for pc in arg_pts for lc in l_pol) if (arg_pts and l_pol) else np.nan
            glu_min = min(float(np.linalg.norm(pc - lc)) for pc in glu_pts for lc in l_pol) if (glu_pts and l_pol) else np.nan
            cys_min = min(float(np.linalg.norm(cys_sg[0] - lc)) for sym, lc in lh if sym == "C") if cys_sg else np.nan
            return {
                "clashes_lt_2.2A": int(clashes),
                "min_heavy_dist_A": round(min_d, 3),
                "arg337_polar_min_A": round(arg_min, 3),
                "glu551_polar_min_A": round(glu_min, 3),
                "cys377_sg_to_ligC_min_A": round(cys_min, 3),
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
        e0 = ff.CalcEnergy()
        ff.Minimize(maxIts=500, forceTol=1e-3, energyTol=1e-4)
        e1 = ff.CalcEnergy()
        cc = combo.GetConformer()
        cp, cl = prot_mol.GetConformer(), lig_mol.GetConformer()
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
            "elapsed_s": round(time.time() - t0, 2),
            "lig_rmsd_A": rmsd,
            "energy_before": round(float(e0), 2),
            "energy_after": round(float(e1), 2),
            **{f"before_{k}": v for k, v in before.items()},
            **{f"after_{k}": v for k, v in after.items()},
        })
    rdf = pd.DataFrame(results)
    rdf.to_csv(OUT_DIR / "bc_2ndgen_relaxation.csv", index=False)
    print(rdf[["Name", "lig_rmsd_A", "before_clashes_lt_2.2A", "after_clashes_lt_2.2A", "after_arg337_polar_min_A", "after_glu551_polar_min_A", "after_cys377_sg_to_ligC_min_A"]].to_string(index=False))
    return top3


# --- Step 3: Trimmed ANM/GNM (115-581) ---
def run_trimmed_nma(struct, top3, pose_paths):
    t0 = time.time()
    ca_coords, resnums, resnames = [], [], []
    for res in struct[0]["A"].get_residues():
        if res.id[1] >= 115 and "CA" in res:
            ca_coords.append(res["CA"].get_coord())
            resnums.append(res.id[1])
            resnames.append(res.get_resname())
    ca_coords = np.array(ca_coords, dtype=float)
    resnums = np.array(resnums, dtype=int)
    n_prot = len(ca_coords)
    cte_mask = (resnums >= 512) & (resnums <= 581)
    core_mask = (resnums >= 156) & (resnums <= 511)
    res_to_idx = {int(r): i for i, r in enumerate(resnums)}
    latch_res = [337, 375, 377, 512, 551]
    cat_res = [219, 228, 362, 384, 402]

    systems = {"Apo": ca_coords}
    for name in top3:
        l_coords = []
        with open(pose_paths[name], "r", encoding="utf-8") as f:
            for line in f:
                if line.startswith(("ATOM", "HETATM")) and not line[76:78].strip().startswith("H"):
                    l_coords.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        systems[name] = np.vstack([ca_coords, np.array(l_coords, dtype=float)])

    msf_rows, dccm_rows = [], []
    apo_gnm10 = apo_anm20 = None
    for sname, coords in systems.items():
        # GNM
        dists = cdist(coords, coords)
        adj = ((dists <= 10.0) & (dists > 0)).astype(float)
        kmat = -adj
        np.fill_diagonal(kmat, -kmat.sum(axis=1))
        ge, gv = eigh(kmat)
        ge, gv = ge[1:], gv[:, 1:]
        g_msf10 = np.sum((gv[:n_prot, :10] ** 2) / ge[:10][None, :], axis=1)

        # ANM
        n = len(coords)
        diff = coords[:, None, :] - coords[None, :, :]
        dist2 = np.sum(diff ** 2, axis=-1)
        hess = np.zeros((3 * n, 3 * n), dtype=float)
        ii, jj = np.where(np.triu((dist2 <= 225.0) & (dist2 > 0), k=1))
        for i, j in zip(ii, jj):
            r = diff[i, j]
            blk = -np.outer(r, r) / dist2[i, j]
            hess[3*i:3*i+3, 3*j:3*j+3] = blk
            hess[3*j:3*j+3, 3*i:3*i+3] = blk
        for i in range(n):
            hess[3*i:3*i+3, 3*i:3*i+3] = -np.sum(hess[3*i:3*i+3, :].reshape(3, n, 3), axis=1)
        ae, av = eigh(hess)
        ae, av = ae[6:], av[:, 6:]
        u20 = av[:3*n_prot, :20]
        w20 = 1.0 / ae[:20]
        a_msf20 = np.sum(np.sum((u20 ** 2) * w20[None, :], axis=1).reshape(n_prot, 3), axis=1)
        cov = (u20 * w20[None, :]) @ u20.T
        ctrace = cov[0::3, 0::3] + cov[1::3, 1::3] + cov[2::3, 2::3]
        norms = np.sqrt(np.diag(ctrace))
        dccm = ctrace / np.outer(norms, norms)

        cg, ca = float(np.mean(g_msf10[cte_mask])), float(np.mean(a_msf20[cte_mask]))
        if sname == "Apo":
            apo_gnm10, apo_anm20 = cg, ca
        msf_rows.append({
            "system": sname,
            "n_nodes": n,
            "cte_gnm10_msf": round(cg, 6),
            "cte_gnm10_damping_pct": round(100.0 * (apo_gnm10 - cg) / apo_gnm10, 2),
            "cte_anm20_msf": round(ca, 6),
            "cte_anm20_damping_pct": round(100.0 * (apo_anm20 - ca) / apo_anm20, 2),
            "core_anm20_msf": round(float(np.mean(a_msf20[core_mask])), 6),
        })
        for lr in latch_res:
            for cr in cat_res:
                dccm_rows.append({
                    "system": sname,
                    "pair": f"{resnames[res_to_idx[lr]]}{lr}-{resnames[res_to_idx[cr]]}{cr}",
                    "dccm_top20": round(float(dccm[res_to_idx[lr], res_to_idx[cr]]), 4),
                })

    mdf = pd.DataFrame(msf_rows)
    ddf = pd.DataFrame(dccm_rows)
    mdf.to_csv(OUT_DIR / "bc_2ndgen_nma_msf.csv", index=False)
    ddf.to_csv(OUT_DIR / "bc_2ndgen_nma_dccm.csv", index=False)
    print(f"\nTrimmed NMA (115-581) completed in {time.time() - t0:.1f}s")
    print(mdf.to_string(index=False))


def main():
    struct, df, pose_paths = run_docking()
    top3 = relax_top_hits(struct, df, pose_paths)
    run_trimmed_nma(struct, top3, pose_paths)


if __name__ == "__main__":
    main()
