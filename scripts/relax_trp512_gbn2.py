# /// script
# requires-python = ">=3.10"
# dependencies = ["rdkit>=2023.9", "openmm>=8.0", "pandas>=2.0", "numpy>=1.24"]
# ///
"""Coarse OpenMM GBn2 geometry-QC relaxation on Vina-docked poses (full 115-581 PINK1).

Note: Outputs (including GBn2_PE_kJ_mol_UNCALIBRATED) are uncalibrated, non-comparable
coarse geometry-QC metrics (ad hoc MMFF94s charges, generic element LJ,
cloned protein GBn2 parameters, 500-iteration minimization without convergence
check, and ARG337:CZ inclusion), not thermodynamic binding energies.
"""

import argparse
import re
import time
from pathlib import Path
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem

import openmm as mm
from openmm import app, unit

ROOT = Path(__file__).resolve().parent.parent
PROT_PDB = ROOT / "data" / "structures" / "PINK1_115_581.pdb"
ANALOGS_CSV = ROOT / "data" / "ligands" / "trp512_nextgen_analogs.csv"
COMPOUNDS_CSV = ROOT / "data" / "ligands" / "compounds.csv"
POSE_DIR = ROOT / "data" / "docking" / "vina" / "poses"
OUT_CSV = ROOT / "data" / "docking" / "dynamics" / "gbn2_trp512_analogs.csv"
OUT_PARENTS_CSV = ROOT / "data" / "docking" / "dynamics" / "gbn2_vina_parents.csv"
PARENT_PANEL = ["BC_Ind_N9", "BC_ImPy_N9", "BC_Bzt_N9", "CID_5396150", "Urolithin_A", "CID_13698516"]

LJ_PARAMS = {
    "C": (0.340, 0.360),
    "N": (0.325, 0.711),
    "O": (0.296, 0.879),
    "S": (0.356, 1.046),
    "F": (0.312, 0.255),
    "H": (0.250, 0.066),
}


def measure_contacts(prot_atoms, prot_pos_nm, lig_mol, lig_pos_nm):
    prot_pos_A = prot_pos_nm * 10.0
    lig_pos_A = lig_pos_nm * 10.0

    ph = [
        (r_id, r_name, a_name, prot_pos_A[idx])
        for idx, (r_id, r_name, a_name, elem) in enumerate(prot_atoms)
        if elem != "H"
    ]
    lh = [
        (a.GetIdx(), a.GetSymbol().upper(), lig_pos_A[a.GetIdx()])
        for a in lig_mol.GetAtoms()
        if a.GetSymbol() != "H"
    ]

    ph_coords = np.array([pc for _, _, _, pc in ph], dtype=float)
    lh_coords = np.array([lc for _, _, lc in lh], dtype=float)
    dmat = np.linalg.norm(ph_coords[:, None, :] - lh_coords[None, :, :], axis=-1)
    clash_count = int(np.sum(dmat < 2.2))

    arg_pts = [pc for r_id, _, a_name, pc in ph if r_id == 337 and a_name in ("NH1", "NH2", "NE", "CZ")]
    glu_pts = [pc for r_id, _, a_name, pc in ph if r_id == 551 and a_name in ("OE1", "OE2")]
    cys_sg = [pc for r_id, _, a_name, pc in ph if r_id == 377 and a_name == "SG"]
    trp_ind = [pc for r_id, _, a_name, pc in ph if r_id == 512 and a_name in ("CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2")]
    l_pol = [lc for _, sym, lc in lh if sym in ("N", "O")]
    l_carb = [lc for _, sym, lc in lh if sym == "C"]
    l_all = [lc for _, _, lc in lh]

    assert arg_pts and glu_pts and cys_sg and trp_ind and l_pol and l_carb, (
        "Missing expected pocket or ligand atom group for contact measurement"
    )
    assert len(cys_sg) == 1, f"Expected 1 CYS377 SG atom, got {len(cys_sg)}"

    return {
        "clashes_lt_2.2A": clash_count,
        "arg337_polar_min_A": round(min(float(np.linalg.norm(pc - lc)) for pc in arg_pts for lc in l_pol), 3),
        "glu551_polar_min_A": round(min(float(np.linalg.norm(pc - lc)) for pc in glu_pts for lc in l_pol), 3),
        "cys377_sg_to_ligC_min_A": round(min(float(np.linalg.norm(cys_sg[0] - lc)) for lc in l_carb), 3),
        "trp512_indole_min_A": round(min(float(np.linalg.norm(pc - lc)) for pc in trp_ind for lc in l_all), 3),
    }


def main():
    parser = argparse.ArgumentParser(description="OpenMM GBn2 relaxation on Vina-docked poses.")
    parser.add_argument("--mode", choices=("analogs", "parents"), default="analogs")
    args = parser.parse_args()

    t0 = time.time()
    if args.mode == "parents":
        df_cmp = pd.read_csv(COMPOUNDS_CSV).set_index("Name")
        records = [
            {"Name": n, "Parent": n, "Core_Type": "Parent", "TRP512_Vector": "Parent (Vina AF_CTE)"}
            for n in PARENT_PANEL
            if n in df_cmp.index
        ]
        out_csv = OUT_PARENTS_CSV
    else:
        records = pd.read_csv(ANALOGS_CSV).to_dict("records")
        out_csv = OUT_CSV
    pdb = app.PDBFile(str(PROT_PDB))
    ff = app.ForceField("amber14-all.xml", "implicit/gbn2.xml")
    modeller = app.Modeller(pdb.topology, pdb.positions)
    modeller.addHydrogens(ff, pH=7.4)
    print(f"Prepared protein 115-581: {modeller.topology.getNumAtoms()} atoms in {time.time()-t0:.1f}s", flush=True)

    prot_atoms = []
    for res in modeller.topology.residues():
        m = re.match(r"^\s*(-?\d+)", str(res.id))
        if not m:
            raise ValueError(f"Unparseable residue ID: {res.id!r}")
        r_id = int(m.group(1))
        r_name = res.name.strip()
        for atom in res.atoms():
            elem = atom.element.symbol.upper() if atom.element else "C"
            prot_atoms.append((r_id, r_name, atom.name.strip(), elem))

    prot_pos_nm_init = np.array(modeller.positions.value_in_unit(unit.nanometers), dtype=float)
    n_prot = len(prot_atoms)

    platform = mm.Platform.getPlatformByName("CPU")
    props_cpu = {"Threads": "2"}

    rows = []
    for rec in records:
        name = rec["Name"]
        sdf_path = POSE_DIR / f"{name}_af_cte.sdf"
        suppl = Chem.SDMolSupplier(str(sdf_path), removeHs=False)
        if len(suppl) == 0:
            raise RuntimeError(f"Empty docked SDF: {sdf_path}")
        rd_lig = suppl[0]
        if rd_lig is None:
            raise RuntimeError(f"Failed to load docked SDF: {sdf_path}")
        Chem.SanitizeMol(rd_lig)
        rd_lig = Chem.AddHs(rd_lig, addCoords=True)

        mmff_props = AllChem.MMFFGetMoleculeProperties(rd_lig, mmffVariant="MMFF94s")
        if mmff_props is None:
            raise RuntimeError(f"MMFF94s parameterization failed for {name} ({sdf_path})")
        conf = rd_lig.GetConformer()
        lig_pos_nm_init = np.array(
            [[conf.GetAtomPosition(i).x * 0.1, conf.GetAtomPosition(i).y * 0.1, conf.GetAtomPosition(i).z * 0.1]
             for i in range(rd_lig.GetNumAtoms())],
            dtype=float,
        )

        before = measure_contacts(prot_atoms, prot_pos_nm_init, rd_lig, lig_pos_nm_init)

        system = ff.createSystem(
            modeller.topology,
            nonbondedMethod=app.CutoffNonPeriodic,
            nonbondedCutoff=1.2 * unit.nanometers,
            constraints=None,
        )
        nb_force = next(f for f in system.getForces() if isinstance(f, mm.NonbondedForce))
        gb_force = next((f for f in system.getForces() if isinstance(f, mm.CustomGBForce)), None)

        ca_restraint = mm.CustomExternalForce("0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
        ca_restraint.addGlobalParameter("k", 50.0)
        ca_restraint.addPerParticleParameter("x0")
        ca_restraint.addPerParticleParameter("y0")
        ca_restraint.addPerParticleParameter("z0")
        for idx, (_, _, a_name, _) in enumerate(prot_atoms):
            if a_name == "CA":
                x0, y0, z0 = prot_pos_nm_init[idx]
                ca_restraint.addParticle(idx, [x0, y0, z0])
        system.addForce(ca_restraint)

        gb_template = {}
        if gb_force is not None:
            for idx, (_, _, _, elem) in enumerate(prot_atoms):
                if elem not in gb_template:
                    gb_template[elem] = list(gb_force.getParticleParameters(idx))

        lig_bond_force = mm.HarmonicBondForce()
        n_lig = rd_lig.GetNumAtoms()
        for i in range(n_lig):
            atom = rd_lig.GetAtomWithIdx(i)
            sym = atom.GetSymbol().upper()
            system.addParticle(atom.GetMass())
            q = float(mmff_props.GetMMFFPartialCharge(i))
            if sym not in LJ_PARAMS:
                raise ValueError(f"Unsupported ligand element for LJ_PARAMS: {sym!r}")
            sigma, eps = LJ_PARAMS[sym]
            nb_force.addParticle(q, sigma, eps)
            if gb_force is not None:
                if sym not in gb_template:
                    raise ValueError(f"Unsupported ligand element for GBn2 template: {sym!r}")
                gparams = list(gb_template[sym])
                gparams[0] = q
                gb_force.addParticle(gparams)

        bond_pairs = []
        for b in rd_lig.GetBonds():
            i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
            d0 = float(np.linalg.norm(lig_pos_nm_init[i] - lig_pos_nm_init[j]))
            lig_bond_force.addBond(n_prot + i, n_prot + j, d0, 200000.0)
            bond_pairs.append((i, j))
            nb_force.addException(n_prot + i, n_prot + j, 0.0, 1.0, 0.0)

        adj = {i: [] for i in range(n_lig)}
        for i, j in bond_pairs:
            adj[i].append(j)
            adj[j].append(i)
        seen_12 = {(min(i, j), max(i, j)) for i, j in bond_pairs}
        seen_13 = set()
        for j in range(n_lig):
            nbrs = adj[j]
            for a in range(len(nbrs)):
                for b in range(a + 1, len(nbrs)):
                    i, k = min(nbrs[a], nbrs[b]), max(nbrs[a], nbrs[b])
                    if (i, k) not in seen_13 and (i, k) not in seen_12:
                        seen_13.add((i, k))
                        d0 = float(np.linalg.norm(lig_pos_nm_init[i] - lig_pos_nm_init[k]))
                        lig_bond_force.addBond(n_prot + i, n_prot + k, d0, 50000.0)
                        nb_force.addException(n_prot + i, n_prot + k, 0.0, 1.0, 0.0)

        ri = rd_lig.GetRingInfo()
        for rset in [set(r) for r in ri.AtomRings()]:
            rlist = sorted(rset)
            for a in range(len(rlist)):
                for b in range(a + 1, len(rlist)):
                    i, k = rlist[a], rlist[b]
                    if (i, k) not in seen_13 and k not in adj[i]:
                        d0 = float(np.linalg.norm(lig_pos_nm_init[i] - lig_pos_nm_init[k]))
                        lig_bond_force.addBond(n_prot + i, n_prot + k, d0, 20000.0)

        system.addForce(lig_bond_force)

        integrator = mm.LangevinMiddleIntegrator(300 * unit.kelvin, 1.0 / unit.picosecond, 0.002 * unit.picoseconds)
        context = mm.Context(system, integrator, platform, props_cpu)
        context.setPositions(np.vstack([prot_pos_nm_init, lig_pos_nm_init]) * unit.nanometers)

        mm.LocalEnergyMinimizer.minimize(
            context,
            tolerance=10.0 * unit.kilojoule_per_mole / unit.nanometer,
            maxIterations=500,
        )
        state = context.getState(getPositions=True, getEnergy=True)
        final_pos = np.array(state.getPositions(asNumpy=True).value_in_unit(unit.nanometers), dtype=float)
        prot_pos_final = final_pos[:n_prot]
        lig_pos_final = final_pos[n_prot:]
        pe_kj = float(state.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole))

        after = measure_contacts(prot_atoms, prot_pos_final, rd_lig, lig_pos_final)
        heavy_idx = [a.GetIdx() for a in rd_lig.GetAtoms() if a.GetSymbol() != "H"]
        lig_rmsd_A = float(
            np.sqrt(np.mean(np.sum(((lig_pos_final[heavy_idx] - lig_pos_nm_init[heavy_idx]) * 10.0) ** 2, axis=1)))
        )

        rows.append(
            {
                "Name": name,
                "Parent": rec["Parent"],
                "Core_Type": rec["Core_Type"],
                "TRP512_Vector": rec["TRP512_Vector"],
                "lig_rmsd_A": round(lig_rmsd_A, 3),
                "before_clashes": before["clashes_lt_2.2A"],
                "after_clashes": after["clashes_lt_2.2A"],
                "before_arg337_A": before["arg337_polar_min_A"],
                "after_arg337_A": after["arg337_polar_min_A"],
                "before_glu551_A": before["glu551_polar_min_A"],
                "after_glu551_A": after["glu551_polar_min_A"],
                "after_cys377_sg_A": after["cys377_sg_to_ligC_min_A"],
                "before_trp512_indole_A": before["trp512_indole_min_A"],
                "after_trp512_indole_A": after["trp512_indole_min_A"],
                "TRP512_lt_4A": bool(after["trp512_indole_min_A"] < 4.0),
                # Uncalibrated/non-comparable coarse geometry-QC energy only
                "GBn2_PE_kJ_mol_UNCALIBRATED": round(pe_kj, 1),
            }
        )
        print(
            f"[{name}] RMSD={lig_rmsd_A:.3f}A | clashes {before['clashes_lt_2.2A']}->{after['clashes_lt_2.2A']} | "
            f"ARG337={after['arg337_polar_min_A']}A | GLU551={after['glu551_polar_min_A']}A | "
            f"TRP512={before['trp512_indole_min_A']}->{after['trp512_indole_min_A']}A",
            flush=True,
        )

    out_csv.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(out_csv, index=False)
    print(f"Saved {out_csv} in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
