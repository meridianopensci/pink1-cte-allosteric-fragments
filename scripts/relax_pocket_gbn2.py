# /// script
# requires-python = ">=3.10"
# dependencies = ["rdkit>=2023.9", "openmm>=8.0", "pandas>=2.0", "numpy>=1.24"]
# ///
"""Coarse OpenMM GBn2 geometry-QC relaxation on 5-ligand CTE poses (full 115-581 PINK1).

Note: Outputs (including GBn2_PE_kJ_mol_UNCALIBRATED) are uncalibrated, non-comparable
coarse geometry-QC metrics (ad hoc MMFF94s charges, generic element LJ,
cloned protein GBn2 parameters, 500-iteration minimization without convergence
check, and ARG337:CZ inclusion), not thermodynamic binding energies.
"""
import json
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
LIG_JSON = ROOT / "data" / "structures" / "ligands.json"
OUT_CSV = ROOT / "data" / "docking" / "dynamics" / "gbn2_pocket_relaxation.csv"
OUT_JSON = ROOT / "data" / "docking" / "dynamics" / "gbn2_pocket_relaxation.json"
OUT_CSV.parent.mkdir(parents=True, exist_ok=True)

LIGANDS = ["CID_5396150", "BC_Ind_N9", "BC_ImPy_N9", "Urolithin_A", "CID_13698516"]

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

    clash_pairs = []
    for r_id, r_name, a_name, pc in ph:
        for l_idx, sym, lc in lh:
            d = float(np.linalg.norm(pc - lc))
            if d < 2.2:
                clash_pairs.append(f"{r_name}{r_id}:{a_name}-L{l_idx}({sym})={d:.2f}A")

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
        "clashes_lt_2.2A": len(clash_pairs),
        "clash_pairs": clash_pairs,
        "arg337_polar_min_A": round(min(float(np.linalg.norm(pc - lc)) for pc in arg_pts for lc in l_pol), 3),
        "glu551_polar_min_A": round(min(float(np.linalg.norm(pc - lc)) for pc in glu_pts for lc in l_pol), 3),
        "cys377_sg_to_ligC_min_A": round(min(float(np.linalg.norm(cys_sg[0] - lc)) for lc in l_carb), 3),
        "trp512_indole_min_A": round(min(float(np.linalg.norm(pc - lc)) for pc in trp_ind for lc in l_all), 3),
    }


def main():
    t0 = time.time()
    lig_meta = json.loads(LIG_JSON.read_text(encoding="utf-8"))
    pdb = app.PDBFile(str(PROT_PDB))
    ff = app.ForceField("amber14-all.xml", "implicit/gbn2.xml")
    modeller = app.Modeller(pdb.topology, pdb.positions)
    modeller.addHydrogens(ff, pH=7.4)
    print(f"Prepared protein 115-581: {modeller.topology.getNumAtoms()} atoms in {time.time()-t0:.1f}s", flush=True)

    prot_atoms = []
    for res in modeller.topology.residues():
        r_id = int(res.id)
        r_name = res.name.strip()
        for atom in res.atoms():
            elem = atom.element.symbol.upper() if atom.element else "C"
            prot_atoms.append((r_id, r_name, atom.name.strip(), elem))

    prot_pos_nm_init = np.array(modeller.positions.value_in_unit(unit.nanometers), dtype=float)
    n_prot = len(prot_atoms)

    platform = mm.Platform.getPlatformByName("CPU")
    props_cpu = {"Threads": "2"}

    summary_rows = []
    detail_dict = {}

    for name in LIGANDS:
        info = lig_meta[name]
        pose_path = ROOT / info["pose_pdb"]
        raw_lig = Chem.MolFromPDBFile(str(pose_path), removeHs=False, sanitize=False)
        tmpl = Chem.MolFromSmiles(info["smiles"])
        rd_lig = AllChem.AssignBondOrdersFromTemplate(tmpl, raw_lig)
        Chem.SanitizeMol(rd_lig)
        rd_lig = Chem.AddHs(rd_lig, addCoords=True)

        mmff_props = AllChem.MMFFGetMoleculeProperties(rd_lig, mmffVariant="MMFF94s")
        if mmff_props is None:
            raise RuntimeError(f"MMFF94s parameterization failed for {name} ({pose_path})")
        conf = rd_lig.GetConformer()
        lig_pos_nm_init = np.array(
            [[conf.GetAtomPosition(i).x * 0.1, conf.GetAtomPosition(i).y * 0.1, conf.GetAtomPosition(i).z * 0.1]
             for i in range(rd_lig.GetNumAtoms())],
            dtype=float,
        )

        before = measure_contacts(prot_atoms, prot_pos_nm_init, rd_lig, lig_pos_nm_init)

        # Build OpenMM GBn2 system for protein + ligand
        system = ff.createSystem(
            modeller.topology,
            nonbondedMethod=app.CutoffNonPeriodic,
            nonbondedCutoff=1.2 * unit.nanometers,
            constraints=None,
        )

        nb_force = None
        gb_force = None
        for f in system.getForces():
            if isinstance(f, mm.NonbondedForce):
                nb_force = f
            elif isinstance(f, mm.CustomGBForce):
                gb_force = f

        # Weak backbone CA restraints (50 kJ/mol/nm^2) outside flexible pocket side chains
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

        # Map element -> template protein particle index in CustomGBForce
        gb_template = {}
        if gb_force is not None:
            for idx, (_, _, _, elem) in enumerate(prot_atoms):
                if elem not in gb_template:
                    gb_template[elem] = list(gb_force.getParticleParameters(idx))

        # Add ligand particles to system, NonbondedForce, and GBn2 CustomGBForce
        lig_bond_force = mm.HarmonicBondForce()
        n_lig = rd_lig.GetNumAtoms()
        for i in range(n_lig):
            atom = rd_lig.GetAtomWithIdx(i)
            sym = atom.GetSymbol().upper()
            mass = atom.GetMass()
            p_idx = system.addParticle(mass)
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

        # Bonded 1-2 and 1-3 + ring 1-4 stiffness for ligand internal geometry
        bond_pairs = []
        for b in rd_lig.GetBonds():
            i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
            d0 = float(np.linalg.norm(lig_pos_nm_init[i] - lig_pos_nm_init[j]))
            lig_bond_force.addBond(n_prot + i, n_prot + j, d0, 200000.0)
            bond_pairs.append((i, j))
            nb_force.addException(n_prot + i, n_prot + j, 0.0, 1.0, 0.0)

        # 1-3 angle restraints
        adj = {i: [] for i in range(n_lig)}
        for i, j in bond_pairs:
            adj[i].append(j)
            adj[j].append(i)
        seen_13 = set()
        for j in range(n_lig):
            nbrs = adj[j]
            for a in range(len(nbrs)):
                for b in range(a + 1, len(nbrs)):
                    i, k = min(nbrs[a], nbrs[b]), max(nbrs[a], nbrs[b])
                    if (i, k) not in seen_13:
                        seen_13.add((i, k))
                        d0 = float(np.linalg.norm(lig_pos_nm_init[i] - lig_pos_nm_init[k]))
                        lig_bond_force.addBond(n_prot + i, n_prot + k, d0, 50000.0)
                        nb_force.addException(n_prot + i, n_prot + k, 0.0, 1.0, 0.0)

        # Ring planarity 1-4 restraints (only for atoms sharing a ring)
        ri = rd_lig.GetRingInfo()
        ring_sets = [set(r) for r in ri.AtomRings()]
        for rset in ring_sets:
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
        all_pos = np.vstack([prot_pos_nm_init, lig_pos_nm_init])
        context.setPositions(all_pos * unit.nanometers)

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

        row = {
            "Name": name,
            "lig_rmsd_A": round(lig_rmsd_A, 3),
            "before_clashes": before["clashes_lt_2.2A"],
            "after_clashes": after["clashes_lt_2.2A"],
            "before_arg337_A": before["arg337_polar_min_A"],
            "after_arg337_A": after["arg337_polar_min_A"],
            "before_glu551_A": before["glu551_polar_min_A"],
            "after_glu551_A": after["glu551_polar_min_A"],
            "after_cys377_sg_A": after["cys377_sg_to_ligC_min_A"],
            "after_trp512_indole_A": after["trp512_indole_min_A"],
            "GBn2_PE_kJ_mol_UNCALIBRATED": round(pe_kj, 1),
        }
        summary_rows.append(row)
        detail_dict[name] = {"before": before, "after": after, "lig_rmsd_A": round(lig_rmsd_A, 3)}
        print(f"[{name}] RMSD={lig_rmsd_A:.3f} A | clashes {before['clashes_lt_2.2A']}->{after['clashes_lt_2.2A']} | ARG337 {before['arg337_polar_min_A']}->{after['arg337_polar_min_A']} A | GLU551 {before['glu551_polar_min_A']}->{after['glu551_polar_min_A']} A", flush=True)

    df = pd.DataFrame(summary_rows)
    df.to_csv(OUT_CSV, index=False)
    OUT_JSON.write_text(json.dumps(detail_dict, indent=2), encoding="utf-8")
    print(f"\nGBn2 relaxation finished in {time.time() - t0:.1f}s -> {OUT_CSV}")


if __name__ == "__main__":
    main()
