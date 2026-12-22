# /// script
# requires-python = ">=3.10,<3.14"
# dependencies = [
#   "meeko>=0.5,<1.0",
#   "gemmi>=0.6,<0.7.5",
#   "rdkit>=2023.9,<2027.0",
#   "biopython>=1.81,<2.0",
#   "scipy>=1.11,<2.0",
#   "pandas>=2.0,<4.0",
#   "numpy>=1.24,<3.0",
#   "openmm>=8.2,<9.0",
#   "pdbfixer>=1.9,<2.0",
#   "dimorphite_dl>=2.0,<3.0",
# ]
# ///
"""Multi-structure ensemble AutoDock Vina 1.2.5 docking QC benchmark.

Evaluates the 8-compound priority panel across:
  - AlphaFold apo PINK1 (115-581): CTE and ATP boxes
  - 4 open human PINK1-TOM cryo-EM chains (9EIH_A, 9EIH_B, 9EII_B, 9EIJ_B): CTE box
  - AlphaFold holo PINK1 + Vina-docked ATP4- and coordinated Mg2+ (AF_ATP_Mg): CTE and ATP boxes
with both ``vina`` and ``vinardo`` scoring functions (8 x 8 x 2 = 128 runs).

Key QC and archival features:
  - Archives all 6 prepared receptor PDBQT files in ``data/docking/vina/receptors_ensemble/``
    (protonated at pH 7.4 via PDBFixer + OpenMM ff14SB Modeller.addHydrogens) and all 128 top
    docked poses (.pdbqt with polar HD + named heavy-atom .sdf) in ``data/docking/vina/poses_ensemble/``.
  - Selects each ligand's global lowest-energy conformer from 200 converged ETKDGv3 + aqueous
    MMFF94s (dielectric=78.4) conformers (selecting the equatorial THP chair for BC_ImPy_Lac_C2_THP)
    and reports both aqueous (primary) and gas-phase (secondary) DeltaE_strain_kcal.
  - Builds AF_ATP_Mg with a >= 3.05 A Mg2+-P exclusion floor and >= 2.60 A Mg2+-other-ATP floor;
    note that Vina/Vinardo scoring omits Coulombic electrostatics (Mg maps to neutral XS_TYPE_Met_D,
    radius 1.2 A; ATP4- Gasteiger partial charges are ignored), so AF_ATP_Mg models steric/H-bond
    occlusion rather than electrostatic repulsion or metal coordination.
  - Self-contained strict pH 7.4 directional H-bond audit preserving exact Vina PDBQT polar HD
    coordinates on ligands and exact OpenMM ff14SB polar H coordinates on receptors (backbone N-H
    and HID/HIE tautomers preserved), chemically filtered ligand acceptors, discrete clash-free
    bond-axis torsion sampling for rotatable protein sidechain donors (SER/THR/TYR -OH 1-fold and
    rigid coupled LYS -NH3+ 3-fold, checking both heavy atoms and ligand polar HD >= 1.80 A),
    per-(prot_key, lig_atom, direction) + per-donor-H deduplication, and cross-atom bidirectional
    H...H collision rejection (< 1.80 A) across all opposite-direction hits sharing a protein atom.
  - Mass-weighted COM_to_BoxCenter_A, Vina 0.375 A grid half-box wall flag (MaxAxis_A >= 10.85 A
    against true 59 x 0.375 / 2 = 11.0625 A wall), and descriptive Pocket_Zone + tightened
    In_Latch_Pocket classification.
  - Ligand pH 7.4 microstate & tautomer QC via dimorphite_dl (pH 7.0-7.8, precision=1.0,
    deprotonated-first unranked; known rule artifacts documented in Report 16) + RDKit TautomerEnumerator.
"""

from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import warnings
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from Bio.Align import PairwiseAligner
from Bio.Data.PDBData import protein_letters_3to1
from Bio.PDB import Atom, Chain, MMCIFParser, Model, PDBIO, PDBParser, Residue, Select, Structure, Superimposer
from meeko import MoleculePreparation, PDBQTMolecule, PDBQTWriterLegacy, RDKitMolCreate
from openmm import app
from pdbfixer import PDBFixer
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms
from rdkit.Chem.MolStandardize import rdMolStandardize
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parent.parent

# Input paths
AF_PDB = ROOT / "data" / "structures" / "PINK1_115_581.pdb"
AF_CIF = ROOT / "data" / "structures" / "AF-Q9BXM7-F1-model_v6.cif"
EXP_DIR = ROOT / "data" / "structures" / "experimental"
COMPOUNDS_CSV = ROOT / "data" / "ligands" / "compounds.csv"
ANALOGS_CSV = ROOT / "data" / "ligands" / "trp512_nextgen_analogs.csv"

# Output paths (new ensemble docking QC outputs only - never overwrite legacy v1.0.1 CSVs)
OUT_DIR = ROOT / "data" / "docking" / "vina"
OUT_CSV = OUT_DIR / "ensemble_docking_qc.csv"
POSE_DIR = OUT_DIR / "poses_ensemble"
RECEPTOR_CACHE_DIR = OUT_DIR / "receptors_ensemble"

# Priority 8-compound panel
PANEL_COMPOUNDS = [
    "BC_Ind_N9",
    "BC_ImPy_N9",
    "BC_Bzt_N9",
    "CID_5396150",
    "Urolithin_A",
    "CID_13698516",
]
PANEL_ANALOGS = [
    "BC_ImPy_Lac_C2_THP",
    "BC_Ind_Lac_C3_cPr",
]

# Cryo-EM open human PINK1-TOM ensemble
CRYOEM_CHAINS = [
    ("9EIH_A", EXP_DIR / "9EIH.cif", "A"),
    ("9EIH_B", EXP_DIR / "9EIH.cif", "B"),
    ("9EII_B", EXP_DIR / "9EII.cif", "B"),
    ("9EIJ_B", EXP_DIR / "9EIJ.cif", "B"),
]

# Full 8 receptor/box pairs
RECEPTOR_BOX_PAIRS = [
    ("AF", "CTE"),
    ("AF", "ATP"),
    ("9EIH_A", "CTE"),
    ("9EIH_B", "CTE"),
    ("9EII_B", "CTE"),
    ("9EIJ_B", "CTE"),
    ("AF_ATP_Mg", "CTE"),
    ("AF_ATP_Mg", "ATP"),
]

# Docking parameters
RES_MIN = 115
RES_MAX = 581
CTE_CENTER = [5.86, 10.66, 20.55]
ATP_CENTER = [15.58, 0.69, -3.36]
BOX_CENTERS = {"CTE": CTE_CENTER, "ATP": ATP_CENTER}
BOX_SIZE = [22.0, 22.0, 22.0]
VINA_GRID_SPACING_A = 0.375
VINA_TRUE_HALF_BOX_A = int(np.ceil(BOX_SIZE[0] / VINA_GRID_SPACING_A)) * VINA_GRID_SPACING_A / 2.0  # 11.0625 A
BOX_WALL_AXIS_THRESHOLD_A = 10.85
EXHAUSTIVENESS = 16
SEED = 42
VINA_CPU = 0
SCORERS = ["vina", "vinardo"]
NUM_MODES = 9

# Strain & H-bond parameters
STRAIN_NUM_CONFS = 200
MMFF_DIELECTRIC_AQ = 78.4
MMFF_DIELECTRIC_VAC = 1.0
STRAIN_FLAG_THRESHOLD_KCAL = 3.0
HBOND_DIST_MIN = 2.45
HBOND_DIST_MAX = 3.55
HBOND_MIN_ANGLE_DEG = 120.0
HBOND_COLLISION_HH_A = 1.80
HBOND_ROT_CLASH_A = 1.80

# Key CTE residues for heavy-atom proximity and H-bond pocket padding
KEY_RESIDUES = (337, 375, 377, 512, 551)

# ATP4- SMILES (dominant physiological pH 7.4 tetraanion)
ATP4_SMILES = (
    "Nc1ncnc2c1ncn2[C@@H]1O[C@H](COP(=O)([O-])OP(=O)([O-])OP(=O)([O-])[O-])"
    "[C@@H](O)[C@H]1O"
)
HOLO_CSV_SOURCE = "AF + Vina-docked ATP4- + Mg2+ (steric/H-bond blocker)"
HOLO_META_SOURCE = (
    "Vina-docked ATP4- + Mg2+ steric/H-bond blocker "
    "(Boltz-2 ATP_Mg models rejected: complex_pLDDT 0.301-0.316, pTM 0.550-0.593, core RMSD 17.5-23.4 A)"
)
ELECTROSTATICS_NOTE = (
    "AutoDock Vina/Vinardo omit Coulombic electrostatics: Mg2+ maps to neutral XS_TYPE_Met_D "
    "(VDW radius 1.2 A) and ATP4- Gasteiger partial charges are ignored (formal -4 e, 3-decimal "
    "PDBQT charge sum residual ~0.002 e). AF_ATP_Mg therefore models steric and H-bond occlusion."
)


class ProteinResidueRangeSelect(Select):
    """Select standard protein residues within [RES_MIN, RES_MAX] containing CA."""

    def accept_residue(self, residue):
        return (
            residue.id[0] == " "
            and RES_MIN <= residue.id[1] <= RES_MAX
            and "CA" in residue
        )


def _write_text_lf(path: Path, text: str) -> None:
    """Write UTF-8 text using canonical LF line endings across all platforms."""
    normalized = text.replace("\r\n", "\n").replace("\r", "\n")
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(normalized)


def _normalize_file_lf(path: Path) -> None:
    """Normalize an existing UTF-8 file on disk to LF line endings."""
    raw = path.read_text(encoding="utf-8")
    _write_text_lf(path, raw)


def _file_sha256(path: Path) -> str:
    """Compute SHA-256 hex digest of a file on disk."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def find_vina_binary() -> str:
    env_bin = os.environ.get("VINA_BIN")
    if env_bin:
        if Path(env_bin).exists():
            return env_bin
        raise FileNotFoundError(f"VINA_BIN environment variable points to missing path: {env_bin}")
    which_bin = shutil.which("vina") or shutil.which("vina.exe")
    if which_bin:
        return which_bin
    raise FileNotFoundError(
        "AutoDock Vina binary not found. Put `vina` on PATH or set the VINA_BIN environment variable."
    )


def find_mk_prepare_receptor() -> str:
    scripts_dir = Path(sys.executable).parent
    for cand in (
        scripts_dir / "mk_prepare_receptor.exe",
        scripts_dir / "mk_prepare_receptor",
        scripts_dir / "mk_prepare_receptor.py",
    ):
        if cand.exists():
            return str(cand)
    which_bin = shutil.which("mk_prepare_receptor") or shutil.which("mk_prepare_receptor.py")
    if which_bin:
        return which_bin
    raise FileNotFoundError("mk_prepare_receptor not found in environment.")


def load_priority_panel() -> pd.DataFrame:
    """Load the 8-compound priority panel from compounds.csv and trp512_nextgen_analogs.csv."""
    df_cmp = pd.read_csv(COMPOUNDS_CSV).set_index("Name")
    df_ana = pd.read_csv(ANALOGS_CSV).set_index("Name")

    records = []
    for name in PANEL_COMPOUNDS:
        if name not in df_cmp.index:
            raise KeyError(f"Compound {name!r} not found in {COMPOUNDS_CSV}")
        smi = str(df_cmp.loc[name, "SMILES"]).strip()
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            raise ValueError(f"Invalid SMILES for {name}: {smi}")
        records.append(
            {
                "Name": name,
                "Source": "compounds.csv",
                "SMILES": smi,
                "HeavyAtoms": int(mol.GetNumHeavyAtoms()),
            }
        )

    for name in PANEL_ANALOGS:
        if name not in df_ana.index:
            raise KeyError(f"Analog {name!r} not found in {ANALOGS_CSV}")
        smi = str(df_ana.loc[name, "SMILES"]).strip()
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            raise ValueError(f"Invalid SMILES for {name}: {smi}")
        records.append(
            {
                "Name": name,
                "Source": "trp512_nextgen_analogs.csv",
                "SMILES": smi,
                "HeavyAtoms": int(mol.GetNumHeavyAtoms()),
            }
        )

    return pd.DataFrame(records)


def _align_chain_to_af(af_res: list, target_res: list) -> tuple[Superimposer, float, int, int, tuple[int, int], int]:
    """Globally align target chain to AF (115-581), filter to uniform median offset, and compute CA superposition.

    Filtering aligned pairs to ``ra.id[1] - rt.id[1] == median_offset`` removes single-residue
    gapped alignment artifacts (e.g. AF PRO212 <-> cryo-EM PRO176) prior to superposition.

    Returns (superimposer, rmsd, n_aligned, median_offset, (raw_min_offset, raw_max_offset), n_dropped).
    """
    af_seq = "".join(protein_letters_3to1.get(r.get_resname().strip(), "X") for r in af_res)
    tgt_seq = "".join(protein_letters_3to1.get(r.get_resname().strip(), "X") for r in target_res)

    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -5
    aligner.extend_gap_score = -0.5
    aln = aligner.align(af_seq, tgt_seq)[0]

    raw_pairs = []
    raw_offsets = []
    for (a0, a1), (t0, t1) in zip(*aln.aligned):
        for d in range(a1 - a0):
            ra = af_res[a0 + d]
            rt = target_res[t0 + d]
            off = int(ra.id[1] - rt.id[1])
            raw_pairs.append((ra["CA"], rt["CA"], off))
            raw_offsets.append(off)

    if len(raw_pairs) < 50:
        raise RuntimeError(f"Insufficient aligned C-alpha atoms ({len(raw_pairs)}) for superposition.")

    median_offset = int(round(float(np.median(raw_offsets))))
    raw_offset_range = (int(min(raw_offsets)), int(max(raw_offsets)))
    af_ca = [a for a, _, off in raw_pairs if off == median_offset]
    tgt_ca = [t for _, t, off in raw_pairs if off == median_offset]
    n_dropped = len(raw_pairs) - len(af_ca)

    if len(af_ca) < 50:
        raise RuntimeError(
            f"Insufficient uniform-offset aligned C-alpha atoms ({len(af_ca)}, offset={median_offset})."
        )

    sup = Superimposer()
    sup.set_atoms(af_ca, tgt_ca)
    return sup, float(sup.rms), len(af_ca), median_offset, raw_offset_range, n_dropped


def _build_remapped_chain_a_structure(src_chain, offset: int, struct_id: str) -> Structure.Structure:
    """Create a fresh Structure with chain ID 'A', shifted UniProt IDs in [115, 581], standard residues."""
    new_struct = Structure.Structure(struct_id)
    new_model = Model.Model(0)
    new_chain = Chain.Chain("A")
    seen_resids = set()

    for res in src_chain:
        if res.id[0] != " " or "CA" not in res:
            continue
        new_resid = int(res.id[1]) + offset
        if not (RES_MIN <= new_resid <= RES_MAX):
            continue
        if new_resid in seen_resids:
            continue
        seen_resids.add(new_resid)
        res_copy = res.copy()
        res_copy.id = (" ", new_resid, " ")
        new_chain.add(res_copy)

    new_model.add(new_chain)
    new_struct.add(new_model)
    return new_struct


def prepare_superposed_cryoem_pdb(
    af_res: list,
    cif_path: Path,
    chain_id: str,
    label: str,
    out_pdb: Path,
) -> tuple[Structure.Structure, dict[str, Any]]:
    """Superpose a cryo-EM chain onto AF (115-581), remap to chain A (115-581), save PDB."""
    parser = MMCIFParser(QUIET=True)
    exp_struct = parser.get_structure(label, str(cif_path))
    ch = exp_struct[0][chain_id]
    exp_res = [r for r in ch if r.id[0] == " " and "CA" in r]

    sup, rmsd, n_aln, offset, raw_offset_range, n_dropped = _align_chain_to_af(af_res, exp_res)
    sup.apply(list(ch.get_atoms()))

    remapped = _build_remapped_chain_a_structure(ch, offset=offset, struct_id=label)
    io_obj = PDBIO()
    io_obj.set_structure(remapped)
    io_obj.save(str(out_pdb), ProteinResidueRangeSelect())

    n_saved = len(list(remapped[0]["A"].get_residues()))
    meta = {
        "receptor": label,
        "cif": cif_path.name,
        "orig_chain": chain_id,
        "aligned_ca": n_aln,
        "dropped_offset_outliers": n_dropped,
        "ca_rmsd_A": round(rmsd, 3),
        "resid_offset_applied": offset,
        "raw_offset_range": raw_offset_range,
        "saved_residues": n_saved,
    }
    return remapped, meta


def pdb_to_receptor_pdbqt(pdb_path: Path, pdbqt_path: Path, work_dir: Path, tag: str) -> tuple[Path, Structure.Structure]:
    """Fix missing sidechains, add force-field-relaxed pH 7.4 Hs (ff14SB), and export PDBQT via Meeko.

    Using OpenMM ``Modeller.addHydrogens(ForceField('amber14/protein.ff14SB.xml'), pH=7.4)``
    avoids the distorted, un-minimized amide N-H geometry produced by ``PDBFixer.addMissingHydrogens``
    without a force field. Returns ``(prot_pdb_path, post_pdbfixer_heavy_struct)``.
    """
    fixer = PDBFixer(filename=str(pdb_path))
    fixer.findMissingResidues()
    fixer.missingResidues = {}
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()

    ff = app.ForceField("amber14/protein.ff14SB.xml")
    modeller = app.Modeller(fixer.topology, fixer.positions)
    modeller.addHydrogens(ff, pH=7.4)

    prot_pdb = work_dir / f"{tag}_ph74.pdb"
    with open(prot_pdb, "w", encoding="utf-8", newline="\n") as fh:
        app.PDBFile.writeFile(modeller.topology, modeller.positions, fh, keepIds=True)

    # Parse back post-PDBFixer structure (chain A, heavy atoms + ff14SB polar Hs cleanly synced)
    pdb_parser = PDBParser(QUIET=True)
    fixed_struct = pdb_parser.get_structure(tag, str(prot_pdb))

    mk_rec = find_mk_prepare_receptor()
    base_cmd = [sys.executable, mk_rec] if mk_rec.endswith(".py") else [mk_rec]
    attempts = [
        ("primary", base_cmd + ["--read_pdb", str(prot_pdb), "-a", "-p", str(pdbqt_path)]),
        ("forgive_extra_bonds", base_cmd + ["--read_pdb", str(prot_pdb), "-a", "--forgive_extra_bonds", "-p", str(pdbqt_path)]),
    ]
    errors = []
    for mode, cmd in attempts:
        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode == 0:
            _normalize_file_lf(pdbqt_path)
            if mode != "primary":
                print(f"[Receptor] {tag}: mk_prepare_receptor succeeded with {mode}.", flush=True)
            return prot_pdb, fixed_struct
        errors.append(f"{mode} stderr:\n{res.stderr}")

    # Fallback for Meeko 0.5 CLI (-o <prefix> -p)
    prefix = work_dir / f"{tag}_meeko"
    cmd_fb = base_cmd + ["--read_pdb", str(prot_pdb), "-a", "--forgive_extra_bonds", "-o", str(prefix), "-p"]
    res_fb = subprocess.run(cmd_fb, capture_output=True, text=True)
    if res_fb.returncode == 0:
        shutil.move(str(prefix.with_suffix(".pdbqt")), str(pdbqt_path))
        _normalize_file_lf(pdbqt_path)
        print(f"[Receptor] {tag}: mk_prepare_receptor succeeded with meeko05_forgive_extra_bonds.", flush=True)
        return prot_pdb, fixed_struct
    errors.append(f"fallback stderr:\n{res_fb.stderr}")
    raise RuntimeError(f"mk_prepare_receptor failed for {tag}:\n" + "\n".join(errors))


def _heavy_coords_from_residue(res) -> np.ndarray:
    coords = []
    for a in res.get_atoms():
        el = (a.element or "").strip().upper()
        if el != "H":
            coords.append(a.get_coord())
    return np.asarray(coords, dtype=float) if coords else np.empty((0, 3), dtype=float)


def _strip_pdbqt_flex_tags_as_hetatm(pdbqt_str: str, chain_id: str = "C", res_name: str = "ATP", res_seq: int = 601) -> list[str]:
    """Convert ligand PDBQT text to rigid HETATM lines with fixed chain/resname/resseq."""
    lines = []
    drop_prefixes = ("ROOT", "ENDROOT", "BRANCH", "ENDBRANCH", "TORSDOF", "REMARK", "MODEL", "ENDMDL")
    for line in pdbqt_str.splitlines():
        if not line.strip():
            continue
        if line.startswith(drop_prefixes):
            continue
        if line.startswith(("ATOM  ", "HETATM")):
            body = list(line)
            if len(body) < 79:
                body.extend([" "] * (79 - len(body)))
            s = "".join(body)
            out_line = (
                "HETATM"
                + s[6:17]
                + f"{res_name:>3s} "
                + f"{chain_id:1s}"
                + f"{res_seq:4d}"
                + s[26:]
            )
            lines.append(out_line)
    return lines


def _format_mg_pdbqt_line(coord: np.ndarray, serial: int = 9999, chain_id: str = "D", res_seq: int = 602) -> str:
    """Format Mg2+ ion HETATM line with AutoDock type Mg and formal charge +2.000."""
    x, y, z = float(coord[0]), float(coord[1]), float(coord[2])
    return (
        f"HETATM{serial:5d} {'MG':<4s} {'MG':>3s} {chain_id:1s}{res_seq:4d}    "
        f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00     2.000 {'Mg':<2s}"
    )


def _classify_atp_phosphate_atoms(atp_mol: Chem.Mol) -> tuple[list[int], list[int], list[int], list[int]]:
    """Return (terminal_PO_idxs, P_idxs, bridging_POP_O_idxs, other_non_term_PO_idxs)."""
    p_idxs = [a.GetIdx() for a in atp_mol.GetAtoms() if a.GetSymbol() == "P"]
    po_idxs = []
    bridge_o_idxs = []
    for atom in atp_mol.GetAtoms():
        if atom.GetSymbol() != "O":
            continue
        nbs = list(atom.GetNeighbors())
        p_nbs = [n for n in nbs if n.GetSymbol() == "P"]
        if atom.GetDegree() == 1 and len(p_nbs) == 1:
            po_idxs.append(atom.GetIdx())
        elif len(p_nbs) >= 1:
            bridge_o_idxs.append(atom.GetIdx())
    other_idxs = [i for i in range(atp_mol.GetNumAtoms()) if i not in po_idxs and i not in p_idxs]
    return po_idxs, p_idxs, bridge_o_idxs, other_idxs


def _place_mg_coordinating(
    atp_xyz: np.ndarray,
    po_idxs: list[int],
    p_idxs: list[int],
    bridge_o_idxs: list[int],
    other_atp_idxs: list[int],
    asp384_o_pts: np.ndarray,
    af_heavy_coords: np.ndarray,
) -> dict[str, Any]:
    """Place Mg2+ on the ASP384-facing side of the triphosphate chain with physical exclusion floors.

    Enforces:
      - Mg2+ to phosphorus (P): >= 3.05 A (target >= 3.12 A, matching experimental 3.1-3.4 A)
      - Mg2+ to bridging P-O-P oxygens & non-coordinating ATP heavy atoms: >= 2.60 A
      - Mg2+ to terminal PO4 oxygens: >= 2.02 A
      - Mg2+ to AF protein heavy atoms: >= 2.05 A
    All returned distances are computed from the final %.3f-rounded PDBQT coordinates.
    """
    po_pts = atp_xyz[po_idxs]
    p_pts = atp_xyz[p_idxs]
    other_pts = atp_xyz[other_atp_idxs]
    bridge_pts = atp_xyz[bridge_o_idxs]

    d_po_asp = np.linalg.norm(po_pts[:, None, :] - asp384_o_pts[None, :, :], axis=-1)
    chosen_po = po_pts[np.argsort(d_po_asp.min(axis=1))[:2]]
    closest_asp_idx = int(np.argmin(d_po_asp.min(axis=0)))
    anchor_asp = asp384_o_pts[closest_asp_idx : closest_asp_idx + 1]
    targets = np.vstack([chosen_po, anchor_asp])

    # Initialize on the exterior side away from the phosphorus centroid to avoid the P-O-P wedge
    p_ctr = p_pts.mean(axis=0)
    base_x0 = targets.mean(axis=0)
    out_vec = base_x0 - p_ctr
    out_vec /= float(np.linalg.norm(out_vec)) + 1e-8
    starts = [base_x0 + s * out_vec for s in (0.5, 1.2, 2.0)] + [anchor_asp[0] + 2.1 * out_vec]

    def _obj(x: np.ndarray) -> float:
        d_t = np.linalg.norm(targets - x[None, :], axis=-1)
        coord_pen = float(np.sum((d_t - 2.10) ** 2)) * 12.0
        d_af = np.linalg.norm(af_heavy_coords - x[None, :], axis=-1)
        af_clash = float(np.sum(np.maximum(0.0, 2.08 - d_af) ** 2)) * 400.0
        d_po = np.linalg.norm(po_pts - x[None, :], axis=-1)
        po_clash = float(np.sum(np.maximum(0.0, 2.05 - d_po) ** 2)) * 500.0
        d_p = np.linalg.norm(p_pts - x[None, :], axis=-1)
        p_clash = float(np.sum(np.maximum(0.0, 3.12 - d_p) ** 2)) * 1200.0
        d_oth = np.linalg.norm(other_pts - x[None, :], axis=-1)
        oth_clash = float(np.sum(np.maximum(0.0, 2.65 - d_oth) ** 2)) * 800.0
        return coord_pen + af_clash + po_clash + p_clash + oth_clash

    best_res = None
    for x0 in starts:
        res = minimize(_obj, x0, method="Nelder-Mead", options={"maxiter": 2000, "xatol": 1e-4, "fatol": 1e-5})
        if best_res is None or res.fun < best_res.fun:
            best_res = res

    mg_xyz = np.asarray(best_res.x, dtype=float)

    # Hard safety nudge to enforce all physical floors strictly
    for _ in range(200):
        d_af = np.linalg.norm(af_heavy_coords - mg_xyz[None, :], axis=-1)
        d_po = np.linalg.norm(po_pts - mg_xyz[None, :], axis=-1)
        d_p = np.linalg.norm(p_pts - mg_xyz[None, :], axis=-1)
        d_oth = np.linalg.norm(other_pts - mg_xyz[None, :], axis=-1)
        c_af = np.where(d_af < 2.05)[0]
        c_po = np.where(d_po < 2.02)[0]
        c_p = np.where(d_p < 3.05)[0]
        c_oth = np.where(d_oth < 2.60)[0]
        if len(c_af) == 0 and len(c_po) == 0 and len(c_p) == 0 and len(c_oth) == 0:
            break
        shift = np.zeros(3, dtype=float)
        for pts, idxs, floor in (
            (af_heavy_coords, c_af, 2.05),
            (po_pts, c_po, 2.02),
            (p_pts, c_p, 3.05),
            (other_pts, c_oth, 2.60),
        ):
            for idx in idxs:
                vec = mg_xyz - pts[idx]
                nrm = float(np.linalg.norm(vec))
                if nrm > 1e-6:
                    shift += (vec / nrm) * (floor - nrm)
        norm_s = float(np.linalg.norm(shift))
        if norm_s > 0.15:
            shift *= 0.15 / norm_s
        mg_xyz += shift * 0.5

    # Round to exact PDBQT 3-decimal coordinates before measuring all reported metrics
    mg_xyz_r = np.round(mg_xyz, 3)
    d_af_final = np.linalg.norm(af_heavy_coords - mg_xyz_r[None, :], axis=-1)
    d_atp_final = np.linalg.norm(atp_xyz - mg_xyz_r[None, :], axis=-1)
    return {
        "mg_xyz": mg_xyz_r,
        "min_po_A": round(float(np.min(np.linalg.norm(po_pts - mg_xyz_r[None, :], axis=-1))), 3),
        "min_asp384_A": round(float(np.min(np.linalg.norm(asp384_o_pts - mg_xyz_r[None, :], axis=-1))), 3),
        "min_af_A": round(float(np.min(d_af_final)), 3),
        "min_p_A": round(float(np.min(np.linalg.norm(p_pts - mg_xyz_r[None, :], axis=-1))), 3),
        "min_bridge_o_A": round(float(np.min(np.linalg.norm(bridge_pts - mg_xyz_r[None, :], axis=-1))), 3),
        "mg_af_clashes_lt_2.0A": int(np.sum(d_af_final < 2.0)),
        "mg_af_clashes_lt_2.5A": int(np.sum(d_af_final < 2.5)),
        "mg_atp_clashes_lt_2.0A": int(np.sum(d_atp_final < 2.0)),
        "mg_atp_clashes_lt_2.5A": int(np.sum(d_atp_final < 2.5)),
    }


def _split_pdbqt_models(pdbqt_text: str) -> list[str]:
    """Split a multi-model Vina output PDBQT string into individual model blocks."""
    models = []
    cur = []
    in_model = False
    for line in pdbqt_text.splitlines():
        if line.startswith("MODEL"):
            in_model = True
            cur = [line]
        elif line.startswith("ENDMDL"):
            cur.append(line)
            models.append("\n".join(cur) + "\n")
            cur = []
            in_model = False
        elif in_model:
            cur.append(line)
    if not models and pdbqt_text.strip():
        models.append(pdbqt_text)
    return models


def _parse_pdbqt_atom_records(pdbqt_text: str) -> tuple[list[tuple[np.ndarray, str, float]], list[tuple[np.ndarray, str, float]]]:
    """Parse first MODEL of a PDBQT block into (heavy_records, polar_h_records) of (xyz, ad_type, charge)."""
    heavy: list[tuple[np.ndarray, str, float]] = []
    polar_h: list[tuple[np.ndarray, str, float]] = []
    seen_model = False
    for line in pdbqt_text.splitlines():
        if line.startswith("MODEL"):
            if seen_model:
                break
            seen_model = True
            continue
        if line.startswith("ENDMDL"):
            if seen_model:
                break
            continue
        if line.startswith(("ATOM  ", "HETATM")):
            xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=float)
            ad_type = line[77:].strip() if len(line) >= 78 else ""
            q_str = line[66:76].strip() if len(line) >= 76 else "0.0"
            q_val = float(q_str) if q_str else 0.0
            if ad_type in ("HD", "H"):
                polar_h.append((xyz, ad_type, q_val))
            else:
                heavy.append((xyz, ad_type, q_val))
    return heavy, polar_h


def _load_receptor_pdbqt_as_struct(pdbqt_path: Path, struct_id: str) -> Structure.Structure:
    """Parse chain A protein ATOM records (heavy atoms + ff14SB polar HD) from an archived receptor PDBQT."""
    struct = Structure.Structure(struct_id)
    model = Model.Model(0)
    chain = Chain.Chain("A")
    res_map: dict[int, Residue.Residue] = {}
    for line in pdbqt_path.read_text(encoding="utf-8").splitlines():
        if not line.startswith("ATOM  "):
            continue
        ch_id = line[21:22].strip() or "A"
        if ch_id != "A":
            continue
        resname = line[17:20].strip()
        resid = int(line[22:26].strip())
        aname = line[12:16].strip()
        xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=float)
        ad_type = line[77:].strip() if len(line) >= 78 else ""
        elem = _ad_type_to_element(ad_type) if ad_type else aname[:1].upper()
        if resid not in res_map:
            res = Residue.Residue((" ", resid, " "), resname, "")
            chain.add(res)
            res_map[resid] = res
        else:
            res = res_map[resid]
        # Disambiguate rare duplicate H atom names within a residue (e.g. Meeko generic HD names)
        final_name = aname
        suffix = 1
        while final_name in res:
            final_name = f"{aname[:3]}{suffix}"
            suffix += 1
        atom = Atom.Atom(
            name=final_name,
            coord=xyz,
            bfactor=0.0,
            occupancy=1.0,
            altloc=" ",
            fullname=f" {final_name:<3s}"[:4],
            serial_number=int(line[6:11].strip()),
            element=elem,
        )
        res.add(atom)
    model.add(chain)
    struct.add(model)
    return struct


def _ad_type_to_element(ad_type: str) -> str:
    t = ad_type.strip()
    if t in ("A", "C", "CG0", "G0"):
        return "C"
    if t in ("N", "NA", "NS"):
        return "N"
    if t in ("O", "OA", "OS"):
        return "O"
    if t in ("S", "SA"):
        return "S"
    if t in ("H", "HD", "HS"):
        return "H"
    if t in ("P",):
        return "P"
    if t in ("F", "Cl", "Br", "I"):
        return t
    return t[:1].upper()


def _build_holo_atp_mol_h(holo_pdbqt_path: Path) -> Chem.Mol:
    """Reconstruct RDKit ATP4- molecule with exact PDBQT heavy + polar HD coordinates from AF_ATP_Mg.pdbqt."""
    atp_lines = [
        ln for ln in holo_pdbqt_path.read_text(encoding="utf-8").splitlines()
        if ln.startswith("HETATM") and ln[17:20].strip() == "ATP"
    ]
    if not atp_lines:
        raise RuntimeError(f"No ATP HETATM records found in {holo_pdbqt_path}")

    heavy_pdb_lines: list[str] = []
    pdbqt_polar_hs: list[np.ndarray] = []
    serial = 0
    for ln in atp_lines:
        ad_type = ln[77:].strip() if len(ln) >= 78 else ""
        elem = _ad_type_to_element(ad_type)
        x, y, z = float(ln[30:38]), float(ln[38:46]), float(ln[46:54])
        if elem == "H":
            pdbqt_polar_hs.append(np.array([x, y, z], dtype=float))
        else:
            serial += 1
            aname = f"{elem}{serial}"[:4]
            heavy_pdb_lines.append(
                f"HETATM{serial:5d} {aname:<4s} ATP C 601    "
                f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {elem:>2s}"
            )
    heavy_pdb_lines.append("END")

    raw_no_h = Chem.MolFromPDBBlock("\n".join(heavy_pdb_lines), removeHs=True, sanitize=False)
    if raw_no_h is None or raw_no_h.GetNumHeavyAtoms() != 31:
        raise RuntimeError(f"Failed to parse 31 heavy ATP atoms from {holo_pdbqt_path}")
    atp_tmpl = Chem.MolFromSmiles(ATP4_SMILES)
    restored = AllChem.AssignBondOrdersFromTemplate(atp_tmpl, raw_no_h)
    Chem.SanitizeMol(restored)
    restored.SetProp("_Name", "ATP601")

    conf = restored.GetConformer(0)
    heavy_xyz = np.array(
        [[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y, conf.GetAtomPosition(i).z]
         for i in range(restored.GetNumAtoms())],
        dtype=float,
    )
    atp_mol_h = Chem.AddHs(Chem.Mol(restored), addCoords=True)
    h_conf = atp_mol_h.GetConformer(0)

    parent_to_hs: dict[int, list[np.ndarray]] = {}
    for h_xyz in pdbqt_polar_hs:
        dists = np.linalg.norm(heavy_xyz - h_xyz[None, :], axis=-1)
        p_idx = int(np.argmin(dists))
        if dists[p_idx] > 1.35 or restored.GetAtomWithIdx(p_idx).GetSymbol() not in ("N", "O"):
            raise RuntimeError(f"Could not map ATP PDBQT polar HD at {h_xyz} to N/O atom (d={dists[p_idx]:.3f} A).")
        parent_to_hs.setdefault(p_idx, []).append(h_xyz)

    for p_idx, h_coords in parent_to_hs.items():
        rd_h_idxs = [
            nb.GetIdx()
            for nb in atp_mol_h.GetAtomWithIdx(p_idx).GetNeighbors()
            if nb.GetSymbol() == "H"
        ]
        if len(rd_h_idxs) != len(h_coords):
            raise RuntimeError(f"ATP polar H count mismatch on atom {p_idx}: {len(rd_h_idxs)} vs {len(h_coords)}")
        remaining = list(rd_h_idxs)
        for h_xyz in h_coords:
            best_i = min(
                remaining,
                key=lambda ri: float(
                    np.linalg.norm(
                        np.array([
                            h_conf.GetAtomPosition(ri).x,
                            h_conf.GetAtomPosition(ri).y,
                            h_conf.GetAtomPosition(ri).z,
                        ]) - h_xyz
                    )
                ),
            )
            h_conf.SetAtomPosition(best_i, (float(h_xyz[0]), float(h_xyz[1]), float(h_xyz[2])))
            remaining.remove(best_i)
    return atp_mol_h


def build_af_atp_mg_pdbqt(
    vina_bin: str,
    af_struct: Structure.Structure,
    af_res: list,
    af_pdbqt_path: Path,
    out_holo_pdbqt: Path,
    work_dir: Path,
    atp_exhaustiveness: int = 16,
    cpu: int = VINA_CPU,
) -> dict[str, Any]:
    """Build AF_ATP_Mg.pdbqt via Vina-docked ATP4- into AF ATP cleft + coordinated Mg2+."""
    af_chain = af_struct[0]["A"]
    af_heavy_coords = np.vstack([_heavy_coords_from_residue(r) for r in af_res])

    # Catalytic cleft anchor atoms on AF: Lys219:NZ, Asp362:OD1/OD2, Asp384:OD1/OD2, hinge GLU319:O / TYR321:N
    lys219_nz = af_chain[219]["NZ"].get_coord()
    asp362_o = np.array([af_chain[362]["OD1"].get_coord(), af_chain[362]["OD2"].get_coord()], dtype=float)
    asp384_o = np.array([af_chain[384]["OD1"].get_coord(), af_chain[384]["OD2"].get_coord()], dtype=float)
    hinge_pts = np.array([af_chain[319]["O"].get_coord(), af_chain[321]["N"].get_coord()], dtype=float)
    cleft_pts = np.vstack([lys219_nz[None, :], asp362_o, asp384_o])
    cleft_center = cleft_pts.mean(axis=0)

    # 1. Prepare ATP4- ligand PDBQT from 200-conformer aqueous MMFF94s global minimum
    atp_lig_pdbqt = work_dir / "atp4_lig.pdbqt"
    smiles_to_pdbqt(ATP4_SMILES, atp_lig_pdbqt, num_confs=STRAIN_NUM_CONFS)

    # 2. Dock ATP4- directly into AF ATP box (exhaustiveness=atp_exhaustiveness, seed=42)
    atp_dock_out = work_dir / "atp4_docked_af.pdbqt"
    cmd = [
        vina_bin,
        "--receptor", str(af_pdbqt_path),
        "--ligand", str(atp_lig_pdbqt),
        "--scoring", "vina",
        "--center_x", str(ATP_CENTER[0]),
        "--center_y", str(ATP_CENTER[1]),
        "--center_z", str(ATP_CENTER[2]),
        "--size_x", str(BOX_SIZE[0]),
        "--size_y", str(BOX_SIZE[1]),
        "--size_z", str(BOX_SIZE[2]),
        "--exhaustiveness", str(atp_exhaustiveness),
        "--cpu", str(cpu),
        "--seed", str(SEED),
        "--num_modes", str(NUM_MODES),
        "--out", str(atp_dock_out),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"ATP4- Vina docking failed:\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}")

    mode_scores: dict[int, float] = {}
    for line in res.stdout.splitlines():
        m = re.match(r"^\s*(\d+)\s+(-?\d+\.\d+)", line)
        if m:
            mode_scores[int(m.group(1))] = float(m.group(2))

    # 3. Inspect all docked modes and select cleanest catalytic-cleft pose
    dock_text = atp_dock_out.read_text(encoding="utf-8")
    model_blocks = _split_pdbqt_models(dock_text)
    pmol = PDBQTMolecule.from_file(str(atp_dock_out), skip_typing=True)
    rdmols = RDKitMolCreate.from_pdbqt_mol(pmol)
    atp_template = Chem.MolFromSmiles(ATP4_SMILES)

    candidates = []
    for mode_idx, block in enumerate(model_blocks, start=1):
        if len(rdmols) == 1 and mode_idx - 1 < rdmols[0].GetNumConformers():
            raw_m = Chem.Mol(rdmols[0])
            c_idx = mode_idx - 1
        elif mode_idx - 1 < len(rdmols) and rdmols[mode_idx - 1] is not None:
            raw_m = Chem.Mol(rdmols[mode_idx - 1])
            c_idx = 0
        else:
            continue

        raw_no_h = Chem.RemoveHs(raw_m, sanitize=False)
        if raw_no_h.GetNumHeavyAtoms() != 31:
            continue
        try:
            restored = AllChem.AssignBondOrdersFromTemplate(atp_template, raw_no_h)
            Chem.SanitizeMol(restored)
        except Exception as exc:
            raise RuntimeError(
                f"Failed to restore ATP4- bond orders for docked mode {mode_idx}: {exc}"
            ) from exc

        rconf = restored.GetConformer(c_idx if c_idx < restored.GetNumConformers() else 0)
        atp_xyz = np.round(
            np.array(
                [[rconf.GetAtomPosition(i).x, rconf.GetAtomPosition(i).y, rconf.GetAtomPosition(i).z]
                 for i in range(restored.GetNumAtoms())],
                dtype=float,
            ),
            3,
        )
        po_idxs, p_idxs, bridge_o_idxs, other_atp_idxs = _classify_atp_phosphate_atoms(restored)

        d_atp_af = np.linalg.norm(atp_xyz[:, None, :] - af_heavy_coords[None, :, :], axis=-1)
        n_clash_atp_20 = int(np.sum(d_atp_af < 2.0))
        n_clash_atp_25 = int(np.sum(d_atp_af < 2.5))
        min_atp_af = float(d_atp_af.min())

        po_pts = atp_xyz[po_idxs]
        d_lys219 = float(np.min(np.linalg.norm(atp_xyz - lys219_nz[None, :], axis=-1)))
        d_asp362 = float(np.min(np.linalg.norm(atp_xyz[:, None, :] - asp362_o[None, :, :], axis=-1)))
        d_asp384 = float(np.min(np.linalg.norm(atp_xyz[:, None, :] - asp384_o[None, :, :], axis=-1)))
        d_hinge = float(np.min(np.linalg.norm(atp_xyz[:, None, :] - hinge_pts[None, :, :], axis=-1)))
        po_to_asp384 = float(np.min(np.linalg.norm(po_pts[:, None, :] - asp384_o[None, :, :], axis=-1)))
        atp_centroid_dist = float(np.linalg.norm(atp_xyz.mean(axis=0) - cleft_center))

        mg_info = _place_mg_coordinating(
            atp_xyz, po_idxs, p_idxs, bridge_o_idxs, other_atp_idxs, asp384_o, af_heavy_coords
        )
        total_clashes_20 = n_clash_atp_20 + mg_info["mg_af_clashes_lt_2.0A"] + mg_info["mg_atp_clashes_lt_2.0A"]
        mg_geom_ok = (mg_info["min_p_A"] >= 3.05) and (mg_info["min_bridge_o_A"] >= 2.60)

        cleft_engaged = (po_to_asp384 <= 6.5) and (d_lys219 <= 7.0) and (d_asp362 <= 7.0)
        hinge_engaged = d_hinge <= 4.5
        score = mode_scores.get(mode_idx, 0.0)
        rank_key = (
            0 if (total_clashes_20 == 0 and mg_geom_ok) else 1,
            0 if (cleft_engaged and hinge_engaged) else 1,
            0 if cleft_engaged else 1,
            total_clashes_20,
            round(score, 3),
            round(d_hinge + po_to_asp384, 3),
        )
        candidates.append(
            {
                "rank_key": rank_key,
                "mode": mode_idx,
                "vina_score": score,
                "block": block,
                "total_clashes_lt_2.0A": total_clashes_20,
                "atp_af_clashes_lt_2.0A": n_clash_atp_20,
                "atp_af_clashes_lt_2.5A": n_clash_atp_25,
                "mg_af_clashes_lt_2.0A": mg_info["mg_af_clashes_lt_2.0A"],
                "mg_af_clashes_lt_2.5A": mg_info["mg_af_clashes_lt_2.5A"],
                "mg_atp_clashes_lt_2.0A": mg_info["mg_atp_clashes_lt_2.0A"],
                "mg_atp_clashes_lt_2.5A": mg_info["mg_atp_clashes_lt_2.5A"],
                "min_atp_AF_A": round(min_atp_af, 3),
                "min_mg_AF_A": mg_info["min_af_A"],
                "atp_to_LYS219_NZ_A": round(d_lys219, 3),
                "atp_to_ASP362_O_A": round(d_asp362, 3),
                "atp_to_ASP384_O_A": round(d_asp384, 3),
                "atp_to_hinge_A": round(d_hinge, 3),
                "po4_to_ASP384_O_A": round(po_to_asp384, 3),
                "atp_centroid_to_cleft_A": round(atp_centroid_dist, 3),
                "mg_xyz": mg_info["mg_xyz"],
                "mg_to_PO4_A": mg_info["min_po_A"],
                "mg_to_ASP384_O_A": mg_info["min_asp384_A"],
                "mg_to_P_min_A": mg_info["min_p_A"],
                "mg_to_bridging_O_min_A": mg_info["min_bridge_o_A"],
            }
        )

    if not candidates:
        raise RuntimeError("No valid docked ATP4- modes parsed from Vina output.")

    candidates.sort(key=lambda c: c["rank_key"])
    best = candidates[0]
    if (
        best["total_clashes_lt_2.0A"] > 0
        or best["mg_to_P_min_A"] < 3.05
        or best["mg_to_bridging_O_min_A"] < 2.60
    ):
        raise RuntimeError(
            f"Best Vina-docked ATP4-+Mg2+ mode (mode {best['mode']}) failed geometry QC: "
            f"clashes(<2.0A)={best['total_clashes_lt_2.0A']}, "
            f"mg_to_P_min_A={best['mg_to_P_min_A']}, "
            f"mg_to_bridging_O_min_A={best['mg_to_bridging_O_min_A']}."
        )

    atp_lines = _strip_pdbqt_flex_tags_as_hetatm(
        best["block"], chain_id="C", res_name="ATP", res_seq=601
    )
    if not atp_lines:
        raise RuntimeError("Docked ATP4- PDBQT stripping produced zero HETATM lines.")

    base_lines = af_pdbqt_path.read_text(encoding="utf-8").splitlines()
    max_serial = 0
    for line in base_lines:
        if line.startswith(("ATOM  ", "HETATM")):
            serial_str = line[6:11].strip()
            if not serial_str.isdigit():
                raise ValueError(f"Malformed atom serial in {af_pdbqt_path}: {line!r}")
            max_serial = max(max_serial, int(serial_str))

    renum_atp_lines = []
    atp_charge_sum = 0.0
    cur_serial = max_serial
    for line in atp_lines:
        cur_serial += 1
        renum_atp_lines.append(f"{line[:6]}{cur_serial:5d}{line[11:]}")
        atp_charge_sum += float(line[66:76].strip())

    mg_line = _format_mg_pdbqt_line(best["mg_xyz"], serial=cur_serial + 1, chain_id="D", res_seq=602)
    combined = base_lines + ["TER"] + renum_atp_lines + ["TER", mg_line]
    _write_text_lf(out_holo_pdbqt, "\n".join(combined) + "\n")

    return {
        "holo_source": HOLO_META_SOURCE,
        "electrostatics_note": ELECTROSTATICS_NOTE,
        "af_pdbqt_sha256": _file_sha256(af_pdbqt_path),
        "atp_exhaustiveness": int(atp_exhaustiveness),
        "n_modes_evaluated": len(candidates),
        "selected_mode": best["mode"],
        "atp_vina_score_kcal": round(float(best["vina_score"]), 3),
        "total_clashes_lt_2.0A": best["total_clashes_lt_2.0A"],
        "atp_af_clashes_lt_2.0A": best["atp_af_clashes_lt_2.0A"],
        "atp_af_clashes_lt_2.5A": best["atp_af_clashes_lt_2.5A"],
        "mg_af_clashes_lt_2.0A": best["mg_af_clashes_lt_2.0A"],
        "mg_af_clashes_lt_2.5A": best["mg_af_clashes_lt_2.5A"],
        "mg_atp_clashes_lt_2.0A": best["mg_atp_clashes_lt_2.0A"],
        "mg_atp_clashes_lt_2.5A": best["mg_atp_clashes_lt_2.5A"],
        "min_atp_AF_A": best["min_atp_AF_A"],
        "min_mg_AF_A": best["min_mg_AF_A"],
        "atp_to_LYS219_NZ_A": best["atp_to_LYS219_NZ_A"],
        "atp_to_ASP362_O_A": best["atp_to_ASP362_O_A"],
        "atp_to_ASP384_O_A": best["atp_to_ASP384_O_A"],
        "atp_to_hinge_A": best["atp_to_hinge_A"],
        "po4_to_ASP384_O_A": best["po4_to_ASP384_O_A"],
        "atp_centroid_to_cleft_A": best["atp_centroid_to_cleft_A"],
        "mg_to_PO4_A": best["mg_to_PO4_A"],
        "mg_to_ASP384_O_A": best["mg_to_ASP384_O_A"],
        "mg_to_P_min_A": best["mg_to_P_min_A"],
        "mg_to_bridging_O_min_A": best["mg_to_bridging_O_min_A"],
        "atp_charge_sum_e": round(atp_charge_sum, 3),
        "mg_charge_e": 2.0,
        "atp_pdbqt_atom_lines": len(renum_atp_lines),
        "mg_pdbqt_line": mg_line,
    }


def embed_lowest_energy_mmff94s(
    smiles: str,
    num_confs: int = STRAIN_NUM_CONFS,
    dielectric: float = MMFF_DIELECTRIC_AQ,
) -> tuple[Chem.Mol, float, int]:
    """Generate num_confs ETKDGv3 conformers, minimize in MMFF94s(dielectric), return global-min conformer."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid ligand SMILES: {smiles}")
    mol_h = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = SEED
    cids = list(AllChem.EmbedMultipleConfs(mol_h, numConfs=num_confs, params=params))
    if not cids:
        params.useRandomCoords = True
        cids = list(AllChem.EmbedMultipleConfs(mol_h, numConfs=num_confs, params=params))
    if not cids:
        raise RuntimeError(f"ETKDGv3 multi-conformer embedding failed for {smiles}")

    props = AllChem.MMFFGetMoleculeProperties(mol_h, mmffVariant="MMFF94s")
    if props is None:
        raise RuntimeError(f"MMFF94s parameterization failed for {smiles}")
    props.SetMMFFDielectricConstant(float(dielectric))

    scored: list[tuple[float, int]] = []
    for cid in cids:
        ff = AllChem.MMFFGetMoleculeForceField(mol_h, props, confId=cid)
        if ff is None:
            continue
        rc = ff.Minimize(maxIts=500)
        if rc != 0:
            rc = ff.Minimize(maxIts=1000)
        if rc == 0:
            scored.append((float(ff.CalcEnergy()), int(cid)))
    if not scored:
        raise RuntimeError(f"No converged MMFF94s(eps={dielectric}) conformers for {smiles}")

    e_min, best_cid = min(scored, key=lambda x: x[0])
    best_mol = Chem.Mol(mol_h)
    best_conf = Chem.Conformer(mol_h.GetConformer(best_cid))
    best_conf.SetId(0)
    best_mol.RemoveAllConformers()
    best_mol.AddConformer(best_conf, assignId=False)
    return best_mol, e_min, len(scored)


def smiles_to_pdbqt(
    smiles: str,
    pdbqt_path: Path,
    num_confs: int = STRAIN_NUM_CONFS,
    dielectric: float = MMFF_DIELECTRIC_AQ,
) -> tuple[float, int]:
    """Embed global lowest-energy aqueous MMFF94s conformer from ETKDGv3 ensemble and export PDBQT via Meeko."""
    best_mol, e_min, n_confs = embed_lowest_energy_mmff94s(
        smiles, num_confs=num_confs, dielectric=dielectric
    )

    prep = MoleculePreparation()
    mol_setups = prep.prepare(best_mol)
    pdbqt_str, is_ok, err = PDBQTWriterLegacy.write_string(mol_setups[0])
    if not is_ok:
        raise RuntimeError(f"Meeko ligand prep failed for {smiles}: {err}")
    _write_text_lf(pdbqt_path, pdbqt_str)
    return e_min, n_confs


def run_vina(
    vina_bin: str,
    rec_pdbqt: Path,
    lig_pdbqt: Path,
    center: list[float],
    scoring: str,
    out_pdbqt: Path,
    exhaustiveness: int = EXHAUSTIVENESS,
    cpu: int = VINA_CPU,
) -> float:
    """Run AutoDock Vina 1.2.5 and return top mode affinity (kcal/mol)."""
    cmd = [
        vina_bin,
        "--receptor", str(rec_pdbqt),
        "--ligand", str(lig_pdbqt),
        "--scoring", scoring,
        "--center_x", str(center[0]),
        "--center_y", str(center[1]),
        "--center_z", str(center[2]),
        "--size_x", str(BOX_SIZE[0]),
        "--size_y", str(BOX_SIZE[1]),
        "--size_z", str(BOX_SIZE[2]),
        "--exhaustiveness", str(exhaustiveness),
        "--cpu", str(cpu),
        "--seed", str(SEED),
        "--num_modes", str(NUM_MODES),
        "--out", str(out_pdbqt),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(
            f"Vina failed (scoring={scoring}, rec={rec_pdbqt.name}, lig={lig_pdbqt.name}):\n"
            f"STDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"
        )
    if out_pdbqt.exists():
        _normalize_file_lf(out_pdbqt)
    for line in res.stdout.splitlines():
        m = re.match(r"^\s*1\s+(-?\d+\.\d+)", line)
        if m:
            return float(m.group(1))
    raise RuntimeError(f"Could not parse Vina score from stdout:\n{res.stdout}")


def _extract_top_pose_mol_with_template(
    pdbqt_path: Path, template_smiles: str, pose_name: str
) -> tuple[Chem.Mol, Chem.Mol, np.ndarray]:
    """Load top docked PDBQT pose, restore bond orders, and preserve exact Vina PDBQT polar HD coords.

    Returns ``(restored_heavy_mol, restored_mol_with_pdbqt_polar_h, heavy_xyz)``.
    """
    template = Chem.MolFromSmiles(template_smiles)
    if template is None:
        raise ValueError(f"Invalid template SMILES: {template_smiles}")
    expected_heavy = template.GetNumHeavyAtoms()

    pmol = PDBQTMolecule.from_file(str(pdbqt_path), skip_typing=True)
    rdmols = RDKitMolCreate.from_pdbqt_mol(pmol)
    raw_mol = rdmols[0]
    if raw_mol is None:
        raise RuntimeError(f"RDKitMolCreate failed for {pdbqt_path}")

    raw_no_h = Chem.RemoveHs(Chem.Mol(raw_mol), sanitize=False)
    if raw_no_h.GetNumHeavyAtoms() != expected_heavy:
        raise RuntimeError(
            f"Heavy-atom count mismatch for {pdbqt_path.name}: "
            f"pose={raw_no_h.GetNumHeavyAtoms()} vs template={expected_heavy}"
        )

    restored = AllChem.AssignBondOrdersFromTemplate(template, raw_no_h)
    Chem.SanitizeMol(restored)
    if restored.GetNumHeavyAtoms() != expected_heavy:
        raise RuntimeError(
            f"Heavy-atom count mismatch after AssignBondOrdersFromTemplate for {pdbqt_path.name}: "
            f"{restored.GetNumHeavyAtoms()} vs {expected_heavy}"
        )
    # Keep conformer 0 only and set SDF _Name header
    single_conf = Chem.Conformer(restored.GetConformer(0))
    single_conf.SetId(0)
    restored.RemoveAllConformers()
    restored.AddConformer(single_conf, assignId=False)
    restored.SetProp("_Name", pose_name)

    conf = restored.GetConformer(0)
    lig_xyz = np.array(
        [[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y, conf.GetAtomPosition(i).z]
         for i in range(restored.GetNumAtoms())],
        dtype=float,
    )

    # Preserve Vina's exact docked polar HD coordinates onto restored_h (for strict H-bond audit)
    restored_h = Chem.AddHs(Chem.Mol(restored), addCoords=True)
    h_conf = restored_h.GetConformer(0)
    _, pdbqt_polar_hs = _parse_pdbqt_atom_records(pdbqt_path.read_text(encoding="utf-8"))

    # Group PDBQT polar H coordinates by their nearest heavy N/O parent atom in restored
    parent_to_pdbqt_hs: dict[int, list[np.ndarray]] = {}
    for h_xyz, _, _ in pdbqt_polar_hs:
        dists = np.linalg.norm(lig_xyz - h_xyz[None, :], axis=-1)
        p_idx = int(np.argmin(dists))
        if dists[p_idx] > 1.35 or restored.GetAtomWithIdx(p_idx).GetSymbol() not in ("N", "O"):
            raise RuntimeError(
                f"Could not map PDBQT polar HD at {h_xyz} to an N/O heavy atom in {pdbqt_path.name} "
                f"(nearest idx={p_idx}, sym={restored.GetAtomWithIdx(p_idx).GetSymbol()}, d={dists[p_idx]:.3f} A)."
            )
        parent_to_pdbqt_hs.setdefault(p_idx, []).append(h_xyz)

    transferred = 0
    for p_idx, h_coords in parent_to_pdbqt_hs.items():
        rd_h_idxs = [
            nb.GetIdx()
            for nb in restored_h.GetAtomWithIdx(p_idx).GetNeighbors()
            if nb.GetSymbol() == "H"
        ]
        if len(rd_h_idxs) != len(h_coords):
            raise RuntimeError(
                f"Polar H count mismatch on atom {p_idx} in {pdbqt_path.name}: "
                f"RDKit={len(rd_h_idxs)} vs PDBQT={len(h_coords)}"
            )
        # Assign each PDBQT HD to the closest RDKit H slot on that parent atom
        remaining = list(rd_h_idxs)
        for h_xyz in h_coords:
            best_i = min(
                remaining,
                key=lambda ri: float(
                    np.linalg.norm(
                        np.array([
                            h_conf.GetAtomPosition(ri).x,
                            h_conf.GetAtomPosition(ri).y,
                            h_conf.GetAtomPosition(ri).z,
                        ]) - h_xyz
                    )
                ),
            )
            h_conf.SetAtomPosition(best_i, (float(h_xyz[0]), float(h_xyz[1]), float(h_xyz[2])))
            remaining.remove(best_i)
            transferred += 1

    if transferred != len(pdbqt_polar_hs):
        raise RuntimeError(f"PDBQT polar H transfer incomplete for {pdbqt_path.name}: {transferred}/{len(pdbqt_polar_hs)}")

    return restored, restored_h, lig_xyz


def save_pose_sdf(mol_no_h: Chem.Mol, sdf_path: Path) -> None:
    """Write heavy-atom SDF with populated _Name header and LF line endings (polar HD in companion .pdbqt)."""
    w = Chem.SDWriter(str(sdf_path))
    w.write(mol_no_h, confId=0)
    w.close()
    _normalize_file_lf(sdf_path)


# ---------------------------------------------------------------------------
# Self-contained Strict pH 7.4 Directional H-Bond Audit (C1, C2, H3, H4, M6)
# ---------------------------------------------------------------------------

def _dha_angle_deg(d_xyz: np.ndarray, h_xyz: np.ndarray, a_xyz: np.ndarray) -> float:
    v1 = d_xyz - h_xyz
    v2 = a_xyz - h_xyz
    n1 = float(np.linalg.norm(v1))
    n2 = float(np.linalg.norm(v2))
    if n1 < 1e-6 or n2 < 1e-6:
        return 0.0
    cos_val = float(np.clip(np.dot(v1, v2) / (n1 * n2), -1.0, 1.0))
    return float(np.degrees(np.arccos(cos_val)))


def _is_carbonyl_carbon(atom: Chem.Atom) -> bool:
    if atom.GetSymbol() != "C":
        return False
    for bond in atom.GetBonds():
        if bond.GetBondTypeAsDouble() == 2.0 and bond.GetOtherAtom(atom).GetSymbol() in ("O", "S"):
            return True
    return False


def get_strict_ligand_donors_acceptors(lig_mol_h: Chem.Mol) -> tuple[list[tuple[int, int]], list[int]]:
    """Identify chemically valid ligand N/O donors (d_idx, h_idx) and acceptors.

    Excludes non-accepting or negligible-basicity heteroatoms:
      - 3-coordinate aromatic N (bridgehead, N-alkylated, or pyrrole-like nH)
      - aromatic O (furan O, RDKit-perceived aromatic lactone ring O)
      - single-bonded ester/lactone O attached to C=O
      - amide/lactam N attached to C=O
      - aryl-conjugated single-bonded N (e.g., aniline/purine C6-NH-R)
    Retains carbonyl =O, -OH, sp3 aliphatic ether O (e.g., THP), sp2 aromatic =N- with lone pair,
    and deprotonated phosphate/carboxylate O-.
    """
    donor_h_pairs: list[tuple[int, int]] = []
    acceptor_indices: list[int] = []
    for atom in lig_mol_h.GetAtoms():
        sym = atom.GetSymbol().upper()
        if sym not in ("N", "O"):
            continue
        idx = atom.GetIdx()
        h_nbs = [nb.GetIdx() for nb in atom.GetNeighbors() if nb.GetSymbol() == "H"]
        heavy_nbs = [nb for nb in atom.GetNeighbors() if nb.GetSymbol() != "H"]

        for h_idx in h_nbs:
            donor_h_pairs.append((idx, h_idx))

        if atom.GetFormalCharge() > 0:
            continue
        if sym == "O":
            if atom.GetIsAromatic():
                continue
            if (
                len(h_nbs) == 0
                and any(_is_carbonyl_carbon(nb) for nb in heavy_nbs)
                and all(b.GetBondTypeAsDouble() == 1.0 for b in atom.GetBonds())
            ):
                continue
            acceptor_indices.append(idx)
        elif sym == "N":
            if atom.GetIsAromatic():
                if atom.GetTotalDegree() >= 3:
                    continue
                acceptor_indices.append(idx)
            else:
                if any(_is_carbonyl_carbon(nb) for nb in heavy_nbs):
                    continue
                if any(nb.GetIsAromatic() for nb in heavy_nbs) and all(
                    b.GetBondTypeAsDouble() == 1.0 for b in atom.GetBonds()
                ):
                    continue
                acceptor_indices.append(idx)
    return donor_h_pairs, sorted(set(acceptor_indices))


def _rodrigues_rotate(point: np.ndarray, axis_origin: np.ndarray, axis_unit: np.ndarray, angle_rad: float) -> np.ndarray:
    v = point - axis_origin
    cos_a = float(np.cos(angle_rad))
    sin_a = float(np.sin(angle_rad))
    rot = v * cos_a + np.cross(axis_unit, v) * sin_a + axis_unit * float(np.dot(axis_unit, v)) * (1.0 - cos_a)
    return axis_origin + rot


def _extract_protein_donors_acceptors_ff14sb(
    struct: Structure.Structure,
    padded_res: set[int],
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], np.ndarray, dict[tuple[int, str], int]]:
    """Extract protein pH 7.4 H-bond donors/acceptors directly from OpenMM ff14SB coordinates.

    Preserves exact OpenMM ff14SB polar H coordinates (backbone N-H geometry and HID/HIE/HIP
    tautomer states) without stripping/regenerating Hs via RDKit Chem.AddHs.
    Rotatable sidechain donors:
      - SER:OG (parent CB), THR:OG1 (parent CB), TYR:OH (parent CZ): 1-fold rotor (24 x 15 deg)
      - LYS:NZ (parent CE): coupled rigid 3-fold rotor (12 x 10 deg across all 3 Hs simultaneously)
    """
    chain = struct[0]["A"]
    acceptor_only_sc = {
        ("ASP", "OD1"), ("ASP", "OD2"),
        ("GLU", "OE1"), ("GLU", "OE2"),
        ("ASN", "OD1"), ("GLN", "OE1"),
    }
    donor_only_rigid = {
        ("ARG", "NE"), ("ARG", "NH1"), ("ARG", "NH2"),
        ("TRP", "NE1"),
        ("ASN", "ND2"), ("GLN", "NE2"),
    }
    dual_oh_parent = {
        ("SER", "OG"): "CB",
        ("THR", "OG1"): "CB",
        ("TYR", "OH"): "CZ",
    }
    his_res = {"HIS", "HID", "HIE", "HIP"}

    prot_heavy_list: list[np.ndarray] = []
    prot_key_to_hrow: dict[tuple[int, str], int] = {}
    donor_groups: list[dict[str, Any]] = []
    acceptors: list[dict[str, Any]] = []

    for resid in sorted(padded_res):
        if resid not in chain:
            continue
        res = chain[resid]
        if res.id[0] != " ":
            continue
        rname = res.get_resname().strip().upper()
        res_lbl = f"{rname}{resid}"

        heavy_atoms: dict[str, np.ndarray] = {}
        h_coords: list[np.ndarray] = []
        for atom in res.get_atoms():
            el = (atom.element or "").strip().upper()
            aname = atom.get_name().strip().upper()
            xyz = np.asarray(atom.get_coord(), dtype=float)
            if el == "H" or (not el and aname.startswith("H")):
                h_coords.append(xyz)
            else:
                heavy_atoms[aname] = xyz
                prot_key_to_hrow[(resid, aname)] = len(prot_heavy_list)
                prot_heavy_list.append(xyz)

        # Map each polar H in this residue to its covalently bonded heavy N/O atom (<= 1.35 A)
        no_atoms = [(an, xyz) for an, xyz in heavy_atoms.items() if an[:1] in ("N", "O") and an != "OXT"]
        attached_hs: dict[str, list[np.ndarray]] = {an: [] for an, _ in no_atoms}
        if no_atoms and h_coords:
            no_names = [an for an, _ in no_atoms]
            no_xyz = np.array([xyz for _, xyz in no_atoms], dtype=float)
            for h_xyz in h_coords:
                dists = np.linalg.norm(no_xyz - h_xyz[None, :], axis=-1)
                best_i = int(np.argmin(dists))
                if dists[best_i] <= 1.35:
                    attached_hs[no_names[best_i]].append(h_xyz)

        # Peptide-bond checks to exclude severed N-/C-termini cleanly
        has_prev_peptide = False
        if (resid - 1) in chain and "C" in chain[resid - 1] and "N" in heavy_atoms:
            prev_c = np.asarray(chain[resid - 1]["C"].get_coord(), dtype=float)
            has_prev_peptide = float(np.linalg.norm(prev_c - heavy_atoms["N"])) <= 1.80
        has_next_peptide = False
        if (resid + 1) in chain and "N" in chain[resid + 1] and "C" in heavy_atoms:
            next_n = np.asarray(chain[resid + 1]["N"].get_coord(), dtype=float)
            has_next_peptide = float(np.linalg.norm(heavy_atoms["C"] - next_n)) <= 1.80

        for aname, xyz in no_atoms:
            hs = attached_hs.get(aname, [])
            if aname == "N":
                if rname != "PRO" and has_prev_peptide and hs:
                    for h_slot, h_xyz in enumerate(hs):
                        donor_groups.append(
                            {
                                "resid": resid,
                                "res_lbl": res_lbl,
                                "prot_atom": aname,
                                "prot_key": f"{res_lbl}.{aname}",
                                "d_xyz": xyz,
                                "h_xyz_list": [h_xyz],
                                "rot_parent_name": None,
                                "rot_parent_xyz": None,
                                "rot_fold": 0,
                                "h_slot_base": h_slot,
                            }
                        )
                continue

            if aname == "O":
                if has_next_peptide:
                    acceptors.append(
                        {
                            "resid": resid,
                            "res_lbl": res_lbl,
                            "prot_atom": aname,
                            "prot_key": f"{res_lbl}.{aname}",
                            "a_xyz": xyz,
                        }
                    )
                continue

            key = (rname, aname)
            if key in acceptor_only_sc:
                acceptors.append(
                    {
                        "resid": resid,
                        "res_lbl": res_lbl,
                        "prot_atom": aname,
                        "prot_key": f"{res_lbl}.{aname}",
                        "a_xyz": xyz,
                    }
                )
            elif key in donor_only_rigid:
                for h_slot, h_xyz in enumerate(hs):
                    donor_groups.append(
                        {
                            "resid": resid,
                            "res_lbl": res_lbl,
                            "prot_atom": aname,
                            "prot_key": f"{res_lbl}.{aname}",
                            "d_xyz": xyz,
                            "h_xyz_list": [h_xyz],
                            "rot_parent_name": None,
                            "rot_parent_xyz": None,
                            "rot_fold": 0,
                            "h_slot_base": h_slot,
                        }
                    )
            elif key == ("LYS", "NZ"):
                if hs:
                    parent_xyz = heavy_atoms.get("CE")
                    donor_groups.append(
                        {
                            "resid": resid,
                            "res_lbl": res_lbl,
                            "prot_atom": aname,
                            "prot_key": f"{res_lbl}.{aname}",
                            "d_xyz": xyz,
                            "h_xyz_list": list(hs),
                            "rot_parent_name": "CE" if parent_xyz is not None else None,
                            "rot_parent_xyz": parent_xyz,
                            "rot_fold": 3 if (parent_xyz is not None and len(hs) == 3) else 0,
                            "h_slot_base": 0,
                        }
                    )
            elif key in dual_oh_parent:
                acceptors.append(
                    {
                        "resid": resid,
                        "res_lbl": res_lbl,
                        "prot_atom": aname,
                        "prot_key": f"{res_lbl}.{aname}",
                        "a_xyz": xyz,
                    }
                )
                if hs:
                    pname = dual_oh_parent[key]
                    parent_xyz = heavy_atoms.get(pname)
                    donor_groups.append(
                        {
                            "resid": resid,
                            "res_lbl": res_lbl,
                            "prot_atom": aname,
                            "prot_key": f"{res_lbl}.{aname}",
                            "d_xyz": xyz,
                            "h_xyz_list": [hs[0]],
                            "rot_parent_name": pname if parent_xyz is not None else None,
                            "rot_parent_xyz": parent_xyz,
                            "rot_fold": 1 if parent_xyz is not None else 0,
                            "h_slot_base": 0,
                        }
                    )
            elif rname in his_res and aname in ("ND1", "NE2"):
                if hs:
                    for h_slot, h_xyz in enumerate(hs):
                        donor_groups.append(
                            {
                                "resid": resid,
                                "res_lbl": res_lbl,
                                "prot_atom": aname,
                                "prot_key": f"{res_lbl}.{aname}",
                                "d_xyz": xyz,
                                "h_xyz_list": [h_xyz],
                                "rot_parent_name": None,
                                "rot_parent_xyz": None,
                                "rot_fold": 0,
                                "h_slot_base": h_slot,
                            }
                        )
                else:
                    acceptors.append(
                        {
                            "resid": resid,
                            "res_lbl": res_lbl,
                            "prot_atom": aname,
                            "prot_key": f"{res_lbl}.{aname}",
                            "a_xyz": xyz,
                        }
                    )

    prot_heavy_xyz = (
        np.asarray(prot_heavy_list, dtype=float)
        if prot_heavy_list
        else np.empty((0, 3), dtype=float)
    )
    return donor_groups, acceptors, prot_heavy_xyz, prot_key_to_hrow


def filter_pose_strict_hbonds_v2(
    struct: Structure.Structure,
    lig_mol_h: Chem.Mol,
    lig_heavy_xyz: np.ndarray,
    extra_atp_mol_h: Chem.Mol | None = None,
    dist_min: float = HBOND_DIST_MIN,
    dist_max: float = HBOND_DIST_MAX,
    min_angle_deg: float = HBOND_MIN_ANGLE_DEG,
    pocket_radius: float = 6.0,
) -> tuple[list[dict[str, Any]], list[str], list[str]]:
    """Strict pH 7.4 directional H-bond evaluation with exact ligand PDBQT HD & receptor ff14SB Hs.

    Safeguards enforced:
      - Exact Vina docked polar HD coordinates on ligands (transferred from mode-1 PDBQT).
      - Exact OpenMM ff14SB polar H coordinates on receptors (preserves backbone N-H geometry and
        HID/HIE/HIP tautomers; never strips/regenerates receptor Hs via RDKit Chem.AddHs).
      - Chemically filtered ligand acceptors (no bridgehead/pyrrolic N, furan/lactone ring O,
        ester O, amide/lactam N, or aryl-conjugated single-bonded N).
      - Discrete clash-free bond-axis rotation for SER/THR/TYR -OH (1-fold, 24 x 15 deg) and
        coupled rigid 3-fold rotation for LYS -NH3+ (12 x 10 deg across all 3 Hs simultaneously),
        requiring >= 1.80 A clearance against non-bonded protein heavy atoms, non-acceptor ligand
        heavy atoms, AND ligand polar HD atoms; never falls back to a clashing base H.
      - Per-(prot_key, lig_atom_idx, direction) deduplication plus cross-atom bidirectional
        H...H collision rejection (< 1.80 A) across all opposite-direction hits sharing prot_key.
      - Per-unique-donor-H deduplication recording secondary bifurcations separately, plus
        optional ATP601 H-bond evaluation in AF_ATP_Mg ATP-box runs.
    """
    lig_coords = np.asarray(lig_heavy_xyz, dtype=float)
    pocket_res: set[int] = set()
    for res in struct[0]["A"].get_residues():
        if res.id[0] != " ":
            continue
        for atom in res.get_atoms():
            el = (atom.element or "").strip().upper()
            if el == "H":
                continue
            if float(np.min(np.linalg.norm(lig_coords - atom.get_coord(), axis=1))) <= pocket_radius:
                pocket_res.add(int(res.id[1]))
                break
    for r in KEY_RESIDUES:
        if r in struct[0]["A"]:
            pocket_res.add(r)

    chain_res = {int(res.id[1]) for res in struct[0]["A"].get_residues() if res.id[0] == " "}
    padded_res: set[int] = set()
    for r in pocket_res:
        for nb in (r - 1, r, r + 1):
            if nb in chain_res:
                padded_res.add(nb)

    p_donor_groups, p_acceptors, prot_heavy_xyz, prot_key_to_hrow = _extract_protein_donors_acceptors_ff14sb(
        struct, padded_res
    )
    l_donors, l_acceptors = get_strict_ligand_donors_acceptors(lig_mol_h)
    cl = lig_mol_h.GetConformer(0)

    def _pos(conf, idx: int) -> np.ndarray:
        p = conf.GetAtomPosition(idx)
        return np.array([p.x, p.y, p.z], dtype=float)

    lig_polar_h_xyz = (
        np.array([_pos(cl, h_idx) for _, h_idx in l_donors], dtype=float)
        if l_donors
        else np.empty((0, 3), dtype=float)
    )

    raw_hits: list[dict[str, Any]] = []

    # 1. Protein donor -> Ligand acceptor (exact ff14SB rigid Hs + coupled clash-free rotamers)
    for dg in p_donor_groups:
        resid = dg["resid"]
        res_lbl = dg["res_lbl"]
        p_atom = dg["prot_atom"]
        prot_key = dg["prot_key"]
        d_xyz = dg["d_xyz"]
        h_xyz_list: list[np.ndarray] = dg["h_xyz_list"]
        rot_fold = dg["rot_fold"]
        rot_parent_name = dg["rot_parent_name"]
        rot_parent_xyz = dg["rot_parent_xyz"]
        h_slot_base = dg["h_slot_base"]

        # Pre-filter ligand acceptors within D-A cutoff before sampling rotations
        cand_acc: list[tuple[int, np.ndarray, float]] = []
        for a_idx in l_acceptors:
            a_xyz = _pos(cl, a_idx)
            d_da = float(np.linalg.norm(d_xyz - a_xyz))
            if dist_min <= d_da <= dist_max:
                cand_acc.append((a_idx, a_xyz, d_da))
        if not cand_acc:
            continue

        if rot_fold == 0 or rot_parent_xyz is None:
            # Rigid ff14SB donor (no rotation)
            for h_slot_off, h_xyz in enumerate(h_xyz_list):
                for a_idx, a_xyz, d_da in cand_acc:
                    ang = _dha_angle_deg(d_xyz, h_xyz, a_xyz)
                    if ang >= min_angle_deg:
                        raw_hits.append(
                            {
                                "direction": "prot->lig",
                                "res": res_lbl,
                                "prot_atom": p_atom,
                                "prot_key": prot_key,
                                "donor_h_key": ("prot", res_lbl, p_atom, h_slot_base + h_slot_off),
                                "lig_atom_idx": int(a_idx),
                                "lig_elem": lig_mol_h.GetAtomWithIdx(a_idx).GetSymbol().upper(),
                                "dist_DA_A": round(d_da, 3),
                                "angle_DHA_deg": round(ang, 1),
                                "h_xyz": h_xyz,
                            }
                        )
            continue

        # Rotatable sidechain donor (1-fold -OH or coupled 3-fold LYS -NH3+)
        axis = d_xyz - rot_parent_xyz
        axis_norm = float(np.linalg.norm(axis))
        if axis_norm < 1e-6:
            continue
        axis_u = axis / axis_norm
        step_deg = 15.0 if rot_fold == 1 else 10.0
        n_steps = int(round((360.0 / rot_fold) / step_deg))

        excl_rows = {
            prot_key_to_hrow[k]
            for k in ((resid, p_atom), (resid, rot_parent_name))
            if k in prot_key_to_hrow
        }
        keep_mask = np.ones(len(prot_heavy_xyz), dtype=bool)
        for er in excl_rows:
            keep_mask[er] = False
        other_prot_xyz = prot_heavy_xyz[keep_mask]

        # Build clash-free coupled rotor phases against non-bonded protein heavy atoms AND ligand polar HD
        valid_phases: list[tuple[int, list[np.ndarray]]] = []
        for k in range(n_steps):
            ang_rad = np.radians(k * step_deg)
            rot_hs = [_rodrigues_rotate(hx, d_xyz, axis_u, ang_rad) for hx in h_xyz_list]
            clash = False
            for rh in rot_hs:
                if len(other_prot_xyz) > 0 and float(np.min(np.linalg.norm(other_prot_xyz - rh[None, :], axis=-1))) < HBOND_ROT_CLASH_A:
                    clash = True
                    break
                if len(lig_polar_h_xyz) > 0 and float(np.min(np.linalg.norm(lig_polar_h_xyz - rh[None, :], axis=-1))) < HBOND_ROT_CLASH_A:
                    clash = True
                    break
            if not clash:
                valid_phases.append((k, rot_hs))
        if not valid_phases:
            # L8: never reinstate a clashing base rotamer when all angles clash
            continue

        # For each phase, evaluate non-acceptor ligand heavy-atom clearance & best H-bond(s)
        if rot_fold == 1:
            for a_idx, a_xyz, d_da in cand_acc:
                other_lig_xyz = np.delete(lig_coords, a_idx, axis=0) if a_idx < len(lig_coords) else lig_coords
                best_ang = -1.0
                best_h_xyz: np.ndarray | None = None
                for _, rot_hs in valid_phases:
                    rh = rot_hs[0]
                    if len(other_lig_xyz) > 0 and float(np.min(np.linalg.norm(other_lig_xyz - rh[None, :], axis=-1))) < HBOND_ROT_CLASH_A:
                        continue
                    ang = _dha_angle_deg(d_xyz, rh, a_xyz)
                    if ang > best_ang:
                        best_ang = ang
                        best_h_xyz = rh
                if best_h_xyz is not None and best_ang >= min_angle_deg:
                    raw_hits.append(
                        {
                            "direction": "prot->lig",
                            "res": res_lbl,
                            "prot_atom": p_atom,
                            "prot_key": prot_key,
                            "donor_h_key": ("prot", res_lbl, p_atom, h_slot_base),
                            "lig_atom_idx": int(a_idx),
                            "lig_elem": lig_mol_h.GetAtomWithIdx(a_idx).GetSymbol().upper(),
                            "dist_DA_A": round(d_da, 3),
                            "angle_DHA_deg": round(best_ang, 1),
                            "h_xyz": best_h_xyz,
                        }
                    )
        else:
            # H1: Coupled rigid 3-fold LYS -NH3+ rotor — choose ONE physically consistent phase k
            # maximizing simultaneous H-bonds across candidate acceptors (at most 1 H per acceptor, 1 acceptor per H)
            best_phase_hits: list[dict[str, Any]] = []
            best_phase_key: tuple[int, float, float] = (0, -1.0, 999.0)
            for _, rot_hs in valid_phases:
                # Check all 3 Hs clear non-target ligand heavy atoms; for each acceptor keep best H slot
                phase_cands: list[dict[str, Any]] = []
                for a_idx, a_xyz, d_da in cand_acc:
                    other_lig_xyz = np.delete(lig_coords, a_idx, axis=0) if a_idx < len(lig_coords) else lig_coords
                    if len(other_lig_xyz) > 0 and any(
                        float(np.min(np.linalg.norm(other_lig_xyz - rh[None, :], axis=-1))) < HBOND_ROT_CLASH_A
                        for rh in rot_hs
                    ):
                        continue
                    best_slot = -1
                    best_ang = -1.0
                    for h_slot, rh in enumerate(rot_hs):
                        ang = _dha_angle_deg(d_xyz, rh, a_xyz)
                        if ang > best_ang:
                            best_ang = ang
                            best_slot = h_slot
                    if best_slot >= 0 and best_ang >= min_angle_deg:
                        # Non-donating Hs must also clear the target acceptor heavy atom
                        if any(
                            float(np.linalg.norm(a_xyz - rot_hs[j])) < HBOND_ROT_CLASH_A
                            for j in range(len(rot_hs))
                            if j != best_slot
                        ):
                            continue
                        phase_cands.append(
                            {
                                "direction": "prot->lig",
                                "res": res_lbl,
                                "prot_atom": p_atom,
                                "prot_key": prot_key,
                                "donor_h_key": ("prot", res_lbl, p_atom, h_slot_base + best_slot),
                                "lig_atom_idx": int(a_idx),
                                "lig_elem": lig_mol_h.GetAtomWithIdx(a_idx).GetSymbol().upper(),
                                "dist_DA_A": round(d_da, 3),
                                "angle_DHA_deg": round(best_ang, 1),
                                "h_xyz": rot_hs[best_slot],
                            }
                        )
                if not phase_cands:
                    continue
                # Distinct donor H count in this shared phase (after per-H dedup)
                unique_slots: dict[tuple, dict[str, Any]] = {}
                for pc in sorted(phase_cands, key=lambda r: (r["dist_DA_A"], -r["angle_DHA_deg"])):
                    unique_slots.setdefault(pc["donor_h_key"], pc)
                n_uniq = len(unique_slots)
                ang_sum = sum(r["angle_DHA_deg"] for r in unique_slots.values())
                dist_sum = sum(r["dist_DA_A"] for r in unique_slots.values())
                pkey = (n_uniq, ang_sum, -dist_sum)
                if pkey > best_phase_key:
                    best_phase_key = pkey
                    best_phase_hits = phase_cands
            raw_hits.extend(best_phase_hits)

    # 2. Ligand donor (exact Vina PDBQT HD coords) -> Protein acceptor
    for d_idx, h_idx in l_donors:
        d_xyz = _pos(cl, d_idx)
        h_xyz = _pos(cl, h_idx)
        for acc in p_acceptors:
            a_xyz = acc["a_xyz"]
            d_da = float(np.linalg.norm(d_xyz - a_xyz))
            if dist_min <= d_da <= dist_max:
                ang = _dha_angle_deg(d_xyz, h_xyz, a_xyz)
                if ang >= min_angle_deg:
                    raw_hits.append(
                        {
                            "direction": "lig->prot",
                            "res": acc["res_lbl"],
                            "prot_atom": acc["prot_atom"],
                            "prot_key": acc["prot_key"],
                            "donor_h_key": ("lig", int(d_idx), int(h_idx)),
                            "lig_atom_idx": int(d_idx),
                            "lig_elem": lig_mol_h.GetAtomWithIdx(d_idx).GetSymbol().upper(),
                            "dist_DA_A": round(d_da, 3),
                            "angle_DHA_deg": round(ang, 1),
                            "h_xyz": h_xyz,
                        }
                    )

    # 3. Optional ATP601 donor/acceptor checks for AF_ATP_Mg ATP box
    if extra_atp_mol_h is not None:
        ca = extra_atp_mol_h.GetConformer(0)
        atp_donors, atp_acceptors = get_strict_ligand_donors_acceptors(extra_atp_mol_h)
        for d_idx, h_idx in atp_donors:
            d_xyz, h_xyz = _pos(ca, d_idx), _pos(ca, h_idx)
            p_atom = f"{extra_atp_mol_h.GetAtomWithIdx(d_idx).GetSymbol()}{d_idx}"
            for a_idx in l_acceptors:
                a_xyz = _pos(cl, a_idx)
                d_da = float(np.linalg.norm(d_xyz - a_xyz))
                if dist_min <= d_da <= dist_max:
                    ang = _dha_angle_deg(d_xyz, h_xyz, a_xyz)
                    if ang >= min_angle_deg:
                        raw_hits.append(
                            {
                                "direction": "atp->lig",
                                "res": "ATP601",
                                "prot_atom": p_atom,
                                "prot_key": f"ATP601.{p_atom}",
                                "donor_h_key": ("atp", int(d_idx), int(h_idx)),
                                "lig_atom_idx": int(a_idx),
                                "lig_elem": lig_mol_h.GetAtomWithIdx(a_idx).GetSymbol().upper(),
                                "dist_DA_A": round(d_da, 3),
                                "angle_DHA_deg": round(ang, 1),
                                "h_xyz": h_xyz,
                            }
                        )
        for d_idx, h_idx in l_donors:
            d_xyz, h_xyz = _pos(cl, d_idx), _pos(cl, h_idx)
            for a_idx in atp_acceptors:
                a_xyz = _pos(ca, a_idx)
                d_da = float(np.linalg.norm(d_xyz - a_xyz))
                if dist_min <= d_da <= dist_max:
                    ang = _dha_angle_deg(d_xyz, h_xyz, a_xyz)
                    if ang >= min_angle_deg:
                        p_atom = f"{extra_atp_mol_h.GetAtomWithIdx(a_idx).GetSymbol()}{a_idx}"
                        raw_hits.append(
                            {
                                "direction": "lig->atp",
                                "res": "ATP601",
                                "prot_atom": p_atom,
                                "prot_key": f"ATP601.{p_atom}",
                                "donor_h_key": ("lig", int(d_idx), int(h_idx)),
                                "lig_atom_idx": int(d_idx),
                                "lig_elem": lig_mol_h.GetAtomWithIdx(d_idx).GetSymbol().upper(),
                                "dist_DA_A": round(d_da, 3),
                                "angle_DHA_deg": round(ang, 1),
                                "h_xyz": h_xyz,
                            }
                        )

    # H1 guard: Deduplicate per (prot_key, lig_atom_idx, direction) keeping strongest geometry
    dir_dedup: dict[tuple[str, int, str], dict[str, Any]] = {}
    for h in sorted(raw_hits, key=lambda r: (-r["angle_DHA_deg"], r["dist_DA_A"])):
        dkey = (h["prot_key"], h["lig_atom_idx"], h["direction"])
        if dkey not in dir_dedup:
            dir_dedup[dkey] = h
    dedup_hits = list(dir_dedup.values())

    # H2/H4 guard: Reject opposite-direction H...H collisions (< 1.80 A) across ALL hits sharing prot_key
    prot_groups: dict[str, list[dict[str, Any]]] = {}
    for h in dedup_hits:
        prot_groups.setdefault(h["prot_key"], []).append(h)

    no_collision_hits: list[dict[str, Any]] = []
    for grp_list in prot_groups.values():
        if len(grp_list) == 1:
            no_collision_hits.append(grp_list[0])
            continue
        grp_list.sort(key=lambda r: (-r["angle_DHA_deg"], r["dist_DA_A"]))
        kept_grp: list[dict[str, Any]] = []
        for cand in grp_list:
            collides = any(
                cand["direction"] != prev["direction"]
                and float(np.linalg.norm(cand["h_xyz"] - prev["h_xyz"])) < HBOND_COLLISION_HH_A
                for prev in kept_grp
            )
            if not collides:
                kept_grp.append(cand)
        no_collision_hits.extend(kept_grp)

    # Deduplicate per unique donor H atom (keep shortest D-A, tie-break largest angle)
    donor_groups: dict[tuple, list[dict[str, Any]]] = {}
    for h in no_collision_hits:
        donor_groups.setdefault(h["donor_h_key"], []).append(h)

    final_hits: list[dict[str, Any]] = []
    bifurcated_notes: list[str] = []
    for grp in donor_groups.values():
        grp.sort(key=lambda r: (r["dist_DA_A"], -r["angle_DHA_deg"]))
        final_hits.append(grp[0])
        for sec in grp[1:]:
            bifurcated_notes.append(
                f"{sec['direction']}:{sec['res']}.{sec['prot_atom']}-{sec['lig_elem']}"
                f"({sec['dist_DA_A']:.2f}A,{sec['angle_DHA_deg']:.1f}deg)"
            )

    final_hits.sort(key=lambda r: (r["dist_DA_A"], -r["angle_DHA_deg"]))
    res_names = sorted({h["res"] for h in final_hits})
    return final_hits, res_names, bifurcated_notes


def compute_key_residue_distances(struct: Structure.Structure, lig_xyz: np.ndarray) -> dict[str, float]:
    """Compute minimum heavy-atom distances (A) from ligand to KEY_RESIDUES (337, 375, 377:SG, 512, 551)."""
    chain = struct[0]["A"]
    out = {}
    col_map = {
        337: "Dist_ARG337_min_A",
        375: "Dist_ASP375_min_A",
        512: "Dist_TRP512_min_A",
        551: "Dist_GLU551_min_A",
    }
    for rid in KEY_RESIDUES:
        if rid == 377:
            if 377 in chain and "SG" in chain[377]:
                sg_xyz = chain[377]["SG"].get_coord()
                out["Dist_CYS377_SG_min_A"] = round(float(np.min(np.linalg.norm(lig_xyz - sg_xyz[None, :], axis=-1))), 3)
            else:
                out["Dist_CYS377_SG_min_A"] = np.nan
        else:
            col = col_map[rid]
            if rid in chain:
                rcoords = _heavy_coords_from_residue(chain[rid])
                if len(rcoords) > 0:
                    out[col] = round(float(np.min(np.linalg.norm(lig_xyz[:, None, :] - rcoords[None, :, :], axis=-1))), 3)
                else:
                    out[col] = np.nan
            else:
                out[col] = np.nan
    return out


def compute_mass_weighted_com(mol_no_h: Chem.Mol, lig_xyz: np.ndarray) -> np.ndarray:
    """Compute atomic-mass-weighted center of mass across heavy atoms."""
    masses = np.array([a.GetMass() for a in mol_no_h.GetAtoms()], dtype=float)
    return np.average(lig_xyz, axis=0, weights=masses)


def classify_pocket_zone(
    box_name: str,
    com_to_center: float,
    hit_wall: bool,
    dists: dict[str, float],
) -> tuple[str, bool]:
    """Assign descriptive Pocket_Zone and tightened In_Latch_Pocket flag.

    For CTE poses:
      - ``exterior_shelf_ser510``: Dist_ASP375 > 10.0 A and COM > 8.0 A (outside groove on SER510/ARG337 shelf)
      - ``boundary_adjacent``: Hit_Box_Wall (MaxAxis >= 10.85 A) or COM > 8.0 A (latch-adjacent box boundary)
      - ``latch_pocket``: inside upper CTE-C-lobe latch groove (COM <= 8.0, not wall, ASP375 <= 10.0,
                          ARG337 <= 9.5, GLU551 <= 5.0)
      - ``sub_pocket_asp375``: lower ASP375/CYS549 sub-pocket far from the ARG337/GLU551/TRP512 latch mouth
    For ATP poses:
      - ``atp_excluded_wall``: Hit_Box_Wall or COM > 8.0 A
      - ``atp_cleft``: COM <= 8.0 A and not Hit_Box_Wall
    """
    if box_name == "ATP":
        zone = "atp_excluded_wall" if (hit_wall or com_to_center > 8.0) else "atp_cleft"
        return zone, False

    d_asp = dists.get("Dist_ASP375_min_A", np.nan)
    d_arg = dists.get("Dist_ARG337_min_A", np.nan)
    d_glu = dists.get("Dist_GLU551_min_A", np.nan)

    if (not np.isnan(d_asp)) and d_asp > 10.0 and com_to_center > 8.0:
        return "exterior_shelf_ser510", False
    if hit_wall or com_to_center > 8.0:
        return "boundary_adjacent", False
    if (
        (not np.isnan(d_asp) and d_asp <= 10.0)
        and (not np.isnan(d_arg) and d_arg <= 9.5)
        and (not np.isnan(d_glu) and d_glu <= 5.0)
    ):
        return "latch_pocket", True
    return "sub_pocket_asp375", False


def audit_ph74_microstates(smiles: str) -> dict[str, Any]:
    """Run dimorphite_dl (pH 7.0-7.8, precision=1.0) and RDKit TautomerEnumerator on a ligand SMILES.

    Note: dimorphite_dl emits enumerated microstates in deprotonated-first order (NOT ranked by
    thermodynamic population), widens the pKa window by +/-precision (6.0-8.8), and exhibits known
    pKa rule artifacts (over-deprotonating lactam NH and phenolic dianions, while omitting fused
    benzotriazole ionization on BC_Bzt_N9).
    """
    import dimorphite_dl  # type: ignore

    if hasattr(dimorphite_dl, "protonate_smiles"):
        res = dimorphite_dl.protonate_smiles(
            smiles, ph_min=7.0, ph_max=7.8, precision=1.0
        )
        prot_states = list(res)
    elif hasattr(dimorphite_dl, "DimorphiteDL"):
        dl = dimorphite_dl.DimorphiteDL(min_ph=7.0, max_ph=7.8, pka_precision=1.0)
        prot_states = list(dl.protonate(smiles))
    elif hasattr(dimorphite_dl, "run_with_mol_list"):
        mol = Chem.MolFromSmiles(smiles)
        mols = dimorphite_dl.run_with_mol_list(
            [mol], min_ph=7.0, max_ph=7.8, pka_precision=1.0
        )
        prot_states = [Chem.MolToSmiles(m) for m in mols if m is not None]
    else:
        raise AttributeError("Unrecognized dimorphite_dl API")

    canon_prot = []
    for s in prot_states:
        m = Chem.MolFromSmiles(s)
        if m is not None:
            cs = Chem.MolToSmiles(m, isomericSmiles=True)
            if cs not in canon_prot:
                canon_prot.append(cs)
    if not canon_prot:
        raise RuntimeError(f"dimorphite_dl returned zero valid SMILES for {smiles}")

    mol = Chem.MolFromSmiles(smiles)
    enumerator = rdMolStandardize.TautomerEnumerator()
    enumerator.SetMaxTautomers(64)
    canon_taut = enumerator.Canonicalize(mol)
    taut_list = list(enumerator.Enumerate(mol))
    taut_smiles = sorted({Chem.MolToSmiles(t, isomericSmiles=True) for t in taut_list})

    charges = []
    for s in canon_prot:
        m = Chem.MolFromSmiles(s)
        if m is not None:
            charges.append(Chem.GetFormalCharge(m))
    notes = []
    if len(canon_prot) == 1 and charges == [0]:
        notes.append("neutral_single_microstate_pH7.0-7.8")
    else:
        notes.append(f"charges={sorted(set(charges))}; dimorphite_order=deprotonated_first_unranked")

    return {
        "pH74_Microstate_Count": len(canon_prot),
        "pH74_Enumerated_SMILES": ";".join(canon_prot),
        "pH74_Tautomer_Count": len(taut_smiles),
        "pH74_Canonical_Tautomer": Chem.MolToSmiles(canon_taut, isomericSmiles=True),
        "pH74_Notes": "; ".join(notes),
    }


def _find_oh_dihedrals(mol_h: Chem.Mol) -> list[tuple[int, int, int, int, list[float]]]:
    """Identify rotatable -OH torsions (Y-X-O-H) and appropriate rotamer grids."""
    dihedrals = []
    for atom in mol_h.GetAtoms():
        if atom.GetSymbol() != "O" or atom.GetDegree() != 2:
            continue
        nbs = list(atom.GetNeighbors())
        h_nbs = [n for n in nbs if n.GetSymbol() == "H"]
        heavy_nbs = [n for n in nbs if n.GetSymbol() != "H"]
        if len(h_nbs) != 1 or len(heavy_nbs) != 1:
            continue
        x_atom = heavy_nbs[0]
        y_cands = [n for n in x_atom.GetNeighbors() if n.GetIdx() != atom.GetIdx() and n.GetSymbol() != "H"]
        if not y_cands:
            continue
        y_atom = y_cands[0]
        grid = (
            [0.0, 180.0]
            if (x_atom.GetIsAromatic() or x_atom.GetHybridization() == Chem.HybridizationType.SP2)
            else [60.0, 180.0, -60.0]
        )
        dihedrals.append((y_atom.GetIdx(), x_atom.GetIdx(), atom.GetIdx(), h_nbs[0].GetIdx(), grid))
    return dihedrals


def _eval_bound_mmff94s_single_dielectric(
    pose_mol_no_h: Chem.Mol,
    dielectric: float,
    ligand_name: str,
    context_tag: str,
) -> float:
    """Compute E_bound in MMFF94s(dielectric) with heavy atoms frozen and -OH rotamer search."""
    mol_h = Chem.AddHs(Chem.Mol(pose_mol_no_h), addCoords=True)
    props = AllChem.MMFFGetMoleculeProperties(mol_h, mmffVariant="MMFF94s")
    if props is None:
        raise RuntimeError(f"MMFF94s parameterization failed for docked pose {ligand_name} ({context_tag})")
    props.SetMMFFDielectricConstant(float(dielectric))

    heavy_idxs = [atom.GetIdx() for atom in mol_h.GetAtoms() if atom.GetSymbol() != "H"]

    def _min_h_only(m: Chem.Mol) -> float:
        ff = AllChem.MMFFGetMoleculeForceField(m, props, confId=0)
        if ff is None:
            raise RuntimeError(f"MMFF94s force field creation failed for {ligand_name} ({context_tag})")
        for idx in heavy_idxs:
            ff.AddFixedPoint(idx)
        rc = ff.Minimize(maxIts=500)
        if rc != 0:
            rc = ff.Minimize(maxIts=1000)
        if rc != 0:
            raise RuntimeError(
                f"MMFF94s(eps={dielectric}) H-only minimization failed to converge (rc={rc}) for {ligand_name} ({context_tag})"
            )
        return float(ff.CalcEnergy())

    base_mol = Chem.Mol(mol_h)
    e_bound = _min_h_only(base_mol)

    oh_dihedrals = _find_oh_dihedrals(mol_h)
    if oh_dihedrals:
        if len(oh_dihedrals) <= 4:
            grids = [d[4] for d in oh_dihedrals]
            for combo in itertools.product(*grids):
                trial = Chem.Mol(mol_h)
                tconf = trial.GetConformer(0)
                for (y_i, x_i, o_i, h_i, _), deg in zip(oh_dihedrals, combo):
                    rdMolTransforms.SetDihedralDeg(tconf, y_i, x_i, o_i, h_i, float(deg))
                e_trial = _min_h_only(trial)
                if e_trial < e_bound:
                    e_bound = e_trial
        else:
            best_trial = Chem.Mol(base_mol)
            for y_i, x_i, o_i, h_i, grid in oh_dihedrals:
                best_local = Chem.Mol(best_trial)
                for deg in grid:
                    cand = Chem.Mol(best_trial)
                    rdMolTransforms.SetDihedralDeg(cand.GetConformer(0), y_i, x_i, o_i, h_i, float(deg))
                    e_trial = _min_h_only(cand)
                    if e_trial < e_bound:
                        e_bound = e_trial
                        best_local = cand
                best_trial = best_local
    return e_bound


def compute_pose_strain_mmff94s(
    pose_mol_no_h: Chem.Mol,
    e_unbound_aq: float,
    e_unbound_vac: float,
    ligand_name: str,
    context_tag: str,
) -> dict[str, Any]:
    """Compute aqueous (eps=78.4, primary) and gas-phase (eps=1.0, secondary) MMFF94s pose strain."""
    e_bound_aq = _eval_bound_mmff94s_single_dielectric(
        pose_mol_no_h, MMFF_DIELECTRIC_AQ, ligand_name, context_tag
    )
    e_bound_vac = _eval_bound_mmff94s_single_dielectric(
        pose_mol_no_h, MMFF_DIELECTRIC_VAC, ligand_name, context_tag
    )

    def _clean_delta(eb: float, eu: float, tag: str) -> float:
        # Three-band handling:
        #   raw < -0.5      : severe warning (possible unbound conformer search miss), returned raw
        #   -0.5 <= raw < -0.05 : minor negative strain warning, returned raw (never silently negative)
        #   -0.05 <= raw < 0.0  : minimization numerical tolerance noise floor, clamped to 0.0
        raw = eb - eu
        if raw < -0.5:
            warnings.warn(
                f"Unexpectedly negative {tag} strain ({raw:.3f} kcal/mol) for {ligand_name} ({context_tag}): "
                f"E_bound={eb:.3f}, E_unbound_min={eu:.3f}.",
                RuntimeWarning,
                stacklevel=3,
            )
            return raw
        if -0.5 <= raw < -0.05:
            warnings.warn(
                f"Minor negative {tag} strain ({raw:.3f} kcal/mol) for {ligand_name} ({context_tag}): "
                f"E_bound={eb:.3f}, E_unbound_min={eu:.3f}.",
                RuntimeWarning,
                stacklevel=3,
            )
            return raw
        if -0.05 <= raw < 0.0:
            return 0.0
        return raw

    delta_aq = _clean_delta(e_bound_aq, e_unbound_aq, "aqueous")
    delta_vac = _clean_delta(e_bound_vac, e_unbound_vac, "gas-phase")

    return {
        "E_bound_MMFF94s_aq_kcal": round(e_bound_aq, 4),
        "E_unbound_min_MMFF94s_aq_kcal": round(e_unbound_aq, 4),
        "DeltaE_strain_aq_kcal": round(delta_aq, 4),
        "DeltaE_strain_vac_kcal": round(delta_vac, 4),
        "Strain_Flag": bool(delta_aq > STRAIN_FLAG_THRESHOLD_KCAL),
    }


def add_summary_columns(df: pd.DataFrame) -> pd.DataFrame:
    """Append cryo-EM 4-chain ensemble mean/SD, in-latch count, ddG_apo, and ddG_holo per (Ligand, Scorer)."""
    df = df.copy()
    cryo_names = {c[0] for c in CRYOEM_CHAINS}

    cryo_stats = {}
    cryo_inlatch_map = {}
    ddg_apo_map = {}
    ddg_holo_map = {}
    for (lig, scorer), grp in df.groupby(["Name", "Scorer"]):
        cryo_sub = grp[grp["Receptor"].isin(cryo_names) & (grp["Box"] == "CTE")]
        cryo_vals = cryo_sub["Score_kcal"].dropna()
        if len(cryo_vals) > 0:
            cryo_stats[(lig, scorer)] = (
                round(float(cryo_vals.mean()), 3),
                round(float(cryo_vals.std(ddof=1)), 3) if len(cryo_vals) > 1 else np.nan,
            )
            cryo_inlatch_map[(lig, scorer)] = int(cryo_sub["In_Latch_Pocket"].sum())
        else:
            cryo_stats[(lig, scorer)] = (np.nan, np.nan)
            cryo_inlatch_map[(lig, scorer)] = 0

        af_cte = grp[(grp["Receptor"] == "AF") & (grp["Box"] == "CTE")]["Score_kcal"]
        af_atp = grp[(grp["Receptor"] == "AF") & (grp["Box"] == "ATP")]["Score_kcal"]
        ddg_apo_map[(lig, scorer)] = (
            round(float(af_cte.iloc[0] - af_atp.iloc[0]), 3)
            if (len(af_cte) > 0 and len(af_atp) > 0)
            else np.nan
        )

        h_cte = grp[(grp["Receptor"] == "AF_ATP_Mg") & (grp["Box"] == "CTE")]["Score_kcal"]
        h_atp = grp[(grp["Receptor"] == "AF_ATP_Mg") & (grp["Box"] == "ATP")]["Score_kcal"]
        ddg_holo_map[(lig, scorer)] = (
            round(float(h_cte.iloc[0] - h_atp.iloc[0]), 3)
            if (len(h_cte) > 0 and len(h_atp) > 0)
            else np.nan
        )

    df["CryoEM_4ch_CTE_Mean_kcal"] = [cryo_stats[(n, s)][0] for n, s in zip(df["Name"], df["Scorer"])]
    df["CryoEM_4ch_CTE_SD_kcal"] = [cryo_stats[(n, s)][1] for n, s in zip(df["Name"], df["Scorer"])]
    df["CryoEM_4ch_InLatch_Count"] = [cryo_inlatch_map[(n, s)] for n, s in zip(df["Name"], df["Scorer"])]
    df["ddG_apo_kcal"] = [ddg_apo_map[(n, s)] for n, s in zip(df["Name"], df["Scorer"])]
    df["ddG_holo_kcal"] = [ddg_holo_map[(n, s)] for n, s in zip(df["Name"], df["Scorer"])]
    return df


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Multi-structure ensemble AutoDock Vina 1.2.5 docking QC benchmark.")
    p.add_argument(
        "--smoke-test",
        action="store_true",
        help="Run CID_5396150 on AF, 9EII_B, and AF_ATP_Mg (both scorers) without overwriting production CSV.",
    )
    p.add_argument(
        "--rescore-hbonds-only",
        action="store_true",
        help="Re-run filter_pose_strict_hbonds_v2 on archived receptors_ensemble/ & poses_ensemble/ PDBQTs and update H-bond columns in ensemble_docking_qc.csv without re-docking.",
    )
    p.add_argument(
        "--exhaustiveness",
        type=int,
        default=EXHAUSTIVENESS,
        help=f"Vina exhaustiveness (default: {EXHAUSTIVENESS}).",
    )
    p.add_argument(
        "--atp-exhaustiveness",
        type=int,
        default=16,
        help="Vina exhaustiveness for ATP4- holo receptor docking (default: 16; capped at 8 in --smoke-test).",
    )
    p.add_argument(
        "--cpu",
        type=int,
        default=VINA_CPU,
        help=f"CPU threads passed to Vina --cpu (0 = auto; default: {VINA_CPU}).",
    )
    p.add_argument(
        "--rebuild-holo",
        action="store_true",
        help="Force rebuilding cached AF_ATP_Mg.pdbqt.",
    )
    args = p.parse_args()
    if args.exhaustiveness <= 0:
        p.error("--exhaustiveness must be > 0.")
    if args.atp_exhaustiveness <= 0:
        p.error("--atp-exhaustiveness must be > 0.")
    if args.cpu < 0:
        p.error("--cpu must be >= 0.")
    return args


def rescore_archived_hbonds_only() -> None:
    """Re-evaluate strict H-bond columns directly from archived PDBQTs without re-docking."""
    if not OUT_CSV.exists():
        raise FileNotFoundError(f"Production CSV not found: {OUT_CSV}")
    df = pd.read_csv(OUT_CSV)
    rec_names = sorted(df["Receptor"].unique())
    rec_structs: dict[str, Structure.Structure] = {}
    for rn in rec_names:
        rp = RECEPTOR_CACHE_DIR / f"{rn}.pdbqt"
        if not rp.exists():
            raise FileNotFoundError(f"Archived receptor PDBQT not found: {rp}")
        rec_structs[rn] = _load_receptor_pdbqt_as_struct(rp, rn)

    holo_pdbqt = RECEPTOR_CACHE_DIR / "AF_ATP_Mg.pdbqt"
    holo_atp_mol_h = _build_holo_atp_mol_h(holo_pdbqt) if holo_pdbqt.exists() else None

    changed_rows: list[tuple[int, str, int, int, str, str]] = []
    new_counts: list[int] = []
    new_res: list[str] = []
    new_details: list[str] = []
    new_bifs: list[str] = []

    for idx, row in df.iterrows():
        pose_stem = f"{row['Name']}_{row['Receptor']}_{row['Box']}_{row['Scorer']}"
        pose_pdbqt = POSE_DIR / f"{pose_stem}.pdbqt"
        if not pose_pdbqt.exists():
            raise FileNotFoundError(f"Archived pose PDBQT not found: {pose_pdbqt}")
        _, pose_mol_h, lig_xyz = _extract_top_pose_mol_with_template(
            pose_pdbqt, str(row["SMILES"]), pose_name=pose_stem
        )
        extra_atp = holo_atp_mol_h if (row["Receptor"] == "AF_ATP_Mg" and row["Box"] == "ATP") else None
        strict_hb, hb_res, bif_notes = filter_pose_strict_hbonds_v2(
            rec_structs[str(row["Receptor"])],
            pose_mol_h,
            lig_xyz,
            extra_atp_mol_h=extra_atp,
            dist_min=HBOND_DIST_MIN,
            dist_max=HBOND_DIST_MAX,
            min_angle_deg=HBOND_MIN_ANGLE_DEG,
        )
        cnt = len(strict_hb)
        hb_res_str = ";".join(hb_res) if hb_res else "none_found"
        hb_details_str = (
            ";".join(
                f"{h['direction']}:{h['res']}.{h['prot_atom']}-{h['lig_elem']}"
                f"({h['dist_DA_A']:.2f}A,{h['angle_DHA_deg']:.1f}deg)"
                for h in strict_hb
            )
            if strict_hb
            else "none_found"
        )
        bif_str = ";".join(bif_notes) if bif_notes else "none_found"

        if (
            cnt != int(row["Strict_HBond_Count"])
            or hb_res_str != str(row["Strict_HBond_Residues"])
            or hb_details_str != str(row["Strict_HBond_Details"])
            or bif_str != str(row["Bifurcated_Secondary_Notes"])
        ):
            changed_rows.append(
                (int(idx) + 2, pose_stem, int(row["Strict_HBond_Count"]), cnt, str(row["Strict_HBond_Details"]), hb_details_str)
            )
        new_counts.append(cnt)
        new_res.append(hb_res_str)
        new_details.append(hb_details_str)
        new_bifs.append(bif_str)

    df["Strict_HBond_Count"] = new_counts
    df["Strict_HBond_Residues"] = new_res
    df["Strict_HBond_Details"] = new_details
    df["Bifurcated_Secondary_Notes"] = new_bifs
    df.to_csv(OUT_CSV, index=False, lineterminator="\n")
    print(f"Re-scored H-bonds across {len(df)} archived poses. Changed rows: {len(changed_rows)}", flush=True)
    for csv_line, stem, old_c, new_c, old_d, new_d in changed_rows:
        print(f"  CSV L{csv_line:3d} | {stem:42s} | {old_c} -> {new_c} | OLD: {old_d} | NEW: {new_d}", flush=True)


def main() -> None:
    args = parse_args()
    if args.rescore_hbonds_only:
        rescore_archived_hbonds_only()
        return
    vina_bin = find_vina_binary()
    print(f"Using Vina binary: {vina_bin}", flush=True)
    panel_df = load_priority_panel()

    if args.smoke_test:
        panel_df = panel_df[panel_df["Name"] == "CID_5396150"].copy()
        run_pairs = [
            ("AF", "CTE"),
            ("AF", "ATP"),
            ("9EII_B", "CTE"),
            ("AF_ATP_Mg", "CTE"),
            ("AF_ATP_Mg", "ATP"),
        ]
        save_pose_dir = None
        exhaust = min(args.exhaustiveness, 8)
        print("=== SMOKE TEST MODE (CID_5396150; AF, 9EII_B, AF_ATP_Mg; vina + vinardo) ===", flush=True)
    else:
        run_pairs = RECEPTOR_BOX_PAIRS
        save_pose_dir = POSE_DIR
        save_pose_dir.mkdir(parents=True, exist_ok=True)
        RECEPTOR_CACHE_DIR.mkdir(parents=True, exist_ok=True)
        exhaust = args.exhaustiveness
        print(
            f"=== FULL ENSEMBLE DOCKING QC BENCHMARK ({len(panel_df)} ligands x {len(run_pairs)} rec/box x "
            f"{len(SCORERS)} scorers = {len(panel_df)*len(run_pairs)*len(SCORERS)} runs) ===",
            flush=True,
        )

    mmcif_parser = MMCIFParser(QUIET=True)
    af_struct_raw = mmcif_parser.get_structure("AF", str(AF_CIF))
    af_res = [r for r in af_struct_raw[0]["A"] if r.id[0] == " " and "CA" in r and RES_MIN <= r.id[1] <= RES_MAX]

    with tempfile.TemporaryDirectory() as tmp:
        tmp_dir = Path(tmp)
        rec_out_dir = tmp_dir if args.smoke_test else RECEPTOR_CACHE_DIR

        # 1. Prepare and archive AF apo receptor
        af_pdbqt = rec_out_dir / "AF.pdbqt"
        _, af_fixed_struct = pdb_to_receptor_pdbqt(AF_PDB, af_pdbqt, tmp_dir, "AF")
        rec_pdbqts: dict[str, Path] = {"AF": af_pdbqt}
        rec_structs: dict[str, Structure.Structure] = {"AF": af_fixed_struct}
        print(f"[Receptor] AF prepared ({len(af_res)} residues, chain A 115-581; ff14SB pH 7.4 Hs).", flush=True)

        # 2. Prepare and archive superposed cryo-EM receptors
        needed_recs = {r for r, _ in run_pairs}
        for label, cif_path, ch_id in CRYOEM_CHAINS:
            if label not in needed_recs:
                continue
            out_pdb = tmp_dir / f"{label}.pdb"
            out_pdbqt = rec_out_dir / f"{label}.pdbqt"
            _, meta = prepare_superposed_cryoem_pdb(af_res, cif_path, ch_id, label, out_pdb)
            _, fixed_cryo_struct = pdb_to_receptor_pdbqt(out_pdb, out_pdbqt, tmp_dir, label)
            rec_pdbqts[label] = out_pdbqt
            rec_structs[label] = fixed_cryo_struct
            print(
                f"[Cryo-EM] {label:6s} ({meta['cif']} ch {ch_id}) | "
                f"aligned_CA={meta['aligned_ca']} (dropped={meta['dropped_offset_outliers']}) | "
                f"CA_RMSD={meta['ca_rmsd_A']:.3f} A | "
                f"offset={meta['resid_offset_applied']} raw_range={meta['raw_offset_range']} | saved={meta['saved_residues']}",
                flush=True,
            )

        # 3. Prepare and archive AF_ATP_Mg holo receptor
        holo_atp_mol_h: Chem.Mol | None = None
        if "AF_ATP_Mg" in needed_recs:
            cached_holo_pdbqt = rec_out_dir / "AF_ATP_Mg.pdbqt"
            cached_holo_meta = rec_out_dir / "AF_ATP_Mg_meta.json"
            atp_ex = min(args.atp_exhaustiveness, 8) if args.smoke_test else args.atp_exhaustiveness
            af_sha256 = _file_sha256(af_pdbqt)
            use_cache = False
            if (not args.smoke_test) and cached_holo_pdbqt.exists() and cached_holo_meta.exists() and not args.rebuild_holo:
                cand_meta = json.loads(cached_holo_meta.read_text(encoding="utf-8"))
                if (
                    cand_meta.get("af_pdbqt_sha256") == af_sha256
                    and cand_meta.get("atp_exhaustiveness") == atp_ex
                ):
                    holo_meta = cand_meta
                    use_cache = True
                else:
                    print(
                        "[Holo] Cached AF_ATP_Mg invalidated (AF.pdbqt SHA-256 or --atp-exhaustiveness mismatch); rebuilding.",
                        flush=True,
                    )
            if not use_cache:
                af_res_fixed = [r for r in af_fixed_struct[0]["A"] if r.id[0] == " " and "CA" in r]
                holo_meta = build_af_atp_mg_pdbqt(
                    vina_bin,
                    af_fixed_struct,
                    af_res_fixed,
                    af_pdbqt,
                    cached_holo_pdbqt,
                    tmp_dir,
                    atp_exhaustiveness=atp_ex,
                    cpu=args.cpu,
                )
                _write_text_lf(cached_holo_meta, json.dumps(holo_meta, indent=2) + "\n")
            rec_pdbqts["AF_ATP_Mg"] = cached_holo_pdbqt
            rec_structs["AF_ATP_Mg"] = af_fixed_struct
            holo_atp_mol_h = _build_holo_atp_mol_h(cached_holo_pdbqt)
            holo_verb = "loaded from cache" if use_cache else "built"
            print(
                f"[Holo] AF_ATP_Mg {holo_verb}: {holo_meta['holo_source']}\n"
                f"       mode={holo_meta['selected_mode']}/{holo_meta['n_modes_evaluated']} | "
                f"ATP_vina={holo_meta['atp_vina_score_kcal']:.3f} kcal/mol | "
                f"clashes(<2A)={holo_meta['total_clashes_lt_2.0A']} "
                f"(ATP-AF={holo_meta['atp_af_clashes_lt_2.0A']}, MG-AF={holo_meta['mg_af_clashes_lt_2.0A']}, "
                f"MG-ATP={holo_meta['mg_atp_clashes_lt_2.0A']})\n"
                f"       min_ATP_AF={holo_meta['min_atp_AF_A']:.3f} A | min_MG_AF={holo_meta['min_mg_AF_A']:.3f} A | "
                f"MG->P={holo_meta['mg_to_P_min_A']:.3f} A | MG->bridgeO={holo_meta['mg_to_bridging_O_min_A']:.3f} A\n"
                f"       ATP->LYS219:NZ={holo_meta['atp_to_LYS219_NZ_A']:.3f} A | "
                f"ASP362:O={holo_meta['atp_to_ASP362_O_A']:.3f} A | "
                f"ASP384:O={holo_meta['atp_to_ASP384_O_A']:.3f} A | "
                f"Hinge={holo_meta['atp_to_hinge_A']:.3f} A | "
                f"PO4->ASP384:O={holo_meta['po4_to_ASP384_O_A']:.3f} A\n"
                f"       MG->PO4={holo_meta['mg_to_PO4_A']:.3f} A | "
                f"MG->ASP384:O={holo_meta['mg_to_ASP384_O_A']:.3f} A | "
                f"ATP_q={holo_meta['atp_charge_sum_e']:.3f} e | ATP_HETATM={holo_meta['atp_pdbqt_atom_lines']}",
                flush=True,
            )

        # 4. Ligand prep (200-conf aqueous MMFF94s global min), pH 7.4 microstate/tautomer QC, & vac baselines
        lig_pdbqts: dict[str, Path] = {}
        lig_ph74_qc: dict[str, dict[str, Any]] = {}
        lig_unbound_aq: dict[str, float] = {}
        lig_unbound_vac: dict[str, float] = {}
        print("\n=== Ligand pH 7.4 Microstate / Tautomer QC & 200-Conf MMFF94s Unbound Baselines ===", flush=True)
        for _, row in panel_df.iterrows():
            name = row["Name"]
            smi = row["SMILES"]
            lig_pdbqt = tmp_dir / f"{name}.pdbqt"
            e_aq, n_aq = smiles_to_pdbqt(
                smi, lig_pdbqt, num_confs=STRAIN_NUM_CONFS, dielectric=MMFF_DIELECTRIC_AQ
            )
            _, e_vac, n_vac = embed_lowest_energy_mmff94s(
                smi, num_confs=STRAIN_NUM_CONFS, dielectric=MMFF_DIELECTRIC_VAC
            )
            lig_pdbqts[name] = lig_pdbqt
            lig_unbound_aq[name] = e_aq
            lig_unbound_vac[name] = e_vac

            qc = audit_ph74_microstates(smi)
            lig_ph74_qc[name] = qc
            print(
                f"{name:18s} | HA={row['HeavyAtoms']:2d} | pH7.4_states={qc['pH74_Microstate_Count']} | "
                f"tautomers={qc['pH74_Tautomer_Count']:2d} | E_aq={e_aq:7.3f} (n={n_aq}) | "
                f"E_vac={e_vac:7.3f} (n={n_vac}) | {qc['pH74_Notes']}",
                flush=True,
            )

        # 5. Execute docking matrix + strict H-bond + distance + pocket zone + strain audits
        print("\n=== Docking Matrix ===", flush=True)
        rows = []
        for _, lrow in panel_df.iterrows():
            name = lrow["Name"]
            smi = lrow["SMILES"]
            n_heavy = int(lrow["HeavyAtoms"])
            lig_pdbqt = lig_pdbqts[name]
            qc = lig_ph74_qc[name]
            e_unb_aq = lig_unbound_aq[name]
            e_unb_vac = lig_unbound_vac[name]

            for scorer in SCORERS:
                for rec_name, box_name in run_pairs:
                    rec_pdbqt = rec_pdbqts[rec_name]
                    rec_struct = rec_structs[rec_name]
                    center = BOX_CENTERS[box_name]
                    pose_stem = f"{name}_{rec_name}_{box_name}_{scorer}"

                    if save_pose_dir is not None:
                        out_pdbqt = save_pose_dir / f"{pose_stem}.pdbqt"
                    else:
                        out_pdbqt = tmp_dir / f"{pose_stem}.pdbqt"

                    score = run_vina(
                        vina_bin=vina_bin,
                        rec_pdbqt=rec_pdbqt,
                        lig_pdbqt=lig_pdbqt,
                        center=center,
                        scoring=scorer,
                        out_pdbqt=out_pdbqt,
                        exhaustiveness=exhaust,
                        cpu=args.cpu,
                    )
                    le = round(-score / n_heavy, 4)

                    pose_mol, pose_mol_h, lig_xyz = _extract_top_pose_mol_with_template(
                        out_pdbqt, smi, pose_name=pose_stem
                    )
                    if save_pose_dir is not None:
                        save_pose_sdf(pose_mol, save_pose_dir / f"{pose_stem}.sdf")

                    extra_atp = holo_atp_mol_h if (rec_name == "AF_ATP_Mg" and box_name == "ATP") else None
                    strict_hb, hb_res, bif_notes = filter_pose_strict_hbonds_v2(
                        rec_struct,
                        pose_mol_h,
                        lig_xyz,
                        extra_atp_mol_h=extra_atp,
                        dist_min=HBOND_DIST_MIN,
                        dist_max=HBOND_DIST_MAX,
                        min_angle_deg=HBOND_MIN_ANGLE_DEG,
                    )
                    hb_res_str = ";".join(hb_res) if hb_res else "none_found"
                    hb_details_str = (
                        ";".join(
                            f"{h['direction']}:{h['res']}.{h['prot_atom']}-{h['lig_elem']}"
                            f"({h['dist_DA_A']:.2f}A,{h['angle_DHA_deg']:.1f}deg)"
                            for h in strict_hb
                        )
                        if strict_hb
                        else "none_found"
                    )
                    bif_str = ";".join(bif_notes) if bif_notes else "none_found"

                    dists = compute_key_residue_distances(rec_struct, lig_xyz)
                    box_ctr = np.asarray(center, dtype=float)
                    com_xyz = compute_mass_weighted_com(pose_mol, lig_xyz)
                    com_to_center = round(float(np.linalg.norm(com_xyz - box_ctr)), 3)
                    max_axis = round(float(np.max(np.abs(lig_xyz - box_ctr))), 3)
                    hit_wall = bool(max_axis >= BOX_WALL_AXIS_THRESHOLD_A)
                    pocket_zone, in_latch = classify_pocket_zone(box_name, com_to_center, hit_wall, dists)

                    strain = compute_pose_strain_mmff94s(
                        pose_mol,
                        e_unbound_aq=e_unb_aq,
                        e_unbound_vac=e_unb_vac,
                        ligand_name=name,
                        context_tag=f"{rec_name}_{box_name}_{scorer}",
                    )

                    rec_source = (
                        HOLO_CSV_SOURCE if rec_name == "AF_ATP_Mg"
                        else ("AF-Q9BXM7-F1 apo (115-581)" if rec_name == "AF" else f"Cryo-EM open {rec_name}")
                    )
                    row_data = {
                        "Name": name,
                        "Source": lrow["Source"],
                        "SMILES": smi,
                        "HeavyAtoms": n_heavy,
                        "Receptor": rec_name,
                        "Receptor_Source": rec_source,
                        "Box": box_name,
                        "Scorer": scorer,
                        "Score_kcal": round(score, 3),
                        "LE": le,
                        "COM_to_BoxCenter_A": com_to_center,
                        "MaxAxis_A": max_axis,
                        "Hit_Box_Wall": hit_wall,
                        "Pocket_Zone": pocket_zone,
                        "In_Latch_Pocket": in_latch,
                        "Strict_HBond_Count": len(strict_hb),
                        "Strict_HBond_Residues": hb_res_str,
                        "Strict_HBond_Details": hb_details_str,
                        "Bifurcated_Secondary_Notes": bif_str,
                        **dists,
                        **strain,
                        **qc,
                    }
                    rows.append(row_data)

                    print(
                        f"{name:18s} | {rec_name:9s} | {box_name:3s} | {scorer:7s} | "
                        f"Score={score:7.3f} | LE={le:6.4f} | COM={com_to_center:5.2f} | "
                        f"zone={pocket_zone:21s} | HB={len(strict_hb)} ({hb_res_str}) | "
                        f"dE_aq={strain['DeltaE_strain_aq_kcal']:6.2f} | dE_vac={strain['DeltaE_strain_vac_kcal']:6.2f} | "
                        f"flag={strain['Strain_Flag']}",
                        flush=True,
                    )

    df_out = add_summary_columns(pd.DataFrame(rows))
    if args.smoke_test:
        print("\n=== SMOKE TEST SUMMARY ===", flush=True)
        cols = [
            "Name", "Receptor", "Box", "Scorer", "Score_kcal", "LE",
            "Pocket_Zone", "ddG_apo_kcal", "ddG_holo_kcal", "Strict_HBond_Count",
            "Strict_HBond_Residues", "DeltaE_strain_aq_kcal", "DeltaE_strain_vac_kcal", "Strain_Flag",
        ]
        print(df_out[cols].to_string(index=False), flush=True)
        print("Smoke test completed successfully (production CSV not modified).", flush=True)
    else:
        OUT_DIR.mkdir(parents=True, exist_ok=True)
        df_out.to_csv(OUT_CSV, index=False, lineterminator="\n")
        print(f"\nSaved {len(df_out)} rows to {OUT_CSV}", flush=True)
        print(f"Saved all {len(df_out)} top poses (.pdbqt + .sdf) to {POSE_DIR}", flush=True)
        print(f"Saved all 6 receptors (.pdbqt + AF_ATP_Mg_meta.json) to {RECEPTOR_CACHE_DIR}", flush=True)

        sum_rows = []
        for (name, scorer), grp in df_out.groupby(["Name", "Scorer"], sort=False):
            af_cte = grp[(grp["Receptor"] == "AF") & (grp["Box"] == "CTE")]["Score_kcal"].iloc[0]
            h_cte = grp[(grp["Receptor"] == "AF_ATP_Mg") & (grp["Box"] == "CTE")]["Score_kcal"].iloc[0]
            sum_rows.append(
                {
                    "Name": name,
                    "Scorer": scorer,
                    "AF_CTE": af_cte,
                    "ddG_apo": grp["ddG_apo_kcal"].iloc[0],
                    "AF_ATP_Mg_CTE": h_cte,
                    "ddG_holo": grp["ddG_holo_kcal"].iloc[0],
                    "CryoEM_4ch_Mean": grp["CryoEM_4ch_CTE_Mean_kcal"].iloc[0],
                    "CryoEM_4ch_SD": grp["CryoEM_4ch_CTE_SD_kcal"].iloc[0],
                    "CryoEM_InLatch": int(grp["CryoEM_4ch_InLatch_Count"].iloc[0]),
                    "Max_HB_CTE": int(grp[grp["Box"] == "CTE"]["Strict_HBond_Count"].max()),
                    "Strain_Flags": int(grp["Strain_Flag"].sum()),
                }
            )
        print("\n=== ENSEMBLE DOCKING QC SUMMARY ===", flush=True)
        print(pd.DataFrame(sum_rows).to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
