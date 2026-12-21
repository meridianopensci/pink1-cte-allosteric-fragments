# /// script
# requires-python = ">=3.10"
# dependencies = ["meeko>=0.5", "gemmi>=0.6", "rdkit>=2023.9", "biopython>=1.81", "scipy>=1.11", "pandas>=2.0", "numpy>=1.24", "openmm>=8.0", "pdbfixer>=1.9"]
# ///
"""Orthogonal AutoDock Vina 1.2.5 benchmark on AF-Q9BXM7-F1 (115-581) and superposed cryo-EM 9EII Chain B."""

import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import pandas as pd
from Bio.Align import PairwiseAligner
from Bio.Data.PDBData import protein_letters_3to1
from Bio.PDB import MMCIFParser, PDBIO, Select, Superimposer
from meeko import MoleculePreparation, PDBQTMolecule, PDBQTWriterLegacy, RDKitMolCreate
from openmm import app
from pdbfixer import PDBFixer
from rdkit import Chem
from rdkit.Chem import AllChem

ROOT = Path(__file__).resolve().parent.parent
AF_PDB = ROOT / "data" / "structures" / "PINK1_115_581.pdb"
AF_CIF = ROOT / "data" / "structures" / "AF-Q9BXM7-F1-model_v6.cif"
CIF_9EII = ROOT / "data" / "structures" / "experimental" / "9EII.cif"
COMPOUNDS_CSV = ROOT / "data" / "ligands" / "compounds.csv"
ANALOGS_CSV = ROOT / "data" / "ligands" / "trp512_nextgen_analogs.csv"
OUT_CSV = ROOT / "data" / "docking" / "vina" / "vina_benchmark_summary.csv"
OUT_ANALOGS_CSV = ROOT / "data" / "docking" / "vina" / "vina_trp512_analogs.csv"
POSE_DIR = ROOT / "data" / "docking" / "vina" / "poses"

PANEL = ["BC_Ind_N9", "BC_ImPy_N9", "BC_Bzt_N9", "CID_5396150", "Urolithin_A", "CID_13698516"]
CTE_CENTER = [5.86, 10.66, 20.55]
ATP_CENTER = [15.58, 0.69, -3.36]
BOX_SIZE = [22.0, 22.0, 22.0]
EXHAUSTIVENESS = 16
SEED = 42


class ProteinOnlySelect(Select):
    def accept_residue(self, residue):
        return residue.id[0] == " " and "CA" in residue


def find_vina_binary() -> str:
    env_bin = os.environ.get("VINA_BIN")
    if env_bin and Path(env_bin).exists():
        return env_bin
    which_bin = shutil.which("vina") or shutil.which("vina.exe")
    if which_bin:
        return which_bin
    raise FileNotFoundError("AutoDock Vina binary not found. Put `vina` on PATH or set VINA_BIN.")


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


def pdb_to_receptor_pdbqt(pdb_path: Path, pdbqt_path: Path, work_dir: Path, tag: str) -> None:
    """Fix missing sidechain atoms, add pH 7.4 hydrogens with PDBFixer, and export PDBQT via Meeko."""
    fixer = PDBFixer(filename=str(pdb_path))
    fixer.findMissingResidues()
    fixer.missingResidues = {}
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(7.4)

    prot_pdb = work_dir / f"{tag}_ph74.pdb"
    with open(prot_pdb, "w", encoding="utf-8") as fh:
        app.PDBFile.writeFile(fixer.topology, fixer.positions, fh, keepIds=True)

    mk_rec = find_mk_prepare_receptor()
    base_cmd = [sys.executable, mk_rec] if mk_rec.endswith(".py") else [mk_rec]
    cmd = base_cmd + [
        "--read_pdb", str(prot_pdb),
        "-a",
        "-p", str(pdbqt_path),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        # Fallback for Meeko 0.5 CLI (-o <prefix> -p)
        prefix = work_dir / f"{tag}_meeko"
        cmd_fb = base_cmd + ["--read_pdb", str(prot_pdb), "-a", "-o", str(prefix), "-p"]
        res_fb = subprocess.run(cmd_fb, capture_output=True, text=True, check=True)
        shutil.move(str(prefix.with_suffix(".pdbqt")), str(pdbqt_path))


def prepare_superposed_9eii_pdb(out_pdb: Path) -> None:
    parser = MMCIFParser(QUIET=True)
    af_struct = parser.get_structure("AF", str(AF_CIF))
    af_res = [r for r in af_struct[0]["A"] if r.id[0] == " " and "CA" in r and r.id[1] >= 115]

    exp_struct = parser.get_structure("9EII", str(CIF_9EII))
    ch_b = exp_struct[0]["B"]
    exp_res = [r for r in ch_b if r.id[0] == " " and "CA" in r]

    af_seq = "".join(protein_letters_3to1.get(r.get_resname().strip(), "X") for r in af_res)
    exp_seq = "".join(protein_letters_3to1.get(r.get_resname().strip(), "X") for r in exp_res)

    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -5
    aligner.extend_gap_score = -0.5
    aln = aligner.align(af_seq, exp_seq)[0]
    af_ca, exp_ca = [], []
    for (a0, a1), (e0, e1) in zip(*aln.aligned):
        for da in range(a1 - a0):
            af_ca.append(af_res[a0 + da]["CA"])
            exp_ca.append(exp_res[e0 + da]["CA"])

    sup = Superimposer()
    sup.set_atoms(af_ca, exp_ca)
    sup.apply(list(ch_b.get_atoms()))

    io = PDBIO()
    io.set_structure(ch_b)
    io.save(str(out_pdb), ProteinOnlySelect())


def smiles_to_pdbqt(smiles: str, pdbqt_path: Path) -> None:
    mol = Chem.MolFromSmiles(smiles)
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = SEED
    AllChem.EmbedMolecule(mol, params)
    AllChem.MMFFOptimizeMolecule(mol, maxIters=300)

    prep = MoleculePreparation()
    mol_setups = prep.prepare(mol)
    pdbqt_str, is_ok, err = PDBQTWriterLegacy.write_string(mol_setups[0])
    if not is_ok:
        raise RuntimeError(f"Meeko failed: {err}")
    pdbqt_path.write_text(pdbqt_str, encoding="utf-8")


def run_vina(vina_bin: str, rec_pdbqt: Path, lig_pdbqt: Path, center: list[float], out_pdbqt: Path) -> float:
    cmd = [
        vina_bin,
        "--receptor", str(rec_pdbqt),
        "--ligand", str(lig_pdbqt),
        "--center_x", str(center[0]),
        "--center_y", str(center[1]),
        "--center_z", str(center[2]),
        "--size_x", str(BOX_SIZE[0]),
        "--size_y", str(BOX_SIZE[1]),
        "--size_z", str(BOX_SIZE[2]),
        "--exhaustiveness", str(EXHAUSTIVENESS),
        "--seed", str(SEED),
        "--num_modes", "9",
        "--out", str(out_pdbqt),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    for line in res.stdout.splitlines():
        m = re.match(r"^\s*1\s+(-?\d+\.\d+)", line)
        if m:
            return float(m.group(1))
    raise RuntimeError(f"Could not parse Vina score from stdout:\n{res.stdout}")


def save_top_pose_sdf(pdbqt_path: Path, sdf_path: Path) -> None:
    pmol = PDBQTMolecule.from_file(str(pdbqt_path), skip_typing=True)
    rdmols = RDKitMolCreate.from_pdbqt_mol(pmol)
    mol = rdmols[0]
    if mol is None:
        raise RuntimeError(f"Failed to convert {pdbqt_path} to RDKit Mol")
    w = Chem.SDWriter(str(sdf_path))
    w.write(mol, confId=0)
    w.close()


def main():
    vina_bin = find_vina_binary()
    df_cmp = pd.read_csv(COMPOUNDS_CSV).set_index("Name")
    df_ana = pd.read_csv(ANALOGS_CSV)
    POSE_DIR.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory() as tmp:
        tmp_dir = Path(tmp)
        af_pdbqt = tmp_dir / "af_pink1.pdbqt"
        eii_pdb = tmp_dir / "9eii_B.pdb"
        eii_pdbqt = tmp_dir / "9eii_B.pdbqt"

        pdb_to_receptor_pdbqt(AF_PDB, af_pdbqt, tmp_dir, "af")
        prepare_superposed_9eii_pdb(eii_pdb)
        pdb_to_receptor_pdbqt(eii_pdb, eii_pdbqt, tmp_dir, "9eii_B")
        print("Receptors prepared via PDBFixer (pH 7.4) + Meeko.", flush=True)

        print("\n=== 6-Ligand Panel ===", flush=True)
        rows = []
        for name in PANEL:
            smi = df_cmp.loc[name, "SMILES"]
            lig_pdbqt = tmp_dir / f"{name}.pdbqt"
            smiles_to_pdbqt(smi, lig_pdbqt)

            out_cte_pdbqt = POSE_DIR / f"{name}_af_cte.pdbqt"
            cte_score = run_vina(vina_bin, af_pdbqt, lig_pdbqt, CTE_CENTER, out_cte_pdbqt)
            save_top_pose_sdf(out_cte_pdbqt, POSE_DIR / f"{name}_af_cte.sdf")
            atp_score = run_vina(vina_bin, af_pdbqt, lig_pdbqt, ATP_CENTER, tmp_dir / f"{name}_af_atp.pdbqt")
            eii_score = run_vina(vina_bin, eii_pdbqt, lig_pdbqt, CTE_CENTER, tmp_dir / f"{name}_9eii_cte.pdbqt")
            ddg = round(cte_score - atp_score, 3)

            print(f"{name:14s} | AF_CTE={cte_score:6.3f} | AF_ATP={atp_score:6.3f} | ddG={ddg:+6.3f} | 9EII_CTE={eii_score:6.3f}", flush=True)
            rows.append(
                {
                    "Name": name,
                    "Vina_CTE_kcal": round(cte_score, 3),
                    "Vina_ATP_kcal": round(atp_score, 3),
                    "Vina_ddG_kcal": ddg,
                    "Vina_9EII_CTE_kcal": round(eii_score, 3),
                }
            )

        OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(rows).to_csv(OUT_CSV, index=False)
        print(f"Saved {OUT_CSV}", flush=True)

        print("\n=== 12 TRP512 Analogs ===", flush=True)
        ana_rows = []
        for _, rec in df_ana.iterrows():
            name = rec["Name"]
            smi = rec["SMILES"]
            lig_pdbqt = tmp_dir / f"{name}.pdbqt"
            smiles_to_pdbqt(smi, lig_pdbqt)

            out_cte_pdbqt = POSE_DIR / f"{name}_af_cte.pdbqt"
            out_cte_sdf = POSE_DIR / f"{name}_af_cte.sdf"
            cte_score = run_vina(vina_bin, af_pdbqt, lig_pdbqt, CTE_CENTER, out_cte_pdbqt)
            save_top_pose_sdf(out_cte_pdbqt, out_cte_sdf)

            atp_score = run_vina(vina_bin, af_pdbqt, lig_pdbqt, ATP_CENTER, tmp_dir / f"{name}_af_atp.pdbqt")
            eii_score = run_vina(vina_bin, eii_pdbqt, lig_pdbqt, CTE_CENTER, tmp_dir / f"{name}_9eii_cte.pdbqt")
            ddg = round(cte_score - atp_score, 3)

            print(f"{name:22s} | AF_CTE={cte_score:6.3f} | AF_ATP={atp_score:6.3f} | ddG={ddg:+6.3f} | 9EII_CTE={eii_score:6.3f}", flush=True)
            ana_rows.append(
                {
                    "Name": name,
                    "Parent": rec["Parent"],
                    "Core_Type": rec["Core_Type"],
                    "TRP512_Vector": rec["TRP512_Vector"],
                    "Vina_CTE_kcal": round(cte_score, 3),
                    "Vina_ATP_kcal": round(atp_score, 3),
                    "Vina_ddG_kcal": ddg,
                    "Vina_9EII_CTE_kcal": round(eii_score, 3),
                }
            )

        pd.DataFrame(ana_rows).to_csv(OUT_ANALOGS_CSV, index=False)
        print(f"Saved {OUT_ANALOGS_CSV}", flush=True)


if __name__ == "__main__":
    main()
