# /// script
# requires-python = ">=3.10"
# dependencies = ["biopython>=1.81", "pandas>=2.0", "numpy>=1.24"]
# ///
import urllib.request
from pathlib import Path
import numpy as np
import pandas as pd
from Bio.PDB import MMCIFParser, Superimposer
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB.SASA import ShrakeRupley
from Bio.Align import PairwiseAligner
from Bio.Data.PDBData import protein_letters_3to1

ROOT = Path(__file__).resolve().parent.parent
AF_CIF = ROOT / "data" / "structures" / "AF-Q9BXM7-F1-model_v6.cif"
EXP_DIR = ROOT / "data" / "structures" / "experimental"
EXP_DIR.mkdir(parents=True, exist_ok=True)
OUT_CSV = ROOT / "data" / "structures" / "experimental_pink1_validation.csv"

PDB_IDS = ["9EIH", "9EII", "9EIJ", "9KMR", "9KOX", "9KQN"]
POCKET_RES = [337, 341, 375, 377, 512, 551]
POCKET_CENTER = np.array([5.86, 10.66, 20.55], dtype=float)


def res_to_1letter(res):
    name = res.get_resname().strip()
    return protein_letters_3to1.get(name, "X")


def get_chain_residues(chain):
    return [r for r in chain.get_residues() if r.id[0] == " " and "CA" in r]


def align_chain_to_af(af_res_list, exp_res_list):
    af_seq = "".join(res_to_1letter(r) for r in af_res_list)
    exp_seq = "".join(res_to_1letter(r) for r in exp_res_list)
    if len(exp_seq) < 30:
        return [], 0.0
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -5
    aligner.extend_gap_score = -0.5
    aln = aligner.align(af_seq, exp_seq)[0]
    aligned_af, aligned_exp = aln.aligned
    pairs = []
    ident = 0
    for (a0, a1), (e0, e1) in zip(aligned_af, aligned_exp):
        for da in range(a1 - a0):
            ra = af_res_list[a0 + da]
            re = exp_res_list[e0 + da]
            pairs.append((ra, re))
            if res_to_1letter(ra) == res_to_1letter(re):
                ident += 1
    seq_id = ident / max(len(pairs), 1)
    return pairs, seq_id


def residue_sasa_sum(residues):
    return float(sum(getattr(r, "sasa", 0.0) for r in residues))


def main():
    parser = MMCIFParser(QUIET=True)
    af_struct = parser.get_structure("AF_PINK1", str(AF_CIF))
    af_res = [r for r in get_chain_residues(af_struct[0]["A"]) if r.id[1] >= 115]
    af_res_map = {r.id[1]: r for r in af_res}

    sr = ShrakeRupley()
    sr.compute(af_struct[0]["A"], level="R")
    af_pocket_res = [af_res_map[i] for i in POCKET_RES]
    af_pocket_sasa = residue_sasa_sum(af_pocket_res)
    af_res_sasa = {i: round(float(af_res_map[i].sasa), 1) for i in POCKET_RES}

    print(f"AF-Q9BXM7-F1 (115-581) pocket SASA = {af_pocket_sasa:.1f} A^2 | per-res: {af_res_sasa}")

    rows = []
    for pdb_id in PDB_IDS:
        cif_path = EXP_DIR / f"{pdb_id}.cif"
        if not cif_path.exists():
            url = f"https://files.rcsb.org/download/{pdb_id}.cif"
            print(f"Downloading {url}...")
            urllib.request.urlretrieve(url, cif_path)

        mmcif_dict = MMCIF2Dict(str(cif_path))
        title = mmcif_dict.get("_struct.title", ["Unknown"])
        if isinstance(title, list):
            title = title[0]
        method = mmcif_dict.get("_exptl.method", ["Unknown"])
        if isinstance(method, list):
            method = method[0]
        res_val = (
            mmcif_dict.get("_em_3d_reconstruction.resolution")
            or mmcif_dict.get("_refine.ls_d_res_high")
            or ["NA"]
        )
        if isinstance(res_val, list):
            res_val = res_val[0]

        struct = parser.get_structure(pdb_id, str(cif_path))
        model = struct[0]

        # Find PINK1 chains (seq_id >= 0.85 and >= 150 aligned residues)
        pink1_chains_found = 0
        for ch in model:
            exp_res = get_chain_residues(ch)
            pairs, seq_id = align_chain_to_af(af_res, exp_res)
            if len(pairs) < 150 or seq_id < 0.85:
                continue
            pink1_chains_found += 1

            # Superimpose exp chain onto AF using all aligned CA
            sup = Superimposer()
            af_ca = [ra["CA"] for ra, _ in pairs]
            exp_ca = [re["CA"] for _, re in pairs]
            sup.set_atoms(af_ca, exp_ca)
            # Apply transformation to ENTIRE model so partner chains move into AF frame too
            sup.apply(list(model.get_atoms()))
            global_ca_rmsd = float(sup.rms)

            # Map pocket residues
            pair_map = {ra.id[1]: re for ra, re in pairs}
            matched_pocket = [i for i in POCKET_RES if i in pair_map]

            # Pocket CA RMSD and Heavy-Atom RMSD (in AF frame after global alignment)
            ca_sq, heavy_sq = [], []
            for i in matched_pocket:
                ra = af_res_map[i]
                re = pair_map[i]
                ca_sq.append(np.sum((ra["CA"].get_coord() - re["CA"].get_coord()) ** 2))
                for atom in ra.get_atoms():
                    if atom.element == "H":
                        continue
                    if atom.name in re:
                        heavy_sq.append(np.sum((atom.get_coord() - re[atom.name].get_coord()) ** 2))

            pocket_ca_rmsd = float(np.sqrt(np.mean(ca_sq))) if ca_sq else np.nan
            pocket_heavy_rmsd = float(np.sqrt(np.mean(heavy_sq))) if heavy_sq else np.nan

            # Compute both complex SASA and monomer SASA in the same post-superposition frame
            sr.compute(model, level="R")
            cpx_sasa_vals = {
                i: float(getattr(pair_map[i], "sasa", 0.0)) if i in pair_map else np.nan
                for i in POCKET_RES
            }
            sr.compute(ch, level="R")
            mono_sasa_vals = {
                i: float(getattr(pair_map[i], "sasa", 0.0)) if i in pair_map else np.nan
                for i in POCKET_RES
            }

            mono_pocket_sasa = float(np.nansum(list(mono_sasa_vals.values())))
            cpx_pocket_sasa = float(np.nansum(list(cpx_sasa_vals.values())))
            sasa_occlusion_pct = (
                100.0 * (mono_pocket_sasa - cpx_pocket_sasa) / mono_pocket_sasa
                if mono_pocket_sasa > 0 else 0.0
            )

            # Check non-self chain contacts within 5.0 A of pocket residues or pocket center
            pocket_heavy_coords = []
            for i in matched_pocket:
                for atom in pair_map[i].get_atoms():
                    if atom.element != "H":
                        pocket_heavy_coords.append(atom.get_coord())
            pocket_heavy_coords = np.array(pocket_heavy_coords) if pocket_heavy_coords else np.empty((0, 3))

            min_partner_dist = np.inf
            occluding_chains = set()
            for other_ch in model:
                if other_ch.id == ch.id:
                    continue
                other_coords = np.array([
                    a.get_coord() for r in other_ch.get_residues()
                    for a in r.get_atoms() if a.element != "H"
                ])
                if len(other_coords) == 0 or len(pocket_heavy_coords) == 0:
                    continue
                dists = np.linalg.norm(
                    pocket_heavy_coords[:, None, :] - other_coords[None, :, :], axis=-1
                )
                dmin = float(dists.min())
                if dmin < min_partner_dist:
                    min_partner_dist = dmin
                if dmin < 5.0:
                    occluding_chains.add(other_ch.id)

            # Key internal pocket distance: ARG337 CZ to GLU551 CD (or CA-CA)
            arg_glu_sc_dist = np.nan
            if 337 in pair_map and 551 in pair_map:
                r337, r551 = pair_map[337], pair_map[551]
                if "CZ" in r337 and "CD" in r551:
                    arg_glu_sc_dist = float(np.linalg.norm(r337["CZ"].get_coord() - r551["CD"].get_coord()))

            groove_state = "OPEN"
            if len(matched_pocket) < 6:
                groove_state = f"PARTIAL({len(matched_pocket)}/6)"
            elif sasa_occlusion_pct > 25.0 or (np.isfinite(min_partner_dist) and min_partner_dist < 4.0):
                groove_state = "OCCLUDED_BY_PACKING"

            rows.append({
                "PDB_ID": pdb_id,
                "Chain": ch.id,
                "Method": method,
                "Resolution_A": res_val,
                "Seq_ID": round(seq_id, 3),
                "Aligned_Res": len(pairs),
                "Pocket_Res_Present": f"{len(matched_pocket)}/6",
                "Global_CA_RMSD_A": round(global_ca_rmsd, 2),
                "Pocket_CA_RMSD_A": round(pocket_ca_rmsd, 2),
                "Pocket_Heavy_RMSD_A": round(pocket_heavy_rmsd, 2),
                "ARG337_GLU551_Dist_A": round(arg_glu_sc_dist, 2) if np.isfinite(arg_glu_sc_dist) else np.nan,
                "Mono_Pocket_SASA_A2": round(mono_pocket_sasa, 1),
                "Complex_Pocket_SASA_A2": round(cpx_pocket_sasa, 1),
                "Packing_Occlusion_pct": round(sasa_occlusion_pct, 1),
                "Min_Partner_Dist_A": round(min_partner_dist, 2) if np.isfinite(min_partner_dist) else "Monomer",
                "Occluding_Chains": ",".join(sorted(occluding_chains)) if occluding_chains else "None",
                "Groove_State": groove_state,
                "Title": title[:90],
            })

            # Restore complex SASA for next chain if needed (since we mutated ch SASA)
            sr.compute(model, level="R")

        if pink1_chains_found == 0:
            rows.append({
                "PDB_ID": pdb_id,
                "Chain": "None",
                "Method": method,
                "Resolution_A": res_val,
                "Title": title[:90],
                "Groove_State": "NO_PINK1_MATCH",
            })

    df = pd.DataFrame(rows)
    df.to_csv(OUT_CSV, index=False)
    print("\n=== EXPERIMENTAL HUMAN PINK1 VALIDATION ===")
    print(df.drop(columns=["Title"]).to_string(index=False))
    print(f"\nSaved {OUT_CSV}")


if __name__ == "__main__":
    main()
