# /// script
# requires-python = ">=3.10"
# dependencies = ["biopython>=1.81", "scipy>=1.11", "pandas>=2.0", "numpy>=1.24"]
# ///
import os
import json
import numpy as np
import pandas as pd
from scipy.linalg import eigh
from scipy.spatial.distance import cdist
from Bio.PDB import MMCIFParser

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CIF_PATH = os.path.join(ROOT, "data", "structures", "AF-Q9BXM7-F1-model_v6.cif")
POSE_13698516 = os.path.join(ROOT, "data", "docking", "cte_screen", "poses", "Furan_2_ylmethyl__9_isop_13698516_cte.pdb")
POSE_5396150 = os.path.join(ROOT, "data", "docking", "cte_screen", "poses", "1_3_dihydroxy_6H_benzo_c_5396150_cte.pdb")
OUT_DIR = os.path.join(ROOT, "data", "docking", "dynamics")
os.makedirs(OUT_DIR, exist_ok=True)


def load_ca_coords(cif_path):
    parser = MMCIFParser(QUIET=True)
    struct = parser.get_structure("pink1", cif_path)
    coords, resnums, resnames = [], [], []
    for res in struct[0]["A"].get_residues():
        if res.id[1] >= 115 and "CA" in res:
            coords.append(res["CA"].get_coord())
            resnums.append(res.id[1])
            resnames.append(res.get_resname())
    return np.array(coords, dtype=float), np.array(resnums, dtype=int), resnames


def load_ligand_heavy_coords(pdb_path):
    coords = []
    with open(pdb_path, "r", encoding="utf-8") as f:
        for line in f:
            if line.startswith(("ATOM", "HETATM")):
                elem = line[76:78].strip()
                if elem.startswith("H"):
                    continue
                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])
                coords.append([x, y, z])
    return np.array(coords, dtype=float)


def run_gnm(coords, cutoff=10.0, gamma=1.0):
    n = len(coords)
    dists = cdist(coords, coords)
    adj = ((dists <= cutoff) & (dists > 0)).astype(float)
    kirchhoff = -gamma * adj
    np.fill_diagonal(kirchhoff, -kirchhoff.sum(axis=1))
    evals, evecs = eigh(kirchhoff)
    # Discard 1st trivial zero mode
    return evals[1:], evecs[:, 1:]


def run_anm(coords, cutoff=15.0, gamma=1.0):
    n = len(coords)
    diff = coords[:, None, :] - coords[None, :, :]  # (n, n, 3)
    dist2 = np.sum(diff ** 2, axis=-1)
    mask = (dist2 <= cutoff ** 2) & (dist2 > 0)
    hessian = np.zeros((3 * n, 3 * n), dtype=float)

    ii, jj = np.where(np.triu(mask, k=1))
    for i, j in zip(ii, jj):
        r = diff[i, j]
        block = -gamma * np.outer(r, r) / dist2[i, j]
        hessian[3*i:3*i+3, 3*j:3*j+3] = block
        hessian[3*j:3*j+3, 3*i:3*i+3] = block

    for i in range(n):
        # Diagonal 3x3 block = -sum_{j!=i} H_{ij}
        row_blocks = hessian[3*i:3*i+3, :].reshape(3, n, 3)
        hessian[3*i:3*i+3, 3*i:3*i+3] = -np.sum(row_blocks, axis=1)

    evals, evecs = eigh(hessian)
    # Discard 6 trivial rigid-body modes
    return evals[6:], evecs[:, 6:]


def gnm_msf(evals, evecs, n_prot, n_modes=None):
    k = len(evals) if n_modes is None else min(n_modes, len(evals))
    u = evecs[:n_prot, :k]
    w = 1.0 / evals[:k]
    return np.sum((u ** 2) * w[None, :], axis=1)


def anm_msf_and_dccm(evals, evecs, n_prot, n_modes=20):
    k = min(n_modes, len(evals))
    u_all = evecs[:3*n_prot, :]
    w_all = 1.0 / evals
    # Full MSF (all non-zero modes)
    cov_diag_all = np.sum((u_all ** 2) * w_all[None, :], axis=1).reshape(n_prot, 3)
    msf_all = np.sum(cov_diag_all, axis=1)

    # Slow-mode MSF (top k modes)
    u_k = evecs[:3*n_prot, :k]
    w_k = 1.0 / evals[:k]
    cov_diag_k = np.sum((u_k ** 2) * w_k[None, :], axis=1).reshape(n_prot, 3)
    msf_k = np.sum(cov_diag_k, axis=1)

    # Slow-mode DCCM (trace of 3x3 covariance blocks)
    cov_3n = (u_k * w_k[None, :]) @ u_k.T
    cov_trace = (
        cov_3n[0::3, 0::3] +
        cov_3n[1::3, 1::3] +
        cov_3n[2::3, 2::3]
    )
    norms = np.sqrt(np.diag(cov_trace))
    dccm_k = cov_trace / np.outer(norms, norms)
    return msf_all, msf_k, dccm_k


def find_gnm_hinges(evecs, resnums, n_prot, mode_idx=0, thresh=0.015):
    v = evecs[:n_prot, mode_idx]
    hinges = []
    for i in range(1, n_prot - 1):
        if (v[i-1] * v[i+1] <= 0) or (abs(v[i]) < thresh and abs(v[i]) <= abs(v[i-1]) and abs(v[i]) <= abs(v[i+1])):
            hinges.append(int(resnums[i]))
    return hinges


def main():
    ca_coords, resnums, resnames = load_ca_coords(CIF_PATH)
    n_prot = len(ca_coords)
    lig_13698516 = load_ligand_heavy_coords(POSE_13698516)
    lig_5396150 = load_ligand_heavy_coords(POSE_5396150)

    systems = {
        "Apo": ca_coords,
        "CID_13698516": np.vstack([ca_coords, lig_13698516]),
        "CID_5396150": np.vstack([ca_coords, lig_5396150]),
    }

    cte_mask = (resnums >= 512) & (resnums <= 581)
    core_mask = (resnums >= 156) & (resnums <= 511)

    latch_res = [337, 375, 377, 512, 551]
    cat_res = [219, 228, 362, 384, 402]
    res_to_idx = {int(r): i for i, r in enumerate(resnums)}

    eig_rows = []
    msf_rows = []
    hinge_rows = []
    dccm_rows = []
    summary = {}

    apo_cte_anm20 = None
    apo_cte_gnm10 = None

    for name, coords in systems.items():
        print(f"Running GNM & ANM for {name} (N={len(coords)} nodes)...")
        gnm_evals, gnm_evecs = run_gnm(coords, cutoff=10.0)
        anm_evals, anm_evecs = run_anm(coords, cutoff=15.0)

        for m in range(10):
            eig_rows.append({
                "system": name,
                "mode": m + 1,
                "gnm_eigenvalue": float(gnm_evals[m]),
                "anm_eigenvalue": float(anm_evals[m]),
            })

        g_msf_all = gnm_msf(gnm_evals, gnm_evecs, n_prot, n_modes=None)
        g_msf_10 = gnm_msf(gnm_evals, gnm_evecs, n_prot, n_modes=10)
        a_msf_all, a_msf_20, dccm_20 = anm_msf_and_dccm(anm_evals, anm_evecs, n_prot, n_modes=20)

        cte_gnm10 = float(np.mean(g_msf_10[cte_mask]))
        cte_gnm_all = float(np.mean(g_msf_all[cte_mask]))
        cte_anm20 = float(np.mean(a_msf_20[cte_mask]))
        cte_anm_all = float(np.mean(a_msf_all[cte_mask]))

        if name == "Apo":
            apo_cte_anm20 = cte_anm20
            apo_cte_gnm10 = cte_gnm10

        msf_rows.append({
            "system": name,
            "cte_gnm_msf_top10": cte_gnm10,
            "cte_gnm_msf_all": cte_gnm_all,
            "cte_anm_msf_top20": cte_anm20,
            "cte_anm_msf_all": cte_anm_all,
            "core_anm_msf_top20": float(np.mean(a_msf_20[core_mask])),
            "cte_anm20_damping_pct": float(100.0 * (apo_cte_anm20 - cte_anm20) / apo_cte_anm20),
            "cte_gnm10_damping_pct": float(100.0 * (apo_cte_gnm10 - cte_gnm10) / apo_cte_gnm10),
        })

        h1 = find_gnm_hinges(gnm_evecs, resnums, n_prot, mode_idx=0)
        h2 = find_gnm_hinges(gnm_evecs, resnums, n_prot, mode_idx=1)
        hinge_rows.append({
            "system": name,
            "gnm_mode1_hinges_all": ",".join(map(str, h1)),
            "gnm_mode1_hinges_300_581": ",".join(map(str, [x for x in h1 if x >= 300])),
            "gnm_mode2_hinges_300_581": ",".join(map(str, [x for x in h2 if x >= 300])),
        })

        for lr in latch_res:
            for cr in cat_res:
                cval = float(dccm_20[res_to_idx[lr], res_to_idx[cr]])
                dccm_rows.append({
                    "system": name,
                    "latch_res": f"{resnames[res_to_idx[lr]]}{lr}",
                    "core_res": f"{resnames[res_to_idx[cr]]}{cr}",
                    "dccm_top20": cval,
                })

        summary[name] = {
            "n_nodes": int(len(coords)),
            "gnm_lambda1": float(gnm_evals[0]),
            "gnm_lambda2": float(gnm_evals[1]),
            "anm_lambda1": float(anm_evals[0]),
            "anm_lambda2": float(anm_evals[1]),
            "cte_gnm10_msf": cte_gnm10,
            "cte_anm20_msf": cte_anm20,
            "cte_anm20_damping_pct": float(100.0 * (apo_cte_anm20 - cte_anm20) / apo_cte_anm20),
            "cte_gnm10_damping_pct": float(100.0 * (apo_cte_gnm10 - cte_gnm10) / apo_cte_gnm10),
        }

    pd.DataFrame(eig_rows).to_csv(os.path.join(OUT_DIR, "nma_eigenvalues.csv"), index=False)
    pd.DataFrame(msf_rows).to_csv(os.path.join(OUT_DIR, "nma_cte_msf_summary.csv"), index=False)
    pd.DataFrame(hinge_rows).to_csv(os.path.join(OUT_DIR, "nma_gnm_hinges.csv"), index=False)
    dccm_df = pd.DataFrame(dccm_rows)
    dccm_df.to_csv(os.path.join(OUT_DIR, "nma_dccm_latch_vs_core.csv"), index=False)
    with open(os.path.join(OUT_DIR, "nma_summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    print("\n=== NMA SUMMARY ===")
    print(pd.DataFrame(msf_rows).to_string(index=False))
    print("\n=== GNM HINGES (300-581) ===")
    print(pd.DataFrame(hinge_rows)[["system", "gnm_mode1_hinges_300_581", "gnm_mode2_hinges_300_581"]].to_string(index=False))
    print("\n=== DCCM PIVOT (Mean abs & signed shift vs Apo) ===")
    piv = dccm_df.pivot(index=["latch_res", "core_res"], columns="system", values="dccm_top20")
    piv["d_13698516"] = piv["CID_13698516"] - piv["Apo"]
    piv["d_5396150"] = piv["CID_5396150"] - piv["Apo"]
    print(piv.round(4).to_string())


if __name__ == "__main__":
    main()
