# /// script
# requires-python = ">=3.10"
# dependencies = ["biopython>=1.81", "scipy>=1.11", "pandas>=2.0", "numpy>=1.24"]
# ///
import time
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.linalg import eigh
from scipy.spatial.distance import cdist
from Bio.PDB import MMCIFParser

ROOT = Path(__file__).resolve().parent.parent
CIF_PATH = ROOT / "data" / "structures" / "AF-Q9BXM7-F1-model_v6.cif"
POSES_DIR = ROOT / "data" / "structures" / "poses"
OUT_CSV = ROOT / "data" / "docking" / "dynamics" / "nma_normalized_summary.csv"
OUT_CSV.parent.mkdir(parents=True, exist_ok=True)


def load_ca_coords(cif_path):
    parser = MMCIFParser(QUIET=True)
    struct = parser.get_structure("pink1", str(cif_path))
    coords, resnums = [], []
    for res in struct[0]["A"].get_residues():
        if res.id[1] >= 115 and "CA" in res:
            coords.append(res["CA"].get_coord())
            resnums.append(res.id[1])
    return np.array(coords, dtype=float), np.array(resnums, dtype=int)


def load_ligand_heavy_coords(pdb_path):
    coords = []
    with open(pdb_path, "r", encoding="utf-8") as f:
        for line in f:
            if line.startswith(("ATOM", "HETATM")):
                elem = line[76:78].strip()
                if elem.startswith("H"):
                    continue
                coords.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return np.array(coords, dtype=float)


def make_2bead_pca(xyz):
    com = xyz.mean(axis=0)
    centered = xyz - com
    _, _, vt = np.linalg.svd(centered, full_matrices=False)
    proj = centered @ vt[0]
    g1 = xyz[proj >= 0]
    g2 = xyz[proj < 0]
    if len(g1) == 0 or len(g2) == 0:
        return np.vstack([com - 1.5 * vt[0], com + 1.5 * vt[0]])
    return np.vstack([g1.mean(axis=0), g2.mean(axis=0)])


def make_shuffled_decoy(xyz, seed=42):
    rng = np.random.default_rng(seed)
    com = xyz.mean(axis=0)
    # Place non-bridging decoy sphere displaced 4.5 A outward from groove center
    offset = np.array([2.5, -2.5, 2.5])
    return com + offset + rng.normal(0.0, 1.5, size=xyz.shape)


def make_out_of_groove_decoy(xyz, ca_coords, resnums, anchor_res=148, outward_shift_A=5.0):
    """Place a distal N-lobe surface decoy > 15 A from the CTE groove and CTE (512-581),
    while still coupled to distal N-lobe CA nodes within 10/15 A."""
    centered = xyz - xyz.mean(axis=0)
    prot_com = ca_coords.mean(axis=0)
    anchor_idx = int(np.where(resnums == anchor_res)[0][0])
    out_vec = ca_coords[anchor_idx] - prot_com
    out_vec = out_vec / np.linalg.norm(out_vec)
    decoy = ca_coords[anchor_idx] + outward_shift_A * out_vec + centered
    groove_mask = np.isin(resnums, [337, 341, 375, 377, 512, 551])
    cte_mask = (resnums >= 512) & (resnums <= 581)
    d_groove = float(cdist(decoy, ca_coords[groove_mask]).min())
    d_cte = float(cdist(decoy, ca_coords[cte_mask]).min())
    n_prot_10 = int(np.sum(cdist(decoy.mean(axis=0, keepdims=True), ca_coords) <= 10.0))
    assert d_groove > 15.0, f"OutOfGroove_Decoy too close to CTE groove: {d_groove:.2f} A"
    assert d_cte > 15.0, f"OutOfGroove_Decoy too close to CTE (512-581): {d_cte:.2f} A"
    assert n_prot_10 >= 3, f"OutOfGroove_Decoy decoupled from protein surface (n10={n_prot_10})"
    return decoy


def build_gamma_matrix(coords, n_prot, resnums, mut_res=None, gamma_mut=0.25, gamma_lig_prot=1.0, gamma_lig_lig=1.0, cutoff=15.0):
    n = len(coords)
    dists = cdist(coords, coords)
    gamma = np.ones((n, n), dtype=float)
    # Ligand-protein and ligand-ligand spring weights
    if n > n_prot:
        gamma[:n_prot, n_prot:] = gamma_lig_prot
        gamma[n_prot:, :n_prot] = gamma_lig_prot
        gamma[n_prot:, n_prot:] = gamma_lig_lig
    # Single-residue mutant spring attenuation on mut_res only
    if mut_res is not None:
        m_idx = np.where(resnums == mut_res)[0][0]
        gamma[m_idx, :n_prot] *= gamma_mut
        gamma[:n_prot, m_idx] *= gamma_mut
        gamma[m_idx, m_idx] = 1.0
    return dists, gamma


def run_gnm(coords, n_prot, resnums, mut_res=None, gamma_mut=0.25, gamma_lig_prot=1.0, gamma_lig_lig=1.0, cutoff=10.0, n_modes=10):
    n = len(coords)
    dists, gamma = build_gamma_matrix(
        coords, n_prot, resnums, mut_res=mut_res, gamma_mut=gamma_mut,
        gamma_lig_prot=gamma_lig_prot, gamma_lig_lig=gamma_lig_lig, cutoff=cutoff
    )
    adj = ((dists <= cutoff) & (dists > 0)).astype(float) * gamma
    kirchhoff = -adj
    np.fill_diagonal(kirchhoff, -kirchhoff.sum(axis=1))
    if n > n_prot:
        L_pp = kirchhoff[:n_prot, :n_prot]
        L_pl = kirchhoff[:n_prot, n_prot:]
        L_lp = kirchhoff[n_prot:, :n_prot]
        L_ll = kirchhoff[n_prot:, n_prot:]
        L_eff = L_pp - L_pl @ np.linalg.pinv(L_ll, rcond=1e-10) @ L_lp
        L_eff = 0.5 * (L_eff + L_eff.T)
    else:
        L_eff = kirchhoff
    evals, evecs = eigh(L_eff)
    evals, evecs = evals[1:], evecs[:, 1:]
    k = min(n_modes, len(evals))
    u = evecs[:n_prot, :k]
    w = 1.0 / evals[:k]
    return np.sum((u ** 2) * w[None, :], axis=1)


def run_anm(coords, n_prot, resnums, mut_res=None, gamma_mut=0.25, gamma_lig_prot=1.0, gamma_lig_lig=1.0, cutoff=15.0, n_modes=20):
    n = len(coords)
    dists, gamma = build_gamma_matrix(
        coords, n_prot, resnums, mut_res=mut_res, gamma_mut=gamma_mut,
        gamma_lig_prot=gamma_lig_prot, gamma_lig_lig=gamma_lig_lig, cutoff=cutoff
    )
    diff = coords[:, None, :] - coords[None, :, :]
    dist2 = dists ** 2
    mask = (dist2 <= cutoff ** 2) & (dist2 > 0)
    hessian = np.zeros((3 * n, 3 * n), dtype=float)
    ii, jj = np.where(np.triu(mask, k=1))
    for i, j in zip(ii, jj):
        r = diff[i, j]
        block = -gamma[i, j] * np.outer(r, r) / dist2[i, j]
        hessian[3*i:3*i+3, 3*j:3*j+3] = block
        hessian[3*j:3*j+3, 3*i:3*i+3] = block
    for i in range(n):
        row_blocks = hessian[3*i:3*i+3, :].reshape(3, n, 3)
        hessian[3*i:3*i+3, 3*i:3*i+3] = -np.sum(row_blocks, axis=1)
    if n > n_prot:
        p3 = 3 * n_prot
        H_pp = hessian[:p3, :p3]
        H_pl = hessian[:p3, p3:]
        H_lp = hessian[p3:, :p3]
        H_ll = hessian[p3:, p3:]
        H_eff = H_pp - H_pl @ np.linalg.pinv(H_ll, rcond=1e-10) @ H_lp
        H_eff = 0.5 * (H_eff + H_eff.T)
    else:
        H_eff = hessian
    evals, evecs = eigh(H_eff)
    evals, evecs = evals[6:], evecs[:, 6:]
    k = min(n_modes, len(evals))
    u_k = evecs[:3*n_prot, :k]
    w_k = 1.0 / evals[:k]
    cov_diag = np.sum((u_k ** 2) * w_k[None, :], axis=1).reshape(n_prot, 3)
    msf_k = np.sum(cov_diag, axis=1)

    cov_3n = (u_k * w_k[None, :]) @ u_k.T
    cov_trace = cov_3n[0::3, 0::3] + cov_3n[1::3, 1::3] + cov_3n[2::3, 2::3]
    norms = np.sqrt(np.diag(cov_trace))
    dccm_k = cov_trace / np.outer(norms, norms)
    return msf_k, dccm_k


def main():
    t0 = time.time()
    ca_coords, resnums = load_ca_coords(CIF_PATH)
    n_prot = len(ca_coords)
    cte_mask = (resnums >= 512) & (resnums <= 581)
    idx_512 = int(np.where(resnums == 512)[0][0])
    idx_402 = int(np.where(resnums == 402)[0][0])
    idx_362 = int(np.where(resnums == 362)[0][0])

    lig_raw = {
        "BC_Ind_N9": load_ligand_heavy_coords(POSES_DIR / "BC_Ind_N9_cte.pdb"),
        "BC_ImPy_N9": load_ligand_heavy_coords(POSES_DIR / "BC_ImPy_N9_cte.pdb"),
        "CID_5396150": load_ligand_heavy_coords(POSES_DIR / "CID_5396150_cte.pdb"),
        "Urolithin_A": load_ligand_heavy_coords(POSES_DIR / "Urolithin_A_cte.pdb"),
    }
    lig_raw["Shuffled_Decoy"] = make_shuffled_decoy(lig_raw["BC_Ind_N9"], seed=42)
    lig_raw["OutOfGroove_Decoy"] = make_out_of_groove_decoy(lig_raw["BC_Ind_N9"], ca_coords, resnums)

    modes = [
        ("1bead_COM", lambda xyz: (xyz.mean(axis=0, keepdims=True), 1.0, 1.0)),
        ("2bead_PCA", lambda xyz: (make_2bead_pca(xyz), 0.5, 1.0)),
        ("Norm_Heavy", lambda xyz: (xyz, 1.0 / len(xyz), 1.0)),
        ("Unnorm_Heavy_Artifact", lambda xyz: (xyz, 1.0, 1.0)),
    ]

    backgrounds = [
        ("WT", None),
        ("Leu539Phe", 539),
        ("Arg492Gln", 492),
    ]

    rows = []
    for bg, mres in backgrounds:
        g_apo = run_gnm(ca_coords, n_prot, resnums, mut_res=mres)
        a_apo, d_apo = run_anm(ca_coords, n_prot, resnums, mut_res=mres)
        apo_g_cte = float(np.mean(g_apo[cte_mask]))
        apo_a_cte = float(np.mean(a_apo[cte_mask]))

        rows.append({
            "Background": bg, "Mode": "Apo", "Ligand": "Apo", "N_Lig_Nodes": 0,
            "Gamma_Lig_Prot": 0.0, "CTE_GNM10_MSF": round(apo_g_cte, 6),
            "CTE_ANM20_MSF": round(apo_a_cte, 6), "GNM10_Damping_pct": 0.0,
            "ANM20_Damping_pct": 0.0,
            "DCCM_512_402": round(float(d_apo[idx_512, idx_402]), 4),
            "DCCM_512_362": round(float(d_apo[idx_512, idx_362]), 4),
        })

        for mname, builder in modes:
            for lname, lxyz in lig_raw.items():
                nodes, g_lp, g_ll = builder(lxyz)
                coords = np.vstack([ca_coords, nodes])
                gm = run_gnm(coords, n_prot, resnums, mut_res=mres, gamma_lig_prot=g_lp, gamma_lig_lig=g_ll)
                am, dm = run_anm(coords, n_prot, resnums, mut_res=mres, gamma_lig_prot=g_lp, gamma_lig_lig=g_ll)
                cg = float(np.mean(gm[cte_mask]))
                ca = float(np.mean(am[cte_mask]))
                rows.append({
                    "Background": bg,
                    "Mode": mname,
                    "Ligand": lname,
                    "N_Lig_Nodes": len(nodes),
                    "Gamma_Lig_Prot": round(g_lp, 4),
                    "CTE_GNM10_MSF": round(cg, 6),
                    "CTE_ANM20_MSF": round(ca, 6),
                    "GNM10_Damping_pct": round(100.0 * (apo_g_cte - cg) / apo_g_cte, 2) + 0.0,
                    "ANM20_Damping_pct": round(100.0 * (apo_a_cte - ca) / apo_a_cte, 2) + 0.0,
                    "DCCM_512_402": round(float(dm[idx_512, idx_402]), 4),
                    "DCCM_512_362": round(float(dm[idx_512, idx_362]), 4),
                })

    df = pd.DataFrame(rows)
    df.to_csv(OUT_CSV, index=False)
    print(f"Normalized ANM/GNM completed in {time.time()-t0:.1f}s -> {OUT_CSV}")
    print("\n=== WT Comparison Across Normalization Modes ===")
    print(df[df["Background"] == "WT"][["Mode", "Ligand", "N_Lig_Nodes", "Gamma_Lig_Prot", "GNM10_Damping_pct", "ANM20_Damping_pct", "DCCM_512_402"]].to_string(index=False))
    print("\n=== Mutant Rescue (Norm_Heavy & 1bead_COM) ===")
    print(df[(df["Background"] != "WT") & (df["Mode"].isin(["Apo", "1bead_COM", "Norm_Heavy"]))][["Background", "Mode", "Ligand", "GNM10_Damping_pct", "ANM20_Damping_pct"]].to_string(index=False))


if __name__ == "__main__":
    main()
