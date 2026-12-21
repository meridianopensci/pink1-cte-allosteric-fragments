# /// script
# requires-python = ">=3.10"
# dependencies = ["biopython>=1.81", "scipy>=1.11", "numpy>=1.24"]
# ///
import json
from pathlib import Path
import numpy as np
from Bio.PDB import MMCIFParser, PDBIO
from scipy.spatial.transform import Rotation


def main():
    ws = Path(__file__).resolve().parent.parent
    s = MMCIFParser(QUIET=True).get_structure("p", str(ws / "data/structures/AF-Q9BXM7-F1-model_v6.cif"))
    ch = s[0]["A"]
    r495, r362, r219, r384 = ch[495], ch[362], ch[219], ch[384]

    print("=== 1. NATIVE GEOMETRY (AF-Q9BXM7-F1-model_v6.cif) ===")
    print(f"CA(Ser495) - CA(Asp362): {np.linalg.norm(r495['CA'].coord - r362['CA'].coord):.2f} A")
    print(f"OG(Ser495) - OD1(Asp362): {np.linalg.norm(r495['OG'].coord - r362['OD1'].coord):.2f} A")
    print(f"OG(Ser495) - OD2(Asp362): {np.linalg.norm(r495['OG'].coord - r362['OD2'].coord):.2f} A")
    print(f"CA(Ser495) - NZ(Lys219):  {np.linalg.norm(r495['CA'].coord - r219['NZ'].coord):.2f} A")
    print(f"CA(Ser495) - CA(Asp384):  {np.linalg.norm(r495['CA'].coord - r384['CA'].coord):.2f} A")
    print(f"CA(Ser228) - CA(Asp362): {np.linalg.norm(ch[228]['CA'].coord - r362['CA'].coord):.2f} A")
    print(f"CA(Ser402) - CA(Asp362): {np.linalg.norm(ch[402]['CA'].coord - r362['CA'].coord):.2f} A")

    plddts = [(r.id[1], r.resname, float(r["CA"].bfactor)) for r in ch if 485 <= r.id[1] <= 510]
    vals = [x[2] for x in plddts]
    print(f"\n=== 2. LOCAL pLDDT (485-510): mean={np.mean(vals):.2f}, min={min(vals):.2f}, max={max(vals):.2f} ===")
    print(" ".join(f"{i}:{rn}:{v:.1f}" for i, rn, v in plddts))

    pae_data = json.load(open(ws / "data/structures/AF-Q9BXM7-F1-predicted_aligned_error_v6.json"))
    pae = np.array(pae_data[0]["predicted_aligned_error"])
    sub = pae[484:510, 155:484]
    print(f"\n=== 3. PAE (485-510 vs kinase core 156-484): mean={sub.mean():.2f} A, min={sub.min():.2f} A ===")
    print(f"PAE(Ser495 vs Asp362): {pae[494, 361]:.2f} A; PAE(Asp362 vs Ser495): {pae[361, 494]:.2f} A")
    print(f"PAE(Ser228 vs Asp362): {pae[227, 361]:.2f} A; PAE(Ser402 vs Asp362): {pae[401, 361]:.2f} A")

    # Reach check from hinge pivot 485
    p485 = ch[485]["CA"].coord
    d_485_362 = np.linalg.norm(p485 - r362["CA"].coord)
    max_contour_485_495 = 10 * 3.8  # 10 peptide steps * 3.8 A
    print(f"\n=== 4. CIS-REACH CHECK (Hinge 485 -> Ser495) ===")
    print(f"CA(485) - CA(Asp362): {d_485_362:.2f} A vs max extended contour (10 res * 3.8 A) = {max_contour_485_495:.2f} A")

    # Rigid-body CTE hinge rotation sampling (residues 488-581 pivoted at CA 487)
    core_coords = np.array([a.coord for r in ch if 156 <= r.id[1] <= 485 for a in r if a.element != "H"])
    cte_res = [r for r in ch if 488 <= r.id[1] <= 581]
    cte_coords = np.array([a.coord for r in cte_res for a in r if a.element != "H"])
    s495_og_idx = [i for i, (r, a) in enumerate((r, a) for r in cte_res for a in r if a.element != "H") if r.id[1] == 495 and a.name == "OG"][0]
    pivot = ch[487]["CA"].coord
    asp362_od = r362["OD1"].coord

    best_d = 999.0
    best_clash = 999
    best_rot = None
    rng = np.random.default_rng(42)
    for _ in range(3000):
        rot = Rotation.random(random_state=rng).as_matrix()
        moved = (cte_coords - pivot) @ rot.T + pivot
        d = float(np.linalg.norm(moved[s495_og_idx] - asp362_od))
        if d < best_d + 2.0:
            # check steric clashes (< 2.2 A) with kinase core
            dists = np.linalg.norm(moved[:, None, :] - core_coords[None, :, :], axis=-1)
            clashes = int(np.sum(dists < 2.2))
            if clashes <= 5 and d < best_d:
                best_d, best_clash, best_rot = d, clashes, rot

    print(f"Rigid-CTE hinge rotation around 487 (<=5 core clashes): min OG(495)-OD1(362) = {best_d:.2f} A (clashes={best_clash})")

    # 5. Electrostatic / Arg-Lys neighborhood around Ser495 (native)
    print("\n=== 5. POSITIVELY CHARGED RESIDUES NEAR SER495 (Native AF Structure) ===")
    s495_cb = r495["CB"].coord
    s495_og = r495["OG"].coord
    # Approximate pSer495 phosphate center 2.2 A past OG along CB->OG vector
    vec = (s495_og - s495_cb) / np.linalg.norm(s495_og - s495_cb)
    p_center = s495_og + 2.1 * vec
    pos_hits = []
    for r in ch:
        if r.resname in ("ARG", "LYS", "HIS"):
            atoms = [a for a in r if a.name in ("NZ", "NH1", "NH2", "NE", "ND1", "NE2")]
            if not atoms:
                continue
            d_og = min(np.linalg.norm(a.coord - s495_og) for a in atoms)
            d_p = min(np.linalg.norm(a.coord - p_center) for a in atoms)
            if d_og <= 12.0 or d_p <= 12.0:
                lobe = "N-lobe" if r.id[1] < 318 else ("C-lobe" if r.id[1] < 512 else "CTE")
                pos_hits.append((d_p, d_og, r.resname, r.id[1], lobe))
    pos_hits.sort()
    for dp, dog, rn, rid, lobe in pos_hits:
        print(f"{rn}{rid} ({lobe}): d(pSer_P)={dp:.2f} A, d(Ser_OG)={dog:.2f} A")


if __name__ == "__main__":
    main()
