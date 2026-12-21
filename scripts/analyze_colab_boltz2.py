# /// script
# requires-python = ">=3.10"
# dependencies = ["biopython>=1.81", "pandas>=2.0", "numpy>=1.24"]
# ///
import json
from pathlib import Path
import numpy as np
import pandas as pd
from Bio.PDB import MMCIFParser


def main():
    WS = Path(__file__).resolve().parent.parent
    PRED_DIR = WS / "results/boltz2/predictions"
    OUT_ALL = WS / "results/boltz2/boltz2_30models_analyzed.csv"
    OUT_SUM = WS / "results/boltz2/boltz2_condition_summary.csv"

    OFFSET = 114
    CTE_RES = {337, 341, 375, 377, 512, 551}
    ATP_RES = {219, 362, 384}

    parser = MMCIFParser(QUIET=True)
    rows = []

    for cif_path in sorted(PRED_DIR.rglob("*_model_*.cif")):
        cond = cif_path.parent.name
        sample = int(cif_path.stem.split("_model_")[-1])
        conf_path = cif_path.parent / f"confidence_{cif_path.stem}.json"
        conf = json.loads(conf_path.read_text(encoding="utf-8")) if conf_path.exists() else {}

        struct = parser.get_structure(cond, cif_path)
        model = struct[0]
        prot = {r.id[1] + OFFSET: r for r in model["A"]}
        lig_atoms = [a for r in model["B"] for a in r if a.element != "H"]
        lig_com = np.mean([a.coord for a in lig_atoms], axis=0)
        lig_plddt = float(np.mean([a.bfactor for a in lig_atoms]))

        cte_coords = np.array([a.coord for rid in CTE_RES for a in prot[rid] if a.element != "H"])
        atp_coords = np.array([a.coord for rid in ATP_RES for a in prot[rid] if a.element != "H"])
        cte_com = cte_coords.mean(axis=0)
        atp_com = atp_coords.mean(axis=0)

        d_cte_com = float(np.linalg.norm(lig_com - cte_com))
        d_atp_com = float(np.linalg.norm(lig_com - atp_com))
        d_cte_min = float(min(np.linalg.norm(la.coord - pa) for la in lig_atoms for pa in cte_coords))
        d_atp_min = float(min(np.linalg.norm(la.coord - pa) for la in lig_atoms for pa in atp_coords))

        cys_sg = prot[377]["SG"].coord
        d_cys377_sg = float(min(np.linalg.norm(cys_sg - la.coord) for la in lig_atoms))

        arg_no = [a.coord for a in prot[337] if a.name in ("NE", "NH1", "NH2")]
        glu_no = [a.coord for a in prot[551] if a.name in ("OE1", "OE2")]
        lig_no = [la.coord for la in lig_atoms if la.element in ("N", "O")]
        d_arg337 = float(min(np.linalg.norm(p - l) for p in arg_no for l in lig_no)) if lig_no else np.nan
        d_glu551 = float(min(np.linalg.norm(p - l) for p in glu_no for l in lig_no)) if lig_no else np.nan

        if d_cte_com < d_atp_com and d_cte_min < 6.0:
            site = "CTE_Groove"
        elif d_atp_com < d_cte_com and d_atp_min < 6.0:
            site = "ATP_Cleft"
        else:
            site = "Other"

        lig_name, state = cond.rsplit("_", 1) if cond.endswith("_apo") else (cond.replace("_ATP_Mg", ""), "ATP_Mg")

        rows.append({
            "condition": cond,
            "ligand": lig_name,
            "state": state,
            "sample": sample,
            "site": site,
            "d_CTE_COM_A": round(d_cte_com, 2),
            "d_ATP_COM_A": round(d_atp_com, 2),
            "d_CTE_min_A": round(d_cte_min, 2),
            "d_ATP_min_A": round(d_atp_min, 2),
            "d_CYS377_SG_A": round(d_cys377_sg, 2),
            "d_ARG337_A": round(d_arg337, 2),
            "d_GLU551_A": round(d_glu551, 2),
            "lig_pLDDT": round(lig_plddt, 2),
            "ipTM": round(float(conf.get("iptm", np.nan)), 3),
            "lig_ipTM": round(float(conf.get("ligand_iptm", np.nan)), 3),
            "pTM": round(float(conf.get("ptm", np.nan)), 3),
            "complex_pLDDT": round(float(conf.get("complex_plddt", np.nan)), 3),
        })

    df = pd.DataFrame(rows)
    OUT_ALL.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT_ALL, index=False)

    grp = df.groupby(["condition", "ligand", "state"], sort=False).agg(
        n_models=("sample", "count"),
        n_CTE=("site", lambda s: int((s == "CTE_Groove").sum())),
        n_ATP=("site", lambda s: int((s == "ATP_Cleft").sum())),
        n_Other=("site", lambda s: int((s == "Other").sum())),
        d_CTE_COM_mean=("d_CTE_COM_A", "mean"),
        d_ATP_COM_mean=("d_ATP_COM_A", "mean"),
        d_CYS377_SG_min=("d_CYS377_SG_A", "min"),
        d_CYS377_SG_mean=("d_CYS377_SG_A", "mean"),
        lig_pLDDT_mean=("lig_pLDDT", "mean"),
        lig_pLDDT_max=("lig_pLDDT", "max"),
        ipTM_mean=("ipTM", "mean"),
        ipTM_max=("ipTM", "max"),
    ).reset_index().round(3)
    grp.to_csv(OUT_SUM, index=False)

    print("=== CONDITION SUMMARY (30 Boltz-2 Models) ===")
    print(grp.to_string(index=False))
    print("\n=== ALL 30 MODELS ===")
    print(df[["condition", "sample", "site", "d_CTE_COM_A", "d_ATP_COM_A", "d_CYS377_SG_A", "d_ARG337_A", "d_GLU551_A", "lig_pLDDT", "ipTM"]].to_string(index=False))


if __name__ == "__main__":
    main()
