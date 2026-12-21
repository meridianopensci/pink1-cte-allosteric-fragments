# /// script
# requires-python = ">=3.10"
# dependencies = ["biopython>=1.81"]
# ///
from pathlib import Path
from Bio.PDB import MMCIFParser, PDBIO, Select

WS = Path(__file__).resolve().parent.parent
ART_DIR = WS / "pymol"


class StructuredSelect(Select):
    def accept_residue(self, res):
        return res.id[1] >= 115


def main():
    parser = MMCIFParser(QUIET=True)
    struct = parser.get_structure("pink1", str(WS / "data/structures/AF-Q9BXM7-F1-model_v6.cif"))
    io = PDBIO()
    io.set_structure(struct)
    prot_tmp = WS / "pymol/_tmp_prot.pdb"
    io.save(str(prot_tmp), StructuredSelect())

    lines = [l for l in prot_tmp.read_text(encoding="utf-8").splitlines() if l.startswith(("ATOM", "TER"))]
    ligs = [
        ("B", "539", WS / "data/docking/cte_screen/poses/1_3_dihydroxy_6H_benzo_c_5396150_cte.pdb"),
        ("C", "IND", WS / "data/docking/bc_nwalk/poses/BC_Ind_N9_cte.pdb"),
        ("D", "BZT", WS / "data/docking/isosteres_rescue/poses/BC_Bzt_N9_best_cte.pdb"),
        ("E", "IMP", WS / "data/docking/isosteres_rescue/poses/BC_ImPy_N9_best_cte.pdb"),
    ]
    serial = 10000
    for ch, resn, path in ligs:
        for l in path.read_text(encoding="utf-8").splitlines():
            if l.startswith(("ATOM", "HETATM")):
                serial += 1
                new_l = f"HETATM{serial:5d}" + l[11:17] + f"{resn:>3s} {ch:1s}{1:4d}" + l[26:]
                lines.append(new_l)
        lines.append("TER")
    lines.append("END")

    out_ws = WS / "pymol/PINK1_Lead_Isosteres_Overlay.pdb"
    out_ws.parent.mkdir(parents=True, exist_ok=True)
    txt = "\n".join(lines) + "\n"
    out_ws.write_text(txt, encoding="utf-8")
    prot_tmp.unlink(missing_ok=True)
    print(f"Wrote combined PDB to {out_ws}")


if __name__ == "__main__":
    main()
