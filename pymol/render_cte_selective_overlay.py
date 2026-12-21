# /// script
# requires-python = ">=3.10"
# dependencies = ["pymol-open-source"]
# ///
import os
os.environ["PYOPENGL_PLATFORM"] = "osmesa"

import pymol
pymol.finish_launching(["pymol", "-qc"])
from pymol import cmd

repo_ws = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
src_ws = repo_ws
poses = os.path.join(src_ws, "data", "docking", "cte_screen", "poses")
cmd.load(os.path.join(repo_ws, "data", "structures", "AF-Q9BXM7-F1-model_v6.cif"), "PINK1")
cmd.load(os.path.join(poses, "Urolithin_A_5488186_cte.pdb"), "UrolithinA_ref")
cmd.load(os.path.join(poses, "Furan_2_ylmethyl__9_isop_13698516_cte.pdb"), "N9iPr_Kinetin_top1")
cmd.load(os.path.join(poses, "1_3_dihydroxy_6H_benzo_c_5396150_cte.pdb"), "Benzocoumarin_5396150")

cmd.bg_color("white")
cmd.hide("everything", "all")
cmd.show("cartoon", "PINK1")
cmd.color("gray85", "PINK1")
cmd.color("palegreen", "PINK1 and resi 490-581")

# CTE-C-lobe allosteric pocket residues
cmd.select("cte_pocket", "PINK1 and resi 337+338+341+373+375+376+377+512+549+550+551")
cmd.show("sticks", "cte_pocket")
cmd.color("slate", "cte_pocket and elem C")
cmd.color("red", "cte_pocket and elem O")
cmd.color("blue", "cte_pocket and elem N")
cmd.color("yelloworange", "cte_pocket and elem S")
cmd.set("stick_radius", 0.14, "cte_pocket")

# Reference Urolithin A (yellow)
cmd.show("sticks", "UrolithinA_ref")
cmd.color("yellow", "UrolithinA_ref and elem C")
cmd.set("stick_radius", 0.21, "UrolithinA_ref")

# #1 Selective CTE-latch binder: N9-isopropyl kinetin (cyan)
cmd.show("sticks", "N9iPr_Kinetin_top1")
cmd.color("cyan", "N9iPr_Kinetin_top1 and elem C")
cmd.color("blue", "N9iPr_Kinetin_top1 and elem N")
cmd.color("red", "N9iPr_Kinetin_top1 and elem O")
cmd.set("stick_radius", 0.22, "N9iPr_Kinetin_top1")

# #1 Clash-free selective benzocoumarin (magenta)
cmd.show("sticks", "Benzocoumarin_5396150")
cmd.color("magenta", "Benzocoumarin_5396150 and elem C")
cmd.set("stick_radius", 0.19, "Benzocoumarin_5396150")

# H-bonds for #1 selective candidate & Urolithin A
cmd.distance("hb_top1", "N9iPr_Kinetin_top1 and (elem N or elem O)", "cte_pocket and (elem N or elem O)", 3.55, mode=2)
cmd.color("teal", "hb_top1")
cmd.distance("hb_uroA", "UrolithinA_ref and (elem N or elem O)", "cte_pocket and (elem N or elem O)", 3.55, mode=2)
cmd.color("orange", "hb_uroA")
for dname in ("hb_top1", "hb_uroA"):
    try:
        cmd.hide("labels", dname)
    except Exception:
        pass

cmd.select("lbls", "PINK1 and resi 337+375+377+512+549+551 and name CA")
cmd.label("lbls", "'%s%s' % (resn, resi)")
cmd.set("label_size", 16)
cmd.set("label_color", "black")
cmd.set("label_bg_color", -1)
cmd.set("label_outline_color", "white")
cmd.set("float_labels", "on")
cmd.set("label_position", [-5.0, 2.2, 4.0], "PINK1 and resi 551 and name CA")
cmd.set("label_position", [3.2, -1.2, 4.0], "PINK1 and resi 377 and name CA")
cmd.set("label_position", [-3.0, -3.5, 8.0], "PINK1 and resi 337 and name CA")
cmd.set("label_position", [2.5, 4.2, 4.0], "PINK1 and resi 549 and name CA")

cmd.zoom("N9iPr_Kinetin_top1 or UrolithinA_ref or PINK1 and resi 337+512", 7.5)
cmd.set("ray_shadows", 0)
cmd.set("antialias", 2)

pse_dir = os.path.join(repo_ws, "pymol")
fig_dir = os.path.join(repo_ws, "results", "figures")
os.makedirs(pse_dir, exist_ok=True)
os.makedirs(fig_dir, exist_ok=True)
cmd.save(os.path.join(pse_dir, "PINK1_CTE_Selective_Overlay.pse"))
cmd.ray(1600, 1200)
cmd.png(os.path.join(fig_dir, "PINK1_CTE_Selective_Overlay.png"), dpi=300)
print("Saved CTE selective overlay PSE and PNG successfully.")
cmd.quit()
