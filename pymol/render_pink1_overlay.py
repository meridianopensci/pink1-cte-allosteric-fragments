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
cmd.load(os.path.join(repo_ws, "data", "structures", "AF-Q9BXM7-F1-model_v6.cif"), "PINK1")
cmd.load(os.path.join(src_ws, "data", "docking", "docking", "poses", "Kinetin_pose.pdb"), "Kinetin_ref")
cmd.load(os.path.join(src_ws, "data", "docking", "docking", "poses", "Chrysin_pose.pdb"), "Chrysin_opt")

cmd.bg_color("white")
cmd.hide("everything", "all")
cmd.show("cartoon", "PINK1")
cmd.color("gray85", "PINK1")
cmd.set("cartoon_transparency", 0.55, "PINK1")

# Highlight kinase ATP-binding pocket residues
cmd.select("pocket_res", "PINK1 and resi 162-171+217+219+318-324+362+366+369+383-384")
cmd.show("sticks", "pocket_res")
cmd.color("slate", "pocket_res and elem C")
cmd.color("red", "pocket_res and elem O")
cmd.color("blue", "pocket_res and elem N")
cmd.set("stick_radius", 0.14, "pocket_res")

# Reference ligand: Kinetin (cyan)
cmd.show("sticks", "Kinetin_ref")
cmd.color("cyan", "Kinetin_ref and elem C")
cmd.color("red", "Kinetin_ref and elem O")
cmd.color("blue", "Kinetin_ref and elem N")
cmd.set("stick_radius", 0.22, "Kinetin_ref")

# Top bioavailable candidate: Chrysin (bright orange/gold)
cmd.show("sticks", "Chrysin_opt")
cmd.color("brightorange", "Chrysin_opt and elem C")
cmd.color("red", "Chrysin_opt and elem O")
cmd.set("stick_radius", 0.22, "Chrysin_opt")

# Polar H-bonds (mode=2) within 3.55 A
cmd.distance("hb_chrysin", "Chrysin_opt and (elem N or elem O)", "pocket_res and (elem N or elem O)", 3.55, mode=2)
cmd.color("orange", "hb_chrysin")
cmd.distance("hb_kinetin", "Kinetin_ref and (elem N or elem O)", "pocket_res and (elem N or elem O)", 3.55, mode=2)
cmd.color("teal", "hb_kinetin")
try:
    cmd.hide("labels", "hb_chrysin")
    cmd.hide("labels", "hb_kinetin")
except Exception:
    pass

# Label key functional residues
cmd.select("key_lbl", "PINK1 and resi 163+164+219+318+362+366+384 and name CA")
cmd.label("key_lbl", "'%s%s' % (resn, resi)")
cmd.set("label_size", 16)
cmd.set("label_color", "black")
cmd.set("label_bg_color", -1)
cmd.set("label_outline_color", "white")
cmd.set("float_labels", "on")
cmd.set("label_position", [-5.0, 3.8, 8.0], "PINK1 and resi 219 and name CA")
cmd.set("label_position", [2.2, 2.2, 4.0], "PINK1 and resi 163 and name CA")
cmd.set("label_position", [-3.5, 0.8, 5.0], "PINK1 and resi 384 and name CA")
cmd.set("label_position", [-2.5, 1.5, 4.0], "PINK1 and resi 318 and name CA")
cmd.set("label_position", [-4.8, -2.5, 4.0], "PINK1 and resi 366 and name CA")
cmd.set("label_position", [-1.5, -1.2, 4.0], "PINK1 and resi 362 and name CA")

cmd.zoom("Kinetin_ref or Chrysin_opt or PINK1 and resi 318+362", 6.5)
cmd.set("ray_shadows", 0)
cmd.set("antialias", 2)

pse_dir = os.path.join(repo_ws, "pymol")
fig_dir = os.path.join(repo_ws, "results", "figures")
os.makedirs(pse_dir, exist_ok=True)
os.makedirs(fig_dir, exist_ok=True)
cmd.save(os.path.join(pse_dir, "PINK1_Chrysin_Kinetin_overlay.pse"))
cmd.ray(1600, 1200)
cmd.png(os.path.join(fig_dir, "PINK1_Chrysin_Kinetin_overlay.png"), dpi=300)
print("Saved PyMOL overlay PSE and PNG successfully.")
cmd.quit()
