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
cmd.load(os.path.join(src_ws, "data", "docking", "ser495", "cte_poses", "Urolithin_A_cte.pdb"), "UroA_CTE")
cmd.load(os.path.join(src_ws, "data", "docking", "ser495", "cte_poses", "Chrysin_cte.pdb"), "Chrysin_CTE")

cmd.bg_color("white")
cmd.hide("everything", "all")
cmd.show("cartoon", "PINK1")
cmd.color("gray85", "PINK1")
cmd.set("cartoon_transparency", 0.35, "PINK1")
cmd.color("palegreen", "PINK1 and resi 490-581")
cmd.color("wheat", "PINK1 and resi 485-510")

# Key residues: Ser495, basic neighbors, catalytic Asp362/Asp384
cmd.select("ser495", "PINK1 and resi 495")
cmd.show("sticks", "ser495")
cmd.color("magenta", "ser495 and elem C")

cmd.select("basic_clamp", "PINK1 and resi 433+496+497")
cmd.show("sticks", "basic_clamp")
cmd.color("slate", "basic_clamp and elem C")

cmd.select("cat_asp", "PINK1 and resi 362+384")
cmd.show("sticks", "cat_asp")
cmd.color("firebrick", "cat_asp and elem C")

cmd.select("cte_pocket", "PINK1 and resi 337+341+375+376+377+549+550+551")
cmd.show("sticks", "cte_pocket")
cmd.color("aquamarine", "cte_pocket and elem C")
cmd.set("stick_radius", 0.14, "cte_pocket or basic_clamp or cat_asp")

# Distance Ser495 CA to Asp362 CA
cmd.distance("dist_495_362", "PINK1 and resi 495 and name CA", "PINK1 and resi 362 and name CA")
cmd.color("red", "dist_495_362")
cmd.set("label_outline_color", "white", "dist_495_362")
cmd.set("label_bg_color", "white", "dist_495_362")
cmd.set("label_bg_transparency", 0.2, "dist_495_362")

# Docked CTE-latch ligands
cmd.show("sticks", "UroA_CTE")
cmd.color("yellow", "UroA_CTE and elem C")
cmd.show("sticks", "Chrysin_CTE")
cmd.color("brightorange", "Chrysin_CTE and elem C")
cmd.set("stick_radius", 0.22, "UroA_CTE or Chrysin_CTE or ser495")

cmd.select("lbls", "PINK1 and resi 362+375+337+433+495+496+549+551 and name CA")
cmd.label("lbls", "'%s%s' % (resn, resi)")
cmd.set("label_size", 15)
cmd.set("label_color", "black")
cmd.set("label_bg_color", -1)
cmd.set("label_outline_color", "white")
cmd.set("float_labels", "on")
cmd.set("label_position", [-4.8, 2.2, 4.0], "PINK1 and resi 551 and name CA")
cmd.set("label_position", [-2.2, -2.5, 4.0], "PINK1 and resi 337 and name CA")
cmd.set("label_position", [-8.5, 1.8, 8.0], "PINK1 and resi 495 and name CA")
cmd.set("label_position", [-8.5, -2.5, 10.0], "PINK1 and resi 496 and name CA")
cmd.set("label_position", [2.2, 2.8, 4.0], "PINK1 and resi 549 and name CA")
cmd.set("label_position", [-2.5, 4.8, 10.0], "PINK1 and resi 433 and name CA")
cmd.set("label_position", [3.5, -4.8, 10.0], "PINK1 and resi 362 and name CA")

cmd.zoom("PINK1 and resi 337+362+375+495+551", 10.0)
cmd.set("ray_shadows", 0)
cmd.set("antialias", 2)

pse_dir = os.path.join(repo_ws, "pymol")
fig_dir = os.path.join(repo_ws, "results", "figures")
os.makedirs(pse_dir, exist_ok=True)
os.makedirs(fig_dir, exist_ok=True)
cmd.save(os.path.join(pse_dir, "PINK1_Ser495_CTE_Latch.pse"))
cmd.ray(1600, 1200)
cmd.png(os.path.join(fig_dir, "PINK1_Ser495_CTE_Latch.png"), dpi=300)
print("Saved Ser495/CTE-latch PyMOL PSE and PNG successfully.")
cmd.quit()
