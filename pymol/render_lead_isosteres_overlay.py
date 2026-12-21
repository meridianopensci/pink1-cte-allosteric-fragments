import os
from pathlib import Path
os.environ["PYOPENGL_PLATFORM"] = "osmesa"

import pymol
pymol.pymol_argv = ["pymol", "-cq"]
pymol.finish_launching()
from pymol import cmd
from PIL import Image, ImageDraw, ImageFont

WS = Path(__file__).resolve().parent.parent
OUT_PSE = WS / "pymol/PINK1_Lead_Isosteres_Overlay.pse"
OUT_PNG = WS / "results/figures/pink1_cte_glue_cover.png"
RAW_PNG = WS / "pymol/_pocket_raw.png"
INSET_PNG = WS / "pymol/_mutant_inset.png"
OUT_PNG.parent.mkdir(parents=True, exist_ok=True)

cmd.reinitialize()
cmd.load(str(WS / "data/structures/AF-Q9BXM7-F1-model_v6.cif"), "pink1")
cmd.load(str(WS / "data/structures/poses/CID_5396150_cte.pdb"), "CID_5396150")
cmd.load(str(WS / "data/structures/poses/BC_Ind_N9_cte.pdb"), "BC_Ind_N9")
cmd.load(str(WS / "data/structures/poses/BC_Bzt_N9_cte.pdb"), "BC_Bzt_N9")
cmd.load(str(WS / "data/structures/poses/BC_ImPy_N9_cte.pdb"), "BC_ImPy_N9")

cmd.hide("everything")
cmd.show("cartoon", "pink1 and resi 115-581")
cmd.color("gray90", "pink1")
cmd.color("lightblue", "pink1 and resi 320-410")
# Intentional visual CTE highlight spans: 512-581 (cover distal CTE), 490-581 (selective overlay), 485-510 (Ser495 latch helix).
cmd.color("paleyellow", "pink1 and resi 512-581")
cmd.set("cartoon_transparency", 0.40, "pink1")

# Pocket residues
clobe_res = "337+341+375+377"
cte_res = "492+512+539+551"
cmd.select("clobe_key", f"pink1 and resi {clobe_res}")
cmd.select("cte_key", f"pink1 and resi {cte_res}")
cmd.show("sticks", "clobe_key or cte_key")
cmd.color("marine", "clobe_key and elem C")
cmd.color("firebrick", "cte_key and elem C")
cmd.util.cnc("clobe_key or cte_key")

# Ligands (explicit carbon + heteroatom coloring so all 4 match legend)
lig_colors = [
    ("CID_5396150", "gray60"),
    ("BC_Ind_N9",   "cyan"),
    ("BC_Bzt_N9",   "orange"),
    ("BC_ImPy_N9",  "forest"),
]
for name, col in lig_colors:
    cmd.show("sticks", name)
    cmd.color(col, name)
    cmd.color("blue", f"{name} and elem N")
    cmd.color("red", f"{name} and elem O")
    cmd.set("stick_radius", 0.20, name)

# Clean single-representative dashed distances (no hairball clutter)
all_ligs = "CID_5396150 or BC_Ind_N9 or BC_Bzt_N9 or BC_ImPy_N9"
cmd.distance("hb_ARG337", "pink1 and resi 337 and name NE+NH1+NH2", "CID_5396150 and elem N+O", 3.0, mode=0)
cmd.distance("hb_GLU551", "pink1 and resi 551 and name OE1+OE2", "BC_ImPy_N9 and elem N+O", 3.25, mode=0)
cmd.distance("dist_CYS377_SG", "pink1 and resi 377 and name SG", "BC_Ind_N9 and elem C", 3.35, mode=0)

cmd.color("blue", "hb_ARG337")
cmd.color("red", "hb_GLU551")
cmd.color("gold", "dist_CYS377_SG")
cmd.set("dash_gap", 0.25)
cmd.set("dash_width", 2.5)
cmd.set("label_position", [1.8, -0.4, 5.0], "hb_ARG337")
cmd.set("label_position", [-1.2, 0.6, 5.0], "hb_GLU551")
cmd.set("label_position", [2.4, 0.8, 5.0], "dist_CYS377_SG")

# Clean transparent labels with white outline & 2-decimal distance digits
cmd.set("label_bg_color", -1)
cmd.set("label_outline_color", "white")
cmd.set("label_font_id", 7)
cmd.set("label_size", 18)
cmd.set("label_color", "black")
cmd.set("label_digits", 2)
cmd.set("label_distance_digits", 2)

# Label ONLY CA (one label per residue) with screen-space offsets
pocket_labels = [
    (337, "ARG337", [-1.8, -2.0, 4.0]),
    (341, "MET341", [-3.6,  0.2, 3.5]),
    (375, "ASP375", [ 2.6,  1.6, 3.5]),
    (377, "CYS377", [ 2.8, -1.2, 3.5]),
    (512, "TRP512", [-3.0, -1.0, 3.5]),
    (551, "GLU551", [-3.0,  2.6, 3.5]),
]
for r, lbl, pos in pocket_labels:
    sel = f"pink1 and resi {r} and name CA"
    cmd.label(sel, f'"{lbl}"')
    cmd.set("label_position", pos, sel)

cmd.bg_color("white")
cmd.set("ray_shadows", 0)
cmd.set("antialias", 2)

# Tighter pocket framing
cmd.center("pink1 and resi 337+377+512+551")
cmd.zoom(f"pink1 and resi 337+341+375+377+512+551 or ({all_ligs})", 2.0)

cmd.save(str(OUT_PSE))
cmd.png(str(RAW_PNG), width=1600, height=1120, dpi=300, ray=1)

# Corner inset showing LEU539 and ARG492 mutant rescue context
for r, lbl, pos in [(492, "ARG492", [1.5, -1.8, 2.5]), (539, "LEU539", [0.0, 2.0, 2.5])]:
    sel = f"pink1 and resi {r} and name CA"
    cmd.label(sel, f'"{lbl}"')
    cmd.set("label_position", pos, sel)
cmd.set("label_size", 14)
cmd.center("pink1 and resi 492+539+512")
cmd.zoom("pink1 and resi 492+512+539+551", 6.0)
cmd.png(str(INSET_PNG), width=420, height=310, dpi=200, ray=1)

# Composite inset + clean bottom legend bar via Pillow
main = Image.open(RAW_PNG).convert("RGB")
inset = Image.open(INSET_PNG).convert("RGB")

W, H = main.size
legend_h = 90
canvas = Image.new("RGB", (W, H + legend_h), (255, 255, 255))
canvas.paste(main, (0, 0))

# Place mutant context inset in bottom-left of main frame
ix, iy = 24, H - inset.height - 24
draw = ImageDraw.Draw(canvas)
draw.rectangle([ix - 2, iy - 24, ix + inset.width + 2, iy + inset.height + 2], fill=(248, 249, 250), outline=(140, 140, 140), width=2)
canvas.paste(inset, (ix, iy))

try:
    font_title = ImageFont.truetype("arialbd.ttf", 16)
    font_leg = ImageFont.truetype("arialbd.ttf", 20)
    font_sub = ImageFont.truetype("arial.ttf", 18)
except Exception:
    font_title = font_leg = font_sub = ImageFont.load_default()

draw.text((ix + 8, iy - 21), "Mutant Rescue Sites (LEU539 / ARG492)", fill=(40, 40, 40), font=font_title)

# Bottom legend bar
draw.line([(0, H), (W, H)], fill=(200, 200, 200), width=2)
items = [
    ((128, 128, 128), "CID 5396150 (Ref)"),
    ((0, 200, 210),   "BC_Ind_N9"),
    ((255, 140, 0),   "BC_Bzt_N9"),
    ((34, 139, 34),   "BC_ImPy_N9"),
]
x = 40
y = H + 18
for rgb, label in items:
    draw.rectangle([x, y + 4, x + 28, y + 20], fill=rgb, outline=(60, 60, 60))
    draw.text((x + 38, y), label, fill=(20, 20, 20), font=font_leg)
    x += 270

# Distance legend on second line
draw.text((40, H + 54), "Dashed Contacts (A):  Blue = ARG337 polar contact   |   Red = GLU551 polar contact   |   Gold = CYS377:SG (Pre-MMFF94s RDKit/Powell docked poses)", fill=(70, 70, 70), font=font_sub)

canvas.save(OUT_PNG, dpi=(300, 300))
RAW_PNG.unlink(missing_ok=True)
INSET_PNG.unlink(missing_ok=True)
print("Saved updated PyMOL PSE and PNG successfully.")
cmd.quit()
