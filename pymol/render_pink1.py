# /// script
# requires-python = ">=3.10"
# dependencies = [
#     "pymol-open-source",
# ]
# ///

import os
import sys

os.environ["PYOPENGL_PLATFORM"] = "osmesa"

import pymol  # pytype: disable=import-error

pymol.pymol_argv = ["pymol", "-cq"]
pymol.finish_launching()

from pymol import cmd  # pytype: disable=import-error

repo_ws = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
cif_path = os.path.join(repo_ws, "data", "structures", "AF-Q9BXM7-F1-model_v6.cif")
out_dir = os.path.join(repo_ws, "pymol")

if not os.path.exists(cif_path):
    print(f"ERROR: Missing structure file {cif_path}", file=sys.stderr)
    cmd.quit()
    sys.exit(1)

cmd.load(cif_path, "PINK1")
n_atoms = cmd.count_atoms("all")
if n_atoms == 0:
    print("ERROR: Loaded 0 atoms from structure", file=sys.stderr)
    cmd.quit()
    sys.exit(1)

print(f"Loaded PINK1 ({n_atoms} atoms)")

# Base cartoon styling
cmd.bg_color("white")
cmd.hide("everything", "all")
cmd.show("cartoon", "PINK1")
cmd.color("grey80", "PINK1")

# Functional regions (UniProt Q9BXM7 + AlphaFold PAE)
cmd.select("transit_peptide", "resi 1-77")
cmd.color("palecyan", "transit_peptide")

cmd.select("tom_motif", "resi 111-117")
cmd.color("teal", "tom_motif")

cmd.select("kinase_domain", "resi 156-511")
cmd.color("slate", "kinase_domain")

cmd.select("atp_ploop", "resi 162-170+186+219")
cmd.color("yelloworange", "atp_ploop")
cmd.show("sticks", "resi 186+219")

cmd.select("active_site", "resi 362+384")
cmd.color("red", "active_site")
cmd.show("sticks", "active_site")
cmd.show("spheres", "resi 362+384 and name CA")
cmd.set("sphere_scale", 0.5, "active_site")

cmd.select("autophos_sites", "resi 228+402+257")
cmd.color("magenta", "autophos_sites")
cmd.show("sticks", "autophos_sites")
cmd.show("spheres", "resi 228+402 and name OG")
cmd.set("sphere_scale", 0.55, "autophos_sites")

cmd.select("c_term_reg", "resi 532+539")
cmd.color("orange", "c_term_reg")
cmd.show("sticks", "c_term_reg")

# Focus on structured kinase+CTE domain (115-581) without cropping termini
cmd.orient("kinase_domain")
cmd.zoom("all", 3)

fig_dir = os.path.join(repo_ws, "results", "figures")
os.makedirs(fig_dir, exist_ok=True)
pse_path = os.path.join(out_dir, "PINK1_Q9BXM7_functional_sites.pse")
png_path = os.path.join(fig_dir, "PINK1_Q9BXM7_functional_sites.png")
cmd.save(pse_path)
cmd.png(png_path, width=1600, height=1200, dpi=300, ray=0)

from PIL import Image, ImageDraw, ImageFont

img = Image.open(png_path).convert("RGB")
draw = ImageDraw.Draw(img)
try:
    font = ImageFont.truetype("arialbd.ttf", 20)
except Exception:
    font = ImageFont.load_default()

legend_items = [
    ((105, 115, 175), "Slate: Kinase Domain"),
    ((70, 170, 175),  "Pale Cyan: MTS (1-77); Teal: TOM Motif (111-117)"),
    ((220, 60, 130),  "Highlighted sticks: Catalytic/Regulatory Sites"),
]
box_x, box_y = 28, img.height - 130
box_w, box_h = 560, 104
draw.rectangle([box_x, box_y, box_x + box_w, box_y + box_h], fill=(250, 250, 252), outline=(150, 150, 150), width=2)
for i, (rgb, text) in enumerate(legend_items):
    y = box_y + 12 + i * 30
    draw.rectangle([box_x + 14, y + 3, box_x + 36, y + 21], fill=rgb, outline=(60, 60, 60))
    draw.text((box_x + 48, y), text, fill=(25, 25, 25), font=font)
img.save(png_path, dpi=(300, 300))

print(f"Saved PyMOL session: {pse_path}")
print(f"Saved PNG render: {png_path}")
cmd.quit()
