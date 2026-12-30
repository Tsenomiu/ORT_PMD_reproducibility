#!/usr/bin/env python3
"""Draw Figure 6 from two focal TSVs; no external genotype files are needed."""
import argparse
import csv
import os
import subprocess
from pathlib import Path
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor

HERE = Path(__file__).resolve().parent
parser = argparse.ArgumentParser()
target = parser.add_mutually_exclusive_group()
target.add_argument("--output-dir", type=Path, default=HERE.parent,
                    help="Write Figure_6.pdf and Figure_6.png here (default: parent of script folder).")
target.add_argument("--output", type=Path, help="Write only this PDF, for the repository figure runner.")
parser.add_argument("--font-dir", type=Path, help="Directory with DejaVuSans.ttf and DejaVuSans-Bold.ttf")
args = parser.parse_args()
if args.output is not None and args.output.suffix.lower() != ".pdf":
    parser.error("--output expects a .pdf path")
pdf_path = args.output if args.output is not None else args.output_dir / "Figure_6.pdf"
pdf_path.parent.mkdir(parents=True, exist_ok=True)
paths = ([args.font_dir] if args.font_dir else []) + [
    Path("/usr/share/fonts/truetype/dejavu"), Path("/Library/Fonts"),
    Path.home() / "Library/Fonts", Path(os.environ.get("WINDIR", "C:/Windows")) / "Fonts"]
try:
    import matplotlib
    paths.append(Path(matplotlib.get_data_path()) / "fonts/ttf")
except ImportError:
    pass
fonts = next((p for p in paths if all((p / f).exists() for f in
              ["DejaVuSans.ttf", "DejaVuSans-Bold.ttf"])), None)
if not fonts:
    parser.error("Supply --font-dir pointing to the regular and bold DejaVu Sans TTF files.")
for f, name in [("normal", "DejaVuSans.ttf"), ("bold", "DejaVuSans-Bold.ttf")]:
    pdfmetrics.registerFont(TTFont(f, str(fonts / name)))

def read(name):
    with (HERE / name).open(encoding="utf-8", newline="") as fp:
        return list(csv.DictReader(fp, delimiter="\t"))

groups = [("fu_fu", "full-UDG × full-UDG"), ("nu_nu", "non-UDG × non-UDG"),
          ("15nu_16fu", "non-UDG × full-UDG"), ("16nu_15fu", "full-UDG × non-UDG")]
states = [
    ("raw", "Uncorrected", "#4D4D4D", "circle"),
    ("trim5", "Trim-5", "#C87900", "square"),
    ("bamrefine5", "bamRefine-5", "#008564", "diamond"),
    ("rescale5", "Rescale-5", "#0072B2", "triangle")]
rows = read("hrc_native.tsv")
data = {(r["group"], r["state"]): r for r in rows}
assert len(data) == len(rows) == 16
king, = read("king_ibs0.tsv")
assert king["analysis"] == "genomewide"
obs, kin = (float(king[x]) for x in ("observed_IBS0_per_site", "KING_robust"))
assert round(int(king["IBS0"]) / int(king["sites"]), 5) == obs
fs, unrel = (float(king[x]) for x in ("full_sibling_expected", "unrelated_expected"))
W, H = 518.4, 316.8
pdf = canvas.Canvas(str(pdf_path), pagesize=(W,H), invariant=1, initialFontName="normal")
pdf.setTitle("Figure 6. Kinship of ORT15 and ORT16")
pdf.setAuthor("ORT study authors")
ink, grey = "#1A2027", "#46505C"

def txt(x,y,s,size=8,align="left",bold=False,colour=ink,rot=0):
    pdf.saveState()
    pdf.translate(x, y)
    pdf.rotate(rot)
    pdf.setFont("bold" if bold else "normal",size)
    pdf.setFillColor(HexColor(colour))
    {"left":pdf.drawString,"center":pdf.drawCentredString,"right":pdf.drawRightString}[align](0,0,s)
    pdf.restoreState()

def line(x,y,x2,y2,colour=ink,lw=.65,dash=()):
    pdf.saveState()
    pdf.setLineWidth(lw)
    pdf.setStrokeColor(HexColor(colour))
    if dash:
        pdf.setDash(list(dash), 0)
    pdf.line(x,y,x2,y2)
    pdf.restoreState()

def point(x,y,colour,shape):
    pdf.setFillColor(HexColor(colour))
    if shape=="circle":
        pdf.circle(x,y,2.55,stroke=0,fill=1)
    elif shape=="square":
        pdf.rect(x-2.35,y-2.35,4.7,4.7,stroke=0,fill=1)
    else:
        p=pdf.beginPath()
        corners = [(0,3.28),(-3.28,0),(0,-3.28),(3.28,0)] if shape=="diamond" \
                  else [(0,3.4),(-3.12,-2.45),(3.12,-2.45)]
        p.moveTo(x+corners[0][0], y+corners[0][1])
        for dx,dy in corners[1:]:
            p.lineTo(x+dx,y+dy)
        p.close()
        pdf.drawPath(p,stroke=0,fill=1)

# Both frames use the same dimensions, baselines and grid positions.
# Their scales are independent: HRC on the left and IBS0 on the right.
side, bottom = 210, 46.8
left, xl = 41.76, 300.96
right, xr = left + side, xl + side
frame_ink, grid_ink = "#47515C", "#E2E7EC"
key_y = 278
red = "#BA1526"


def frame(x0, letter, title, ylabel, ticks):
    x1 = x0 + side
    txt(x0-34, 300, letter, 12, bold=True)
    txt(x0-18, 300, title, 9.3, bold=True)
    txt(x0-30.5, bottom+side/2, ylabel, 8.3, "center", rot=90)
    # Identical margins beyond the first and last labelled values.
    def ordinate(value):
        pos = (value-ticks[0])/(ticks[-1]-ticks[0])
        return bottom + side*(1+12*pos)/14

    for tick in ticks:
        cy = ordinate(tick)
        line(x0, cy, x1, cy, grid_ink, .45)
        line(x0-2.5, cy, x0, cy, frame_ink, .6)
        txt(x0-5, cy-2.6, f"{tick:.2f}", 7.5, "right")
    pdf.saveState()
    pdf.setLineWidth(.65)
    pdf.setStrokeColor(HexColor(frame_ink))
    pdf.rect(x0, bottom, side, side, stroke=1, fill=0)
    pdf.restoreState()
    return ordinate


hrc_y = frame(left, "a", "TKGWV2 relatedness by library pair",
              "Halved relatedness coefficient", [.14, .17, .20, .23, .26])
by = frame(xl, "b", "KING-robust kinship and IBS0",
           "IBS0 rate per site", [.00, .02, .04, .06, .08])

# A: show the four treatments in the same order for each library combination.
for (_, name, col, mark), cx in zip(states, [9, 81, 133, 201]):
    point(cx, key_y, col, mark)
    txt(cx+6, key_y-2.6, name, 7.5)
cut = hrc_y(.1875)
line(left, cut, right, cut, grey, .9, (3, 2.5))
txt(left+4, cut+4.5, "Cutoff 0.1875", 7.35, bold=True, colour=grey)
for j, name in enumerate(("ORT15", "ORT16")):
    txt(left-5, bottom-14-15*j, name, 7.5, "right", True, grey)
for i, (key, pair) in enumerate(groups):
    cx = left + (i+.5)*side/len(groups)
    line(cx, bottom, cx, bottom-2.5, frame_ink, .6)
    for j, name in enumerate(pair.split(" × ")):
        txt(cx, bottom-14-15*j, name, 7.5, "center")
    for j, (state, _, col, mark) in enumerate(states):
        row = data[key, state]
        x = cx + (j-1.5)*10
        v, lo, hi, se = [float(row[k]) for k in ("hrc", "lo", "hi", "se")]
        assert row["panel"] == "native" and int(row["n"]) > 0
        assert .13 < lo < v < hi < .27 and abs((hi+lo)/2-v) < 1e-10
        assert abs((hi-v)/se - 2.079614) < 1e-6
        line(x, hrc_y(lo), x, hrc_y(hi), col, 1)
        for end in (lo, hi):
            line(x-2, hrc_y(end), x+2, hrc_y(end), col, .9)
        point(x, hrc_y(v), col, mark)

# B: same KING coordinates and reference expectations as the submitted figure.
def bx(value):
    return xl + (value+.03)/.66*side

for i in range(7):
    v = i/10
    x = bx(v)
    line(x, bottom, x, bottom-2.5, frame_ink, .6)
    txt(x, bottom-14, f"{v:.1f}", 7.5, "center")
txt((xl+xr)/2, bottom-29, "KING-robust kinship coefficient", 8.3, "center")
point(xl+20, key_y, red, "circle")
txt(xl+27, key_y-2.6, "ORT15 × ORT16", 7.5, bold=True, colour=red)
txt(xl+104, key_y-2.6, f"({kin:.4f}, {obs:.5f})", 7.5, colour=grey)
for label,v,w,dx,dy,align in [
    ("Unrelated",0.,unrel,7,-2.6,"left"),
    ("Second degree",.125,2*fs,7,-2.6,"left"),
    ("Full siblings",.25,fs,7,-2.6,"left"),
    ("Parent–offspring",.25,0.,7,3,"left"),
    ("MZ twins / duplicate",.50,0.,-6,17,"center")]:
    pdf.setStrokeColor(HexColor("#7A828D"))
    pdf.setFillColor(HexColor("#FFFFFF"))
    pdf.setLineWidth(.95)
    pdf.circle(bx(v),by(w),3.45,stroke=1,fill=1)
    txt(bx(v)+dx,by(w)+dy,label,7.5,align,False,grey)
    if v == .50:
        line(bx(v),by(w)+5,bx(v),by(w)+14,"#7A828D",.6)
pdf.setFillColor(HexColor(red))
pdf.setStrokeColor(HexColor(ink))
pdf.setLineWidth(.6)
pdf.circle(bx(kin),by(obs),4.2,stroke=1,fill=1)
pdf.showPage()
pdf.save()
if args.output is None:
    subprocess.run(["pdftocairo", "-singlefile", "-png", "-r", "600", str(pdf_path),
                    str(pdf_path.with_suffix(""))], check=True)
