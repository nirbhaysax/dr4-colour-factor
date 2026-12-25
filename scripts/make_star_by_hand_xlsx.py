"""make_star_by_hand_xlsx.py: builds paper/star_by_hand.xlsx (to fill in) and paper/star_by_hand_solution.xlsx from the tables written by src/star_by_hand.py. Needs openpyxl.
Usage: python scripts/make_star_by_hand_xlsx.py empty | solution   (then open and save once, or recalculate with LibreOffice, so that previews show the numbers)"""
import csv, json, sys
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.chart import ScatterChart, Reference, Series
from openpyxl.chart.shapes import GraphicalProperties
from openpyxl.utils import get_column_letter as L

import os
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
U, OUT = ROOT + "/", ROOT + "/paper/"
T = list(csv.DictReader(open(U + "data/derived/star_by_hand_transits.csv")))
C = list(csv.DictReader(open(U + "data/derived/star_by_hand_colours.csv")))
A = json.load(open(U + "results/star_by_hand.json"))
_k = __import__("numpy").polyfit(*zip(*[(float(q["G_mag"]), float(q["BP_minus_RP"])) for q in C if not q["left_out"]]), 1)
A["colour_slope"], A["colour_intercept"] = map(float, _k)      # from the rounded values that stand in the sheet
N15 = sum(2015.10 <= float(t["year"]) < 2015.38 for t in T)
SOL = sys.argv[1] == "solution"
F = "Arial"
f = lambda **k: Font(name=F, size=k.pop("size", 10), **k)
YEL, GREY, HEAD = (PatternFill("solid", fgColor=c) for c in ("FFFF99", "E7E6E6", "1F3864"))
thin = Side(style="thin", color="BFBFBF")
wrap = Alignment(wrap_text=True, vertical="top")
wb = Workbook()

# ---------------------------------------------------------------- Start
w = wb.active
w.title = "Start"
w.sheet_view.showGridLines = False
w.column_dimensions["A"].width = 5
w.column_dimensions["B"].width = 112
rows = [
    ("h", "One star, by hand" + (" (SOLUTION: open only when you are stuck or finished)" if SOL else "")),
    ("p", f"Star: Gaia DR4 {A['source_id']}, an RR Lyrae of brightness G = 12.7. It was chosen by a rule, not by its result: of our 1,444 stars it is the one that gives the smallest error with this simple method (results/star_by_hand_pick.csv)."),
    ("p", "The question: when this star changes colour, does its measured position move as Gaia's column colour_factor_al says it should? The answer is one number, g. g = 1: exactly as the column says. g = 0: not at all."),
    ("p", "Time: about 45 minutes. Works in Excel, Google Sheets (File > Import) and LibreOffice."),
    ("h2", "Colours of the cells"),
    ("y", "Yellow: you type here."),
    ("g", "Grey: the value you must get. If your number differs, stop and find out why before you go on."),
    ("p", "White: numbers from the Gaia archive. Do not change them."),
    ("h2", "Step 1. Sheet 'Colours': how blue is the star when it is bright?"),
    ("p", "Every row is one visit: the star's brightness G and its colour BP - RP. Smaller G = brighter. Smaller BP - RP = bluer. Look at the picture: brighter means bluer. Fit a straight line: type the two yellow formulas."),
    ("h2", "Step 2. Sheet 'Star': columns I to S"),
    ("p", f"Every row is one visit ({A['n']} of them). Row 3 tells you what to type into row 8. Compare with the grey row 4. Then copy row 8 down to the last row (row {7 + len(T)}). Leave column T for step 4."),
    ("p", "Columns I and J: the star's colour at that moment, then the same colour in Gaia's unit (effective wavenumber, 1 per micrometre)."),
    ("p", "Columns K to R: everything else that moves the star or could fake a signal: its place on the sky, parallax, proper motion, the colour Gaia assumed, its brightness in each field of view."),
    ("p", "Column S: the shift that Gaia's column predicts from the colour change, in milliarcseconds. This is the column the whole paper is about."),
    ("h2", "Step 3. Rows 5 and 6 of 'Star': the fit"),
    ("p", "LINEST finds the best multiple of every column K to S at the same time. Type the formula in K5 and copy it to the right up to S5; the same for row 6 (the errors). S5 is g, S6 is its error. K5 to O5 are the star's position, parallax and proper motion."),
    ("p", "Check with the Gaia archive (gea.esac.esa.int/archive, DR4): SELECT parallax, pmra, pmdec FROM gaiadr4.gaia_source WHERE source_id = " + A["source_id"] + ". M5, N5 and O5 should come out close to these."),
    ("h2", "Step 4. Column T and sheet 'Picture'"),
    ("p", "Now type T8 and copy it down (it needs the results in row 5). Column T is what is left of the measured position when everything except the colour shift is taken off. The picture shows it against the shift that Gaia's column predicts. If the column were exactly right for this star, the points would follow the red line."),
    ("h2", "Step 5. What you may conclude, and what not"),
    ("p", f"All {A['n_all_stars']:,} stars done this simple way give a middle value of g = {A['median_g_all_stars']:.2f}. The full analysis (better weights, dust, the CCD rows, stretches of time) gives averages of 0.69 +- 0.10 and 0.64 +- 0.10 for the two fields of view."),
    ("p", "One star can show that g is not 1. It cannot show that the mismatch changes with time: that needs all stars together."),
    ("h2", "Say it out loud (answers in the solution file)"),
    ("p", "1. Why is there a minus sign in front of Gaia's column in S?"),
    ("p", "2. Why must the brightness be in the fit at all?"),
    ("p", "3. How many error bars is this star's g away from 1? Is one star enough for a paper?"),
    ("p", "4. Why can this one star not tell you that early 2015 is special?"),
    ("h2", "If you want to go one level deeper"),
    ("p", f"Open data/raw/c1_full_epoch_parts/{A['source_id']}_astrometry.csv and look at its first data row. The field centroid_pos_al holds ten numbers, one per CCD. Leave out the first (it is the sky mapper) and average the other nine: you get F8 of 'Star'."),
    ("p", "Written by src/star_by_hand.py (numbers) and checked against its own fit: results/star_by_hand.json."),
]
if SOL:
    i = next(k for k, r in enumerate(rows) if r[1].startswith("4. Why can"))
    rows[i + 1:i + 1] = [("h2", "Answers"),
        ("p", "1. The column says how much must be added to a position per unit of colour. Gaia added it for ONE assumed colour. What is missing is the column times (colour now minus assumed colour), so the published position is short by that amount: minus (Hernandez et al. 2026, Eq. D.5)."),
        ("p", "2. The star is brightest when it is bluest. If brightness also shifted the position, that shift would look like a colour shift. With brightness in the fit, only the part that follows the column's own changes counts for g."),
        ("p", f"3. (1 - {A['g']:.2f}) / {A['g_err']:.2f} = {(1 - A['g']) / A['g_err']:.1f}. Not enough: this star could be odd (a hidden companion, for example). 1,445 stars cannot all be odd in the same way."),
        ("p", f"4. Only {N15} of its {A['n']} visits fall into the early-2015 block (2015.10 to 2015.38), so its error for that stretch alone is far too large.")]
r = 1
for k, t in rows:
    c = w.cell(r, 1 if k == "h" else 2, t)
    c.alignment = Alignment(wrap_text=k != "h", vertical="top")
    c.font = f(size=16, bold=True) if k == "h" else f(size=11, bold=True, color="1F3864") if k == "h2" else f()
    if k == "y":
        c.fill = YEL
    if k == "g":
        c.fill = GREY
    if k == "h2":
        w.row_dimensions[r].height = 22
        c.alignment = Alignment(vertical="bottom")
    elif k in "pyg":
        w.row_dimensions[r].height = 14 * (1 + len(t) // 118)
    r += 1

# ---------------------------------------------------------------- Colours
c1 = wb.create_sheet("Colours")
for j, (t, wd) in enumerate((("Brightness G (mag)", 14), ("Colour BP - RP (mag)", 14), ("Left out?", 10), ("", 3), ("", 44), ("You", 14), ("Must be", 14), ("Type this", 40)), 1):
    x = c1.cell(1, j, t or None)
    c1.column_dimensions[L(j)].width = wd
    if t:
        x.font, x.fill, x.alignment = f(bold=True, color="FFFFFF"), HEAD, Alignment(wrap_text=True, vertical="center")
c1.row_dimensions[1].height = 30
good = [q for q in C if not q["left_out"]] + [q for q in C if q["left_out"]]
ng = sum(not q["left_out"] for q in C)
for i, q in enumerate(good, 2):
    c1.cell(i, 1, float(q["G_mag"])).number_format = "0.000"
    c1.cell(i, 2, float(q["BP_minus_RP"])).number_format = "0.000"
    if q["left_out"]:
        c1.cell(i, 3, "yes, outlier")
    for j in (1, 2, 3):
        c1.cell(i, j).font = f()
fo = [("Slope of the line (colour change per magnitude)", f"=SLOPE(B2:B{ng + 1},A2:A{ng + 1})", A["colour_slope"]),
      ("Where the line starts (intercept)", f"=INTERCEPT(B2:B{ng + 1},A2:A{ng + 1})", A["colour_intercept"])]
for i, (t, fm, v) in enumerate(fo, 3):
    c1.cell(i, 5, t).font = f()
    x = c1.cell(i, 6, fm if SOL else None)
    x.fill, x.font, x.number_format = YEL, f(bold=True), "0.0000"
    x = c1.cell(i, 7, round(v, 4))
    x.fill, x.font, x.number_format = GREY, f(), "0.0000"
    c1.cell(i, 8, "type:  " + fm).font = f(color="7F7F7F")
c1.cell(5, 5, "Colour that Gaia assumed for this star (nu_eff, 1/micrometre)").font = f()
x = c1.cell(5, 6, float(T[0]["nu_assumed_by_gaia"]))
x.font, x.number_format = f(), "0.0000"
c1.cell(5, 8, "given: nu_eff_used_in_astrometry").font = f(color="7F7F7F")
for i in (3, 4, 5):
    c1.cell(i, 5).alignment = wrap
ch = ScatterChart()
ch.style, ch.height, ch.width = 2, 9.5, 16
ch.title, ch.x_axis.title, ch.y_axis.title = "Brighter means bluer", "Brightness G (mag; bright is left)", "Colour BP - RP (mag; blue is down)"
s = Series(Reference(c1, min_col=2, min_row=2, max_row=ng + 1), Reference(c1, min_col=1, min_row=2, max_row=ng + 1), title="visits")
s.marker.symbol, s.marker.size = "circle", 5
s.marker.graphicalProperties = GraphicalProperties(solidFill="000000")
s.marker.graphicalProperties.line.solidFill = "000000"
s.graphicalProperties = GraphicalProperties()
s.graphicalProperties.line.noFill = True
ch.series.append(s)
G = [float(q["G_mag"]) for q in C]
B = [float(q["BP_minus_RP"]) for q in C if not q["left_out"]]
ch.x_axis.scaling.min, ch.x_axis.scaling.max = round(min(G) - .1, 1), round(max(G) + .1, 1)
ch.y_axis.scaling.min, ch.y_axis.scaling.max = round(min(B) - .1, 1), round(max(B) + .1, 1)
ch.legend = None
for t in (ch.title, ch.x_axis.title, ch.y_axis.title):
    t.overlay = False
ch.roundedCorners = False
ch.x_axis.delete = ch.y_axis.delete = False
ch.x_axis.number_format = ch.y_axis.number_format = "0.0"
ch.x_axis.majorUnit, ch.y_axis.majorUnit = 0.2, 0.1
ch.x_axis.majorGridlines = None
c1.add_chart(ch, "E8")
c1.freeze_panes = "A2"

# ---------------------------------------------------------------- Star
q = wb.create_sheet("Star")
n0, n1 = 8, 7 + len(T)
raw = [("Visit (transit id)", "", 21), ("Date", "year", 10), ("Scan angle", "degrees", 10), ("Parallax factor", "", 10), ("Gaia's column", "mas x micrometre", 12), ("Measured position", "mas, along the scan", 12), ("Brightness G", "mag", 11), ("Field of view", "1 preceding, 2 following", 11)]
S = f"$F${n0}:$F${n1}"
X = f"$K${n0}:$S${n1}"
work = [("Colour now", "BP - RP, mag", f"=Colours!$F$3*G{n0}+Colours!$F$4"),
        ("Colour now", "nu_eff, 1/micrometre", f"=1.76-1.61/PI()*ATAN(0.531*I{n0})"),
        ("Position, east", "sine of the angle", f"=SIN(RADIANS(C{n0}))"),
        ("Position, north", "cosine of the angle", f"=COS(RADIANS(C{n0}))"),
        ("Parallax", "copy of column D", f"=D{n0}"),
        ("Motion, east", "years since 2017.5 x sine", f"=(B{n0}-2017.5)*K{n0}"),
        ("Motion, north", "years since 2017.5 x cosine", f"=(B{n0}-2017.5)*L{n0}"),
        ("Assumed colour", "minus Gaia's column", f"=-E{n0}"),
        ("Brightness, preceding", "G minus average, field 1 only", f"=IF(H{n0}=1,G{n0}-AVERAGE(G${n0}:G${n1}),0)"),
        ("Brightness, following", "G minus average, field 2 only", f"=IF(H{n0}=2,G{n0}-AVERAGE(G${n0}:G${n1}),0)"),
        ("COLOUR SHIFT", "as Gaia's column predicts it, mas", f"=-E{n0}*(J{n0}-Colours!$F$5)"),
        ("What is left", "position minus everything but the colour shift, mas", f"=F{n0}-SUMPRODUCT(K$5:R$5,K{n0}:R{n0})")]
import numpy as np
yr, th, pf, cf, y, g, fov = (np.array([float(t[k]) for t in T]) for k in ("year", "scan_angle_deg", "parallax_factor", "column_mas_um", "position_mas", "G_mag", "field"))
nu0 = float(T[0]["nu_assumed_by_gaia"])
col = A["colour_slope"] * g + A["colour_intercept"]
nu = 1.76 - 1.61 / np.pi * np.arctan(.531 * col)
sn, cs, dt, dG = np.sin(np.deg2rad(th)), np.cos(np.deg2rad(th)), yr - 2017.5, g - g.mean()
XX = np.column_stack([sn, cs, pf, dt * sn, dt * cs, -cf, dG * (fov == 1), dG * (fov == 2), -cf * (nu - nu0)])
b = np.linalg.lstsq(XX, y, rcond=None)[0]
rr = y - XX @ b
e = np.sqrt(np.diag(np.linalg.inv(XX.T @ XX)) * (rr @ rr) / (len(y) - 9))
left = y - XX[:, :8] @ b[:8]
first = [col[0], nu[0], *XX[0], left[0]]
lab = {3: "Type this in row 8, then copy it down:", 4: "Row 8 must then show:", 5: "THE FIT: best multiple of the column", 6: "Its error (1 sigma)"}
for j, (a, u, wd) in enumerate(raw, 1):
    for i, t in ((1, a), (2, u)):
        z = q.cell(i, j, t or None)
        z.font, z.fill, z.alignment = f(bold=i == 1, color="FFFFFF"), HEAD, Alignment(wrap_text=True, vertical="center")
    q.column_dimensions[L(j)].width = wd
for i, t in lab.items():
    q.merge_cells(start_row=i, start_column=1, end_row=i, end_column=8)
    z = q.cell(i, 1, t)
    z.font, z.alignment = f(bold=True), Alignment(horizontal="right", vertical="center")
for j, (a, u, fm) in enumerate(work, 9):
    for i, t in ((1, a), (2, u)):
        z = q.cell(i, j, t)
        z.font, z.fill, z.alignment = f(bold=i == 1, color="FFFFFF"), HEAD, Alignment(wrap_text=True, vertical="center")
    q.column_dimensions[L(j)].width = 17
    z = q.cell(3, j, "type:  " + fm)
    z.font, z.alignment = f(size=9, color="7F7F7F"), Alignment(wrap_text=True, vertical="top")
    z = q.cell(4, j, round(float(first[j - 9]), 4))
    z.fill, z.font, z.number_format = GREY, f(), "0.0000"
    for i in range(n0, n1 + 1):
        z = q.cell(i, j)
        if SOL:
            z.value = None
        z.fill, z.font, z.number_format = YEL, f(), "0.0000"
import re
if SOL:
    for j, (a, u, fm) in enumerate(work, 9):
        for i in range(n0, n1 + 1):
            q.cell(i, j).value = re.sub(r"(?<![$A-Z\d])([A-Z]{1,2})" + str(n0) + r"(?!\d)", lambda m: m.group(1) + str(i), fm)
for j in range(11, 20):
    for i, k in ((5, 1), (6, 2)):
        z = q.cell(i, j)
        if SOL:
            z.value = f"=INDEX(LINEST({S},{X},FALSE,TRUE),{k},20-COLUMN())"
        z.fill, z.font, z.number_format = YEL, f(bold=True), "0.0000"
z = q.cell(5, 9, f"K5, then copy to the right up to S5:  =INDEX(LINEST({S},{X},FALSE,TRUE),1,20-COLUMN())")
q.merge_cells("I5:J5")
z.font, z.alignment = f(size=8, color="7F7F7F"), Alignment(wrap_text=True, vertical="top")
z = q.cell(6, 9, f"K6, then copy to the right up to S6:  =INDEX(LINEST({S},{X},FALSE,TRUE),2,20-COLUMN())")
q.merge_cells("I6:J6")
z.font, z.alignment = f(size=8, color="7F7F7F"), Alignment(wrap_text=True, vertical="top")
z = q.cell(5, 20, f"g must be {A['g']:.2f}")
z.fill, z.font = GREY, f(bold=True)
z = q.cell(6, 20, f"error must be {A['g_err']:.2f}")
z.fill, z.font = GREY, f(bold=True)
q.row_dimensions[1].height, q.row_dimensions[2].height, q.row_dimensions[3].height, q.row_dimensions[5].height, q.row_dimensions[6].height = 30, 40, 52, 46, 46
z = q.cell(7, 1, "Data: one row per visit")
z.font = f(bold=True)
for i, t in enumerate(T, n0):
    for j, (k, fmt) in enumerate((("transit_id", "@"), ("year", "0.0000"), ("scan_angle_deg", "0.000"), ("parallax_factor", "0.0000"), ("column_mas_um", "0.0000"), ("position_mas", "0.0000"), ("G_mag", "0.000"), ("field", "0")), 1):
        z = q.cell(i, j, t[k] if j == 1 else int(t[k]) if j == 8 else float(t[k]))
        z.number_format, z.font = fmt, f()
q.freeze_panes = q.cell(n0, 2)

# ---------------------------------------------------------------- Picture
v = wb.create_sheet("Picture")
v.sheet_view.showGridLines = False
v.column_dimensions["A"].width = 34
for j in "BCD":
    v.column_dimensions[j].width = 16
for j, t in enumerate(("Lines in the picture", "Predicted shift", "Column right (g = 1)", "Best fit (your g)"), 1):
    z = v.cell(1, j, t)
    z.font, z.fill, z.alignment = f(bold=True, color="FFFFFF"), HEAD, Alignment(wrap_text=True)
lim = float(np.ceil(np.abs(XX[:, 8]).max() * 10 + .3) / 10)
for i, xx in ((2, -lim), (3, lim)):
    v.cell(i, 1, "left end" if i == 2 else "right end").font = f()
    v.cell(i, 2, xx).number_format = "0.00"
    v.cell(i, 3, f"=B{i}").number_format = "0.00"
    v.cell(i, 4, f"=B{i}*Star!$S$5").number_format = "0.00"
    for j in (2, 3, 4):
        v.cell(i, j).font = f()
p = ScatterChart()
p.style, p.height, p.width = 2, 13, 22
p.title, p.x_axis.title, p.y_axis.title = "Does the star move as Gaia's column says?", "Shift predicted by Gaia's column (mas)", "Shift measured (mas)"
s = Series(Reference(q, min_col=20, min_row=n0, max_row=n1), Reference(q, min_col=19, min_row=n0, max_row=n1), title="one visit")
s.marker.symbol, s.marker.size = "circle", 5
s.marker.graphicalProperties = GraphicalProperties(solidFill="000000")
s.marker.graphicalProperties.line.solidFill = "000000"
s.graphicalProperties = GraphicalProperties()
s.graphicalProperties.line.noFill = True
p.series.append(s)
for jc, name, colr, dash in ((3, "column exactly right (g = 1)", "C00000", "solid"), (4, "best fit to this star", "1546A0", "dash")):
    s = Series(Reference(v, min_col=jc, min_row=2, max_row=3), Reference(v, min_col=2, min_row=2, max_row=3), title=name)
    s.marker.symbol = "none"
    s.graphicalProperties = GraphicalProperties()
    s.graphicalProperties.line.solidFill, s.graphicalProperties.line.width, s.graphicalProperties.line.dashStyle = colr, 22000, dash
    s.smooth = False
    p.series.append(s)
p.x_axis.scaling.min, p.x_axis.scaling.max = -lim, lim
ylim = float(np.ceil(np.abs(left).max() * 10 + .3) / 10)
p.x_axis.majorUnit = p.y_axis.majorUnit = 0.1
p.y_axis.scaling.min, p.y_axis.scaling.max = -ylim, ylim
p.legend.position, p.legend.overlay = "b", False
for t in (p.title, p.x_axis.title, p.y_axis.title):
    t.overlay = False
p.roundedCorners = False
p.x_axis.delete = p.y_axis.delete = False
p.x_axis.tickLblPos = p.y_axis.tickLblPos = "low"
p.x_axis.number_format = p.y_axis.number_format = "0.0"
p.x_axis.majorGridlines = None
v.add_chart(p, "A6")
v.cell(4, 1, "Before step 3 the blue line lies flat, because S5 of 'Star' is still empty.").font = f(color="7F7F7F")

for s_ in wb.worksheets:
    s_.page_setup.orientation = "landscape"
    s_.page_setup.fitToWidth, s_.page_setup.fitToHeight = 1, 0
    s_.sheet_properties.pageSetUpPr = __import__("openpyxl").worksheet.properties.PageSetupProperties(fitToPage=True)
out = OUT + ("star_by_hand_solution.xlsx" if SOL else "star_by_hand.xlsx")
wb.save(out)
print(out, "numpy g", b[8], e[8], "first", np.round(first, 4))
