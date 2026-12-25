"""digitise_b2.py: AGIS linear G-magnitude coefficients (AL) from the vector graphics of Fig. B.2 of Hernandez et al. 2026
(arXiv:2612.03167v1, page 42), for PF18. Same method as src/digitise_b3.py. Needs PyMuPDF and the arXiv PDF (not committed).
Usage: python src/digitise_b2.py PDF OUT.csv
Each panel holds 62 AF CCDs x 32 time blocks per field, drawn as horizontal segments. Legend of panel (a): blue = P-FoV (preceding),
red = F-FoV (following); this is the OPPOSITE of Fig. B.3. Axis scales come from the tick marks. coef in mas per mag."""
import csv
import sys

import numpy as np
import pymupdf

PANELS = {"wc0g0": (265.0, 350.2), "wc1": (367.8, 453.0), "wc2": (470.6, 555.8)}
Y0, Y1 = 155.9, 248.8
COL = {(0.0, 0.0, 1.0): 1, (1.0, 0.0, 0.0): 2}          # blue P-FoV -> FoV 1, red F-FoV -> FoV 2


def main(pdf, out):
    page = pymupdf.open(pdf)[41]
    seg, blk = [], []
    for g in page.get_drawings():
        c = tuple(round(v, 2) for v in g["color"]) if g.get("color") else None
        for it in g["items"]:
            if it[0] == "l":
                a, b = it[1], it[2]
                (seg if c in COL else blk).append((c, a.x, a.y, b.x, b.y))
    words = page.get_text("words")
    rows, rep = [], {}
    for name, (x0, x1) in PANELS.items():
        yt = sorted({round((a[2] + a[4]) / 2, 3) for a in blk if abs(a[2] - a[4]) < .02 and .5 < abs(a[1] - a[3]) < 4
                     and x0 - 5 < min(a[1], a[3]) < x0 + 1 and Y0 - 1 < a[2] < Y1 + 1})
        xt = sorted({round((a[1] + a[3]) / 2, 3) for a in blk if abs(a[1] - a[3]) < .02 and .5 < abs(a[2] - a[4]) < 4
                     and x0 - 1 < a[1] < x1 + 1 and Y1 - 1 < max(a[2], a[4]) < Y1 + 5})
        yl = []
        for w in words:
            t = w[4].replace("\u2212", "-")
            try:
                v = float(t)
            except ValueError:
                continue
            if w[2] < x0 and w[0] > x0 - 16 and Y0 - 6 < w[1] < Y1 + 2:
                yl.append(((w[1] + w[3]) / 2, v))
        yl.sort()
        pairs = [(min(yt, key=lambda t: abs(t - y)), v) for y, v in yl]
        assert len(pairs) == len(yt) == len({p[0] for p in pairs}), (name, yt, yl)
        ky, cy = np.polyfit(*zip(*pairs), 1)
        ex = float(np.max(np.abs(np.polyval((ky, cy), [p[0] for p in pairs]) - [p[1] for p in pairs])))
        assert len(xt) == 4, (name, xt)
        kx, cx = np.polyfit(xt, [2000, 4000, 6000, 8000], 1)
        exx = float(np.max(np.abs(np.polyval((kx, cx), xt) - [2000, 4000, 6000, 8000])))
        rep[name] = (len(yt), [v for _, v in yl], ex, exx)
        for c, fov in COL.items():
            s = [q for q in seg if q[0] == c and abs(q[2] - q[4]) < .05 and min(q[1], q[3]) >= x0 - 1 and max(q[1], q[3]) <= x1 + 1 and Y0 - 1 <= q[2] <= Y1 + 1]
            assert len(s) == 62 * 32, (name, fov, len(s))
            for i, q in enumerate(s):
                a, b = sorted((q[1], q[3]))
                rows.append((name, fov, i // 32, i % 32, kx * a + cx, kx * b + cx, ky * (q[2] + q[4]) / 2 + cy))
    with open(out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["part", "fov", "line", "block", "obmt0", "obmt1", "coef"])
        w.writerows([(r[0], r[1], r[2], r[3], f"{r[4]:.2f}", f"{r[5]:.2f}", f"{r[6]:.6f}") for r in rows])
    print("ticks, labels, max y-scale error (mas/mag), max x-scale error (rev):", rep)
    print(len(rows), "values written")


if __name__ == "__main__":
    main(*sys.argv[1:])
