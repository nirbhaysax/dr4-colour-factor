"""plot_c1_split.py: pilot figure of the g split (review 004 r3; QUESTION.md v3 consolidated, tests 1-4).
Reads results/c1_fov.json (injection-corrected values; Lindegren nu relation) and writes results/figures/c1_split.png.
(a) g per field of view for the pooled model (a) and the two parts of the split model (d): within-transit
(CCD-to-CCD) and transit-to-transit; (b) FoV contrast g_FoV1 - g_FoV2 of the same three per G band.
Run from the repo root:  python src/plot_c1_split.py  (style helpers, if loaded by the caller, are optional)
"""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
BANDS = ("13.5-15.5", "15.5-16.5", "16.5-18.5")
PARTS = (("Pooled", "fov_{v}", "fov"), ("Within transit\n(CCD to CCD)", "gs_w{v}", "gsfovw"),
         ("Transit to\ntransit", "gs_t{v}", "gsfovt"))
COL = {1: "#1f5fa8", 2: "#c0661a"}            # preceding (blue), following (orange): colour-vision safe pair
MK = {1: "o", 2: "s"}


def values():
    fv = json.loads((ROOT / "results/c1_fov.json").read_text())
    a = {(name, v): (fv[f"c1_fov_{k.format(v=v)}_all_g"], fv[f"c1_fov_{k.format(v=v)}_all_g_err"])
         for name, k, _ in PARTS for v in (1, 2)}
    b = {(name, band): (fv[f"c1_fov_{c}_gdiff_{band}"], fv[f"c1_fov_{c}_gdiff_{band}_err"])
         for name, _, c in PARTS for band in ("all",) + BANDS}
    return a, b


def draw(path=ROOT / "results/figures/c1_split.png"):
    a, b = values()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.2, 2.9), gridspec_kw={"width_ratios": [1, 1.15], "wspace": 0.42})
    for v, dx, lab in ((1, -0.12, "Preceding FoV"), (2, 0.12, "Following FoV")):
        xs = [i + dx for i in range(len(PARTS))]
        ys = [a[(n, v)][0] for n, _, _ in PARTS]
        es = [a[(n, v)][1] for n, _, _ in PARTS]
        ax1.errorbar(xs, ys, yerr=es, fmt=MK[v], color=COL[v], ms=5, capsize=2, lw=1, label=lab)
    ax1.axhline(1.0, color="#6B6B6B", lw=0.8, ls="--")
    ax1.text(3.05, 1.008, "g = 1 (DR4 exact)", color="#6B6B6B", fontsize=7, va="bottom", ha="right")
    ax1.set_xticks(range(len(PARTS)), [n for n, _, _ in PARTS])
    ax1.set_xlim(-0.5, 3.1)
    ax1.set_ylabel("chromatic scale g")
    ax1.set_title("FoV 2 is ~0.6 in both parts", loc="left")
    ax1.legend(loc="lower left", fontsize=8, frameon=False)
    ax1.margins(y=0.08)
    grey = {"Pooled": "#333333", PARTS[1][0]: "#1b7837", PARTS[2][0]: "#762a83"}
    mk = {"Pooled": "o", PARTS[1][0]: "^", PARTS[2][0]: "D"}
    for j, (n, _, _) in enumerate(PARTS):
        xs = [i + (j - 1) * 0.2 for i in range(len(BANDS))]
        ys = [b[(n, band)][0] for band in BANDS]
        es = [b[(n, band)][1] for band in BANDS]
        ax2.errorbar(xs, ys, yerr=es, fmt=mk[n], color=grey[n], ms=4.5, capsize=2, lw=1,
                     label=n.replace("\n", " "))
    ax2.axhline(0.0, color="#6B6B6B", lw=0.8)
    ax2.set_xticks(range(len(BANDS)), [f"G {x}" for x in BANDS])
    ax2.set_ylabel(r"$g_\mathrm{FoV1} - g_\mathrm{FoV2}$")
    ax2.set_title("FoV contrast by G band", loc="left")
    ax2.legend(loc="lower left", fontsize=8, frameon=False)
    ax2.margins(y=0.1)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path)
    return fig, path


if __name__ == "__main__":
    draw()
