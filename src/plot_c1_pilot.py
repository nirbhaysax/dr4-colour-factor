"""plot_c1_pilot.py: results/figures/c1_pilot.png from data/derived/c1_pilot_fits.csv and results/c1_pilot.json.
(a) colour-term coefficient g per star vs mean G, band means; (b) k / error vs N(0,1); (c) p-values of b.
Plain matplotlib (the original was drawn with Claude Science's figure-style helpers; look may differ slightly).
Run from the repo root:  python src/plot_c1_pilot.py
"""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8,
                     "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False,
                     "axes.spines.right": False, "savefig.dpi": 400, "savefig.bbox": "tight"})
df = pd.read_csv(ROOT / "data/derived/c1_pilot_fits.csv")
s = json.loads((ROOT / "results/c1_pilot.json").read_text())
zk = df.Mall_k / df.Mall_k_se
bands = sorted(df.band.unique())
cols = {"13.5-15.5": "#1b4f8a", "15.5-16.5": "#c2722a", "16.5-18.5": "#6b8e23"}
marks = {"13.5-15.5": "o", "15.5-16.5": "s", "16.5-18.5": "^"}
fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.6), gridspec_kw={"width_ratios": [1.6, 1, 1], "wspace": 0.5})
ax = axs[0]
ax.axhline(1, color="#6B6B6B", lw=0.8, ls="--"); ax.axhline(0, color="#6B6B6B", lw=0.8)
for b in bands:
    g = df[df.band == b]
    ax.errorbar(g.G, g.Mall_g, yerr=g.Mall_g_se, fmt=marks[b], ms=3, mfc="none", mec=cols[b], ecolor=cols[b],
                elinewidth=0.5, alpha=0.8, label=f"G {b}")
    ax.errorbar([g.G.median()], [s[f"c1_pilot_g_stack_band_{b}"]], yerr=[s[f"c1_pilot_g_stack_band_{b}_err"]],
                fmt="D", ms=6, color="k", zorder=5)
ax.set_ylim(-1.35, 2.45)
ax.text(13.55, 2.3, "dashed: calibration predicts 1\nblack: band means", fontsize=7, color="#6B6B6B", va="top")
ax.set_xlabel("Mean G magnitude"); ax.set_ylabel("Colour-term coefficient g")
ax.set_title("Colour-linked shift is real but\nsmaller than predicted, fading at faint G", fontsize=8, loc="left")
ax.legend(loc="lower left", fontsize=7, frameon=False)
ax = axs[1]
bins = np.linspace(-4.5, 4.5, 19)
ax.hist(zk, bins=bins, color="#9a9a9a", edgecolor="white", lw=0.5)
xx = np.linspace(-4.5, 4.5, 200)
ax.plot(xx, len(df) * (bins[1] - bins[0]) * np.exp(-xx ** 2 / 2) / np.sqrt(2 * np.pi), color="k", lw=1)
ax.set_ylim(0, 40); ax.set_xlabel("k / error (scan-locked)"); ax.set_ylabel("Stars")
ax.set_title("No scan-locked flux shift", fontsize=8, loc="left")
ax.text(0.02, 0.97, "curve: N(0,1)", transform=ax.transAxes, va="top", fontsize=7)
ax = axs[2]
ax.hist(df.p_b, bins=np.linspace(0, 1, 11), color="#9a9a9a", edgecolor="white", lw=0.5)
ax.axhline(len(df) / 10, color="k", lw=1)
ax.set_ylim(0, 27); ax.set_xlabel("p-value of b (sky-fixed)"); ax.set_ylabel("Stars")
ax.set_title("No companion-like shift", fontsize=8, loc="left")
ax.text(0.02, 0.97, "line: no-effect level", transform=ax.transAxes, va="top", fontsize=7)
for a, l in zip(axs, "abc"):
    a.text(-0.18, 1.02, l, transform=a.transAxes, fontweight="bold", fontsize=10, va="bottom")
fig.savefig(ROOT / "results/figures/c1_pilot.png")
