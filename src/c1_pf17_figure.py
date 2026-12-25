"""c1_pf17_figure.py: the colour factor measured from RR Lyrae per time block against DR4's column (results/c1_pf17.json).
Usage: python src/c1_pf17_figure.py [output.png]  (default results/figures/c1_pf17.png)"""
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent


def draw():
    plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "legend.fontsize": 8,
                         "axes.spines.top": False, "axes.spines.right": False, "axes.titlelocation": "left", "legend.frameon": False, "savefig.dpi": 400})
    r = json.loads((ROOT / "results/c1_pf17.json").read_text())
    e = np.array(r["c1_pf17_block_edges"])
    mid = (e[1:] + e[:-1]) / 2
    fig, ax = plt.subplots(2, 1, figsize=(7.2, 5.0), sharex=True, layout="constrained")
    for a, v, t in zip(ax, (1, 2), ("Preceding field of view", "Following field of view")):
        m, p, s = (np.array(r[f"c1_pf17_time{v}_{k}"]) for k in ("measured", "column", "sd"))
        a.stairs(p, e, baseline=None, color="#8A8A8A", lw=2.2, label="Gaia's column (colour_factor_al)")
        a.errorbar(mid, m, s, fmt="o", ms=4.5, color="#0B5394", lw=1.2, label="Measured from 1,445 RR Lyrae")
        a.set_title(t)
        a.margins(y=0.08)
        a.set_ylabel("Change in colour factor\n(mas µm, from its mean)")
    ax[0].legend(loc="lower right")
    ax[1].set_xlabel("Year")
    ax[1].set_xlim(2014.4, 2020.2)
    return fig


if __name__ == "__main__":
    f = draw()
    f.savefig(sys.argv[1] if len(sys.argv) > 1 else ROOT / "results/figures/c1_pf17.png")
