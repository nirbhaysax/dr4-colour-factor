"""paper_figure.py: Figure 1 of the paper, from results/c1_pf17b.json (time blocks and CCD rows fitted together).
Usage: python src/paper_figure.py [output.pdf]  (default paper/overleaf/figure1.pdf; RNAAS takes PDF, not PNG)
Also writes the data behind the figure, paper/overleaf/figure1_data.csv (RNAAS encourages including it)."""
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent


STYLE = {"font.family": "STIXGeneral", "mathtext.fontset": "stix", "font.size": 10, "axes.labelsize": 10, "legend.fontsize": 9, "xtick.labelsize": 9, "ytick.labelsize": 9,
         "axes.linewidth": 0.8, "axes.spines.top": True, "axes.spines.right": True, "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
         "xtick.minor.visible": True, "ytick.minor.visible": True, "xtick.major.size": 5, "ytick.major.size": 5, "xtick.minor.size": 2.5, "ytick.minor.size": 2.5,
         "xtick.major.width": 0.8, "ytick.major.width": 0.8, "xtick.minor.width": 0.6, "ytick.minor.width": 0.6, "legend.frameon": False, "savefig.dpi": 400, "pdf.fonttype": 42}
RED = "#C8102E"


BLUE = "#1546A0"


def draw(cepheids=False):
    """Left: preceding field, right: following field. Top: RR Lyrae and the DR4 column; bottom: measured minus column (cepheids=True: the Cepheids of results/c1_v5c.json too)."""
    plt.rcParams.update(STYLE)
    r = json.loads((ROOT / "results/c1_pf17b.json").read_text())
    e = np.array(json.loads((ROOT / "results/c1_pf17.json").read_text())["c1_pf17_block_edges"])
    mid = (e[1:] + e[:-1]) / 2
    fig, ax = plt.subplots(2, 2, figsize=(7.1, 4.6 if cepheids else 4.3), sharex=True, sharey="row", gridspec_kw={"height_ratios": [1.9, 1.15] if cepheids else [2.3, 1], "hspace": 0, "wspace": 0})
    fig.subplots_adjust(left=0.085, right=0.985, bottom=0.105, top=0.985)
    pt = dict(fmt="o", ms=3.6, color="black", lw=0.9, capsize=2, capthick=0.9, zorder=3)
    for k, (v, t) in enumerate(((1, "(a) Preceding field of view"), (2, "(b) Following field of view"))):
        m, p, s = (np.array(r[f"c1_pf17b_time{v}_{q}"]) for q in ("measured", "column", "sd"))
        a, b = ax[:, k]
        a.stairs(p, e, baseline=None, color=RED, lw=1.5, label=r"DR4 column $\mathtt{colour\_factor\_al}$")
        a.errorbar(mid, m, s, label="Measured, 1445 RR Lyrae stars", **pt)
        a.text(0.03, 0.955, t, transform=a.transAxes, va="top")
        b.axhline(0, color=RED, lw=1.2)
        if cepheids:
            c = json.loads((ROOT / "results/c1_v5c.json").read_text())
            b.errorbar(mid - 0.04, m - p, s, **pt)
            b.errorbar(mid[-len(c[f"c1_v5c_D{v}"]):] + 0.05, c[f"c1_v5c_D{v}"], c[f"c1_v5c_D{v}_sd"], fmt="s", ms=3.6, mfc="white", mec=BLUE, ecolor=BLUE, mew=1.0, lw=0.9, capsize=2, capthick=0.9, zorder=4,
                       label=f"{c['c1_v5c_n_primary']} Cepheids")
        else:
            b.errorbar(mid, m - p, s, **pt)
        b.set_xlabel("Year")
    ax[0, 0].set_ylim(-3.1, 2.3)
    ax[1, 0].set_ylim(-1.15, 1.25)
    ax[1, 0].set_xlim(2014.3, 2020.3)
    ax[1, 0].set_xticks(range(2015, 2021))
    ax[0, 0].set_ylabel(r"Colour factor $-$ mean (mas µm)")
    ax[1, 0].set_ylabel("Measured $-$ DR4\n(mas µm)")
    ax[0, 0].legend(loc="lower right", handlelength=1.8)
    if cepheids:
        ax[1, 1].legend(loc="lower right", handlelength=1.2, borderaxespad=0.3)
    fig.align_ylabels(ax[:, 0])
    return fig


def data():
    r = json.loads((ROOT / "results/c1_pf17b.json").read_text())
    e = json.loads((ROOT / "results/c1_pf17.json").read_text())["c1_pf17_block_edges"]
    L = ["field,year_start,year_end,measured_mas_um,measured_err_mas_um,column_mas_um"]
    for v, n in ((1, "preceding"), (2, "following")):
        m, p, s = (r[f"c1_pf17b_time{v}_{k}"] for k in ("measured", "column", "sd"))
        L += [f"{n},{e[i]:.3f},{e[i + 1]:.3f},{m[i]:.4f},{s[i]:.4f},{p[i]:.4f}" for i in range(len(m))]
    f = ROOT / "results/c1_v5c.json"
    if f.exists():
        c = json.loads(f.read_text())
        L[0] += ",cepheids_measured_minus_column_mas_um,cepheids_err_mas_um"
        for k in range(1, len(L)):
            v, i = 1 + (k - 1) // 20, (k - 1) % 20
            D, j = c[f"c1_v5c_D{v}"], i - 20 + len(c[f"c1_v5c_D{v}"])      # no Cepheid data in the first block
            L[k] += f",{D[j]:.4f},{c[f'c1_v5c_D{v}_sd'][j]:.4f}" if j >= 0 else ",,"
    (ROOT / "paper/overleaf/figure1_data.csv").write_text("\n".join(L) + "\n")


if __name__ == "__main__":
    data()
    f = draw(cepheids="--cepheids" in sys.argv)
    f.savefig(ROOT / "paper/overleaf/figure1.pdf")
