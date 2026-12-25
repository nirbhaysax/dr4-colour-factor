"""plot_c1_time.py: results/figures/c1_time.png from results/c1_fov_tests.json (review 004: split by field of view).
Stacked chromatic coefficient g (a) and flux term k (b) of the 150 pilot RR Lyrae in five equal mission time bins
(c1_pilot_colour.TBIN_EDGES_YR), with g and k fitted per FoV x time bin ("ftb" in src/c1_fov_tests.py; AL offsets per
FoV x window class, colour-vs-G transit colour), for the preceding and the following FoV. Error bars:
inverse-variance stack error x max(1, sqrt(chi2/dof)). Raw values (no attenuation correction). Dashed line: end of
the Gaia DR3 data span (2017-05-28); dotted line: the 10-11 Sept 2017 solar proton storm (2017.69).
Plain matplotlib. Run from the repo root:  python src/plot_c1_time.py   (main() returns the figure)
"""
import json
import sys
from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
from c1_pilot_colour import TBIN_EDGES_YR  # noqa: E402

DR3_END_YR = 2017.4041
SERIES = (("preceding FoV", 1, "#1b4f8a", "o", -0.06), ("following FoV", 2, "#c2722a", "s", 0.06))
STORM_YR = 2017.69


def main(save=True):
    plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8,
                         "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False,
                         "axes.spines.right": False, "savefig.dpi": 400, "savefig.bbox": "tight",
                         "legend.frameon": False, "axes.titlelocation": "left"})
    pc = json.loads((ROOT / "results/c1_fov_tests.json").read_text())
    centres = [(a + b) / 2 for a, b in zip(TBIN_EDGES_YR[:-1], TBIN_EDGES_YR[1:])]
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.6), gridspec_kw={"wspace": 0.35})
    for ax, par, lab in ((axs[0], "g", "stacked chromatic coefficient $g$"),
                         (axs[1], "k", "stacked flux term $k$ (mas)")):
        ax.axvline(DR3_END_YR, color="#6B6B6B", lw=0.8, ls="--")
        ax.axvline(STORM_YR, color="#6B6B6B", lw=0.8, ls=":")
        if par == "k":
            ax.axhline(0, color="#6B6B6B", lw=0.6)
        for name, f, c, m, dx in SERIES:
            y, e = [], []
            for i in range(1, len(centres) + 1):
                key = f"c1_ft_ftb_{par}_{f * 10 + i}_all"
                y.append(pc[key])
                e.append(pc[key + "_err"] * max(1.0, np.sqrt(pc[key + "_chi2dof"])))
            ax.errorbar(np.array(centres) + dx, y, yerr=e, fmt=m, ms=4, color=c, lw=1, capsize=0, label=name)
        ax.set_xlabel("mission time (year)")
        ax.set_ylabel(lab)
        ax.set_xlim(TBIN_EDGES_YR[0], TBIN_EDGES_YR[-1])
    axs[0].set_title("$g$: falls in preceding FoV, flat in following")
    axs[1].set_title("$k$: opposite signs in the two FoVs throughout")
    axs[0].text(DR3_END_YR - 0.08, 0.98, "end of\nDR3 data", transform=axs[0].get_xaxis_transform(), ha="right",
                va="top", fontsize=7, color="#6B6B6B")
    axs[0].text(STORM_YR + 0.08, 0.98, "proton\nstorm", transform=axs[0].get_xaxis_transform(), ha="left",
                va="top", fontsize=7, color="#6B6B6B")
    h, l = axs[0].get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", bbox_to_anchor=(0.5, -0.1), ncol=2)
    for ax, letter in zip(axs, "ab"):
        ax.text(-0.14, 1.04, letter, transform=ax.transAxes, fontweight="bold", fontsize=10, va="bottom")
    if save:
        fig.savefig(ROOT / "results/figures/c1_time.png")
    return fig


if __name__ == "__main__":
    matplotlib.use("Agg")
    main()
