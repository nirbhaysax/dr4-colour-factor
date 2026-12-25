"""plot_c1_fov.py: results/figures/c1_fov.png from results/c1_fov.json and results/c1_fov_tests.json (review 004).
(a) Chromatic coefficient g of the 150 pilot RR Lyrae fitted separately for transits in Gaia's preceding (FoV 1) and
following (FoV 2) field of view, per G band and overall, corrected for attenuation (src/c1_fov.py; "fov" model: AL
offsets per FoV x window class, colour-vs-G transit colour); error bars as c1_fov.json (inflated, with MC error).
(b) The flux term k per FoV in the same model (filled, leakage-corrected) and in the model with a chromatic zero-point
term per FoV ("cz", open, raw stacks x max(1, sqrt(chi2/dof))), which absorbs the FoV contrast in k.
Plain matplotlib. Run from the repo root:  python src/plot_c1_fov.py   (main() returns the figure)
"""
import json
from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
BANDS = ("all", "13.5-15.5", "15.5-16.5", "16.5-18.5")
TICKS = ("all", "13.5–\n15.5", "15.5–\n16.5", "16.5–\n18.5")
SERIES = (("preceding FoV", "1", "#1b4f8a", "o", -0.1), ("following FoV", "2", "#c2722a", "s", 0.1))


def main(save=True):
    plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8,
                         "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False,
                         "axes.spines.right": False, "savefig.dpi": 400, "savefig.bbox": "tight",
                         "legend.frameon": False, "axes.titlelocation": "left"})
    fv = json.loads((ROOT / "results/c1_fov.json").read_text())
    ft = json.loads((ROOT / "results/c1_fov_tests.json").read_text())
    x = np.arange(len(BANDS))
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.6), gridspec_kw={"wspace": 0.6})
    ax = axs[0]
    ax.axhline(1, color="#6B6B6B", lw=0.8, ls="--")
    for name, f, c, m, dx in SERIES:
        y = [fv[f"c1_fov_fov_{f}_{b}_g"] for b in BANDS]
        e = [fv[f"c1_fov_fov_{f}_{b}_g_err"] for b in BANDS]
        ax.errorbar(x + dx, y, yerr=e, fmt=m, ms=4, color=c, lw=1, capsize=0, label=name)
    ax.set_ylabel("chromatic coefficient $g$ (corrected)")
    ax = axs[1]
    ax.axhline(0, color="#6B6B6B", lw=0.6)
    for name, f, c, m, dx in SERIES:
        y = [fv[f"c1_fov_fov_{f}_{b}_k"] for b in BANDS]
        e = [fv[f"c1_fov_fov_{f}_{b}_k_err"] for b in BANDS]
        ax.errorbar(x + dx, y, yerr=e, fmt=m, ms=4, color=c, lw=1, capsize=0)
        keys = [f"c1_ft_cz_k_{f}_{b}" for b in BANDS]
        yz = [ft[k] for k in keys]
        ez = [ft[k + "_err"] * max(1.0, np.sqrt(ft[k + "_chi2dof"])) for k in keys]
        ax.errorbar(x + dx + 0.06, yz, yerr=ez, fmt=m, ms=4, color=c, mfc="white", lw=0.8, capsize=0)
    ax.set_ylabel("flux term $k$ (mas)")
    for ax in axs:
        ax.set_xticks(x, TICKS)
        ax.set_xlabel("G band (mag)")
        ax.set_xlim(-0.5, len(BANDS) - 0.5)
    axs[0].set_title("$g$ near 1 only in the preceding FoV")
    axs[1].set_title("$k$: per FoV (filled), with zero-point (open)")
    axs[0].text(len(BANDS) - 0.45, 1.0, "calibration\nexact", fontsize=7, color="#6B6B6B", ha="left", va="center")
    axs[0].legend(loc="lower left")
    for ax, letter in zip(axs, "ab"):
        ax.text(-0.14, 1.04, letter, transform=ax.transAxes, fontweight="bold", fontsize=10, va="bottom")
    if save:
        fig.savefig(ROOT / "results/figures/c1_fov.png")
    return fig


if __name__ == "__main__":
    matplotlib.use("Agg")
    main()
