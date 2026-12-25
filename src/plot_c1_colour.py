"""plot_c1_colour.py: results/figures/c1_colour.png from results/c1_pilot_colour.json and results/c1_injection.json.
(a) pilot stacked g per G band with four transit colours (epoch BP-RP; Fourier order 3 and 2 in phase; quadratic
colour-G relation), BP/RP-cosmic-flagged colours removed; (b) injection test: mean stacked g / injected g per band for the
same estimators, truth = order-3 curve, colour noise resampled from each star's own residuals ("T3_resamp"), 50 draws;
(c) stacked scan-locked flux term k per band (pilot, filled) and the k that the injection (g = 1, no k) produces
(chromatic leakage, open). Revised for review 003 round 1.
Plain matplotlib. Run from the repo root:  python src/plot_c1_colour.py   (main() returns the figure)
"""
import json
from pathlib import Path

import matplotlib
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
BANDS = ("13.5-15.5", "15.5-16.5", "16.5-18.5")
TICKS = ("13.5\u2013\n15.5", "15.5\u2013\n16.5", "16.5\u2013\n18.5")
# (label, key in c1_pilot_colour.json, key in c1_injection.json, colour, marker)
EST = (("epoch BP$-$RP (pilot)", "epoch", "epoch", "#6B6B6B", "o"),
       ("Fourier order 3", "m3", "model", "#c2722a", "s"),
       ("Fourier order 2", "m2", "model2", "#6b8e23", "^"),
       ("colour vs G", "G2", "G2", "#1b4f8a", "D"))
SCEN = "T3_resamp_g1"


def main(save=True):
    plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8,
                         "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False,
                         "axes.spines.right": False, "savefig.dpi": 400, "savefig.bbox": "tight",
                         "legend.frameon": False, "axes.titlelocation": "left"})
    pc = json.loads((ROOT / "results/c1_pilot_colour.json").read_text())
    inj = json.loads((ROOT / "results/c1_injection.json").read_text())
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.6), gridspec_kw={"wspace": 0.45, "width_ratios": [1.2, 1, 1]})
    x = np.arange(len(BANDS))
    off = np.linspace(-0.24, 0.24, len(EST))
    ax = axs[0]
    ax.axhline(1, color="#6B6B6B", lw=0.8, ls="--")
    ax.axhline(0, color="#6B6B6B", lw=0.6)
    for (lab, kp, _, c, m), dx in zip(EST, off):
        y = [pc[f"c1_pc_{kp}_g_{b}"] for b in BANDS]
        e = [pc[f"c1_pc_{kp}_g_{b}_err"] for b in BANDS]
        ax.errorbar(x + dx, y, yerr=e, fmt=m, ms=4, color=c, mfc=c if kp != "epoch" else "white", lw=1, capsize=0,
                    label=lab)
    ax.set_xticks(x, TICKS)
    ax.set_xlabel("G band (mag)")
    ax.set_ylabel("stacked chromatic coefficient $g$")
    ax.set_title("Pilot: model colours raise $g$")
    ax.text(2.45, 1.0, "calibration\nexact", fontsize=7, color="#6B6B6B", ha="right", va="bottom")
    ax.set_ylim(-0.08, 1.25)
    ax.set_xlim(-0.5, 2.5)
    ax = axs[1]
    ax.axhline(1, color="#6B6B6B", lw=0.8, ls="--")
    for (lab, _, ki, c, m), dx in zip(EST, off):
        y = [inj[f"c1_inj_{SCEN}_{ki}_{b}_mean"] for b in BANDS]
        e = [inj[f"c1_inj_{SCEN}_{ki}_{b}_sd"] for b in BANDS]
        ax.errorbar(x + dx, y, yerr=e, fmt=m, ms=4, color=c, mfc=c if ki != "epoch" else "white", lw=1, capsize=0)
    ax.set_xticks(x, TICKS)
    ax.set_xlabel("G band (mag)")
    ax.set_ylabel("recovered / injected $g$")
    ax.set_title("Injected $g$ = 1")
    ax.set_ylim(-0.08, 1.25)
    ax.set_xlim(-0.5, 2.5)
    ax = axs[2]
    ax.axhline(0, color="#6B6B6B", lw=0.6)
    for (lab, kp, ki, c, m), dx in zip((EST[0], EST[3]), (-0.1, 0.1)):
        y = [pc[f"c1_pc_{kp}_k_{b}"] for b in BANDS]
        e = [pc[f"c1_pc_{kp}_k_{b}_err"] for b in BANDS]
        ax.errorbar(x + dx, y, yerr=e, fmt=m, ms=4, color=c, mfc=c, lw=1, capsize=0)
        yl = [inj[f"c1_inj_{SCEN}_{ki}_{b}_k_mean"] for b in BANDS]
        el = [inj[f"c1_inj_{SCEN}_{ki}_{b}_k_sd"] for b in BANDS]
        ax.errorbar(x + dx + 0.06, yl, yerr=el, fmt=m, ms=4, color=c, mfc="white", lw=0.8, capsize=0)
    ax.set_xticks(x, TICKS)
    ax.set_xlabel("G band (mag)")
    ax.set_ylabel("stacked flux term $k$ (mas)")
    ax.set_title("$k$: pilot (filled), leakage (open)")
    ax.set_xlim(-0.5, 2.5)
    for ax, letter in zip(axs, "abc"):
        ax.text(-0.14, 1.04, letter, transform=ax.transAxes, fontweight="bold", fontsize=10, va="bottom")
    h, l = axs[0].get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", bbox_to_anchor=(0.5, -0.1), ncol=4, fontsize=7, handletextpad=0.3,
               columnspacing=1.2)
    if save:
        fig.savefig(ROOT / "results/figures/c1_colour.png")
    return fig


if __name__ == "__main__":
    matplotlib.use("Agg")
    main()
