"""paper_figures_full.py: Figures 2 - 4 of the full version of the paper, in the style of Figure 1 (STYLE and colours come from src/paper_figure.py). Draws only numbers that are already in results/ and data/derived/.
  figure2  mismatch between the 7 CCD rows                                   results/c1_pf17b.json
  figure3  colour or brightness?                                             results/c1_pf17b.json, c1_pf18.json, c1_pf20.json
  figure4  what is left with no correction, a smooth colour, single colours   data/derived/c1_impact_pf17b.csv
Usage: python src/paper_figures_full.py -> paper/full/figure2.pdf ... figure4.pdf and the numbers behind them, paper/full/figure2_data.csv ... (Figure 1: src/paper_figure.py --cepheids)"""
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from paper_figure import RED, ROOT, STYLE  # noqa: E402

OUT = ROOT / "paper/full"
PURPLE, TEAL, ORANGE = "#6A3D9A", "#0B7A75", "#B85C00"
J = lambda f: json.loads((ROOT / f"results/{f}.json").read_text(encoding="utf-8"))
FIELDS = ((1, "(a) Preceding field of view", "preceding"), (2, "(b) Following field of view", "following"))
PT = dict(fmt="o", ms=3.6, color="black", lw=0.9, capsize=2, capthick=0.9, zorder=3)


def open_marker(c, m):
    return dict(fmt=m, ms=4.0, mfc="white", mec=c, ecolor=c, mew=1.0, lw=0.9, capsize=2, capthick=0.9, zorder=4)


def save_csv(name, head, rows):
    (OUT / f"{name}_data.csv").write_text("\n".join([head] + [",".join(x if isinstance(x, str) else f"{x:.4f}" for x in r) for r in rows]) + "\n", encoding="utf-8")


def figure2():
    r = J("c1_pf17b")
    fig, ax = plt.subplots(2, 2, figsize=(7.1, 4.3), sharex=True, sharey="row", gridspec_kw={"height_ratios": [2.1, 1], "hspace": 0, "wspace": 0})
    fig.subplots_adjust(left=0.085, right=0.985, bottom=0.11, top=0.985)
    x, e, rows = np.arange(1, 8), np.arange(0.5, 8), []
    for k, (v, t, n) in enumerate(FIELDS):
        m, p, s = (np.array(r[f"c1_pf17b_row{v}_{q}"]) for q in ("measured", "column", "sd"))
        a, b = ax[:, k]
        a.stairs(p, e, baseline=None, color=RED, lw=1.5, label=r"DR4 column $\mathtt{colour\_factor\_al}$")
        a.errorbar(x, m, s, label="Measured, 1445 RR Lyrae stars", **PT)
        a.text(0.03, 0.955, t, transform=a.transAxes, va="top")
        b.axhline(0, color=RED, lw=1.2)
        b.errorbar(x, m - p, s, **PT)
        b.set_xlabel("CCD row")
        rows += [[n, str(i), a1, s1, p1] for i, a1, s1, p1 in zip(x, m, s, p)]
    ax[0, 0].set_ylim(-2.1, 2.1)
    ax[1, 0].set_ylim(-1.2, 0.75)
    ax[1, 0].set_xlim(0.4, 7.6)
    for a in ax.flat:
        a.set_xticks(x)
        a.tick_params(axis="x", which="minor", bottom=False, top=False)
    ax[0, 0].set_ylabel(r"Colour factor $-$ mean (mas µm)")
    ax[1, 0].set_ylabel("Measured $-$ DR4\n(mas µm)")
    ax[0, 0].legend(loc="lower right", handlelength=1.8)
    fig.align_ylabels(ax[:, 0])
    save_csv("figure2", "field,ccd_row,measured_mas_um,measured_err_mas_um,column_mas_um", rows)
    return fig


def figure3():
    r, q, c = J("c1_pf17b"), J("c1_pf18"), J("c1_pf20")
    e = np.array(J("c1_pf17")["c1_pf17_block_edges"])
    mid = (e[1:] + e[:-1]) / 2
    fig = plt.figure(figsize=(7.1, 5.1))
    top = fig.add_gridspec(1, 2, left=0.085, right=0.985, top=0.985, bottom=0.47, wspace=0)
    a0 = fig.add_subplot(top[0])
    a1 = fig.add_subplot(top[1], sharex=a0, sharey=a0)
    a1.tick_params(labelleft=False)
    g = fig.add_gridspec(1, 1, left=0.185, right=0.985, top=0.345, bottom=0.095)
    b = fig.add_subplot(g[0])
    rows = []
    for a, (v, t, n) in zip((a0, a1), FIELDS):
        m, p, s = (np.array(r[f"c1_pf17b_time{v}_{k}"]) for k in ("measured", "column", "sd"))
        m3, s3 = np.array(q["c1_pf18_t3_curve"][v - 1]), np.array(q["c1_pf18_t3_sd"][v - 1])
        a.axhline(0, color=RED, lw=1.2)
        a.errorbar(mid - 0.04, m - p, s, label="Colour term only", **PT)
        a.errorbar(mid + 0.05, m3, s3, label="With free brightness term", **open_marker(PURPLE, "^"))
        a.text(0.03, 0.955, t, transform=a.transAxes, va="top")
        a.set_xlabel("Year")
        rows += [[n, e[i], e[i + 1], m[i] - p[i], s[i], m3[i], s3[i]] for i in range(len(m))]
    a0.set_xlim(2014.3, 2020.3)
    a0.set_xticks(range(2015, 2021))
    a0.set_ylim(-1.75, 2.05)
    a0.set_ylabel(r"Measured $-$ DR4 (mas µm)")
    a1.legend(loc="lower right", handlelength=1.2, borderaxespad=0.3)
    G = [("RR Lyrae, G < 13", "c1_pf18_t1_both_G<13"), ("RR Lyrae, 13 ≤ G < 16", "c1_pf18_t1_both_13-16"), ("RR Lyrae, G ≥ 16", "c1_pf18_t1_both_>=16")]
    val = [(n, q[k + "_gain_colour"], q[k + "_gain_bright"]) for n, k in G] + [("Cepheids", *c["c1_pf20_cepheids_both_gains_colour_bright_joint"][:2])]
    y = np.arange(len(val))[::-1]
    for yy, (n, col, bri) in zip(y, val):
        b.plot([bri, col], [yy, yy], color="0.6", lw=1.0, zorder=1)
    b.plot([v_[1] for v_ in val], y, "o", ms=4.6, color="black", ls="none", label="Colour", zorder=3)
    b.plot([v_[2] for v_ in val], y, "^", ms=5, mfc="white", mec=PURPLE, mew=1.0, ls="none", label="Brightness", zorder=3)
    b.set_yticks(y, [v_[0] for v_ in val])
    b.tick_params(axis="y", which="both", right=False, left=False)
    b.set_ylim(-0.6, len(val) + 0.15)
    b.set_xlim(0, 1790)
    b.set_xlabel(r"Reduction in $\chi^2$")
    b.text(0.018, 0.93, "(c)", transform=b.transAxes, va="top")
    b.legend(loc="lower right", handlelength=1.2, borderaxespad=0.3)
    save_csv("figure3ab", "field,year_start,year_end,mismatch_mas_um,mismatch_err_mas_um,mismatch_with_free_brightness_mas_um,mismatch_with_free_brightness_err_mas_um", rows)
    save_csv("figure3c", "stars,fall_in_chi2_colour,fall_in_chi2_brightness", [[n.replace(",", ""), a_, b_] for n, a_, b_ in val])
    return fig


def figure4():
    d = pd.read_csv(ROOT / "data/derived/c1_impact_pf17b.csv")
    d = d[d["skipped"] == 0]
    bands = ["12-13", "13-14.5", "14.5-16", "16-17", "17-18", "18-19"]
    x = np.array([np.mean([float(z) for z in b.split("-")]) for b in bands])
    fig, ax = plt.subplots(1, 2, figsize=(7.1, 3.0), sharex=True, gridspec_kw={"wspace": 0.2})
    fig.subplots_adjust(left=0.075, right=0.985, bottom=0.155, top=0.975)
    K = (("none", "No correction", -0.13, PT), ("single", "Single-visit colours", 0.0, open_marker(ORANGE, "D")), ("smoothn", "Smooth colour", 0.13, {**open_marker(TEAL, "s"), "mfc": TEAL}))
    rows = []
    for a, q, t, yl in ((ax[0], "rms", "(a) Positions", "Residual position error (µas)"), (ax[1], "plx_over_err", "(b) Parallax", "Parallax shift / parallax error")):
        for k, lab, dx, st in K:
            z = d[f"L1_{k}_{q}"].abs().groupby(d["band"]).quantile([0.16, 0.5, 0.84]).unstack().loc[bands].to_numpy()
            a.errorbar(x + dx, z[:, 1], [z[:, 1] - z[:, 0], z[:, 2] - z[:, 1]], label=lab, **{**st, "ms": 4.2 if k != "none" else 3.8})
            rows += [[t[4:], lab, b, *w] for b, w in zip(bands, z)]
        a.text(0.03, 0.955, t, transform=a.transAxes, va="top")
        a.set_xlabel("G (mag)")
        a.set_ylabel(yl)
        a.set_ylim(0)
    ax[0].set_xlim(11.9, 19.1)
    ax[0].set_xticks(range(12, 20))
    ax[0].set_ylim(0, 205)
    ax[1].set_ylim(0, 2.35)
    ax[1].legend(loc="upper right", handlelength=1.2, borderaxespad=0.4)
    save_csv("figure4", "quantity,correction,G_bin,percentile16,median,percentile84", rows)
    return fig


if __name__ == "__main__":
    plt.rcParams.update(STYLE)
    OUT.mkdir(exist_ok=True)
    for f in (figure2, figure3, figure4):
        g = f()
        g.savefig(OUT / f"{f.__name__}.pdf")
        plt.close(g)
