"""note_figure.py: the one figure of paper/note.tex and the per-bin values it shows.

(a) calibrated transit-to-transit scale g_t per G bin and field of view, per-star synthetic colour relation with dust-map
    reddening (V4-3, case "map"; same per-bin stack as src/c1_v4_spec.py step_summary);
(b) g_t in the DR3 span minus g_t after it (PF9, model "gse"; results/c1_t7ccd.json).
Writes results/note_fig.json and results/figures/note_fig.png.   Usage: python src/note_figure.py
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import c1_postfreeze as pf  # noqa: E402
import c1_synth_star as ss  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
BLUE, ORANGE = "#1F5FA8", "#C8570B"


def values():
    ij = json.loads((ROOT / "results/c1_injection_fov_full.json").read_text())
    R = lambda v, b, q="mean": ij[f"c1_injfov_T3_resamp_g1_G2gsplit_{v}_{b}_{q}"]
    df = pd.read_csv(ROOT / "data/derived/c1_v4_dust.csv", dtype={"source_id": "int64"})
    df = df[df.star_skipped == 0]
    t7 = json.loads((ROOT / "results/c1_t7ccd.json").read_text())
    s = {}
    for v in (1, 2):
        rmap = {b: R(f"t{v}", b) for b in pf.BANDS}
        for b in ("all",) + tuple(pf.BANDS):
            x = df if b == "all" else df[df.band == b]
            m, e, n = ss.stack_deatt(x, f"map_gs_g_t{v}", rmap, R(f"t{v}", b, "mc_se"), R(f"t{v}", b, "pull_sd_centred"))
            s.update({f"note_gt{v}_{b}": m, f"note_gt{v}_{b}_err": e, f"note_gt{v}_{b}_n": n})
            s.update({f"note_era{v}_{b}": t7[f"c1_t7c_gse_t{v}_{b}"], f"note_era{v}_{b}_err": t7[f"c1_t7c_gse_t{v}_{b}_err"]})
    d = json.loads((ROOT / "results/c1_v4_dust.json").read_text())
    for v in (1, 2):
        assert abs(s[f"note_gt{v}_all"] - d[f"c1_v4d_all_map_t{v}_g"]) < 1e-9, "overall value differs from V4-3"
    return s


def draw(s):
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9,
                         "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.linewidth": 0.8, "savefig.dpi": 400})
    fig, ax = plt.subplots(1, 2, figsize=(7.0, 2.9))
    edges = [tuple(float(q) for q in b.split("-")) for b in pf.BANDS]
    x = np.array([sum(e) / 2 for e in edges])
    for v, c, mk, dx in ((1, BLUE, "o", -0.07), (2, ORANGE, "s", 0.07)):
        for a, key in zip(ax, ("gt", "era")):
            y = np.array([s[f"note_{key}{v}_{b}"] for b in pf.BANDS])
            e = np.array([s[f"note_{key}{v}_{b}_err"] for b in pf.BANDS])
            a.errorbar(x + dx, y, e, fmt=mk, color=c, ms=5, lw=1.2, capsize=0, zorder=3,
                       label=("Preceding field" if v == 1 else "Following field"))
    ax[0].axhline(1, color="0.35", lw=0.9, ls="--", zorder=1)
    ax[1].axhline(0, color="0.35", lw=0.9, ls="--", zorder=1)
    ax[0].text(12.05, 1.02, "factors predict the full shift", fontsize=8, color="0.3", va="bottom")
    ax[1].text(12.05, -0.03, "no change", fontsize=8, color="0.3", va="top")
    ax[0].set_ylabel(r"Measured / predicted shift, $g_{\rm t}$")
    ax[1].set_ylabel(r"$g_{\rm t}$ before minus after 2017 May 28")
    ax[0].set_title("Shifts are smaller than predicted in most bins", loc="left")
    ax[1].set_title("The ratio was higher early on for G < 16", loc="left")
    for a, l in zip(ax, "ab"):
        a.set_xlabel("Mean G magnitude")
        a.set_xlim(11.8, 19.1)
        a.text(-0.16, 1.05, l, transform=a.transAxes, fontsize=10, fontweight="bold")
    ax[0].legend(frameon=False, fontsize=8, loc="lower left", handletextpad=0.3, borderaxespad=0.1)
    fig.tight_layout(w_pad=2.0)
    return fig


if __name__ == "__main__":
    s = values()
    (ROOT / "results/note_fig.json").write_text(json.dumps(s, indent=1))
    fig = draw(s)
    fig.savefig(ROOT / "results/figures/note_fig.png")
    for v in (1, 2):
        print(v, [f"{s[f'note_gt{v}_{b}']:.3f}+-{s[f'note_gt{v}_{b}_err']:.3f}" for b in ("all",) + tuple(pf.BANDS)])
        print("  era", [f"{s[f'note_era{v}_{b}']:.3f}+-{s[f'note_era{v}_{b}_err']:.3f}" for b in ("all",) + tuple(pf.BANDS)])
