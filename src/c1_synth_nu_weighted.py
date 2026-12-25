"""c1_synth_nu_weighted.py: review 005 finding 6. The synthetic slope ratio s of src/c1_synth_nu.py weights the seven
Teff grid points equally; here the synthetic nu(C) relation is sampled as the data sample it.
For each pilot star (data and colour model as src/c1_fov_tests.py), take the model colour C_G of each used transit.
nu_syn(C): the primary synthetic track (definition A; also B and C), [M/H] -1.5, alpha +0.4, A_V 0.3, cycle track,
linear in C between the grid points (data/derived/c1_synth_nu_grid.csv), extended linearly beyond them by the end
segments. Per star, the within-star covariances cov(C, nu_syn(C)) and cov(C, nu_L(C)) over its transits (nu_L: the
Lindegren et al. 2021 relation used by C1); pooled ratio s_w = sum cov_syn / sum cov_L, which is the factor by which
the formula's slope differs from the synthetic one where the stars actually are, weighted as a pooled within-star
regression weights them. Also the fraction of transit colours outside the grid's colour range.
Output: results/c1_synth_nu_weighted.json. Run from the repo root:  python src/c1_synth_nu_weighted.py
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import c1_colour  # noqa: E402
import c1_fit  # noqa: E402
import c1_fov_tests as ft  # noqa: E402
import c1_pilot  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
PRIMARY = {"meta": -1.5, "alpha": 0.4, "av": 0.3}
TEFFS = tuple(range(6000, 7501, 250))


def track(grid, d):
    pts = [grid[(grid.teff == t) & (grid.logg == round(2 * (2.0 + (t - 6000) / 1500)) / 2) &
                (grid.meta == PRIMARY["meta"]) & (grid.alpha == PRIMARY["alpha"]) & (grid.av == PRIMARY["av"])]
           for t in TEFFS]
    pts = pd.concat(pts).sort_values("C")
    return pts["C"].to_numpy(float), pts[f"nu_{d}"].to_numpy(float)


def nu_syn(C, xs, ys):
    """Piecewise linear in C, extended linearly beyond the ends."""
    C = np.asarray(C, float)
    y = np.interp(C, xs, ys)
    lo, hi = C < xs[0], C > xs[-1]
    y[lo] = ys[0] + (C[lo] - xs[0]) * (ys[1] - ys[0]) / (xs[1] - xs[0])
    y[hi] = ys[-1] + (C[hi] - xs[-1]) * (ys[-1] - ys[-2]) / (xs[-1] - xs[-2])
    return y


def main():
    grid = pd.read_csv(ROOT / "data/derived/c1_synth_nu_grid.csv")
    tracks = {d: track(grid, d) for d in ("A", "B", "C")}
    sample = pd.read_csv(ROOT / "data/raw/c1_rrl_pilot_sample.csv", dtype={"source_id": "int64"})
    sample = sample[[c1_pilot.has_star(s) for s in sample.source_id]]
    cov = {d: 0.0 for d in tracks}
    cov_L, n_tr, n_out, n_star = 0.0, 0, 0, 0
    for m in sample.itertuples():
        tr, ph = c1_pilot.load_star(m.source_id)
        d, flux, nu_used, eps = c1_fit.prepare(tr, ph)
        dg, fitg = c1_colour.add_g_colour(d, ph, transits=flux.index)
        if fitg["n"] < ft.MIN_COLOURS:
            continue
        C = dg.groupby("transit_id")["C_G"].first().dropna().to_numpy(float)
        if len(C) < 2:
            continue
        n_star += 1
        n_tr += len(C)
        n_out += int(((C < tracks["A"][0][0]) | (C > tracks["A"][0][-1])).sum())
        Cc = C - C.mean()
        cov_L += float((Cc * c1_fit.nu_from_colour(C)).sum())
        for dd, (xs, ys) in tracks.items():
            cov[dd] += float((Cc * nu_syn(C, xs, ys)).sum())
    s = {"c1_synw_n_stars": n_star, "c1_synw_n_transits": n_tr, "c1_synw_frac_outside_grid": n_out / n_tr,
         "c1_synw_grid_cmin": float(tracks["A"][0][0]), "c1_synw_grid_cmax": float(tracks["A"][0][-1])}
    s["c1_synw_cov_lindegren"] = cov_L
    for dd in tracks:
        s[f"c1_synw_cov_{dd}"] = cov[dd]
        s[f"c1_synw_{dd}_ratio"] = cov[dd] / cov_L
    (ROOT / "results/c1_synth_nu_weighted.json").write_text(json.dumps(s, indent=2))
    return s


if __name__ == "__main__":
    main()
