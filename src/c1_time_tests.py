"""c1_time_tests.py: what makes the 2017 step in g and k? (review 003 round 3, finding 3; Gemini's alternative: the
10-11 September 2017 solar proton storm, 2017.69, raised Gaia's CCD CTI). Pilot data, colour vs G, M_win throughout.

Per star (data/derived/c1_time_tests_fits.csv):
  "t<YYYY.YY>": g and k split at epoch t0 for t0 = 2016.5, 2016.6, ..., 2018.6 (k_split; per-star dg = g_before -
               g_after and dk with their covariance) -> where is the step?
  "b10_<i>":   g and k in ten equal mission time bins (2014.5-2020.1) -> step vs linear ramp (fitted to the stacks).
  "eraC":      era model with the colour-vs-G relation fitted SEPARATELY per era (no whole-mission colour model).
  "eraM2", "eraEp": era model with the Fourier-2 colour and with the epoch colour.
  "fov":       g and k per field of view (1 preceding, 2 following; transit_id bits, checked: every pair of transits
               1.776 h apart runs 1 -> 2); "fovoff": the same with AL offsets per FoV x window class;
               "fovera": per field of view and era.
  "dG":        k regressor = transit G (normalised like 1/F) instead of 1/F; "dGera": the same with g and k per era.
  "q25":       AL offsets per 0.25-mag bin of transit G (in place of window-class offsets); "q25era": with eras.
Also counted: AF CCD observations with a non-zero gate (pilot stars are all fainter than G 13.5).
Stacks (as c1_pilot_colour._stack) -> results/c1_time_tests.json as c1_tt_<column>_<band><suffix>. Step epoch:
for each t0 the stacked dk and dg and their z; step-vs-ramp: weighted least squares of the ten stacked bins of k
(and g) on (a) a constant, (b) a line in time, (c) a step at each inner bin edge; chi2 of each and the best edge.
Run from the repo root:  python src/c1_time_tests.py
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import c1_colour  # noqa: E402
import c1_fit  # noqa: E402
import c1_pilot  # noqa: E402
from c1_pilot_colour import ERA_SPLIT_DAY, _par, _stack  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
YR0 = 2010.0
T0_GRID = tuple(round(2016.5 + 0.1 * i, 1) for i in range(22))          # 2016.5 .. 2018.6
B10_EDGES_YR = tuple(round(2014.5 + 0.56 * i, 2) for i in range(11))     # 2014.5 .. 2020.1
TERMS = ("b", "k", "g")


def day(yr):
    return (yr - YR0) * 365.25


def _split(f, prefix, r, vals_map=None):
    for v in f["g_vals"]:
        lab = vals_map.get(v, v) if vals_map else v
        for n in ("g", "k"):
            r[f"{prefix}_{n}_{lab}"], r[f"{prefix}_{n}_{lab}_se"] = _par(f, f"{n}@{v}")


def _diff(f, prefix, r, a, b):
    if all(f"g@{v}" in f["names"] for v in (a, b)):
        for n in ("g", "k"):
            i, j = f["names"].index(f"{n}@{a}"), f["names"].index(f"{n}@{b}")
            r[f"{prefix}_{n}diff"] = float(f["est"][i] - f["est"][j])
            r[f"{prefix}_{n}diff_se"] = float(np.sqrt(f["cov"][i, i] + f["cov"][j, j] - 2 * f["cov"][i, j]))


def one_star(meta):
    tr, ph = c1_pilot.load_star(meta.source_id)
    d, flux, nu_used, eps = c1_fit.prepare(tr, ph)
    r = {"source_id": meta.source_id, "band": meta.band, "n_gated_ccd": int((d["gate"].fillna(0) != 0).sum())}
    dg, _ = c1_colour.add_g_colour(d, ph, transits=flux.index)
    fit = lambda dd, **kw: c1_fit.fit_model(dd, flux, nu_used, eps, TERMS, window=kw.pop("window", True),
                                           colour_col=kw.pop("colour_col", "C_G"), **kw)
    for t0 in T0_GRID:                                  # step epoch scan
        dg["s"] = np.where(dg["t_obs"] < day(t0), "a", "b")
        _diff(fit(dg, g_groups="s", k_split=True), f"t{t0:.1f}", r, "a", "b")
    dg["b10"] = np.digitize(dg["t_obs"].to_numpy(), [day(y) for y in B10_EDGES_YR])
    _split(fit(dg, g_groups="b10", k_split=True), "b10", r)
    dg["era"] = np.where(dg["t_obs"] < ERA_SPLIT_DAY, "DR3", "post")
    # colour-vs-G relation fitted per era
    tids = pd.Series(dg.groupby("transit_id").era.first())
    dc = dg.copy()
    dc["C_Ge"] = np.nan
    for v in ("DR3", "post"):
        tv = tids.index[tids == v]
        dv, _ = c1_colour.add_g_colour(d, ph, transits=flux.index.intersection(tv), col="C_Ge")
        m = dc["era"].to_numpy() == v
        dc.loc[m, "C_Ge"] = dv.loc[m, "C_Ge"].to_numpy()
    fc = fit(dc, colour_col="C_Ge", g_groups="era", k_split=True)
    _split(fc, "eraC", r); _diff(fc, "eraC", r, "DR3", "post")
    period = meta.pf if np.isfinite(meta.pf) else meta.p1_o
    dm, _ = c1_colour.add_model_colour(dg, ph, period, order=2, transits=flux.index)
    fm = fit(dm, colour_col="C_model", g_groups="era", k_split=True)
    _split(fm, "eraM2", r); _diff(fm, "eraM2", r, "DR3", "post")
    fe = fit(dg, colour_col="C", g_groups="era", k_split=True)
    _split(fe, "eraEp", r); _diff(fe, "eraEp", r, "DR3", "post")
    _split(fit(dg, g_groups="fov", k_split=True), "fov", r)
    _diff(fit(dg, g_groups="fov", k_split=True), "fov", r, 1, 2)
    # the same with an AL offset per field of view x window class (a constant FoV offset cannot leak into k@fov)
    dfo = dg.copy()
    dfo["g_class"] = dfo["fov"] * 10 + dfo["g_class"]
    ffo = fit(dfo, g_groups="fov", k_split=True)
    _split(ffo, "fovoff", r); _diff(ffo, "fovoff", r, 1, 2)
    dg["fovera"] = dg["fov"].astype(str) + dg["era"]
    _split(fit(dg, g_groups="fovera", k_split=True), "fovera", r)
    # transit G as the flux regressor (normalised like 1/F: pass 1/G as "flux")
    Gt = pd.to_numeric(ph.loc[flux.index, "g_mag"], errors="coerce")
    flux_g = (1.0 / Gt).where(Gt > 0)
    okg = flux_g.notna()
    fdg = lambda dd, **kw: c1_fit.fit_model(dd[dd.transit_id.isin(flux_g.index[okg])].reset_index(drop=True),
                                           flux_g[okg], nu_used, eps, TERMS, window=True, colour_col="C_G", **kw)
    f1 = fdg(dg)
    r["dG_g"], r["dG_g_se"] = _par(f1, "g"); r["dG_k"], r["dG_k_se"] = _par(f1, "k")
    f2 = fdg(dg, g_groups="era", k_split=True)
    _split(f2, "dGera", r); _diff(f2, "dGera", r, "DR3", "post")
    # 0.25-mag offsets of transit G in place of window classes
    dq = dg.copy()
    dq["g_class"] = np.floor(pd.to_numeric(ph["g_mag"], errors="coerce").reindex(dq["transit_id"]).to_numpy() * 4) / 4
    dq = dq[np.isfinite(dq["g_class"])].reset_index(drop=True)
    f3 = fit(dq)
    r["q25_g"], r["q25_g_se"] = _par(f3, "g"); r["q25_k"], r["q25_k_se"] = _par(f3, "k")
    f4 = fit(dq, g_groups="era", k_split=True)
    _split(f4, "q25era", r); _diff(f4, "q25era", r, "DR3", "post")
    return r


def wls(x, y, e, cols):
    A = np.column_stack(cols)
    W = 1 / e ** 2
    p = np.linalg.solve(A.T @ (A * W[:, None]), A.T @ (W * y))
    return p, float((W * (y - A @ p) ** 2).sum())


def step_vs_ramp(s, par):
    """Ten stacked bins of par (g or k, all stars): chi2 of constant, line, best step at an inner edge."""
    cen = np.array([(a + b) / 2 for a, b in zip(B10_EDGES_YR[:-1], B10_EDGES_YR[1:])])
    keys = [f"c1_tt_b10_{par}_{i}_all" for i in range(1, 11)]
    ok = np.array([k in s for k in keys])
    x = cen[ok]
    y = np.array([s[k] for k in np.array(keys)[ok]])
    e = np.array([s[k + "_err"] * max(1.0, np.sqrt(s[k + "_chi2dof"])) for k in np.array(keys)[ok]])
    one = np.ones_like(x)
    out = {}
    _, out["chi2_const"] = wls(x, y, e, [one])
    p, out["chi2_line"] = wls(x, y, e, [one, x - 2017.5])
    out["line_slope_per_yr"] = float(p[1])
    best = None
    for edge in B10_EDGES_YR[1:-1]:
        stp = (x >= edge).astype(float)
        if 0 < stp.sum() < len(x):
            p, c2 = wls(x, y, e, [one, stp])
            if best is None or c2 < best[1]:
                best = (edge, c2, float(p[1]))
    out["best_step_edge"], out["chi2_step"], out["step_size"] = best
    out["n_bins"] = int(ok.sum())
    return {f"c1_tt_{par}_steptest_{k}": v for k, v in out.items()}


def summarise(df):
    s = {"c1_tt_n_stars": int(len(df)), "c1_tt_n_gated_ccd": int(df.n_gated_ccd.sum())}
    cols = [c[:-3] for c in df.columns if c.endswith("_se")]
    for b, sb in [("all", df)] + list(df.groupby("band")):
        for col in cols:
            if col in sb and np.isfinite(sb[col]).sum() > 1:
                for k, v in _stack(sb, col).items():
                    s[f"c1_tt_{col}_{b}{k}"] = v
    for par in ("g", "k"):
        s.update(step_vs_ramp(s, par))
    for n in ("g", "k"):
        zs = {t0: s[f"c1_tt_t{t0:.1f}_{n}diff_all"] / s[f"c1_tt_t{t0:.1f}_{n}diff_all_err"] for t0 in T0_GRID
              if f"c1_tt_t{t0:.1f}_{n}diff_all" in s}
        best = max(zs, key=lambda t: abs(zs[t]))
        s[f"c1_tt_{n}diff_best_t0"], s[f"c1_tt_{n}diff_best_absz"] = best, abs(zs[best])
    return s


def main():
    sample = pd.read_csv(ROOT / "data/raw/c1_rrl_pilot_sample.csv", dtype={"source_id": "int64"})
    df = pd.DataFrame([one_star(m) for m in sample.itertuples()])
    s = summarise(df)
    df.to_csv(ROOT / "data/derived/c1_time_tests_fits.csv", index=False)
    (ROOT / "results/c1_time_tests.json").write_text(json.dumps(s, indent=2))
    return df, s


if __name__ == "__main__":
    main()
