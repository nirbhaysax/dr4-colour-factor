"""c1_fov_tests.py: tests of the field-of-view (FoV) result asked for by review 004 (pilot data, colour vs G unless
stated; AL offsets per FoV x window class unless stated; g and k fitted per group with k_split).

Per star (data/derived/c1_fov_tests_fits.csv):
  "fov":      g and k per FoV (as c1_time_tests "fovoff") with the per-star covariances cov_g_fov, cov_k_fov, so the
              FoV contrast can be de-attenuated per star (src/c1_fov.py).
  "fe":       [primary model of the draft rule] g and k per FoV x era (1DR3, 1post, 2DR3, 2post); per-star contrasts
              with covariance: era within each FoV (fe_era1, fe_era2) and FoV within each era (fe_fovDR3, fe_fovpost).
  "feo":      the same with AL offsets per FoV x era x window class.
  "ftb":      g and k per FoV x five equal mission time bins (c1_pilot_colour.TBIN_EDGES_YR).
  "ft<t0>":   era split at t0 = 2016.5 ... 2018.6 within each FoV: per-star contrasts (before - after) per FoV.
  "pair":     only transits in a matched pair (a FoV-1 transit followed 1.6-1.95 h later by a FoV-2 transit).
  "pcs":      the ESA pseudo-colour column split per FoV.
  "q25":      AL offsets per FoV x 0.25-mag bin of transit G (any pure function of G per FoV absorbed).
  "m2", "ep": Fourier-2 and epoch colours.
  "dG":       transit G instead of 1/F as the k regressor.
  "cz":       plus a chromatic zero-point term per FoV, (nu(C) - nu_used) x 1e-3 x [FoV = v], without cf.
  "gate":     gated AF observations dropped (draft rule's cut) - pilot sensitivity.
  [review 004 r2]
  "czc":      as "cz" but (nu(C) - nu_used) centred on the star's mean per FoV, plus one common AL offset column
              ("x:one"), so the per-FoV chromatic zero-point uses only the pulsational colour change.
  "fcc":      g and k per FoV x AF CCD (1-9): does the attenuation in FoV 2 follow the CCD-to-CCD variation of cf?
  cf diagnostics per star and FoV (and FoV x window class): mean, SD, median within-transit SD, fraction > 0 of
              cf = -1e3 colour_factor_al, and its correlation with nu(C_G) - nu_used over the observations; stacked
              as medians over stars (c1_ft_cfdiag_<stat>_<band>_median, _n).
  Note: in "cz" the g per FoV is the coefficient of the within-star deviation (cf - <cf>_v)(nu - nu_used) only,
  since cz absorbs <cf>_v (nu - nu_used); "cz" is the mean / deviation split of cf asked for by review 004 r2.
Skips: per model, the number of stars whose fit raised FitError (c1_ft_nskip_<model>_<band>); gated observations
dropped per band (c1_ft_n_gated_dropped_<band>).
Options: --sample CSV (default the pilot), --exclude-gated (gate cut on every fit: the full-sample rule),
--suffix S (outputs c1_fov_tests<S>.json / _fits<S>.csv).
Also per star: peak_to_peak_g, bp_rp, spread of nu(C_G) and of 1/F over the transits (for correlations with k).
Stacks (c1_pilot_colour._stack) -> results/c1_fov_tests.json as c1_ft_<column>_<band><suffix>; plus, within each FoV,
step vs line on the five time-bin stacks, the t0 of the largest |z| of the era contrast, and Spearman rank
correlations of k_1, k_2 and g_1 - g_2 with the per-star quantities.
Run from the repo root:  python src/c1_fov_tests.py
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
from c1_pilot_colour import ERA_SPLIT_DAY, TBIN_EDGES, TBIN_EDGES_YR, _stack  # noqa: E402
from flare_fit import normalised_inverse_flux  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
T0_GRID = tuple(round(2016.5 + 0.1 * i, 1) for i in range(22))
TERMS = ("b", "k", "g")
PAIR_H = (1.6, 1.95)


def day(yr):
    return (yr - 2010.0) * 365.25


def rec(r, f, prefix, groups, pairs=()):
    """g and k per group value, and per-star contrasts (label, a, b) with covariance."""
    if f is None:
        return
    nm = f["names"]
    for v in groups:
        for n in ("g", "k"):
            if f"{n}@{v}" in nm:
                i = nm.index(f"{n}@{v}")
                r[f"{prefix}_{n}_{v}"], r[f"{prefix}_{n}_{v}_se"] = float(f["est"][i]), float(np.sqrt(f["cov"][i, i]))
    for lab, a, b in pairs:
        for n in ("g", "k"):
            if f"{n}@{a}" in nm and f"{n}@{b}" in nm:
                i, j = nm.index(f"{n}@{a}"), nm.index(f"{n}@{b}")
                r[f"{prefix}_{lab}_{n}diff"] = float(f["est"][i] - f["est"][j])
                r[f"{prefix}_{lab}_{n}diff_se"] = float(np.sqrt(f["cov"][i, i] + f["cov"][j, j] - 2 * f["cov"][i, j]))
                r[f"{prefix}_{lab}_cov_{n}"] = float(f["cov"][i, j])


def safe(fn):
    try:
        return fn()
    except c1_fit.FitError:
        return None


GS_NAMES = {"w1": "x:gw1", "w2": "x:gw2", "t1": "x:gt1", "t2": "x:gt2"}
GS_PAIRS = (("fovw", "w1", "w2"), ("fovt", "t1", "t2"), ("wt1", "w1", "t1"), ("wt2", "w2", "t2"))


def gsplit_columns(d, nu_used):
    """review 004 r3: cf_ij dnu_i = (cf_ij - cfbar_vi) dnu_i + (cfbar_vi - <cf>_v) dnu_i + <cf>_v dnu_i, with cfbar_vi the
    mean cf over the CCDs of transit i (FoV v) and <cf>_v the star's mean over its FoV-v observations. Columns gw_v
    (within-transit, CCD-to-CCD), gt_v (transit-to-transit) and cz_v = dnu x [FoV = v] (absorbs <cf>_v dnu); all x 1e-3.
    g_w = g_t = g reproduces model (c) ("cz")."""
    d = d[np.isfinite(d["C_G"])].reset_index(drop=True).copy()
    dnu = (c1_fit.nu_from_colour(d["C_G"].to_numpy()) - nu_used) * 1e-3
    cf = d["cf"].to_numpy()
    cfbar = d.groupby("transit_id")["cf"].transform("mean").to_numpy()
    cfv = d.groupby("fov")["cf"].transform("mean").to_numpy()
    for f in (1, 2):
        m = (d["fov"] == f).to_numpy()
        d[f"gw{f}"] = (cf - cfbar) * dnu * m
        d[f"gt{f}"] = (cfbar - cfv) * dnu * m
        d[f"cz{f}"] = dnu * m
    return d


def gsplit_fit(dfo, flux, nu_used, eps, fl=None):
    d = gsplit_columns(dfo, nu_used)
    return safe(lambda: c1_fit.fit_model(d, flux if fl is None else fl, nu_used, eps, ("b", "k"), window=True,
                                         colour_col="C_G", g_groups="fov", k_split=True,
                                         extra_cols=("gw1", "gw2", "gt1", "gt2", "cz1", "cz2")))


def rx(r, f, prefix, names, pairs):
    """Like rec, for coefficients of extra columns: r[prefix_g_<label>] (+ _se) and per-star contrasts with covariance."""
    r[f"skip_{prefix}"] = int(f is None)
    if f is None:
        return
    nm = f["names"]
    for lab, n in names.items():
        if n not in nm:                 # review 005 r3: a group lost to the cuts leaves its terms out
            continue
        i = nm.index(n)
        r[f"{prefix}_g_{lab}"], r[f"{prefix}_g_{lab}_se"] = float(f["est"][i]), float(np.sqrt(f["cov"][i, i]))
    for lab, a, b in pairs:
        if names[a] not in nm or names[b] not in nm:
            continue
        i, j = nm.index(names[a]), nm.index(names[b])
        r[f"{prefix}_{lab}_gdiff"] = float(f["est"][i] - f["est"][j])
        r[f"{prefix}_{lab}_gdiff_se"] = float(np.sqrt(f["cov"][i, i] + f["cov"][j, j] - 2 * f["cov"][i, j]))
        r[f"{prefix}_{lab}_cov_g"] = float(f["cov"][i, j])
    for v in (1, 2):
        if f"k@{v}" not in nm:
            continue
        i = nm.index(f"k@{v}")
        r[f"{prefix}_k_{v}"], r[f"{prefix}_k_{v}_se"] = float(f["est"][i]), float(np.sqrt(f["cov"][i, i]))


def fcc_means(r, f):
    """review 004 r3: per-star mean of the per-CCD g in each FoV with the fit's full covariance (best linear unbiased
    common value of the nine g@vj: weights C_v^-1 1 / 1' C_v^-1 1), and the FoV difference with its full variance."""
    if f is None:
        return
    nm = f["names"]
    idx = {v: [nm.index(f"g@{v * 10 + c}") for c in range(1, 10) if f"g@{v * 10 + c}" in nm] for v in (1, 2)}
    if not idx[1] or not idx[2]:
        return
    a = np.zeros(len(nm))
    for v, sgn in ((1, 1.0), (2, -1.0)):
        C = f["cov"][np.ix_(idx[v], idx[v])]
        wv = np.linalg.solve(C, np.ones(len(idx[v])))
        wv = wv / wv.sum()
        r[f"fccm_g_{v}"] = float(wv @ f["est"][idx[v]])
        r[f"fccm_g_{v}_se"] = float(np.sqrt(wv @ C @ wv))
        a[idx[v]] = sgn * wv
    r["fccm_fov_gdiff"] = float(a @ f["est"])
    r["fccm_fov_gdiff_se"] = float(np.sqrt(a @ f["cov"] @ a))


MIN_COLOURS = 10                        # usable epoch colours needed for the colour-vs-G model (star skipped below)
MODELS = ("fov", "fe", "feo", "ftb", "pair", "pcs", "q25", "m2", "ep", "dG", "cz", "czc", "fcc", "czcc", "gs", "gate")
CF_STATS = ("mean", "sd", "sdw", "fpos", "corr")
EXCLUDE_GATED = False


def cf_diag(r, d, nu_used):
    """review 004 r2 finding 4: the cf distribution per FoV and per FoV x window class."""
    dnu = c1_fit.nu_from_colour(d["C_G"].to_numpy()) - nu_used
    grp = [(str(f), d["fov"].to_numpy() == f) for f in (1, 2)] + \
          [(f"{f}w{w}", (d["fov"].to_numpy() == f) & (d["g_class"].to_numpy() == w)) for f in (1, 2) for w in (0, 1, 2, 3)]
    for lab, m in grp:
        sub = d[m]
        if sub["transit_id"].nunique() < c1_fit.MIN_WIN_TRANSITS:
            continue
        cf = sub["cf"].to_numpy()
        r[f"cf_mean_{lab}"], r[f"cf_sd_{lab}"] = float(cf.mean()), float(cf.std())
        r[f"cf_sdw_{lab}"] = float(sub.groupby("transit_id")["cf"].std().median())
        r[f"cf_fpos_{lab}"] = float((cf > 0).mean())
        x = dnu[m]
        ok = np.isfinite(x)
        r[f"cf_corr_{lab}"] = float(np.corrcoef(cf[ok], x[ok])[0, 1]) if ok.sum() > 2 and np.std(x[ok]) > 0 else np.nan


def one_star(meta):
    tr, ph = c1_pilot.load_star(meta.source_id)
    d, flux, nu_used, eps = c1_fit.prepare(tr, ph, exclude_gated=EXCLUDE_GATED)
    dg, fitg = c1_colour.add_g_colour(d, ph, transits=flux.index)
    if fitg["n"] < MIN_COLOURS:         # 2026-12-17: degenerate colour model (pilot minimum is 22 colours)
        raise c1_fit.FitError(f"only {fitg['n']} usable epoch colours")
    dg["era"] = np.where(dg["t_obs"] < ERA_SPLIT_DAY, "DR3", "post")
    dfo = dg.copy()
    dfo["g_class"] = dfo["fov"] * 10 + dfo["g_class"]
    fit = lambda dd, fl=flux, **kw: safe(lambda: c1_fit.fit_model(dd, fl, nu_used, eps, TERMS, window=True,
                                                                  colour_col=kw.pop("colour_col", "C_G"), **kw))
    r = {"source_id": meta.source_id, "band": meta.band, "amp": meta.peak_to_peak_g, "bp_rp": meta.bp_rp}
    _rec = globals()["rec"]

    def rec(r_, f, prefix, *a):          # also count skipped fits per model (review 004 r2)
        if prefix in MODELS:
            r_[f"skip_{prefix}"] = int(f is None)
        _rec(r_, f, prefix, *a)
    tids = np.unique(dg.transit_id)
    r["sd_nu_CG"] = float(np.std(c1_fit.nu_from_colour(dg.groupby("transit_id").C_G.first().to_numpy())))
    r["sd_invF"] = float(np.std(1.0 / flux.loc[tids].to_numpy()) / np.mean(1.0 / flux.loc[tids].to_numpy()))
    F2 = (("fov", 1, 2),)
    rec(r, fit(dfo, g_groups="fov", k_split=True), "fov", (1, 2), F2)
    dfe = dfo.copy()
    dfe["fe"] = dfe["fov"].astype(str) + dfe["era"]
    FEP = (("era1", "1DR3", "1post"), ("era2", "2DR3", "2post"), ("fovDR3", "1DR3", "2DR3"), ("fovpost", "1post", "2post"))
    rec(r, fit(dfe, g_groups="fe", k_split=True), "fe", ("1DR3", "1post", "2DR3", "2post"), FEP)
    dfeo = dfe.copy()
    dfeo["g_class"] = dfeo["g_class"] * 10 + (dfeo["era"] == "post")
    rec(r, fit(dfeo, g_groups="fe", k_split=True), "feo", ("1DR3", "1post", "2DR3", "2post"), FEP)
    dtb = dfo.copy()
    dtb["ftb"] = dtb["fov"] * 10 + np.digitize(dtb["t_obs"].to_numpy(), TBIN_EDGES)
    rec(r, fit(dtb, g_groups="ftb", k_split=True), "ftb", [f * 10 + i for f in (1, 2) for i in range(1, 6)])
    for t0 in T0_GRID:
        dt = dfo.copy()
        dt["s"] = dt["fov"].astype(str) + np.where(dt["t_obs"] < day(t0), "a", "b")
        rec(r, fit(dt, g_groups="s", k_split=True), f"ft{t0:.1f}", (), (("f1", "1a", "1b"), ("f2", "2a", "2b")))
    # matched FoV-1 -> FoV-2 pairs
    tt = dg.groupby("transit_id")[["t_obs", "fov"]].first().sort_values("t_obs")
    t, fv, ids = tt.t_obs.to_numpy(), tt.fov.to_numpy(), tt.index.to_numpy()
    dt_h = np.diff(t) * 24
    m = (fv[:-1] == 1) & (fv[1:] == 2) & (dt_h > PAIR_H[0]) & (dt_h < PAIR_H[1])
    keep_ids = set(ids[:-1][m]) | set(ids[1:][m])
    r["n_pairs"] = int(m.sum())
    rec(r, fit(dfo[dfo.transit_id.isin(keep_ids)].reset_index(drop=True), g_groups="fov", k_split=True), "pair", (1, 2), F2)
    rec(r, fit(dfo, g_groups="fov", k_split=True, pc_split=True), "pcs", (1, 2), F2)
    dq = dg.copy()
    Gt = pd.to_numeric(ph["g_mag"], errors="coerce").reindex(dq["transit_id"]).to_numpy()
    dq["g_class"] = dq["fov"] * 1000 + np.floor(Gt * 4)
    dq = dq[np.isfinite(Gt)].reset_index(drop=True)
    rec(r, fit(dq, g_groups="fov", k_split=True), "q25", (1, 2), F2)
    period = meta.pf if np.isfinite(meta.pf) else meta.p1_o
    try:                                # review 005 r3: no period / too few colours skips "m2" only, not the star
        dm = c1_colour.add_model_colour(dfo, ph, period, order=2, transits=flux.index)[0] if np.isfinite(period) else None
    except c1_fit.FitError:
        dm = None
    rec(r, fit(dm, colour_col="C_model", g_groups="fov", k_split=True) if dm is not None else None, "m2", (1, 2), F2)
    rec(r, fit(dfo, colour_col="C", g_groups="fov", k_split=True), "ep", (1, 2), F2)
    Gtr = pd.to_numeric(ph.loc[flux.index, "g_mag"], errors="coerce")
    flux_g = (1.0 / Gtr).where(Gtr > 0).dropna()
    rec(r, fit(dfo[dfo.transit_id.isin(flux_g.index)].reset_index(drop=True), fl=flux_g, g_groups="fov", k_split=True),
        "dG", (1, 2), F2)
    dz = dfo.copy()
    dnu = (c1_fit.nu_from_colour(dz["C_G"].to_numpy()) - nu_used) * 1e-3
    dz["cz1"], dz["cz2"] = dnu * (dz["fov"] == 1), dnu * (dz["fov"] == 2)
    fz = fit(dz, g_groups="fov", k_split=True, extra_cols=("cz1", "cz2"))
    rec(r, fz, "cz", (1, 2), F2)
    if fz is not None:
        for c in ("cz1", "cz2"):
            i = fz["names"].index(f"x:{c}")
            r[f"cz_{c}"], r[f"cz_{c}_se"] = float(fz["est"][i]), float(np.sqrt(fz["cov"][i, i]))
    # review 004 r2: centred chromatic zero-point per FoV, plus a common AL offset
    dc = dfo.copy()
    dn = pd.Series(c1_fit.nu_from_colour(dc["C_G"].to_numpy()) - nu_used)
    dn = dn - dn.groupby(dc["fov"].to_numpy()).transform("mean")
    dc["czc1"] = (dn * (dc["fov"] == 1)).to_numpy() * 1e-3
    dc["czc2"] = (dn * (dc["fov"] == 2)).to_numpy() * 1e-3
    dc["one"] = 1.0
    fc = fit(dc, g_groups="fov", k_split=True, extra_cols=("czc1", "czc2", "one"))
    rec(r, fc, "czc", (1, 2), F2)
    if fc is not None:
        for c in ("czc1", "czc2"):
            i = fc["names"].index(f"x:{c}")
            r[f"czc_{c}"], r[f"czc_{c}_se"] = float(fc["est"][i]), float(np.sqrt(fc["cov"][i, i]))
    # review 004 r2: g and k per FoV x AF CCD
    dcc = dfo.copy()
    dcc["fcc"] = dcc["fov"] * 10 + dcc["ccd"]
    fcc = fit(dcc, g_groups="fcc", k_split=True)
    rec(r, fcc, "fcc", [f * 10 + c for f in (1, 2) for c in range(1, 10)])
    fcc_means(r, fcc)
    # review 004 r3: (a) pooled per-FoV g and k plus a chromatic zero-point per FoV x AF CCD
    dzz = dfo.copy()
    dnu = (c1_fit.nu_from_colour(dzz["C_G"].to_numpy()) - nu_used) * 1e-3
    zc = []
    for f in (1, 2):
        for c in range(1, 10):
            m = ((dzz["fov"] == f) & (dzz["ccd"] == c)).to_numpy()
            if dzz.loc[m, "transit_id"].nunique() >= c1_fit.MIN_WIN_TRANSITS:
                dzz[f"z{f}{c}"] = dnu * m
                zc.append(f"z{f}{c}")
    r["czcc_n_zp"] = len(zc)
    rec(r, fit(dzz, g_groups="fov", k_split=True, extra_cols=tuple(zc)), "czcc", (1, 2), F2)
    # review 004 r3: (b) g split into within-transit (CCD-to-CCD) and transit-to-transit parts, per FoV, with cz
    rx(r, gsplit_fit(dfo, flux, nu_used, eps), "gs", GS_NAMES, GS_PAIRS)
    cf_diag(r, dg, nu_used)
    for f in (1, 2):
        if f"cf_mean_{f}" in r:
            r[f"cf_absmean_{f}"] = abs(r[f"cf_mean_{f}"])
    # review 004 r3: gated observations counted against the ungated table, whatever EXCLUDE_GATED is; the "gate"
    # sensitivity fit only when the main fits keep gated observations (otherwise it would repeat "fov")
    d_all = c1_fit.prepare(tr, ph, exclude_gated=False)[0]
    n_g = int((d_all["gate"].fillna(0) != 0).sum())
    r["n_gated_dropped"] = n_g
    if not EXCLUDE_GATED:
        d6, f6, nu6, e6 = c1_fit.prepare(tr, ph, exclude_gated=True)
        d6g, _ = c1_colour.add_g_colour(d6, ph, transits=f6.index)
        d6g["g_class"] = d6g["fov"] * 10 + d6g["g_class"]
        rec(r, safe(lambda: c1_fit.fit_model(d6g, f6, nu6, e6, TERMS, window=True, colour_col="C_G", g_groups="fov",
                                             k_split=True)), "gate", (1, 2), F2)
    return r


def one_star_safe(meta):
    """review 004 r3: a star whose preparation raises FitError (no 5-parameter solution, nothing left after the gate
    cut) is kept as a row with star_skipped = 1 and counted."""
    try:
        return one_star(meta)
    except c1_fit.FitError:
        return {"source_id": meta.source_id, "band": meta.band, "star_skipped": 1}


def _spearman(x, y):
    m = np.isfinite(x) & np.isfinite(y)
    rx, ry = pd.Series(x[m]).rank().to_numpy(), pd.Series(y[m]).rank().to_numpy()
    return float(np.corrcoef(rx, ry)[0, 1]), int(m.sum())


SPEAR_COLS = ("fov_k_1", "fov_k_2", "fov_fov_gdiff", "fov_fov_kdiff", "fov_g_1", "fov_g_2")
SPEAR_Q = ("amp", "bp_rp", "sd_nu_CG", "sd_invF", "cf_sd_1", "cf_sd_2", "cf_absmean_1", "cf_absmean_2")


def summarise(df):
    sk = df["star_skipped"].fillna(0).astype(int) if "star_skipped" in df else pd.Series(0, index=df.index)
    s0 = {f"c1_ft_n_stars_skipped_{b}": int(sb.sum()) for b, sb in [("all", sk)] + list(sk.groupby(df["band"]))}
    df = df[sk == 0]
    s = {**s0, "c1_ft_n_stars": int(len(df)), "c1_ft_n_gated_dropped": int(df.n_gated_dropped.sum()),
         "c1_ft_n_pairs_median": float(df.n_pairs.median()), "c1_ft_exclude_gated": int(EXCLUDE_GATED)}
    cols = [c[:-3] for c in df.columns if c.endswith("_se")]
    for b, sb in [("all", df)] + list(df.groupby("band")):
        s[f"c1_ft_n_stars_{b}"] = int(len(sb))
        s[f"c1_ft_n_gated_dropped_{b}"] = int(sb.n_gated_dropped.sum())
        for mdl in MODELS:
            if f"skip_{mdl}" in sb:
                s[f"c1_ft_nskip_{mdl}_{b}"] = int(sb[f"skip_{mdl}"].sum())
        for c in [c for c in df.columns if c.startswith("cf_") and c.split("_")[1] in CF_STATS]:
            v = sb[c].to_numpy(float)
            v = v[np.isfinite(v)]
            if len(v):
                s[f"c1_ft_cfdiag_{c[3:]}_{b}_median"], s[f"c1_ft_cfdiag_{c[3:]}_{b}_n"] = float(np.median(v)), int(len(v))
        for col in cols:
            if np.isfinite(sb[col]).sum() > 1:
                for k, v in _stack(sb, col).items():
                    s[f"c1_ft_{col}_{b}{k}"] = v
    cen = np.array([(a + b) / 2 for a, b in zip(TBIN_EDGES_YR[:-1], TBIN_EDGES_YR[1:])])
    for f in (1, 2):
        for n in ("g", "k"):
            keys = [f"c1_ft_ftb_{n}_{f * 10 + i}_all" for i in range(1, 6)]
            ok = [k in s for k in keys]
            x = cen[ok]
            y = np.array([s[k] for k, o in zip(keys, ok) if o])
            e = np.array([s[k + "_err"] * max(1.0, np.sqrt(s[k + "_chi2dof"])) for k, o in zip(keys, ok) if o])
            w = 1 / e ** 2
            m0 = (w * y).sum() / w.sum()
            A = np.column_stack([np.ones_like(x), x - 2017.5])
            p = np.linalg.solve(A.T @ (A * w[:, None]), A.T @ (w * y))
            pre = f"c1_ft_ftb_{n}_fov{f}_"
            s[pre + "chi2_const"] = float((w * (y - m0) ** 2).sum())
            s[pre + "chi2_line"] = float((w * (y - A @ p) ** 2).sum())
            s[pre + "slope_per_yr"] = float(p[1])
            zs = {t0: s[f"c1_ft_ft{t0:.1f}_f{f}_{n}diff_all"] / s[f"c1_ft_ft{t0:.1f}_f{f}_{n}diff_all_err"]
                  for t0 in T0_GRID if f"c1_ft_ft{t0:.1f}_f{f}_{n}diff_all" in s}
            bt = max(zs, key=lambda t: abs(zs[t]))
            s[f"c1_ft_t0scan_fov{f}_{n}_best_t0"], s[f"c1_ft_t0scan_fov{f}_{n}_best_z"] = bt, zs[bt]
    # review 004 r2: per-FoV mean of the nine per-CCD g ("fcc"), errors scaled by max(1, sqrt(chi2/dof)) as for ftb
    wm = {}
    for f in (1, 2):
        pts = [(s[k], s[k + "_err"] * max(1.0, np.sqrt(s[k + "_chi2dof"]))) for k in
               (f"c1_ft_fcc_g_{f * 10 + c}_all" for c in range(1, 10)) if k in s]
        y, e = np.array([p[0] for p in pts]), np.array([p[1] for p in pts])
        w = 1 / e ** 2
        m = float((w * y).sum() / w.sum())
        wm[f] = (m, float(1 / np.sqrt(w.sum())))
        s[f"c1_ft_fcc_g_fov{f}_wmean"], s[f"c1_ft_fcc_g_fov{f}_wmean_err"] = wm[f]
        s[f"c1_ft_fcc_g_fov{f}_chi2_const"], s[f"c1_ft_fcc_g_fov{f}_n"] = float((w * (y - m) ** 2).sum()), int(len(y))
    s["c1_ft_fcc_g_wmean_diff"] = wm[1][0] - wm[2][0]
    s["c1_ft_fcc_g_wmean_diff_err"] = float(np.hypot(wm[1][1], wm[2][1]))
    for col in SPEAR_COLS:
        for q in SPEAR_Q:
            rho, n = _spearman(df[col].to_numpy(float), df[q].to_numpy(float))
            s[f"c1_ft_spearman_{col}_vs_{q}"], s[f"c1_ft_spearman_{col}_vs_{q}_n"] = rho, n
    return s


def main(sample_csv="data/raw/c1_rrl_pilot_sample.csv", exclude_gated=False, suffix="", stars=None,
         summary_only=False):
    global EXCLUDE_GATED
    EXCLUDE_GATED = bool(exclude_gated)
    if summary_only:                    # re-summarise the saved per-star fits without refitting
        df = pd.read_csv(ROOT / f"data/derived/c1_fov_tests_fits{suffix}.csv", dtype={"source_id": "int64"})
        s = summarise(df)
        (ROOT / f"results/c1_fov_tests{suffix}.json").write_text(json.dumps(s, indent=2))
        return df, s
    sample = pd.read_csv(ROOT / sample_csv, dtype={"source_id": "int64"})
    if stars is not None:
        sample = sample.head(stars)
    df = pd.DataFrame([one_star_safe(m) for m in sample.itertuples()])
    s = summarise(df)
    if stars is None:
        df.to_csv(ROOT / f"data/derived/c1_fov_tests_fits{suffix}.csv", index=False)
        (ROOT / f"results/c1_fov_tests{suffix}.json").write_text(json.dumps(s, indent=2))
    return df, s


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", default="data/raw/c1_rrl_pilot_sample.csv")
    ap.add_argument("--exclude-gated", action="store_true")
    ap.add_argument("--suffix", default="")
    ap.add_argument("--summary-only", action="store_true")
    a = ap.parse_args()
    main(a.sample, a.exclude_gated, a.suffix, summary_only=a.summary_only)
