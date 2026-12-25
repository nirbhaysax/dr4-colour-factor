"""c1_synth_star.py: PF8 of notes/c1-postfreeze-checks.md (EXPLORATORY, after the freeze; plan written down before
computing). Does the colour -> nu_eff conversion explain g < 1 and the BP-RP dependence of g?

Per star a synthetic nu_eff(C) relation (src/c1_synth_nu.py: Gaia EDR3 passbands, Castelli & Kurucz ATLAS9 grid on disk,
CCM89 reddening, weight A) along the "cycle" log g track, Teff 5750-8000 K, alpha +0.4, the star's metallicity to the
nearest grid value (-1.5 if missing); nu interpolated in C along Teff, linear beyond the ends. Cases: "L" (Lindegren's
formula; must reproduce the frozen fits), A_V = 0, 0.3, 1.0, 2.0 ("A0", "A0.3", "A1", "A2") and "Acol" (A_V such that
the model colour at 6500 K equals the star's mean BP-RP, clipped to 0-4). For each case the frozen fits are repeated
with c1_fit.nu_from_colour replaced by the star's relation during that star's fits (no file in src/ is changed):
"fov", "gs" (c1_fov_tests.gsplit_fit) and "czcc" (src/c1_postfreeze.czcc_frame). Per star also s_i = cov(C,
nu_case(C)) / cov(C, nu_L(C)) over its transit colours C_G and the fraction of those colours outside the grid's range.
Summary: per case, FoV and band, the per-star de-attenuated inverse-variance stack (frozen injection ratios G2fov /
G2gsplit, PF1 subset ratios for czcc; error x max(sqrt(chi2/dof), injection pull SD, 1), plus the ratios' MC errors),
the contrasts, per-star regressions of raw g on G and BP-RP, the division cross-check (frozen g / s_i), and the PF8
reading. Outputs data/derived/c1_synth_star.csv, results/c1_synth_star.json.
Usage: python src/c1_synth_star.py [fit|summary|all] [--procs 4]
"""
import json
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import c1_fit  # noqa: E402
import c1_fov_tests as ft  # noqa: E402
import c1_postfreeze as pf  # noqa: E402
import c1_synth_nu as sn  # noqa: E402
from c1_pilot_colour import _stack  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
TEFFS = tuple(range(5750, 8001, 250))
METALS = (-2.0, -1.5, -1.0, -0.5)
ALPHA = 0.4
AV_BRACKET = {"A0": 0.0, "A0.3": 0.3, "A1": 1.0, "A2": 2.0}
AV_FINE = tuple(np.round(np.arange(0, 4.001, 0.1), 1))
T_MEAN = 6500
RAW = tuple(AV_BRACKET) + ("Acol",)
ALIGNED = tuple(c + "al" for c in RAW)   # same relation shifted so its mean over the star's transit colours equals
CASES = ("L",) + RAW + ALIGNED           # Lindegren's: only the shape differs (added after the smoke test; see LOG)
NU_L = c1_fit.nu_from_colour
OUT_CSV, OUT_JSON = "data/derived/c1_synth_star.csv", "results/c1_synth_star.json"
BANDS = pf.BANDS


def build_grid():
    lam_pb, S, zp = sn.passbands()
    g = {}
    for meta in METALS:
        spec = {t: sn.spectrum(t, sn.TRACKS["cycle"](t), meta, ALPHA) for t in TEFFS}
        for av in AV_FINE:
            C, nu = [], []
            for t in TEFFS:
                c, n = sn.synth(lam_pb, S, zp, *spec[t], av)
                C.append(c); nu.append(n["A"])
            g[(meta, float(av))] = (np.array(C), np.array(nu))
    return g


def relation(C_nodes, nu_nodes):
    o = np.argsort(C_nodes)
    x, y = C_nodes[o], nu_nodes[o]
    s0, s1 = (y[1] - y[0]) / (x[1] - x[0]), (y[-1] - y[-2]) / (x[-1] - x[-2])

    def f(c):
        c = np.asarray(c, float)
        out = np.interp(c, x, y)
        out = np.where(c < x[0], y[0] + s0 * (c - x[0]), out)
        return np.where(c > x[-1], y[-1] + s1 * (c - x[-1]), out)
    return f, (float(x[0]), float(x[-1]))


def nearest_meta(m):
    return -1.5 if not np.isfinite(m) else float(min(METALS, key=lambda v: abs(v - m)))


def av_from_colour(grid, meta, bp_rp):
    i = TEFFS.index(T_MEAN)
    c = np.array([grid[(meta, float(a))][0][i] for a in AV_FINE])
    return float(np.clip(np.interp(bp_rp, c, np.array(AV_FINE, float)), 0.0, 4.0))


def star_cases(grid, meta_cat, bp_rp):
    meta = nearest_meta(meta_cat)
    out = {"L": (NU_L, (np.nan, np.nan), np.nan)}
    for k, av in AV_BRACKET.items():
        out[k] = (*relation(*grid[(meta, av)]), av)
    avc = av_from_colour(grid, meta, bp_rp)
    out["Acol"] = (*relation(*grid[(meta, round(avc, 1))]), round(avc, 1))
    return out, meta


GRID = None


def one(args):
    meta, _ = args
    row = {"source_id": meta.source_id, "band": meta.band, "phot_g_mean_mag": meta.phot_g_mean_mag, "bp_rp": meta.bp_rp}
    try:
        dg, dfo, flux, nu_used, eps = pf.prep(meta)
    except c1_fit.FitError as e:
        return {**row, "star_skipped": 1, "skip_reason": str(e)}
    cases, mgrid = star_cases(GRID, meta.metallicity, meta.bp_rp)
    row["meta_grid"] = mgrid
    Ct = dg.groupby("transit_id")["C_G"].first().to_numpy()
    Ct = Ct[np.isfinite(Ct)]
    for case in RAW:                    # aligned variants: shape of the synthetic relation, Lindegren's mean level
        fn0, rng, av = cases[case]
        delta = float(np.mean(fn0(Ct) - NU_L(Ct)))
        row[f"{case}_offset"] = delta
        cases[case + "al"] = ((lambda c, f=fn0, d=delta: f(c) - d), rng, av)
    for case, (fn, (cmin, cmax), av) in cases.items():
        p = f"{case}_"
        row[p + "av"] = av
        if np.isfinite(cmin):
            row[p + "frac_out"] = float(((Ct < cmin) | (Ct > cmax)).mean())
        cL, cS = np.cov(Ct, NU_L(Ct))[0, 1], np.cov(Ct, fn(Ct))[0, 1]
        row[p + "s"] = float(cS / cL)
        c1_fit.nu_from_colour = fn
        try:
            fit = lambda dd, **kw: pf._try(lambda: c1_fit.fit_model(dd, flux, nu_used, eps, ft.TERMS, window=True,
                                                                    colour_col="C_G", **kw))
            ft.rec(row, fit(dfo, g_groups="fov", k_split=True), p + "fov", (1, 2), pf.F2)
            ft.rx(row, ft.gsplit_fit(dfo, flux, nu_used, eps), p + "gs", ft.GS_NAMES, ft.GS_PAIRS)
            dz, zc = pf.czcc_frame(dfo, nu_used)
            ft.rec(row, fit(dz, g_groups="fov", k_split=True, extra_cols=zc), p + "czcc", (1, 2), pf.F2)
        finally:
            c1_fit.nu_from_colour = NU_L
    row["star_skipped"] = 0
    return row


def step_fit(procs):
    global GRID
    GRID = build_grid()
    sample = pd.read_csv(ROOT / pf.SAMPLE, dtype={"source_id": "int64"})
    jobs = [(SimpleNamespace(**m._asdict()), i) for i, m in enumerate(sample.itertuples(index=False))]
    df = pd.DataFrame(pf._pool(one, jobs, procs))
    df.to_csv(ROOT / OUT_CSV, index=False)
    # check: the first synthetic test's primary ratio from this grid (Teff 6000-7500, [M/H] -1.5, A_V 0.3, OLS)
    C, nu = GRID[(-1.5, 0.3)]
    m = (np.array(TEFFS) >= 6000) & (np.array(TEFFS) <= 7500)
    chk = sn.ols(C[m], nu[m]) / sn.ols(C[m], sn.nu_lindegren(C[m]))
    (ROOT / "data/derived/c1_synth_star_check.json").write_text(json.dumps({"primary_ratio_regrid": chk}))
    print(f"fit: {len(df)} stars, {int(df.star_skipped.sum())} skipped; primary ratio from this grid {chk:.6f}", flush=True)


def stack_deatt(sb, g, ratio, rmc, pull):
    x = sb[np.isfinite(sb[g]) & np.isfinite(sb[g + "_se"]) & (sb[g + "_se"] > 0)]
    r = x.band.map(ratio)
    y, e = x[g] / r, x[g + "_se"] / r
    w = 1 / e ** 2
    m = float((w * y).sum() / w.sum())
    c2 = float((w * (y - m) ** 2).sum() / max(len(y) - 1, 1))
    infl = max(np.sqrt(max(c2, 0)), pull if np.isfinite(pull) else 1.0, 1.0)
    mc = float(m * rmc / r.mean())
    err = float(np.hypot(np.sqrt(1 / w.sum()) * infl, mc))
    return m, err, int(len(y))


def step_summary():
    df = pd.read_csv(ROOT / OUT_CSV, dtype={"source_id": "int64"})
    df = df[df.star_skipped == 0]
    ij = json.loads((ROOT / "results/c1_injection_fov_full.json").read_text())
    pj = json.loads((ROOT / "results/c1_postfreeze.json").read_text())
    frozen = pd.read_csv(ROOT / pf.FITS, dtype={"source_id": "int64"})
    s = {"c1_ss_n_stars": int(len(df)), "c1_ss_t_mean_for_acol": T_MEAN, "c1_ss_alpha": ALPHA,
         "c1_ss_primary_ratio_regrid": json.loads((ROOT / "data/derived/c1_synth_star_check.json").read_text())[
             "primary_ratio_regrid"]}
    # check: case L reproduces the frozen fits
    mg = df.merge(frozen[["source_id", "fov_g_1", "fov_g_2", "gs_g_t1", "czcc_g_2"]], on="source_id")
    for a, b in (("L_fov_g_1", "fov_g_1"), ("L_fov_g_2", "fov_g_2"), ("L_gs_g_t1", "gs_g_t1"), ("L_czcc_g_2", "czcc_g_2")):
        d = (mg[a] - mg[b]).abs()
        s[f"c1_ss_check_{a}_maxabsdiff"] = float(d.max())
    ratio_src = {"fov": lambda v, b, q: ij[f"c1_injfov_T3_resamp_g1_G2fov_{v}_{b}_{q}"],
                 "gs": lambda v, b, q: ij[f"c1_injfov_T3_resamp_g1_G2gsplit_{v}_{b}_{q}"],
                 "czcc": lambda v, b, q: pj[f"c1_pf_inj_resamp_g1_czcc_g_{v}_{b}_{q}"]}
    groups = {"fov": ("1", "2"), "gs": ("t1", "t2", "w1", "w2"), "czcc": ("1", "2")}
    for case in CASES:
        if f"{case}_s" in df:
            for b in ("all",) + BANDS:
                sb = df if b == "all" else df[df.band == b]
                s[f"c1_ss_{case}_s_{b}_median"] = float(np.nanmedian(sb[f"{case}_s"]))
                if f"{case}_frac_out" in sb:
                    s[f"c1_ss_{case}_frac_out_{b}_mean"] = float(np.nanmean(sb[f"{case}_frac_out"]))
                if case == "Acol":
                    s[f"c1_ss_Acol_av_{b}_median"] = float(np.nanmedian(sb["Acol_av"]))
        for mdl, grs in groups.items():
            for v in grs:
                g = f"{case}_{mdl}_g_{v}"
                if g not in df:
                    continue
                for b in ("all",) + BANDS:
                    sb = df if b == "all" else df[df.band == b]
                    rmap = {bb: ratio_src[mdl](v, bb, "mean") for bb in BANDS}
                    m, e, n = stack_deatt(sb, g, rmap, ratio_src[mdl](v, b, "mc_se"),
                                          ratio_src[mdl](v, b, "pull_sd_centred"))
                    k = f"c1_ss_{case}_{mdl}_{v}_{b}"
                    s[k + "_g"], s[k + "_g_err"], s[k + "_g_z1"], s[k + "_n"] = m, e, (m - 1) / e, n
        # contrasts (per-star de-attenuated, as src/c1_fov.py), band ratios
        for lab, mdl, ga, gb, cc in (("fov", "fov", "1", "2", f"{case}_fov_fov_cov_g"),
                                     ("czcc", "czcc", "1", "2", f"{case}_czcc_fov_cov_g"),
                                     ("gsfovt", "gs", "t1", "t2", f"{case}_gs_fovt_cov_g")):
            A, B = f"{case}_{mdl}_g_{ga}", f"{case}_{mdl}_g_{gb}"
            if A not in df or cc not in df:
                continue
            for b in ("all",) + BANDS:
                sb = df if b == "all" else df[df.band == b]
                ra = sb.band.map(lambda x: ratio_src[mdl](ga, x, "mean"))
                rb = sb.band.map(lambda x: ratio_src[mdl](gb, x, "mean"))
                res = pf.deatt_contrast(sb, A, B, sb[cc], ra, rb, ratio_src[mdl](ga, b, "mc_se"),
                                        ratio_src[mdl](gb, b, "mc_se"), np.nan)
                for kk, vv in res.items():
                    s[f"c1_ss_{case}_{lab}_gdiff_{b}{kk}"] = vv
        # per-star raw g on G and BP-RP (all stars)
        for col in (f"{case}_gs_g_t1", f"{case}_gs_g_t2", f"{case}_fov_g_1", f"{case}_fov_g_2"):
            x = df[np.isfinite(df[col]) & (df[col + "_se"] > 0)]
            Xd = np.column_stack([np.ones(len(x)), x["phot_g_mean_mag"] - 16.0, x["bp_rp"] - 0.7])
            w = 1 / x[col + "_se"].to_numpy() ** 2
            cov = np.linalg.inv(Xd.T @ (Xd * w[:, None]))
            p = cov @ (Xd.T @ (w * x[col].to_numpy()))
            c2 = float((w * (x[col].to_numpy() - Xd @ p) ** 2).sum() / max(len(x) - 3, 1))
            e = np.sqrt(np.diag(cov)) * max(1, np.sqrt(c2))
            for i, nm in enumerate(("const", "G", "bprp")):
                k = f"c1_ss_reg_{col}_{nm}"
                s[k], s[k + "_err"], s[k + "_z"] = float(p[i]), float(e[i]), float(p[i] / e[i])
        # division cross-check: frozen g_t / s_i, calibrated as above
        if case != "L":
            dv = frozen.merge(df[["source_id", f"{case}_s"]], on="source_id")
            for v in ("t1", "t2"):
                dv[f"dv_{v}"], dv[f"dv_{v}_se"] = dv[f"gs_g_{v}"] / dv[f"{case}_s"], dv[f"gs_g_{v}_se"] / dv[f"{case}_s"]
                rmap = {bb: ratio_src["gs"](v, bb, "mean") for bb in BANDS}
                m, e, n = stack_deatt(dv, f"dv_{v}", rmap, ratio_src["gs"](v, "all", "mc_se"),
                                      ratio_src["gs"](v, "all", "pull_sd_centred"))
                s[f"c1_ss_{case}_divcheck_gs_{v}_all_g"], s[f"c1_ss_{case}_divcheck_gs_{v}_all_g_err"] = m, e
    # PF8 reading, separately for the relations as written ("raw") and mean-aligned ("aligned")
    for tag, rc in (("raw", RAW), ("aligned", ALIGNED)):
        below = all(s[f"c1_ss_{c}_gs_{v}_all_g_z1"] <= -3 for c in rc for v in ("t1", "t2"))
        within = all(abs(s[f"c1_ss_{c}_gs_{v}_all_g_z1"]) < 3 for c in rc for v in ("t1", "t2"))
        slope_gone = all(abs(s[f"c1_ss_reg_{c}_gs_g_{v}_bprp_z"]) < 3 for c in rc for v in ("t1", "t2"))
        s[f"c1_ss_reading_{tag}_all_cases_below"], s[f"c1_ss_reading_{tag}_all_cases_within"] = int(below), int(within)
        s[f"c1_ss_reading_{tag}_bprp_slope_gone"] = int(slope_gone)
        s[f"c1_ss_reading_{tag}"] = "MET" if (below and slope_gone) else ("CONVERSION" if within else "UNDECIDED")
    s["c1_ss_reading"] = s["c1_ss_reading_raw"] + " / " + s["c1_ss_reading_aligned"]
    (ROOT / OUT_JSON).write_text(json.dumps(s, indent=2))
    print(f"summary: {len(s)} keys; reading {s['c1_ss_reading']}", flush=True)


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=("fit", "summary", "all"), nargs="?", default="all")
    ap.add_argument("--procs", type=int, default=4)
    a = ap.parse_args()
    if a.step in ("fit", "all"):
        step_fit(a.procs)
    if a.step in ("summary", "all"):
        step_summary()
