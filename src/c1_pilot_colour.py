"""c1_pilot_colour.py: the pilot's chromatic term g refitted with model colours, with the flux terms k and b reported for
every colour, plus the colour-noise and nu_eff diagnostics (STATE 2026-12-16 next step 1b; revised for review 003 round 1;
method development on pilot data after the pilot decision; it changes no number in results/c1_pilot.json).

Colours (epoch BP-RP with the BP/RP cosmic-flag cut of epoch_flags.colour_ok, review 003 finding 1):
  "epoch": epoch BP-RP; "m2", "m3", "m5": Fourier colour curve vs phase of order 2, 3, 5; "G2": quadratic colour-vs-G
  relation (c1_colour.add_g_colour). All model fits use the robust start of c1_colour._wls.
Per star and colour, M_all (b + k + g): g, k, b (Wald, 2 dof), corr(k, g). For G2 also (review 003 findings 2 and 4):
  M_g (g only), M_k (k only), M_win (M_all + window-class AL offsets), g per era (DR3 data span vs after, ERA_SPLIT_DAY)
  and g per window class (g_class) in M_all + offsets.
Stacks per band: inverse-variance mean (with chi2/dof), unweighted mean and median (review 003 finding 5).
Subsets for G2 (finding 3): Galactic latitude |b_gal| >= 30 deg vs < 15 deg; mean bp_rp below/above the median.
Diagnostics: G light-curve residual about an order-6 Fourier fit (phasing), median epoch colour error, extra scatter s
about the order-3 and G2 curves, predicted attenuation lambda = var(model colour) / var(epoch colour).
nu_eff check (450 pilot candidates, catalogue bp_rp vs DR4 nu_eff_used_in_astrometry; finding 3): global OLS slopes
(DR4 and Lindegren et al. 2021), local OLS slopes for 0.55 <= bp_rp < 0.85, the analytic Lindegren derivative at 0.7,
median offset and scatter. (Earlier key names *_slope_at_0p7 were global OLS slopes; renamed.)
Review 003 round 2 (v3), all with the G2 colour: "G2eraW" = M_win with g AND k per era, and the per-star era
differences of g and k with their covariance ("G2eraW_gdiff", "_kdiff"); "G2wck" = M_win with g and k per window class;
"G2tb" = M_win with g and k in five equal mission time bins (TBIN_EDGES_YR); "G2b6" = M_all with colours that have
BP/RP flag bit 6 also dropped (sensitivity; the rule stays 0x80 only); "G2mask" = M_all on the transits that have an
epoch colour (the epoch fit's mask); (eps, tau) of the epoch and G2 fits; stacks over PHASE_OK stars only.
Outputs: data/derived/c1_pilot_colour_fits.csv, results/c1_pilot_colour.json.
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
import epoch_flags  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
EST = ("epoch", "m2", "m3", "m5", "G2")
PHASE_OK = 0.1       # rms(G - Fourier6) / peak_to_peak_g below this = phasing fine (diagnostic only, no cut)
ERA_SPLIT_DAY = (2017.4041 - 2010.0) * 365.25   # end of the Gaia DR3 data span (2017-05-28) in g_obs_time days
# review 003 round 2: five mission time bins of equal length (years; not aligned with decontaminations, whose dates are
# not in the repo), for g and k per bin
TBIN_EDGES_YR = (2014.5, 2015.62, 2016.74, 2017.86, 2018.98, 2020.1)
TBIN_EDGES = tuple((y - 2010.0) * 365.25 for y in TBIN_EDGES_YR)
V3_PREFIXES = ("G2eraW_", "G2wck_", "G2tb_", "G2b6_", "G2mask_")
NGP_RA, NGP_DEC = np.deg2rad(192.85948), np.deg2rad(27.12825)


def gal_lat(ra, dec):
    ra, dec = np.deg2rad(ra), np.deg2rad(dec)
    return np.rad2deg(np.arcsin(np.sin(dec) * np.sin(NGP_DEC) + np.cos(dec) * np.cos(NGP_DEC) * np.cos(ra - NGP_RA)))


def _par(f, n):
    i = f["names"].index(n)
    return float(f["est"][i]), float(np.sqrt(f["cov"][i, i]))


def _terms(f, prefix, r):
    for n in ("g", "k"):
        if n in f["names"]:
            r[f"{prefix}_{n}"], r[f"{prefix}_{n}_se"] = _par(f, n)
    if "bE" in f["names"]:
        r[f"{prefix}_wald_b"] = c1_fit.wald(f["est"], f["cov"], f["names"], ["bE", "bN"])
    if "g" in f["names"] and "k" in f["names"]:
        i, j = f["names"].index("k"), f["names"].index("g")
        r[f"{prefix}_corr_kg"] = float(f["cov"][i, j] / np.sqrt(f["cov"][i, i] * f["cov"][j, j]))


def one_star(meta):
    tr, ph = c1_pilot.load_star(meta.source_id)
    d, flux, nu_used, eps = c1_fit.prepare(tr, ph)
    period = meta.pf if np.isfinite(meta.pf) else meta.p1_o
    r = {"source_id": meta.source_id, "band": meta.band, "G": meta.int_average_g, "amp_g": meta.peak_to_peak_g,
         "period_d": period, "bp_rp": meta.bp_rp, "b_gal": float(gal_lat(meta.ra, meta.dec))}
    gm = pd.to_numeric(ph.loc[flux.index, "g_mag"], errors="coerce")
    gt = pd.to_numeric(ph.loc[flux.index, "g_obs_time"], errors="coerce")
    ok = gm.notna() & gt.notna()
    A = c1_colour.design(np.mod(gt[ok].to_numpy() / period, 1.0), 6)
    rG = gm[ok].to_numpy() - A @ np.linalg.lstsq(A, gm[ok].to_numpy(), rcond=None)[0]
    r["rmsG_fourier6_over_amp"] = float(np.std(rG) / meta.peak_to_peak_g)
    r["n_colour_flagged"] = int((pd.to_numeric(ph.loc[flux.index, "bp_mag"], errors="coerce").notna()
                                 & ~c1_colour.epoch_flags.colour_ok(ph.loc[flux.index])).sum())
    terms = ("b", "k", "g")
    fe0 = c1_fit.fit_model(d, flux, nu_used, eps, terms)
    _terms(fe0, "epoch", r)
    for order in (2, 3, 5):
        dm, cf = c1_colour.add_model_colour(d, ph, period, order=order, transits=flux.index)
        _terms(c1_fit.fit_model(dm, flux, nu_used, eps, terms, colour_col="C_model"), f"m{order}", r)
        if order == c1_colour.ORDER:
            r.update({"sC_median": cf["median_sC"], "s_extra": cf["s"], "rms_C_resid": cf["rms"],
                      "chi2dof_noise_only": cf["chi2dof_noise_only"], "n_colour": cf["n"],
                      "n_colour_clipped": cf["n_clipped"]})
            tC = dm.groupby("transit_id")[["C", "C_model"]].first()
            both = tC.dropna()
            r.update({"sd_C_epoch": float(both.C.std()), "sd_C_model": float(both.C_model.std()),
                      "lambda_pred": float(both.C_model.var() / both.C.var()),
                      "n_transits_all": int(len(tC)), "n_transits_epoch_colour": int(tC.C.notna().sum())})
    dg, fg = c1_colour.add_g_colour(d, ph, transits=flux.index)
    r["s_extra_G2"], r["n_colour_G2"] = fg["s"], fg["n"]
    fg0 = c1_fit.fit_model(dg, flux, nu_used, eps, terms, colour_col="C_G")
    _terms(fg0, "G2", r)
    _terms(c1_fit.fit_model(dg, flux, nu_used, eps, ("g",), colour_col="C_G"), "G2Mg", r)
    _terms(c1_fit.fit_model(dg, flux, nu_used, eps, ("k",), colour_col="C_G"), "G2Mk", r)
    fw = c1_fit.fit_model(dg, flux, nu_used, eps, terms, window=True, colour_col="C_G")
    _terms(fw, "G2win", r)
    r["G2win_n_offsets"] = len(fw["win_cols"])
    dg["era"] = np.where(dg["t_obs"] < ERA_SPLIT_DAY, "DR3", "post")
    fe = c1_fit.fit_model(dg, flux, nu_used, eps, terms, colour_col="C_G", g_groups="era")
    for v in fe["g_vals"]:
        r[f"G2era_g_{v}"], r[f"G2era_g_{v}_se"] = _par(fe, f"g@{v}")
    fc = c1_fit.fit_model(dg, flux, nu_used, eps, terms, window=True, colour_col="C_G", g_groups="g_class")
    for v in fc["g_vals"]:
        r[f"G2wc_g_{v}"], r[f"G2wc_g_{v}_se"] = _par(fc, f"g@{v}")
    # ---- review 003 round 2 (v3) ----
    fa = c1_fit.fit_model(dg, flux, nu_used, eps, terms, window=True, colour_col="C_G", g_groups="era", k_split=True)
    _split(fa, "G2eraW", r, with_k=True)
    if all(f"g@{v}" in fa["names"] for v in ("DR3", "post")):
        for n in ("g", "k"):
            i, j = fa["names"].index(f"{n}@DR3"), fa["names"].index(f"{n}@post")
            r[f"G2eraW_{n}diff"] = float(fa["est"][i] - fa["est"][j])
            r[f"G2eraW_{n}diff_se"] = float(np.sqrt(fa["cov"][i, i] + fa["cov"][j, j] - 2 * fa["cov"][i, j]))
            r[f"G2eraW_cov_{n}"] = float(fa["cov"][i, j])            # review 003 r3: per-star de-attenuated dg
    fk = c1_fit.fit_model(dg, flux, nu_used, eps, terms, window=True, colour_col="C_G", g_groups="g_class", k_split=True)
    _split(fk, "G2wck", r, with_k=True)
    dg["tbin"] = np.digitize(dg["t_obs"].to_numpy(), TBIN_EDGES)       # 1..5 inside the mission span
    ft = c1_fit.fit_model(dg, flux, nu_used, eps, terms, window=True, colour_col="C_G", g_groups="tbin", k_split=True)
    _split(ft, "G2tb", r, with_k=True)
    d6, flux6, nu6, eps6 = c1_fit.prepare(tr, ph, extra_colour_bits=epoch_flags.XP_BIT6)
    d6g, _ = c1_colour.add_g_colour(d6, ph, transits=flux6.index, extra_bits=epoch_flags.XP_BIT6)
    _terms(c1_fit.fit_model(d6g, flux6, nu6, eps6, terms, colour_col="C_G"), "G2b6", r)
    dm = dg[np.isfinite(dg["C"])].reset_index(drop=True)              # same transits as the epoch-colour fit
    fm = c1_fit.fit_model(dm, flux, nu_used, eps, terms, colour_col="C_G")
    _terms(fm, "G2mask", r)
    r["eps_epoch"], r["tau_epoch"] = fe0["eps"], fe0["tau"]
    r["eps_G2"], r["tau_G2"] = fg0["eps"], fg0["tau"]
    return r


def _split(f, prefix, r, with_k=False):
    for v in f["g_vals"]:
        r[f"{prefix}_g_{v}"], r[f"{prefix}_g_{v}_se"] = _par(f, f"g@{v}")
        if with_k:
            r[f"{prefix}_k_{v}"], r[f"{prefix}_k_{v}_se"] = _par(f, f"k@{v}")


def _stack(df, col):
    df = df[np.isfinite(df[col]) & np.isfinite(df[col + "_se"])]
    w = 1 / df[col + "_se"] ** 2
    g = float((w * df[col]).sum() / w.sum())
    return {"": g, "_err": float(1 / np.sqrt(w.sum())),
            "_chi2dof": float((((df[col] - g) ** 2) * w).sum() / max(len(df) - 1, 1)),
            "_unw": float(df[col].mean()), "_unw_err": float(df[col].std(ddof=1) / np.sqrt(len(df))),
            "_median": float(df[col].median()), "_n": int(len(df))}


def nu_check(candidates="data/raw/c1_rrl_candidates.csv"):
    c = pd.read_csv(ROOT / candidates).dropna(subset=["nu_eff_used_in_astrometry", "bp_rp"])
    x, y, yl = c.bp_rp.to_numpy(), c.nu_eff_used_in_astrometry.to_numpy(), c1_fit.nu_from_colour(c.bp_rp)

    def ols(m):
        A = np.column_stack([np.ones(m.sum()), x[m] - 0.7])
        return np.linalg.lstsq(A, y[m], rcond=None)[0][1], np.linalg.lstsq(A, yl[m], rcond=None)[0][1]
    g_dr4, g_lin = ols(np.ones(len(x), bool))
    loc = (x >= 0.55) & (x < 0.85)
    l_dr4, l_lin = ols(loc)
    deriv = -(1.61 / np.pi) * 0.531 / (1 + (0.531 * 0.7) ** 2)
    off = y - yl
    return {"c1_nu_n": int(len(c)), "c1_nu_dr4_minus_lindegren_median": float(np.median(off)),
            "c1_nu_dr4_minus_lindegren_sd": float(np.std(off, ddof=1)),
            "c1_nu_dr4_ols_slope_global": float(g_dr4), "c1_nu_lindegren_ols_slope_global": float(g_lin),
            "c1_nu_slope_ratio_global": float(g_dr4 / g_lin),
            "c1_nu_n_local": int(loc.sum()), "c1_nu_dr4_ols_slope_local": float(l_dr4),
            "c1_nu_lindegren_ols_slope_local": float(l_lin), "c1_nu_slope_ratio_local": float(l_dr4 / l_lin),
            "c1_nu_lindegren_derivative_at_0p7": float(deriv)}


def summarise(df):
    s = {"c1_pc_n_stars": int(len(df)), "c1_pc_n_phase_ok": int((df.rmsG_fourier6_over_amp < PHASE_OK).sum()),
         "c1_pc_n_colour_flagged_total": int(df.n_colour_flagged.sum())}
    cols = [f"{e}_{n}" for e in EST for n in ("g", "k")] + ["G2Mg_g", "G2Mk_k", "G2win_g", "G2win_k",
                                                              "G2era_g_DR3", "G2era_g_post"] + \
        [c[:-3] for c in df.columns if c.startswith("G2wc_g_") and c.endswith("_se")] + \
        [c[:-3] for c in df.columns if c.startswith(V3_PREFIXES) and c.endswith("_se")]
    for b, sb in [("all", df)] + list(df.groupby("band")):
        for col in cols:
            if col in sb and sb[col].notna().sum() > 1:
                for k, v in _stack(sb, col).items():
                    s[f"c1_pc_{col}_{b}{k}"] = v
        for e in EST:
            s[f"c1_pc_{e}_wald_b_mean_{b}"] = float(sb[f"{e}_wald_b"].mean())     # E = 2 under no signal
            s[f"c1_pc_{e}_corr_kg_median_{b}"] = float(sb[f"{e}_corr_kg"].median())
        if b != "all":
            for col in ("sC_median", "s_extra", "s_extra_G2", "chi2dof_noise_only", "sd_C_epoch", "sd_C_model",
                        "lambda_pred", "n_transits_all", "n_transits_epoch_colour"):
                s[f"c1_pc_{col}_median_{b}"] = float(sb[col].median())
    for name, m in (("hilat", df.b_gal.abs() >= 30), ("lowlat", df.b_gal.abs() < 15),
                    ("blue", df.bp_rp < df.bp_rp.median()), ("red", df.bp_rp >= df.bp_rp.median())):
        for k, v in _stack(df[m], "G2_g").items():
            s[f"c1_pc_G2_g_{name}{k}"] = v
    po = df.rmsG_fourier6_over_amp < PHASE_OK
    for b, sb in [("all", df[po])] + list(df[po].groupby("band")):
        for col in ("G2_g", "G2_k", "G2win_g", "G2win_k"):
            for k, v in _stack(sb, col).items():
                s[f"c1_pc_{col}_phaseok_{b}{k}"] = v
    s["c1_pc_eps_G2_minus_epoch_median"] = float((df.eps_G2 - df.eps_epoch).median())
    s["c1_pc_tau_G2_minus_epoch_median"] = float((df.tau_G2 - df.tau_epoch).median())
    s.update(nu_check())
    return s


def main():
    sample = pd.read_csv(ROOT / "data/raw/c1_rrl_pilot_sample.csv", dtype={"source_id": "int64"})
    df = pd.DataFrame([one_star(m) for m in sample.itertuples()])
    s = summarise(df)
    df.to_csv(ROOT / "data/derived/c1_pilot_colour_fits.csv", index=False)
    (ROOT / "results/c1_pilot_colour.json").write_text(json.dumps(s, indent=2))
    return df, s


if __name__ == "__main__":
    main()
