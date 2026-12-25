"""c1_injection.py: injection test of the C1 chromatic coefficient g (STATE 2026-12-16 next step 1a).

For each pilot star, in its real scan geometry (CCD table of c1_fit.prepare: theta, colour_factor_al, sigma, transits,
clean flux, epoch G), simulate along-scan data
    w_ij = g_true * cf_ij * (nu(C_true,i) - nu_used) * 1e-3 + noise,
noise = N(0, sigma_ij^2 + eps^2) per CCD + N(0, tau^2) per transit, (eps, tau) = the star's own fit (v4: M_win, G2).
Truth colour C_true at every transit:
    "T3": the star's Fourier colour curve of order 3, i.e. all scatter about it is noise;
    "T6": a curve of order 6 (more real structure than the order-3 / order-2 estimators can follow).
Simulated epoch colours, only at transits that have a real epoch colour: C_obs = C_true + e_i,
    "gauss":  e_i ~ N(0, sC_i^2 + s^2), sC_i from the flux errors, s the star's extra scatter about its order-3 curve;
    "resamp": e_i = z * sqrt(sC_i^2 + s^2), z drawn with replacement from the star's own standardised residuals about
              its order-3 curve (keeps heavy tails and outliers; no clipping).
Estimators, all from M_all (b + k + g) as c1_pilot, each refitted to the simulated colours:
    "epoch":  C = C_obs (pilot method);   "model": Fourier order 3;   "model2": Fourier order 2;
    "G2":     quadratic colour-G relation at each transit's real epoch G (c1_colour.add_g_colour).
Scenarios (truth, noise, g_true): T3 gauss 0, T3 gauss 1, T3 resamp 1, T6 gauss 1, T6 resamp 1; N_DRAWS per star each.
Per draw and band: inverse-variance stack of g as in c1_pilot, and the unweighted mean. Ratio = mean stacked g / g_true
(attenuation), with its Monte Carlo SE (SD over draws / sqrt(N_DRAWS)). k is recorded too: with g_true = 1 and no
injected k, a non-zero stacked k is chromatic leakage into k (review 003 finding 2). Pull SD per band (finding 5).
Revised for review 003: colours cleaned (epoch_flags.colour_ok) and model colours fitted from a robust start
(c1_colour), N_DRAWS 10 -> 50, stars run in parallel (one seed per star from SeedSequence(SEED)).
Round 2 of review 003 (v3): two more estimators, both with window-class offsets (the draft rule's primary M_win):
    "G2win": colour vs G, M_win;   "G2era": colour vs G, M_win, g AND k fitted separately for the DR3 era (to
             2017-05-28) and after, with cov(g_DR3, g_post) kept, so per-era attenuation and the era difference are
             calibrated; one more scenario, "TG_resamp_g1": truth = the star's own colour-vs-G relation at each transit's
             G (colour noise resampled from the residuals about it), the case where colour vs G is exact. Pull SD of k
             (true k = 0, centred on the mean leakage) and stacks over PHASE_OK stars only (rmsG_fourier6_over_amp < 0.1,
             from data/derived/c1_pilot_colour_fits.csv) are added. Scenarios and random draws of v2 are unchanged.
Round 3 (v4): (eps, tau) from the primary fit (M_win, colour vs G) instead of the epoch-colour M_all fit; each
curve truth resamples its own residuals (T6 used fit3's); per-star k_DR3 - k_post with covariance recorded and
summarised like dg ("G2era_kdiff"); c1_fit's window/group filter fixed. Draws differ from v3 (new noise levels).
Outputs: data/derived/c1_injection_draws.csv (one row per star, scenario and draw), results/c1_injection.json.
"""
import json
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import c1_colour  # noqa: E402
import c1_fit  # noqa: E402
import c1_pilot  # noqa: E402
from flare_fit import normalised_inverse_flux  # noqa: E402
from c1_pilot_colour import ERA_SPLIT_DAY, PHASE_OK  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
N_DRAWS, SEED, N_PROC = 50, 20261217, 4
TRUTH_ORDER = {"T3": 3, "T6": 6}
SCENARIOS = (("T3", "gauss", 0.0), ("T3", "gauss", 1.0), ("T3", "resamp", 1.0), ("T6", "gauss", 1.0),
             ("T6", "resamp", 1.0), ("TG", "resamp", 1.0))
ESTIMATORS = ("epoch", "model", "model2", "G2", "G2win")
ERAS = ("DR3", "post")
# (label, g column, k column) of everything summarised; the era model gives one g and one k per era
PARAMS = tuple((e, f"g_{e}", f"k_{e}") for e in ESTIMATORS) + \
    tuple((f"G2era_{v}", f"g_G2era_{v}", f"k_G2era_{v}") for v in ERAS)


MIN_FOURIER_DOF = 3      # review 005 finding 1


def _curve(ec, period, order):
    """c1_colour.fit_curve with a FitError when clipping leaves < MIN_FOURIER_DOF degrees of freedom (review 005)."""
    fc = c1_colour.fit_curve(ec.t, ec.C, ec.sC, period, order=order)
    if fc["n"] < 1 + 2 * order + MIN_FOURIER_DOF:
        raise c1_fit.FitError(f"order-{order} colour curve: {fc['n']} colours after clipping")
    return fc


def star_setup(meta, exclude_gated=False):
    tr, ph = c1_pilot.load_star(meta.source_id)
    d, flux, nu_used, eps_agis = c1_fit.prepare(tr, ph, exclude_gated=exclude_gated)
    period = meta.pf if np.isfinite(meta.pf) else meta.p1_o
    dg0, fitg = c1_colour.add_g_colour(d, ph, transits=flux.index)
    if fitg["n"] < 10:                  # 2026-12-17: as c1_fov_tests.MIN_COLOURS (pilot minimum is 22)
        raise c1_fit.FitError(f"only {fitg['n']} usable epoch colours")
    # review 003 r3: (eps, tau) from the primary model (M_win, colour vs G), not the epoch-colour M_all fit
    f0 = c1_fit.fit_model(dg0, flux, nu_used, eps_agis, ("b", "k", "g"), window=True, colour_col="C_G")
    ec = c1_colour.epoch_colour(ph.loc[ph.index.intersection(flux.index)])
    ok = np.isfinite(ec.C) & np.isfinite(ec.sC) & (ec.sC > 0)
    # review 005 finding 1: the Fourier truths need a period and enough colours for 1 + 2*order coefficients plus
    # MIN_FOURIER_DOF degrees of freedom, before and after clipping (pilot minimum 22 usable colours: no pilot change)
    if not np.isfinite(period):
        raise c1_fit.FitError("no period")
    if int(ok.sum()) < 1 + 2 * max(TRUTH_ORDER.values()) + MIN_FOURIER_DOF:
        raise c1_fit.FitError(f"only {int(ok.sum())} usable colours for the order-{max(TRUTH_ORDER.values())} truth")
    fit3 = _curve(ec, period, 3)
    z = ((ec.C - c1_colour.predict(fit3, ec.t)) / np.sqrt(ec.sC ** 2 + fit3["s"] ** 2))[ok].to_numpy()
    truths = {}
    for k, o in TRUTH_ORDER.items():    # review 003 r3: each curve truth carries its own residuals (T6 no longer fit3's)
        fc = _curve(ec, period, o)
        zc = ((ec.C - c1_colour.predict(fc, ec.t)) / np.sqrt(ec.sC ** 2 + fc["s"] ** 2))[ok].to_numpy()
        truths[k] = {"curve": fc, "s": fc["s"], "z": zc}
    tids = np.unique(d.transit_id)
    d["era"] = np.where(d["t_obs"] < ERA_SPLIT_DAY, "DR3", "post")
    G_all = pd.to_numeric(ph["g_mag"], errors="coerce").reindex(ec.index).to_numpy()
    fgt = c1_colour.fit_vs_g(G_all, ec.C.to_numpy(), ec.sC.to_numpy())
    okg = ok & np.isfinite(G_all)
    zg = ((ec.C - c1_colour.predict_vs_g(fgt, G_all)) / np.sqrt(ec.sC ** 2 + fgt["s"] ** 2))[okg].to_numpy()
    truths["TG"] = {"vsG": fgt, "s": fgt["s"], "z": zg}
    st = {"d": d, "flux": flux, "nu_used": nu_used, "eps_agis": eps_agis, "period": period, "eps": f0["eps"],
          "tau": f0["tau"], "ec": ec.reindex(tids), "s": fit3["s"], "z": z, "tids": tids,
          "t_tr": d.groupby("transit_id").t_obs.first().reindex(tids).to_numpy(),
          "G_tr": pd.to_numeric(ph["g_mag"], errors="coerce").reindex(tids).to_numpy(),
          "seg": pd.Series(np.arange(len(tids)), index=tids).reindex(d.transit_id).to_numpy()}
    # review 005 r3: simulate() refits colour vs G on the transits kept for astrometry (after the gate cut) that have a
    # usable colour and G; require as many as the Fourier truths need, so a draw cannot run out of colours
    ect = st["ec"]
    n_has = int((np.isfinite(ect.C) & np.isfinite(ect.sC) & (ect.sC > 0) & np.isfinite(st["G_tr"])).sum())
    if n_has < 1 + 2 * max(TRUTH_ORDER.values()) + MIN_FOURIER_DOF:
        raise c1_fit.FitError(f"only {n_has} astrometric transits with a usable colour")
    return st, truths


def simulate(st, truth, noise_kind, g_true, rng, fourier=True, k_fov=None):
    """One simulated data set (CCD table with w, C, C_G and, if fourier, C_model / C_model2). Random draws in a fixed
    order, so the same rng state gives the same data whatever is fitted afterwards (c1_injection_fov.py uses this).
    k_fov: optional {fov: k} injected flux term per field of view (mas x normalised 1/F; review 004); no extra draws."""
    d, tids, ec = st["d"].copy(), st["tids"], st["ec"]
    if "curve" in truth:
        C_true, s_e, z_pool = c1_colour.predict(truth["curve"], st["t_tr"]), truth["s"], truth["z"]
    else:                                   # TG: truth = colour-vs-G relation at each transit's G
        C_true, s_e, z_pool = c1_colour.predict_vs_g(truth["vsG"], st["G_tr"]), truth["s"], truth["z"]
    sC = ec.sC.to_numpy()
    has = np.isfinite(ec.C.to_numpy()) & np.isfinite(sC) & (sC > 0) & np.isfinite(C_true)
    scale = np.sqrt(np.nan_to_num(sC) ** 2 + s_e ** 2)
    z = rng.normal(size=len(tids)) if noise_kind == "gauss" else rng.choice(z_pool, size=len(tids))
    C_obs = np.where(has, C_true + z * scale, np.nan)
    nu_t = c1_fit.nu_from_colour(C_true[st["seg"]])
    signal = g_true * d.cf.to_numpy() * (nu_t - st["nu_used"]) * 1e-3
    if k_fov:
        xt = pd.Series(normalised_inverse_flux(st["flux"].loc[tids]), index=tids).reindex(d.transit_id).to_numpy()
        signal = signal + xt * d["fov"].map(k_fov).fillna(0.0).to_numpy()
    noise = rng.normal(size=len(d)) * np.sqrt(d.sigma.to_numpy() ** 2 + st["eps"] ** 2) + \
        st["tau"] * rng.normal(size=len(tids))[st["seg"]]
    d["w"] = signal + noise
    d["C"] = C_obs[st["seg"]]
    if fourier:
        for col, order in (("C_model", 3), ("C_model2", 2)):
            fm = c1_colour.fit_curve(st["t_tr"][has], C_obs[has], sC[has], st["period"], order=order)
            d[col] = c1_colour.predict(fm, d.t_obs.to_numpy())
    fg = c1_colour.fit_vs_g(st["G_tr"][has], C_obs[has], sC[has])
    d["C_G"] = c1_colour.predict_vs_g(fg, st["G_tr"])[st["seg"]]
    return d


def one_draw(st, truth, noise_kind, g_true, rng):
    d = simulate(st, truth, noise_kind, g_true, rng)
    out = {}
    for est, col, win in zip(ESTIMATORS, ("C", "C_model", "C_model2", "C_G", "C_G"), (False,) * 4 + (True,)):
        f = c1_fit.fit_model(d, st["flux"], st["nu_used"], st["eps_agis"], ("b", "k", "g"), colour_col=col,
                             window=win)
        for n in ("g", "k"):
            i = f["names"].index(n)
            out[f"{n}_{est}"], out[f"{n}_{est}_se"] = float(f["est"][i]), float(np.sqrt(f["cov"][i, i]))
    f = c1_fit.fit_model(d, st["flux"], st["nu_used"], st["eps_agis"], ("b", "k", "g"), colour_col="C_G",
                         window=True, g_groups="era", k_split=True)
    for n in ("g", "k"):
        for v in ERAS:
            nm = f"{n}@{v}"
            i = f["names"].index(nm) if nm in f["names"] else None
            out[f"{n}_G2era_{v}"] = float(f["est"][i]) if i is not None else np.nan
            out[f"{n}_G2era_{v}_se"] = float(np.sqrt(f["cov"][i, i])) if i is not None else np.nan
    for n in ("g", "k"):
        if all(f"{n}@{v}" in f["names"] for v in ERAS):
            i, j = f["names"].index(f"{n}@DR3"), f["names"].index(f"{n}@post")
            out[f"cov_{n}_G2era"] = float(f["cov"][i, j])
        else:
            out[f"cov_{n}_G2era"] = np.nan
    return out


def _ivs(sd, col):
    sd = sd[np.isfinite(sd[col]) & np.isfinite(sd[col + "_se"])]
    w = 1 / sd[f"{col}_se"] ** 2
    return float((w * sd[col]).sum() / w.sum()), float(1 / np.sqrt(w.sum()))


def _era_diff(sd, n="g"):
    """Per-star n_DR3 - n_post (n = g or k) with var = se1^2 + se2^2 - 2 cov, inverse-variance stacked (one draw)."""
    dd = sd[f"{n}_G2era_DR3"] - sd[f"{n}_G2era_post"]
    v = sd[f"{n}_G2era_DR3_se"] ** 2 + sd[f"{n}_G2era_post_se"] ** 2 - 2 * sd[f"cov_{n}_G2era"]
    m = np.isfinite(dd) & np.isfinite(v) & (v > 0)
    w = 1 / v[m]
    return float((w * dd[m]).sum() / w.sum()), dd[m], np.sqrt(v[m])


def _groups(sub):
    out = [("all", sub)] + list(sub.groupby("band"))
    po = sub[sub.phase_ok]
    out += [("phaseok_all", po)] + [(f"phaseok_{b}", sb) for b, sb in po.groupby("band")]
    return out


def summarise(df):
    s = {"c1_inj_n_stars": int(df.source_id.nunique()), "c1_inj_n_draws": int(df.draw.nunique()),
         "c1_inj_n_stars_phaseok": int(df[df.phase_ok].source_id.nunique())}
    for (truth, noise, gt), sub in df.groupby(["truth", "noise", "g_true"]):
        tag = f"{truth}_{noise}_g{gt:g}"
        for est, gcol, kcol in PARAMS:
            for band, sb in _groups(sub):
                key = f"c1_inj_{tag}_{est}_{band}"
                po = band.startswith("phaseok")
                for par, col in (("g", gcol), ("k", kcol)):
                    if po and par == "k":
                        continue
                    per = np.array([(*_ivs(sd, col), sd[col].mean()) for _, sd in sb.groupby("draw")])
                    kk = key if par == "g" else key + "_k"
                    s[kk + "_mean"] = float(per[:, 0].mean())
                    s[kk + "_sd"] = float(per[:, 0].std(ddof=1))
                    s[kk + "_mc_se"] = float(per[:, 0].std(ddof=1) / np.sqrt(len(per)))
                    if not po:
                        s[kk + "_mean_se"] = float(per[:, 1].mean())
                        s[kk + "_unw_mean"] = float(per[:, 2].mean())
                if po:
                    continue
                pull = (sb[gcol] - gt) / sb[gcol + "_se"]
                # pull about the band's own mean recovery (attenuation removed), so it measures the error scale only
                pull_c = (sb[gcol] - s[key + "_mean"]) / sb[gcol + "_se"]
                s[key + "_pull_sd"] = float(pull.std())
                s[key + "_pull_sd_centred"] = float(pull_c.std())
                # k: true k = 0; centred on the mean leakage (review 003 round 2, finding 1)
                s[key + "_k_pull_sd_centred"] = float(((sb[kcol] - s[key + "_k_mean"]) / sb[kcol + "_se"]).std())
            for (band, sb), n in [(x, n) for x in [("all", sub)] + list(sub.groupby("band")) for n in ("g", "k")]:
                key = f"c1_inj_{tag}_G2era_diff_{band}" if n == "g" else f"c1_inj_{tag}_G2era_kdiff_{band}"
                per = [_era_diff(sd, n) for _, sd in sb.groupby("draw")]
                m = np.array([p[0] for p in per])
                s[key + "_mean"] = float(m.mean())
                s[key + "_sd"] = float(m.std(ddof=1))
                s[key + "_mc_se"] = float(m.std(ddof=1) / np.sqrt(len(m)))
                dd = pd.concat([p[1] for p in per]); se = pd.concat([p[2] for p in per])
                s[key + "_pull_sd_centred"] = float(((dd - s[key + "_mean"]) / se).std())
    return s


def _run_star(args):
    meta, seed, n_draws = args
    rng = np.random.default_rng(seed)
    st, truths = star_setup(meta)
    rows = []
    for truth, noise, gt in SCENARIOS:
        for k in range(n_draws):
            r = one_draw(st, truths[truth], noise, gt, rng)
            rows.append({"source_id": meta.source_id, "band": meta.band, "truth": truth, "noise": noise,
                         "g_true": gt, "draw": k, **r})
    return rows


def main(n_draws=N_DRAWS, stars=None, n_proc=N_PROC):
    sample = pd.read_csv(ROOT / "data/raw/c1_rrl_pilot_sample.csv", dtype={"source_id": "int64"})
    if stars is not None:
        sample = sample.head(stars)
    seeds = np.random.SeedSequence(SEED).spawn(len(sample))
    jobs = [(SimpleNamespace(**m._asdict()), sd, n_draws) for m, sd in zip(sample.itertuples(index=False), seeds)]
    if n_proc > 1:
        import multiprocessing as mp
        with mp.get_context("fork").Pool(n_proc) as pool:
            parts = pool.map(_run_star, jobs, chunksize=1)
    else:
        parts = [_run_star(j) for j in jobs]
    df = pd.DataFrame([r for part in parts for r in part])
    fits = pd.read_csv(ROOT / "data/derived/c1_pilot_colour_fits.csv", dtype={"source_id": "int64"})
    pok = set(fits.loc[fits.rmsG_fourier6_over_amp < PHASE_OK, "source_id"])
    df["phase_ok"] = df.source_id.isin(pok)
    s = summarise(df)
    if stars is None:
        df.to_csv(ROOT / "data/derived/c1_injection_draws.csv", index=False)
        (ROOT / "results/c1_injection.json").write_text(json.dumps(s, indent=2))
    return df, s


if __name__ == "__main__":
    main()
