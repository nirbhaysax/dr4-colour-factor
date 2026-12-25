"""pc2_injection.py: Positive Control 2 (QUESTION.md v1.1 + amendments 2026-12-15b/c/d): injection-recovery,
error calibration, and kill-test power / false-pass rates with the full null (permutation + red noise).

Real ingredients: each control quasar's DR4 scan geometry, CCD errors and actual AL noise. Simulated: a
blazar-like light curve at its transit times, and a known shift b. Picks (Claude's, before running):
- Light curves: damped random walk in magnitude, tau_DRW = 200 d, sigma = 0.3 mag ("drw"); or "bursty":
  DRW (0.2 mag, 200 d) plus exponential flares (4 per year, amplitude lognormal with median 0.8x the
  quiescent flux and sigma_ln 0.7, rise 15 d, decay 50 d). Every light curve is redrawn until it passes
  the variability cut (Q95/Q5 flux >= 2; >= 3 transits in top and bottom quartile).
  Observed flux = true flux x (1 + 0.01 N(0,1)).
- Injection kinds (30 trials each per source):
    none   : b = 0 (drw)
    rand   : |b| = 0.5 or 1.0 mas at a random PA (drw)
    scan   : |b| = 1.0 mas along the major axis of the source's b covariance (scan-law direction,
             random sign) (drw)  - review 002 r2 minor 3
    bursty : |b| = 1.0 mas at a random PA, bursty light curve, b non-stationary: b(t) = b x (0.74 + 0.52 f),
             f = fraction of the baseline (1.7x from start to end, mean 1)  - review 002 r2 minor 4
    ecl    : |b| = 1.0 mas towards ecliptic north at the source's position (random sign) (drw)
             - review 002 r3 minor 4 (amendment d)
  The fit uses the observed flux; x_true is from the true flux over the transits in the fit.
- Per trial: flare_fit.fit(noise="free") and N_DRAWS red-noise null draws per kind (flare_fit.null_draws:
  drw and sim, null residuals with the fitted signal removed, amendment d).
- Each control quasar is also given the jet PA of its nearest Plavin et al. 2022 source on the sky
  (jet_sky), for the sky-coupled scenarios (amendment d).
- Sample level: error inflation flare_fit.err_scale(G) applied to b's covariance and the null draws.
Trials of one source share its real noise, so uncertainties come from resampling SOURCES.
Single-source criteria (amendment 2026-12-15b point 5): bias |ratio - 1| < 0.05; error spread in [0.9, 1.1].
Sample level: N_SRC distinct sources; flare_fit.kill_test with permutation + red-noise nulls; rule
flare_fit.kill_avoided (alpha_ZV 0.04). Distinct seed per scenario; N_SAMPLES samples each.
"""
import numpy as np
import pandas as pd

import epoch_flags  # noqa: F401  (clean rule lives in flare_fit / pc1_refit)
import flare_fit
import pc1_refit

SEED = 20261215
N_TRIALS = 30
N_DRAWS = 16
KINDS = (("none", 0.0), ("rand", 0.5), ("rand", 1.0), ("scan", 1.0), ("bursty", 1.0), ("ecl", 1.0))
ECL_POLE_RA, ECL_POLE_DEC = 270.0, 66.560708889       # north ecliptic pole (J2000)


def pa_towards(ra, dec, ra_p, dec_p):
    """Position angle (deg, E of N) at (ra, dec) of the great circle towards (ra_p, dec_p)."""
    a, d, ap, dp = map(np.deg2rad, (ra, dec, ra_p, dec_p))
    return float(np.degrees(np.arctan2(np.sin(ap - a) * np.cos(dp),
                                       np.cos(d) * np.sin(dp) - np.sin(d) * np.cos(dp) * np.cos(ap - a))) % 360)


def nearest_jet_pa(ra, dec, jets):
    """Jet PA of the nearest source in jets (DataFrame with ra_deg, dec_deg, pa_deg)."""
    def uv(r, d):
        r, d = np.deg2rad(r), np.deg2rad(d)
        return np.stack([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)], -1)
    k = int(np.argmax(uv(jets.ra_deg.to_numpy(), jets.dec_deg.to_numpy()) @ uv(ra, dec)))
    return float(jets.pa_deg.iloc[k])
TAU_DRW_D, SIG_MAG, FLUX_NOISE = 200.0, 0.3, 0.01


def transit_times_days(tr):
    t = [np.nanmean(pc1_refit.parse_array(s)) for s in tr["obs_time_tcb"]]
    return pd.Series(np.array(t) / 86400e9, index=tr["transit_id"].to_numpy())


def _passes_cut(f):
    q5, q25, q75, q95 = np.percentile(f, [5, 25, 75, 95])
    return q95 / q5 >= 2 and (f <= q25).sum() >= 3 and (f >= q75).sum() >= 3


def drw_flux(t_days, rng, sig=SIG_MAG, tau=TAU_DRW_D):
    for _ in range(200):
        f = 10 ** (-0.4 * flare_fit.simulate_drw(t_days.to_numpy(), sig, tau, rng))
        if _passes_cut(f):
            return pd.Series(f, index=t_days.index)
    raise RuntimeError("no light curve passed the variability cut")


def bursty_flux(t_days, rng):
    t = t_days.to_numpy()
    span = t.max() - t.min()
    for _ in range(200):
        base = 10 ** (-0.4 * flare_fit.simulate_drw(t, 0.2, 200.0, rng))
        n_fl = rng.poisson(4 * span / 365.25)
        f = base.copy()
        for t0, amp in zip(rng.uniform(t.min() - 100, t.max(), n_fl), 0.8 * np.exp(rng.normal(0, 0.7, n_fl))):
            dt = t - t0
            f += amp * np.where(dt < 0, np.exp(dt / 15.0), np.exp(-dt / 50.0))
        if _passes_cut(f):
            return pd.Series(f, index=t_days.index)
    raise RuntimeError("no bursty light curve passed the variability cut")


def pa_diff(a, b, axial=False):
    p = 180.0 if axial else 360.0
    d = (np.asarray(a) - np.asarray(b)) % p
    return np.minimum(d, p - d)


def run_source(sid, tr, G, seed, n_trials=N_TRIALS, n_draws=N_DRAWS, ra=None, dec=None, jet_sky=np.nan):
    """All trials for one source. Returns (rows, draws) with draws an array (n_rows, len(flare_fit.NULL_KINDS), n_draws, 5)."""
    rng = np.random.default_rng(seed)
    d0 = pc1_refit.ccd_table(tr)
    eps = float(tr["agis_source_excess_noise"].iloc[0])
    ok = d0["used"] & d0["ccd_ok"] & d0["transit_ok"] & np.isfinite(d0["w"]) & np.isfinite(d0["sigma"]) & np.isfinite(d0["cf"])
    fit_tids = np.unique(d0.loc[ok, "transit_id"])
    tdays = transit_times_days(tr).loc[fit_tids]
    s = np.sin(np.deg2rad(d0["theta_deg"])).to_numpy()
    c = np.cos(np.deg2rad(d0["theta_deg"])).to_numpy()
    frac = pd.Series((tdays - tdays.min()) / (tdays.max() - tdays.min()), index=tdays.index)
    # major axis of this source's b covariance (scan-law direction), from one b = 0 fit
    C0 = flare_fit.fit(d0, eps, drw_flux(tdays, rng))["cov_b"]
    evals, evecs = np.linalg.eigh(C0)
    scan_pa = float(np.degrees(np.arctan2(evecs[0, 1], evecs[1, 1])) % 360)    # (E, N) of the major axis
    ecl_pa = pa_towards(ra, dec, ECL_POLE_RA, ECL_POLE_DEC) if ra is not None else np.nan
    rows, draws = [], []
    for kind, amp in KINDS:
        for k in range(n_trials):
            f_true = bursty_flux(tdays, rng) if kind == "bursty" else drw_flux(tdays, rng)
            f_obs = f_true * (1 + FLUX_NOISE * rng.normal(size=len(f_true)))
            x_true = pd.Series(flare_fit.normalised_inverse_flux(f_true), index=f_true.index)
            if kind == "scan":
                pa = (scan_pa + (180.0 if rng.random() < 0.5 else 0.0)) % 360
            elif kind == "ecl":
                pa = (ecl_pa + (180.0 if rng.random() < 0.5 else 0.0)) % 360
            else:
                pa = rng.uniform(0, 360)
            bE, bN = amp * np.sin(np.deg2rad(pa)), amp * np.cos(np.deg2rad(pa))
            scale = (0.74 + 0.52 * frac) if kind == "bursty" else pd.Series(1.0, index=frac.index)
            xt = (x_true * scale).reindex(d0["transit_id"]).fillna(0.0).to_numpy()
            d = d0.copy()
            d["w"] = d0["w"].to_numpy() + xt * (s * bE + c * bN)
            r = flare_fit.fit(d, eps, f_obs)
            C = r["cov_b"]
            bv = np.array([r["bE"], r["bN"]])
            nd = flare_fit.null_draws(r, n_draws, rng)
            draws.append(np.stack([nd[kd][:n_draws] for kd in flare_fit.NULL_KINDS]))
            rows.append({"source_id": sid, "G": G, "jet_sky": jet_sky, "kind": kind, "amp_true": amp,
                         "pa_true": pa, "trial": k,
                         "bE": r["bE"], "bN": r["bN"], "cEE": C[0, 0], "cEN": C[0, 1], "cNN": C[1, 1],
                         "b_amp": r["b_amp"], "sig_amp": np.sqrt(bv @ C @ bv) / r["b_amp"] if r["b_amp"] > 0 else np.nan,
                         "b_pa": r["b_pa_deg"], "b_wald": r["b_wald"], "eps": r["eps"], "tau": r["tau"],
                         "rchi2": r["rchi2"], "n_transits": r["n_transits"], "n_clipped": r["n_clipped"],
                         "drw_sig": nd["_drw_params"][0], "drw_tau_d": nd["_drw_params"][1]})
    return rows, np.array(draws, dtype=np.float32)


def run_pool(sample_csv, epoch_csv, jets, seed=SEED, processes=2):
    """Pool of injection fits (DataFrame) and their null draws (array n_rows x len(NULL_KINDS) x N_DRAWS x 5).
    jets: Plavin et al. 2022 jet table with positions (ra_deg, dec_deg, pa_deg)."""
    cat = pd.read_csv(sample_csv, dtype={"source_id": "int64"}).set_index("source_id")
    ep = pc1_refit.load_epoch(epoch_csv)
    jobs = []
    for i, (sid, tr) in enumerate(ep.groupby("source_id")):
        ra, dec = float(cat.loc[sid, "ra"]), float(cat.loc[sid, "dec"])
        jobs.append((sid, tr, float(cat.loc[sid, "phot_g_mean_mag"]), seed + 7919 * i, N_TRIALS, N_DRAWS,
                     ra, dec, nearest_jet_pa(ra, dec, jets)))
    if processes > 1:
        import multiprocessing as mp
        with mp.get_context("fork").Pool(processes) as pool:
            res = pool.starmap(run_source, jobs)
    else:
        res = [run_source(*j) for j in jobs]
    rows = [r for rr, _ in res for r in rr]
    draws = np.concatenate([dd for _, dd in res])
    return pd.DataFrame(rows), draws


# ------------------------------------------------------------------ single-source summaries
def _std_z(p):
    zE = (p.bE - p.amp_true * np.sin(np.deg2rad(p.pa_true))) / np.sqrt(p.cEE)
    zN = (p.bN - p.amp_true * np.cos(np.deg2rad(p.pa_true))) / np.sqrt(p.cNN)
    return float(np.std(np.r_[zE, zN], ddof=1))


def _along_ratio(p):
    along = p.bE * np.sin(np.deg2rad(p.pa_true)) + p.bN * np.cos(np.deg2rad(p.pa_true))
    return float(along.mean() / p.amp_true.iloc[0])


def source_bootstrap(pool, fn, n_boot=1000, seed=SEED + 7):
    rng = np.random.default_rng(seed)
    groups = {s: g for s, g in pool.groupby("source_id")}
    ids = np.array(list(groups))
    vals = [fn(pd.concat([groups[s] for s in rng.choice(ids, len(ids))])) for _ in range(n_boot)]
    return [float(np.percentile(vals, 16)), float(np.percentile(vals, 84))]


def single_source_summary(pool):
    out = {}
    for kind, amp in KINDS:
        p = pool[(pool.kind == kind) & (pool.amp_true == amp)]
        e = {"std_z": _std_z(p), "std_z_ci68": source_bootstrap(p, _std_z)}
        if amp > 0:
            snr = amp / np.sqrt(0.5 * (p.cEE + p.cNN))
            e.update({"along_ratio": _along_ratio(p), "along_ratio_ci68": source_bootstrap(p, _along_ratio),
                      "frac_pa_within_20_snr_ge5": float((pa_diff(p.b_pa, p.pa_true)[snr >= 5] < 20).mean())
                      if (snr >= 5).any() else float("nan")})
        else:
            e["frac_wald2_p05"] = float((p.b_wald ** 2 > 5.991).mean())
        out[f"{kind}_{amp}"] = e
    return out


# ------------------------------------------------------------------ sample-level kill tests
SCENARIOS = {  # name: (list of (P, kind, amp) per source, jet orientation, misalignment sd)
    "nosignal": ([(1.0, "none", 0.0)], "random", 0.0),
    "random_0.5mas": ([(1.0, "rand", 0.5)], "random", 0.0),
    "random_1mas": ([(1.0, "rand", 1.0)], "random", 0.0),
    "scanaxis_1mas": ([(1.0, "scan", 1.0)], "random", 0.0),
    "aligned_0.5mas": ([(1.0, "rand", 0.5)], "aligned", 0.0),
    "aligned_1mas": ([(1.0, "rand", 1.0)], "aligned", 0.0),
    "aligned_mixed_mis20": ([(0.2, "none", 0.0), (0.4, "rand", 0.5), (0.4, "rand", 1.0)], "aligned", 20.0),
    "aligned_bursty_1mas": ([(1.0, "bursty", 1.0)], "aligned", 0.0),
    "skyjet_scan_1mas": ([(1.0, "scan", 1.0)], "sky", 0.0),        # amendment d: real sky-coupled jet PAs
    "skyjet_ecl_1mas": ([(1.0, "ecl", 1.0)], "sky", 0.0),
}
FALSE_PASS_SCENARIOS = ("nosignal", "random_0.5mas", "random_1mas", "scanaxis_1mas", "skyjet_scan_1mas",
                        "skyjet_ecl_1mas")
POWER_SCENARIOS = ("aligned_0.5mas", "aligned_mixed_mis20")


def _one_sample(args):
    pool_arr, draws, by, sources, mix, orient, mis, n_src, seed = args
    rng = np.random.default_rng(seed)
    rows, dr = [], []
    probs = [m[0] for m in mix]
    for sid in rng.choice(sources, n_src, replace=False):
        kind, amp = mix[rng.choice(len(mix), p=probs)][1:]
        idx = by[(sid, kind, amp)]
        i = idx[rng.integers(len(idx))]
        bE, bN, cEE, cEN, cNN, pa_true, G, jet_sky = pool_arr[i]
        if orient == "sky":
            jet = jet_sky
        elif amp == 0 or orient == "random":
            jet = rng.uniform(0, 360)
        else:
            jet = pa_true + rng.normal(0, mis) + (180.0 if rng.random() < 0.5 else 0.0)
        f = flare_fit.err_scale(G)
        rows.append((bE, bN, np.array([[cEE, cEN], [cEN, cNN]]) * f * f, jet))
        dr.append({k: flare_fit.apply_err_scale(draws[i, j], f, k) for j, k in enumerate(flare_fit.NULL_KINDS)})
    kt = flare_fit.kill_test(rows, dr, seed=int(rng.integers(1 << 31)), leave_one_out="if_needed")
    kt["kill_avoided"] = flare_fit.kill_avoided(kt)
    return kt


def sample_kill_tests(pool, draws, scenario, n_samples=2000, n_src=30, seed=SEED, processes=2):
    mix, orient, mis = SCENARIOS[scenario]
    k = list(SCENARIOS).index(scenario)
    pool_arr = pool[["bE", "bN", "cEE", "cEN", "cNN", "pa_true", "G", "jet_sky"]].to_numpy()
    by = {key: g.index.to_numpy() for key, g in pool.groupby(["source_id", "kind", "amp_true"])}
    sources = pool.source_id.unique()
    base = np.random.default_rng(seed + 1000003 * (k + 1)).integers(1 << 31, size=n_samples)   # distinct per scenario
    args = [(pool_arr, draws, by, sources, mix, orient, mis, n_src, int(s)) for s in base]
    if processes > 1:
        import multiprocessing as mp
        with mp.get_context("fork").Pool(processes) as p:
            out = p.map(_one_sample, args, chunksize=50)
    else:
        out = [_one_sample(a) for a in args]
    return pd.DataFrame(out).assign(scenario=scenario)
