"""c1_postfreeze.py: EXPLORATORY checks for review 006 round 1, defined in notes/c1-postfreeze-checks.md (written and
committed before any of them was computed). After the freeze: nothing here changes a frozen verdict (T1-T7).

Steps (run from the repo root; each writes its own outputs and is skipped if they exist unless --force):
  real    per star of data/derived/c1_full_analysis_sample.csv (same cleaning, gate cut and colour vs G as
          src/c1_fov_tests.py): "fecz" (g, k per FoV x era plus a chromatic zero-point per FoV x era; PF2), "czcc"
          refitted to keep its per FoV x CCD zero-points z_vc and the mean cf per FoV x CCD (PF1 descriptive), and the
          Kadlec pair statistics of src/c1_fov_pairs.py for Mfov, Mcz and Mczcc (PF3; per-star seeds).
          -> data/derived/c1_postfreeze_real.csv
  inj     injection on the first N_INJ fitted stars per G bin in random_index order (seeded), scenarios T3_resamp_g1
          and T3_gauss_g0 (c1_injection.simulate, no Fourier colours), N_DRAWS_PF draws, models fov, czcc, fcc
          (-> fccm, c1_fov_tests.fcc_means) and fecz (PF1, PF2). -> data/derived/c1_postfreeze_inj_draws.csv
  summary attenuation of each model; de-attenuated contrasts as src/c1_fov.py (PF1, PF2); pair summaries (PF3);
          common k (PF4); magnitude / colour regressions (PF5); T2 with the global nu ratio (PF7).
          -> results/c1_postfreeze.json
  impact  sensitivity variants of the "corrected" size on the sky (PF6), each projected on DR4's 5-parameter model
          and (review 006 r1 MAJOR 2(c)) on the 6-parameter model with the pseudo-colour column (x cf). -> data/derived/c1_postfreeze_impact.csv,
          results/c1_postfreeze_impact.json
  puls    nssrv without its SB1 stars, from the saved per-star fits and injection draws (PF7), through the frozen
          summarise / c1_fov / c1_tests code with suffix _full_nssrv_puls.
Usage: python src/c1_postfreeze.py STEP [--procs 4] [--force]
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
import c1_fov_pairs as fp  # noqa: E402
import c1_fov_tests as ft  # noqa: E402
import c1_injection as inj  # noqa: E402
import c1_pilot  # noqa: E402
import pc1_refit  # noqa: E402
from c1_pilot_colour import ERA_SPLIT_DAY, _stack  # noqa: E402
from flare_fit import _block_gls  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
SAMPLE = "data/derived/c1_full_analysis_sample.csv"
FITS = "data/derived/c1_fov_tests_fits_full.csv"
FE = ("1DR3", "1post", "2DR3", "2post")
FEP = (("era1", "1DR3", "1post"), ("era2", "2DR3", "2post"), ("fovDR3", "1DR3", "2DR3"), ("fovpost", "1post", "2post"))
F2 = (("fov", 1, 2),)
N_INJ, N_DRAWS_PF, SEED_PF = 50, 20, 20261219
OUT = {"real": "data/derived/c1_postfreeze_real.csv", "inj": "data/derived/c1_postfreeze_inj_draws.csv",
       "summary": "results/c1_postfreeze.json", "impact": "results/c1_postfreeze_impact.json",
       "puls": "results/c1_tests_full_nssrv_puls.json"}


def _try(fn):
    try:
        return fn()
    except c1_fit.FitError:
        return None


def prep(meta):
    tr, ph = c1_pilot.load_star(meta.source_id)
    d, flux, nu_used, eps = c1_fit.prepare(tr, ph, exclude_gated=True)
    dg, fitg = c1_colour.add_g_colour(d, ph, transits=flux.index)
    if fitg["n"] < ft.MIN_COLOURS:
        raise c1_fit.FitError(f"only {fitg['n']} usable epoch colours")
    dg["era"] = np.where(dg["t_obs"] < ERA_SPLIT_DAY, "DR3", "post")
    dfo = dg.copy()
    dfo["g_class"] = dfo["fov"] * 10 + dfo["g_class"]
    return dg, dfo, flux, nu_used, eps


def dnu_of(d, nu_used):
    return (c1_fit.nu_from_colour(d["C_G"].to_numpy()) - nu_used) * 1e-3


def czcc_frame(dfo, nu_used):
    """As c1_fov_tests "czcc": chromatic zero-point columns per FoV x AF CCD with >= MIN_WIN_TRANSITS transits."""
    dz = dfo.copy()
    dnu = dnu_of(dz, nu_used)
    zc = []
    for f in (1, 2):
        for c in range(1, 10):
            m = ((dz["fov"] == f) & (dz["ccd"] == c)).to_numpy()
            if dz.loc[m, "transit_id"].nunique() >= c1_fit.MIN_WIN_TRANSITS:
                dz[f"z{f}{c}"] = dnu * m
                zc.append(f"z{f}{c}")
    return dz, tuple(zc)


def fecz_frame(dfo, nu_used):
    """PF2: groups FoV x era as "fe", plus (nu(C_G) - nu_used) 1e-3 x [group] for groups with enough transits."""
    de = dfo.copy()
    de["fe"] = de["fov"].astype(str) + de["era"]
    dnu = dnu_of(de, nu_used)
    n = de.groupby("fe")["transit_id"].nunique()
    cols = []
    for gname in FE:
        if n.get(gname, 0) >= c1_fit.MIN_WIN_TRANSITS:
            de[f"ze{gname}"] = dnu * (de["fe"] == gname).to_numpy()
            cols.append(f"ze{gname}")
    return de, tuple(cols)


def cz_frame(dfo, nu_used):
    dz = dfo.copy()
    dnu = dnu_of(dz, nu_used)
    dz["cz1"], dz["cz2"] = dnu * (dz["fov"] == 1).to_numpy(), dnu * (dz["fov"] == 2).to_numpy()
    return dz, ("cz1", "cz2")


def pair_stats(f, extra, row, tag, rng):
    """c1_fov_pairs.one's statistics for one fitted model, the design extended by its extra columns."""
    A, nd = fp.design(f)
    if extra:
        A = np.column_stack([A] + [nd["d"][c].to_numpy(float) for c in extra])
    p = _block_gls(A, nd["y"], nd["starts"], nd["var"], nd["tau2"])[0]
    a = fp.transit_means(nd["d"], nd["y"] - A @ p, nd["var"])
    i, j = fp.pairs(a, "PF")
    dC = a["C"].to_numpy()[j] - a["C"].to_numpy()[i]
    dcal = a["cal"].to_numpy()[j] - a["cal"].to_numpy()[i]
    seg = np.cumsum(np.r_[0, np.diff(nd["g"]) != 0])
    rs_dC, rs_dcal, rpf = [], [], []
    for _ in range(fp.N_SIM):
        ys = rng.normal(0, np.sqrt(nd["var"])) + np.sqrt(nd["tau2"]) * rng.normal(size=len(nd["starts"]))[seg]
        ps = _block_gls(A, ys, nd["starts"], nd["var"], nd["tau2"])[0]
        rsim = fp.transit_means(nd["d"], ys - A @ ps, nd["var"])["r"].to_numpy()
        hds = (rsim[j] - rsim[i]) / 2
        rs_dC.append(fp.spearman(hds, dC)); rs_dcal.append(fp.spearman(hds, dcal))
        rpf.append(fp.pearson(rsim[i], rsim[j]) if len(i) >= fp.MIN_PAIRS else np.nan)
    r = a["r"].to_numpy()
    hd = (r[j] - r[i]) / 2
    row[f"{tag}_rho_hd_dC"], row[f"{tag}_rho_hd_dcal"] = fp.spearman(hd, dC), fp.spearman(hd, dcal)
    for c, v in (("dC", rs_dC), ("dcal", rs_dcal)):
        v = np.array(v, float)
        row[f"{tag}_rhonull_hd_{c}"] = float(np.nanmean(v)) if np.isfinite(v).any() else np.nan
    row[f"{tag}_r_PF"] = fp.pearson(r[i], r[j]) if len(i) >= fp.MIN_PAIRS else np.nan
    v = np.array(rpf, float)
    row[f"{tag}_rnull_PF"] = float(np.nanmean(v)) if np.isfinite(v).any() else np.nan
    row[f"{tag}_n_pairs_hd"] = int(len(i))


def real_star(args):
    meta, idx = args
    row = {"source_id": meta.source_id, "band": meta.band, "phot_g_mean_mag": meta.phot_g_mean_mag,
           "bp_rp": meta.bp_rp, "random_index": meta.random_index}
    try:
        dg, dfo, flux, nu_used, eps = prep(meta)
    except c1_fit.FitError as e:
        return {**row, "star_skipped": 1, "skip_reason": str(e)}
    fit = lambda dd, **kw: _try(lambda: c1_fit.fit_model(dd, flux, nu_used, eps, ft.TERMS, window=True,
                                                         colour_col="C_G", **kw))
    de, zec = fecz_frame(dfo, nu_used)
    f = fit(de, g_groups="fe", k_split=True, extra_cols=zec)
    row["skip_fecz"] = int(f is None)
    ft.rec(row, f, "fecz", FE, FEP)
    dz, zc = czcc_frame(dfo, nu_used)
    fz = fit(dz, g_groups="fov", k_split=True, extra_cols=zc)
    row["skip_czcc"] = int(fz is None)
    ft.rec(row, fz, "czcc", (1, 2), F2)
    if fz is not None:
        for c in zc:
            i = fz["names"].index(f"x:{c}")
            row[f"czz_{c[1:]}"], row[f"czz_{c[1:]}_se"] = float(fz["est"][i]), float(np.sqrt(fz["cov"][i, i]))
    for fv in (1, 2):
        for c in range(1, 10):
            m = ((dfo["fov"] == fv) & (dfo["ccd"] == c)).to_numpy()
            if m.any():
                row[f"cfm_{fv}{c}"] = float(dfo.loc[m, "cf"].mean())
    rng = np.random.default_rng([SEED_PF, idx])
    dcz, czc = cz_frame(dfo, nu_used)
    for tag, dd, extra in (("Mfov", dfo, ()), ("Mcz", dcz, czc), ("Mczcc", dz, zc)):
        f = fit(dd, g_groups="fov", k_split=True, extra_cols=extra)
        if f is None:
            row[f"skip_{tag}"] = 1
            continue
        row[f"skip_{tag}"] = 0
        try:
            pair_stats(f, extra, row, tag, rng)
        except (np.linalg.LinAlgError, ValueError) as e:
            row[f"skip_{tag}"], row[f"err_{tag}"] = 1, str(e)[:80]
    row["star_skipped"] = 0
    return row


def inj_fits(st, d, out):
    nu_used, flux, eps = st["nu_used"], st["flux"], st["eps_agis"]
    dfo = d.copy()
    dfo["g_class"] = dfo["fov"] * 10 + dfo["g_class"]
    fit = lambda dd, **kw: _try(lambda: c1_fit.fit_model(dd, flux, nu_used, eps, ("b", "k", "g"), colour_col="C_G",
                                                         window=True, **kw))
    ft.rec(out, fit(dfo, g_groups="fov", k_split=True), "fov", (1, 2), F2)
    dz, zc = czcc_frame(dfo, nu_used)
    ft.rec(out, fit(dz, g_groups="fov", k_split=True, extra_cols=zc), "czcc", (1, 2), F2)
    dcc = dfo.copy()
    dcc["fcc"] = dcc["fov"] * 10 + dcc["ccd"]
    ft.fcc_means(out, fit(dcc, g_groups="fcc", k_split=True))
    de, zec = fecz_frame(dfo, nu_used)
    ft.rec(out, fit(de, g_groups="fe", k_split=True, extra_cols=zec), "fecz", FE, FEP)


def inj_star(args):
    meta, seed = args
    rng = np.random.default_rng(seed)
    try:
        st, truths = inj.star_setup(meta, exclude_gated=True)
    except c1_fit.FitError:
        return [{"source_id": meta.source_id, "band": meta.band, "setup_failed": 1}]
    rows = []
    for noise, gt in (("resamp", 1.0), ("gauss", 0.0)):
        for k in range(N_DRAWS_PF):
            row = {"source_id": meta.source_id, "band": meta.band, "noise": noise, "g_true": gt, "draw": k}
            try:
                d = inj.simulate(st, truths["T3"], noise, gt, rng, fourier=False)
            except c1_fit.FitError:
                rows.append({**row, "sim_failed": 1})
                continue
            inj_fits(st, d, row)
            rows.append(row)
    return rows


def _pool(fn, jobs, procs):
    if procs > 1:
        import multiprocessing as mp
        method = "fork" if "fork" in mp.get_all_start_methods() else "spawn"
        with mp.get_context(method).Pool(procs) as pool:
            return pool.map(fn, jobs, chunksize=1)
    return [fn(j) for j in jobs]


def step_real(procs):
    sample = pd.read_csv(ROOT / SAMPLE, dtype={"source_id": "int64"})
    jobs = [(SimpleNamespace(**m._asdict()), i) for i, m in enumerate(sample.itertuples(index=False))]
    df = pd.DataFrame(_pool(real_star, jobs, procs))
    df.to_csv(ROOT / OUT["real"], index=False)
    print(f"real: {len(df)} stars, {int(df.star_skipped.sum())} skipped", flush=True)


def inj_sample():
    fits = pd.read_csv(ROOT / FITS, dtype={"source_id": "int64"})
    ok = set(fits.loc[fits.get("star_skipped", pd.Series(0, index=fits.index)).fillna(0) == 0, "source_id"])
    sample = pd.read_csv(ROOT / SAMPLE, dtype={"source_id": "int64"})
    sample = sample[sample.source_id.isin(ok)].sort_values("random_index")
    return sample.groupby("band", sort=False).head(N_INJ).sort_values(["band", "random_index"]).reset_index(drop=True)


def step_inj(procs):
    sample = inj_sample()
    seeds = np.random.SeedSequence(SEED_PF).spawn(len(sample))
    jobs = [(SimpleNamespace(**m._asdict()), sd) for m, sd in zip(sample.itertuples(index=False), seeds)]
    df = pd.DataFrame([r for part in _pool(inj_star, jobs, procs) for r in part])
    df.to_csv(ROOT / OUT["inj"], index=False)
    print(f"inj: {df.source_id.nunique()} stars, {len(df)} rows", flush=True)


BANDS = ("12-13", "13-14.5", "14.5-16", "16-17", "17-18", "18-19")


def _ivs(sd, col):
    x = sd[[col, col + "_se"]].dropna()
    x = x[x[col + "_se"] > 0]
    w = 1 / x[col + "_se"] ** 2
    return float((w * x[col]).sum() / w.sum()) if len(x) else np.nan


def attenuation(D):
    """Per model column and band: mean over draws of the inverse-variance stacked estimate at g_true = 1 (ratio r),
    its MC error, the centred pull SD; at g_true = 0 the mean (leakage of no signal)."""
    out = {}
    cols = [c[:-3] for c in D.columns if c.endswith("_se") and (c.startswith(("fov_", "czcc_", "fccm_", "fecz_")))]
    for (noise, gt), sub in D.groupby(["noise", "g_true"]):
        tag = f"{noise}_g{gt:g}"
        for b, sb in [("all", sub)] + list(sub.groupby("band")):
            for col in cols:
                per = np.array([_ivs(sd, col) for _, sd in sb.groupby("draw")])
                per = per[np.isfinite(per)]
                if len(per) < 2:
                    continue
                k = f"c1_pf_inj_{tag}_{col}_{b}"
                out[k + "_mean"], out[k + "_sd"] = float(per.mean()), float(per.std(ddof=1))
                out[k + "_mc_se"] = float(per.std(ddof=1) / np.sqrt(len(per)))
                x = sb[[col, col + "_se"]].dropna()
                out[k + "_pull_sd_centred"] = float(((x[col] - per.mean()) / x[col + "_se"]).std())
                out[k + "_n_fail"] = int((~np.isfinite(sb[col])).sum())
    return out


def deatt_contrast(df, ga, gb, cov, ra, rb, rmc_a, rmc_b, pull):
    """c1_fov.py's per-star de-attenuated contrast: ra, rb Series (per star) of ratios."""
    m = np.isfinite(df[ga]) & np.isfinite(df[gb]) & np.isfinite(cov) & np.isfinite(ra) & np.isfinite(rb)
    df, cov, ra, rb = df[m], cov[m], ra[m], rb[m]
    dd = df[ga] / ra - df[gb] / rb
    v = (df[ga + "_se"] / ra) ** 2 + (df[gb + "_se"] / rb) ** 2 - 2 * cov / (ra * rb)
    ok = v > 0
    dd, v = dd[ok], v[ok]
    w = 1 / v
    mean = float((w * dd).sum() / w.sum())
    c2 = float((w * (dd - mean) ** 2).sum() / max(len(dd) - 1, 1))
    infl = float(max(np.sqrt(max(c2, 0.0)), pull if np.isfinite(pull) else 1.0, 1.0))
    ga_raw, gb_raw = _ivs(df, ga), _ivs(df, gb)
    ra0, rb0 = float(ra.mean()), float(rb.mean())
    mc = float(np.hypot(ga_raw * rmc_a / ra0 ** 2, gb_raw * rmc_b / rb0 ** 2))
    err = float(np.hypot(np.sqrt(1 / w.sum()) * infl, mc))
    return {"": mean, "_err": err, "_z": mean / err, "_n": int(len(dd)), "_chi2dof": c2, "_infl": infl}


def step_summary():
    D = pd.read_csv(ROOT / OUT["inj"], dtype={"source_id": "int64"})
    D = D[D.get("setup_failed", pd.Series(0, index=D.index)).fillna(0) == 0]
    if "sim_failed" in D:
        D = D[D["sim_failed"].fillna(0) == 0]
    Rr = pd.read_csv(ROOT / OUT["real"], dtype={"source_id": "int64"})
    Rr = Rr[Rr["star_skipped"].fillna(0) == 0]
    F = pd.read_csv(ROOT / FITS, dtype={"source_id": "int64"})
    F = F[F.get("star_skipped", pd.Series(0, index=F.index)).fillna(0) == 0]
    smp = pd.read_csv(ROOT / SAMPLE, dtype={"source_id": "int64"})[["source_id", "phot_g_mean_mag", "bp_rp"]]
    fv = json.loads((ROOT / "results/c1_fov_full.json").read_text())
    cand = json.loads((ROOT / "results/c1_full_candidates.json").read_text())
    s = {"c1_pf_n_inj_stars": int(D.source_id.nunique()), "c1_pf_n_inj_draws": int(D.draw.nunique()),
         "c1_pf_n_real_stars": int(len(Rr)), "c1_pf_n_real_skipped": int(len(pd.read_csv(ROOT / OUT["real"])) - len(Rr))}
    for t in ("fecz", "czcc", "Mfov", "Mcz", "Mczcc"):
        if f"skip_{t}" in Rr:
            s[f"c1_pf_nskip_{t}"] = int(Rr[f"skip_{t}"].fillna(1).sum())
    s.update(att := attenuation(D))
    A = lambda col, b, q="mean", tag="resamp_g1": att.get(f"c1_pf_inj_{tag}_{col}_{b}_{q}", np.nan)
    # PF1 / PF2: de-attenuated contrasts (band ratios as src/c1_fov.py, and one overall ratio)
    F = F.copy()
    F["fccm_fov_cov_g"] = (F["fccm_g_1_se"] ** 2 + F["fccm_g_2_se"] ** 2 - F["fccm_fov_gdiff_se"] ** 2) / 2
    specs = [("fov", F, "fov_g_1", "fov_g_2", "fov_fov_cov_g", "fov_fov_gdiff"),
             ("czcc", F, "czcc_g_1", "czcc_g_2", "czcc_fov_cov_g", "czcc_fov_gdiff"),
             ("fccm", F, "fccm_g_1", "fccm_g_2", "fccm_fov_cov_g", "fccm_fov_gdiff"),
             ("fecz_era1", Rr, "fecz_g_1DR3", "fecz_g_1post", "fecz_era1_cov_g", "fecz_era1_gdiff"),
             ("fecz_era2", Rr, "fecz_g_2DR3", "fecz_g_2post", "fecz_era2_cov_g", "fecz_era2_gdiff")]
    for lab, T, ga, gb, cc, pcol in specs:
        ia, ib = ga, gb
        for b in ("all",) + BANDS:
            sb = T if b == "all" else T[T.band == b]
            if len(sb) < 5:
                continue
            raw = sb.copy()
            for g in (ga, gb):           # raw stacked g and raw contrast (no attenuation correction)
                for k, v in _stack(raw[np.isfinite(raw[g])], g).items():
                    s[f"c1_pf_{lab}_raw_{g.split('_')[-1]}_{b}{k}"] = v
            for mode in ("bandr", "allr"):
                if mode == "bandr":
                    ra, rb = sb.band.map(lambda x: A(ia, x)), sb.band.map(lambda x: A(ib, x))
                    rmc_a, rmc_b = A(ia, b, "mc_se"), A(ib, b, "mc_se")
                else:
                    ra = pd.Series(A(ia, "all"), index=sb.index); rb = pd.Series(A(ib, "all"), index=sb.index)
                    rmc_a, rmc_b = A(ia, "all", "mc_se"), A(ib, "all", "mc_se")
                pull = A(pcol, b, "pull_sd_centred") if pcol else np.nan
                res = deatt_contrast(sb, ga, gb, sb[cc], ra, rb, rmc_a, rmc_b, pull)
                for k, v in res.items():
                    s[f"c1_pf_{lab}_gdiff_{b}_{mode}{k}"] = v
                for g, r_, mc_ in ((ga, ra, rmc_a), (gb, rb, rmc_b)):
                    # review 006 r2 (minor 1): per-star de-attenuation, then the inverse-variance stack
                    dd_ = pd.DataFrame({"x": sb[g] / r_, "x_se": sb[g + "_se"] / r_})
                    s[f"c1_pf_{lab}_{g.split('_')[-1]}_{b}_{mode}_g"] = _ivs(dd_, "x")
    # PF2: k era contrasts in fecz (raw, minus g x the injection's k contrast leakage at g_true = 1) and T7 rule
    for e in ("era1", "era2"):
        for b in ("all",) + BANDS:
            sb = Rr if b == "all" else Rr[Rr.band == b]
            col = f"fecz_{e}_kdiff"
            x = sb[np.isfinite(sb[col]) & np.isfinite(sb[col + "_se"])]
            if len(x) < 5:
                continue
            st = _stack(x, col)
            leak = A(col, b)
            gref = (s.get(f"c1_pf_fecz_{e}_{'1DR3' if e == 'era1' else '2DR3'}_{b}_bandr_g", np.nan) +
                    s.get(f"c1_pf_fecz_{e}_{'1post' if e == 'era1' else '2post'}_{b}_bandr_g", np.nan)) / 2
            infl = max(np.sqrt(max(st["_chi2dof"], 0)), A(col, b, "pull_sd_centred"), 1.0)
            kc = st[""] - gref * leak
            ke = float(np.hypot(st["_err"] * infl, gref * A(col, b, "mc_se")))
            s[f"c1_pf_fecz_{e}_kdiff_{b}"], s[f"c1_pf_fecz_{e}_kdiff_{b}_err"] = float(kc), ke
            s[f"c1_pf_fecz_{e}_kdiff_{b}_z"] = float(kc / ke)
            s[f"c1_pf_fecz_{e}_kdiff_{b}_raw"], s[f"c1_pf_fecz_{e}_kdiff_{b}_leak"] = st[""], float(leak)
    for b in ("all",) + BANDS:
        zg = [s.get(f"c1_pf_fecz_{e}_gdiff_{b}_bandr_z", np.nan) for e in ("era1", "era2")]
        zk = [s.get(f"c1_pf_fecz_{e}_kdiff_{b}_z", np.nan) for e in ("era1", "era2")]
        both = lambda z: (z[0] >= 3 and z[1] >= 3) or (z[0] <= -3 and z[1] <= -3)
        s[f"c1_pf_t7rule_fecz_g_{b}"], s[f"c1_pf_t7rule_fecz_k_{b}"] = int(both(zg)), int(both(zk))
        s[f"c1_pf_t7rule_fecz_{b}"] = int(both(zg) or both(zk))
    # PF1 descriptive: zero-points per FoV x CCD, mean cf, slope of z on cf (between-CCD response minus g_czcc)
    for b in ("all",) + BANDS:
        sb = Rr if b == "all" else Rr[Rr.band == b]
        for v in (1, 2):
            zz, ze, cm = [], [], []
            for c in range(1, 10):
                col = f"czz_{v}{c}"
                if col not in sb or np.isfinite(sb[col]).sum() < 5:
                    continue
                st = _stack(sb[np.isfinite(sb[col])], col)
                s[f"c1_pf_czz_{v}{c}_{b}"], s[f"c1_pf_czz_{v}{c}_{b}_err"] = st[""], st["_err"] * max(1, np.sqrt(st["_chi2dof"]))
                s[f"c1_pf_cfm_{v}{c}_{b}_median"] = float(np.nanmedian(sb[f"cfm_{v}{c}"]))
                zz.append(st[""]); ze.append(s[f"c1_pf_czz_{v}{c}_{b}_err"]); cm.append(s[f"c1_pf_cfm_{v}{c}_{b}_median"])
            if len(zz) >= 3:
                X = np.column_stack([np.ones(len(cm)), np.array(cm)])      # z and cf in the same units: slope dimensionless
                w = 1 / np.array(ze) ** 2
                cov = np.linalg.inv(X.T @ (X * w[:, None]))
                p = cov @ (X.T @ (w * np.array(zz)))
                c2 = float((w * (np.array(zz) - X @ p) ** 2).sum() / max(len(zz) - 2, 1))
                s[f"c1_pf_zslope_{v}_{b}"] = float(p[1])
                s[f"c1_pf_zslope_{v}_{b}_err"] = float(np.sqrt(cov[1, 1]) * max(1, np.sqrt(c2)))
                s[f"c1_pf_zslope_{v}_{b}_chi2dof"] = c2
    # PF3: pair statistics
    for tag in ("Mfov", "Mcz", "Mczcc"):
        for c in ("dC", "dcal"):
            a, n = f"{tag}_rho_hd_{c}", f"{tag}_rhonull_hd_{c}"
            if a not in Rr:
                continue
            ok = Rr[a].notna() & Rr[n].notna()
            ex = (Rr.loc[ok, a] - Rr.loc[ok, n]).to_numpy()
            k = f"c1_pf_pairs_{tag}_rho_hd_{c}"
            s[k + "_n"], s[k + "_excess_mean"] = int(ok.sum()), float(ex.mean())
            s[k + "_excess_se"] = float(ex.std(ddof=1) / np.sqrt(len(ex)))
            s[k + "_excess_z"] = s[k + "_excess_mean"] / s[k + "_excess_se"]
        ok = Rr[f"{tag}_r_PF"].notna() & Rr[f"{tag}_rnull_PF"].notna()
        ex = (Rr.loc[ok, f"{tag}_r_PF"] - Rr.loc[ok, f"{tag}_rnull_PF"]).to_numpy()
        k = f"c1_pf_pairs_{tag}_PF"
        s[k + "_n"], s[k + "_excess_mean"] = int(ok.sum()), float(ex.mean())
        s[k + "_excess_se"] = float(ex.std(ddof=1) / np.sqrt(len(ex)))
        s[k + "_excess_z"] = s[k + "_excess_mean"] / s[k + "_excess_se"]
    # PF4: common k (mean of the two FoVs; covariance neglected) in "cz" and "fov", de-attenuated values of c1_fov
    for mdl in ("cz", "fov"):
        for b in ("all",) + BANDS:
            k1, k2 = fv.get(f"c1_fov_{mdl}_1_{b}_k"), fv.get(f"c1_fov_{mdl}_2_{b}_k")
            if k1 is None or k2 is None:
                continue
            e = 0.5 * float(np.hypot(fv[f"c1_fov_{mdl}_1_{b}_k_err"], fv[f"c1_fov_{mdl}_2_{b}_k_err"]))
            s[f"c1_pf_kcommon_{mdl}_{b}"], s[f"c1_pf_kcommon_{mdl}_{b}_err"] = (k1 + k2) / 2, e
            s[f"c1_pf_kcommon_{mdl}_{b}_z"] = (k1 + k2) / 2 / e
    # PF5: per-star raw FoV contrast (model fov) on G and bp_rp
    X0 = F.merge(smp, on="source_id", suffixes=("", "_s"))
    X0 = X0[np.isfinite(X0["fov_fov_gdiff"]) & (X0["fov_fov_gdiff_se"] > 0)]
    for lab, m in (("all", np.ones(len(X0), bool)), ("faint", (X0["phot_g_mean_mag"] >= 14.5).to_numpy())):
        x = X0[m]
        Xd = np.column_stack([np.ones(len(x)), x["phot_g_mean_mag"] - 16.0, x["bp_rp_s"] - 0.7])
        w = 1 / x["fov_fov_gdiff_se"].to_numpy() ** 2
        cov = np.linalg.inv(Xd.T @ (Xd * w[:, None]))
        p = cov @ (Xd.T @ (w * x["fov_fov_gdiff"].to_numpy()))
        c2 = float((w * (x["fov_fov_gdiff"].to_numpy() - Xd @ p) ** 2).sum() / max(len(x) - 3, 1))
        e = np.sqrt(np.diag(cov)) * max(1, np.sqrt(c2))
        for i, nm in enumerate(("const", "G", "bprp")):
            s[f"c1_pf_reg_{lab}_{nm}"], s[f"c1_pf_reg_{lab}_{nm}_err"] = float(p[i]), float(e[i])
            s[f"c1_pf_reg_{lab}_{nm}_z"] = float(p[i] / e[i])
        s[f"c1_pf_reg_{lab}_n"], s[f"c1_pf_reg_{lab}_chi2dof"] = int(len(x)), c2
    # review 006 r2 (minor 3): per-star raw g of FoV 2 (and FoV 1) itself on G and BP-RP, where a colour effect
    # common to both FoVs would not cancel
    for gcol in ("fov_g_2", "fov_g_1", "gs_g_t2", "czcc_g_2"):
        Xg = X0[np.isfinite(X0[gcol]) & (X0[gcol + "_se"] > 0)]
        for lab, m in (("all", np.ones(len(Xg), bool)), ("faint", (Xg["phot_g_mean_mag"] >= 14.5).to_numpy())):
            x = Xg[m]
            Xd = np.column_stack([np.ones(len(x)), x["phot_g_mean_mag"] - 16.0, x["bp_rp_s"] - 0.7])
            w = 1 / x[gcol + "_se"].to_numpy() ** 2
            cov = np.linalg.inv(Xd.T @ (Xd * w[:, None]))
            p = cov @ (Xd.T @ (w * x[gcol].to_numpy()))
            c2 = float((w * (x[gcol].to_numpy() - Xd @ p) ** 2).sum() / max(len(x) - 3, 1))
            e = np.sqrt(np.diag(cov)) * max(1, np.sqrt(c2))
            for i, nm in enumerate(("const", "G", "bprp")):
                k = f"c1_pf_reg_{gcol}_{lab}_{nm}"
                s[k], s[k + "_err"], s[k + "_z"] = float(p[i]), float(e[i]), float(p[i] / e[i])
            s[f"c1_pf_reg_{gcol}_{lab}_n"], s[f"c1_pf_reg_{gcol}_{lab}_chi2dof"] = int(len(x)), c2
    cen = {"12-13": 12.5, "13-14.5": 13.75, "14.5-16": 15.25, "16-17": 16.5, "17-18": 17.5, "18-19": 18.5}
    for v in (1, 2):
        y = np.array([fv[f"c1_fov_fov_{v}_{b}_g"] for b in BANDS]); e = np.array([fv[f"c1_fov_fov_{v}_{b}_g_err"] for b in BANDS])
        Xd = np.column_stack([np.ones(6), np.array([cen[b] for b in BANDS]) - 16.0]); w = 1 / e ** 2
        cov = np.linalg.inv(Xd.T @ (Xd * w[:, None])); p = cov @ (Xd.T @ (w * y))
        c2 = float((w * (y - Xd @ p) ** 2).sum() / 4)
        s[f"c1_pf_gtrend_fov{v}_slope_per_mag"] = float(p[1])
        s[f"c1_pf_gtrend_fov{v}_slope_err"] = float(np.sqrt(cov[1, 1]) * max(1, np.sqrt(c2)))
        s[f"c1_pf_gtrend_fov{v}_chi2dof"] = c2
    # PF7: T2 with the global nu-slope ratio
    rg = cand["c1_nu_slope_ratio_global"]
    s["c1_pf_nu_slope_ratio_global"], s["c1_pf_nu_slope_ratio_local"] = rg, cand["c1_nu_slope_ratio_local"]
    for b in ("all",) + BANDS:
        for key in (f"c1_fov_fov_2_{b}", f"c1_fov_gs_t2_{b}", f"c1_fov_fov_1_{b}", f"c1_fov_gs_t1_{b}"):
            g, e = fv[key + "_g"] / rg, fv[key + "_g_err"] / rg
            s[f"c1_pf_globalnu_{key[7:]}_g"], s[f"c1_pf_globalnu_{key[7:]}_g_z1"] = g, (g - 1) / e
    (ROOT / OUT["summary"]).write_text(json.dumps(s, indent=2))
    print(f"summary: {len(s)} keys", flush=True)
    return s


def impact_star(args):
    meta, pops = args
    try:
        dg, dfo, flux, nu_used, eps = prep(meta)
    except c1_fit.FitError as e:
        return {"source_id": meta.source_id, "band": meta.band, "skipped": 1, "skip_reason": str(e)}
    dg = dg[np.isfinite(dg["C_G"])].reset_index(drop=True)
    if dg["transit_id"].nunique() < 6:
        return {"source_id": meta.source_id, "band": meta.band, "skipped": 1, "skip_reason": "fewer than 6 transits"}
    A6 = pc1_refit.design(dg)[:, :6]   # review 006 r1 MAJOR 2(c): also DR4's 6-parameter model (+ pseudo-colour x cf)
    wt = 1.0 / (dg["sigma"].to_numpy() ** 2 + eps ** 2)
    cf, fov, ccd = dg["cf"].to_numpy(), dg["fov"].to_numpy(), dg["ccd"].to_numpy()
    dnu = (c1_fit.nu_from_colour(dg["C_G"].to_numpy()) - nu_used) * 1e-3
    s_ = cf * dnu
    Ce = dg["C"].to_numpy()
    s_ep = np.where(np.isfinite(Ce), cf * (c1_fit.nu_from_colour(np.where(np.isfinite(Ce), Ce, 0.7)) - nu_used) * 1e-3, 0.0)
    gp = lambda key: np.where(fov == 1, pops[key][1], pops[key][2])
    zsig = np.zeros(len(dg))
    for v in (1, 2):
        for c in range(1, 10):
            zsig += pops["z"].get((v, c), 0.0) * dnu * ((fov == v) & (ccd == c))
    sig = {"corr_a": (gp("fov") - 1) * s_, "corr_gt": (gp("gt") - 1) * s_, "corr_czcc": (gp("czcc") - 1) * s_ + zsig,
           "corr_ep": gp("fov") * s_ - s_ep, "dr4_czcc": gp("czcc") * s_ + zsig,
           "corr_ep_czcc": gp("czcc") * s_ + zsig - s_ep}      # review 006 r2 (minor 6)
    r = {"source_id": meta.source_id, "band": meta.band, "skipped": 0}
    sig["dr4_a"] = gp("fov") * s_
    for npar, suf in ((5, ""), (6, "_6p")):
        A = A6[:, :npar]
        Aw = A * np.sqrt(wt)[:, None]
        cov = np.linalg.inv(Aw.T @ Aw)
        for lab, y in sig.items():
            p = cov @ (A.T @ (wt * y))
            res = y - A @ p
            r[f"{lab}{suf}_plx"] = 1e3 * p[2]
            r[f"{lab}{suf}_plx_over_err"] = p[2] / np.sqrt(cov[2, 2])
            r[f"{lab}{suf}_resid_rms"] = 1e3 * float(np.sqrt(np.sum(wt * res ** 2) / np.sum(wt)))
    return r


def step_impact(procs):
    fv = json.loads((ROOT / "results/c1_fov_full.json").read_text())
    pfj = json.loads((ROOT / OUT["summary"]).read_text())
    sample = pd.read_csv(ROOT / SAMPLE, dtype={"source_id": "int64"})

    def pops(b):
        get = lambda k, kall: fv[k] if k in fv and np.isfinite(fv[k]) else fv[kall]
        pget = lambda k, kall: pfj[k] if k in pfj and np.isfinite(pfj[k]) else pfj[kall]
        z = {}
        for v in (1, 2):
            for c in range(1, 10):
                k = f"c1_pf_czz_{v}{c}_{b}"
                z[(v, c)] = pfj[k] if k in pfj else pfj.get(f"c1_pf_czz_{v}{c}_all", 0.0)
        return {"fov": {v: get(f"c1_fov_fov_{v}_{b}_g", f"c1_fov_fov_{v}_all_g") for v in (1, 2)},
                "gt": {v: get(f"c1_fov_gs_t{v}_{b}_g", f"c1_fov_gs_t{v}_all_g") for v in (1, 2)},
                "czcc": {v: pget(f"c1_pf_czcc_{v}_{b}_bandr_g", f"c1_pf_czcc_{v}_all_bandr_g") for v in (1, 2)},
                "z": z}
    P = {b: pops(b) for b in BANDS}
    jobs = [(SimpleNamespace(**m._asdict()), P[m.band]) for m in sample.itertuples(index=False)]
    df = pd.DataFrame(_pool(impact_star, jobs, procs))
    df.to_csv(ROOT / "data/derived/c1_postfreeze_impact.csv", index=False)
    s = {"c1_pfimp_n_stars_skipped": int(df["skipped"].sum())}
    ok = df[df["skipped"] == 0]
    q = [c for c in ok.columns if c.endswith(("_plx", "_plx_over_err", "_resid_rms"))]
    for b in ("all",) + BANDS:
        sub = ok if b == "all" else ok[ok.band == b]
        s[f"c1_pfimp_n_{b}"] = int(len(sub))
        for c in q:
            a = np.abs(sub[c].to_numpy(float))
            s[f"c1_pfimp_{c}_{b}_median"], s[f"c1_pfimp_{c}_{b}_p95"] = float(np.median(a)), float(np.percentile(a, 95))
    (ROOT / OUT["impact"]).write_text(json.dumps(s, indent=2))
    print(f"impact: {len(ok)} stars, {s['c1_pfimp_n_stars_skipped']} skipped", flush=True)


def step_puls():
    import c1_fov
    import c1_injection_fov as ijf
    import c1_tests
    det = pd.read_csv(ROOT / "data/raw/c1_nss_detail.csv", dtype={"source_id": "int64"})
    sb1 = set(det.loc[det.nss_solution_type == "SB1", "source_id"])
    fits = pd.read_csv(ROOT / "data/derived/c1_fov_tests_fits_full_nssrv.csv", dtype={"source_id": "int64"})
    fits = fits[~fits.source_id.isin(sb1)]
    fits.to_csv(ROOT / "data/derived/c1_fov_tests_fits_full_nssrv_puls.csv", index=False)
    ft.EXCLUDE_GATED = True
    (ROOT / "results/c1_fov_tests_full_nssrv_puls.json").write_text(json.dumps(ft.summarise(fits), indent=2))
    dr = pd.read_csv(ROOT / "data/derived/c1_injection_fov_draws_full_nssrv.csv", dtype={"source_id": "int64"})
    dr = dr[~dr.source_id.isin(sb1)]
    dr["kfov"] = dr["kfov"].fillna("")
    ijf.EXCLUDE_GATED = True
    (ROOT / "results/c1_injection_fov_full_nssrv_puls.json").write_text(json.dumps(ijf.summarise(dr), indent=2))
    c1_fov.main("_full_nssrv_puls", "results/c1_full_candidates.json")
    c1_tests.main("_full_nssrv_puls")
    print(f"puls: {fits.source_id.nunique()} stars in fits ({len(sb1 & set(dr.source_id))} SB1 in draws after cut: 0 expected)")


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=("real", "inj", "summary", "impact", "puls"))
    ap.add_argument("--procs", type=int, default=4)
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args()
    if (ROOT / OUT[a.step]).exists() and not a.force:
        print(f"{a.step}: {OUT[a.step]} exists, skipped")
    elif a.step in ("real", "inj", "impact"):
        {"real": step_real, "inj": step_inj, "impact": step_impact}[a.step](a.procs)
    else:
        {"summary": step_summary, "puls": step_puls}[a.step]()
