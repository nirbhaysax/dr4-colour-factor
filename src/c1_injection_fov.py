"""c1_injection_fov.py: attenuation and leakage of g and k fitted per field of view (review 003 closing step).

Same simulation as src/c1_injection.py (c1_injection.simulate: real scan geometry, colour noise, g_true x chromatic
shift, no k; same star seeds), with fewer scenarios and two fits per draw, colour vs G throughout:
    "G2win": M_win (one g, one k; reproduces c1_injection's first scenario exactly, a check);
    "G2fov": g and k per field of view (1 preceding, 2 following) with an AL offset per FoV x window class, as
             "fovoff" in src/c1_time_tests.py; per-star covariances of g and k between the FoVs are kept.
    "G2fovera": [review 004] g and k per FoV x era (4 groups: preceding/following x DR3 span/after), AL offsets per
             FoV x window class; covariances kept for the era contrast within each FoV and the FoV contrast within
             each era (the draft rule's primary model).
    "G2fovcz": [review 004 r2] "G2fov" plus a chromatic zero-point per FoV, (nu(C_G) - nu_used) x 1e-3 x [FoV = v]
             (model (c) of the draft rule; as "cz" in src/c1_fov_tests.py); the cz coefficients are kept in the draws.
    "G2gsplit": [review 004 r3] g split per FoV into a within-transit (CCD-to-CCD) part g_w and a transit-to-transit
             part g_t, with per-FoV chromatic zero-points and k per FoV (c1_fov_tests.gsplit_columns); g only.
Every fit that raises c1_fit.FitError (and a star whose setup does) is skipped and counted: per scenario, model and
band, c1_injfov_<tag>_<est>_<band>_n_fail (draws x stars with no estimate), and c1_injfov_n_stars_skipped.
Options: --sample CSV, --exclude-gated, --suffix S (outputs c1_injection_fov<S>.json / _draws<S>.csv).
Scenarios: T3_gauss_g0 (no signal), T3_resamp_g1 (reference), TG_resamp_g1 (colour-vs-G truth), [review 004]
T6_resamp_g1 (order-6 truth) and T3_resamp_g1_kpm (g = 1 plus an injected flux term k = -0.08 / +0.08 mas in the
preceding / following FoV, as observed). 50 draws per star; the first three scenarios reproduce v1 exactly.
Gate cut: EXCLUDE_GATED (False for the pilot, matching its analysis; True for the full sample).
Summary per scenario and band: mean stacked g and k per FoV (ratio, leakage), SD, MC SE, centred pull SDs, and the
stacked per-star FoV differences (g_1 - g_2, k_1 - k_2, with covariance) and their pull SDs.
Outputs: data/derived/c1_injection_fov_draws.csv, results/c1_injection_fov.json.
"""
import json
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import c1_fit  # noqa: E402
import c1_injection as inj  # noqa: E402
from c1_fov_tests import GS_NAMES, gsplit_columns  # noqa: E402
from c1_pilot_colour import PHASE_OK  # noqa: E402,F401

ROOT = Path(__file__).resolve().parent.parent
KPM = {1: -0.08, 2: 0.08}
SCENARIOS = (("T3", "gauss", 0.0, None), ("T3", "resamp", 1.0, None), ("TG", "resamp", 1.0, None),
             ("T6", "resamp", 1.0, None), ("T3", "resamp", 1.0, "kpm"))
EXCLUDE_GATED = False
FOVS = (1, 2)
FE = ("1DR3", "1post", "2DR3", "2post")
PARAMS = (("G2win", "g_G2win", "k_G2win"),) + tuple((f"G2fov_{v}", f"g_G2fov_{v}", f"k_G2fov_{v}") for v in FOVS) + \
    tuple((f"G2fovera_{v}", f"g_G2fovera_{v}", f"k_G2fovera_{v}") for v in FE) + \
    tuple((f"G2fovcz_{v}", f"g_G2fovcz_{v}", f"k_G2fovcz_{v}") for v in FOVS) + \
    tuple((f"G2gsplit_{v}", f"g_G2gsplit_{v}", None) for v in GS_NAMES)     # g only (k: None)
# per-star contrasts: (label, model, group a, group b, parameters)
GK = ("g", "k")
CONTRASTS = (("G2fov_fov", "G2fov", "1", "2", GK), ("G2fovera_era1", "G2fovera", "1DR3", "1post", GK),
             ("G2fovera_era2", "G2fovera", "2DR3", "2post", GK), ("G2fovera_fovDR3", "G2fovera", "1DR3", "2DR3", GK),
             ("G2fovera_fovpost", "G2fovera", "1post", "2post", GK), ("G2fovcz_fov", "G2fovcz", "1", "2", GK),
             ("G2gsplit_fovw", "G2gsplit", "w1", "w2", ("g",)), ("G2gsplit_fovt", "G2gsplit", "t1", "t2", ("g",)),
             ("G2gsplit_wt1", "G2gsplit", "w1", "t1", ("g",)), ("G2gsplit_wt2", "G2gsplit", "w2", "t2", ("g",)))


def _try(fn):
    try:
        return fn()
    except c1_fit.FitError:
        return None


def fits(st, d):
    out = {}
    f = _try(lambda: c1_fit.fit_model(d, st["flux"], st["nu_used"], st["eps_agis"], ("b", "k", "g"), colour_col="C_G",
                                      window=True))
    for n in ("g", "k"):
        i = f["names"].index(n) if f is not None else None
        out[f"{n}_G2win"] = float(f["est"][i]) if i is not None else np.nan
        out[f"{n}_G2win_se"] = float(np.sqrt(f["cov"][i, i])) if i is not None else np.nan
    dfo = d.copy()
    dfo["g_class"] = dfo["fov"] * 10 + dfo["g_class"]
    f = _try(lambda: c1_fit.fit_model(dfo, st["flux"], st["nu_used"], st["eps_agis"], ("b", "k", "g"),
                                      colour_col="C_G", window=True, g_groups="fov", k_split=True))
    _record(out, f, "G2fov", [str(v) for v in FOVS], FOVS)
    dfe = dfo.copy()
    dfe["fovera"] = dfe["fov"].astype(str) + np.where(dfe["t_obs"] < inj.ERA_SPLIT_DAY, "DR3", "post")
    try:
        f = c1_fit.fit_model(dfe, st["flux"], st["nu_used"], st["eps_agis"], ("b", "k", "g"), colour_col="C_G",
                             window=True, g_groups="fovera", k_split=True)
    except c1_fit.FitError:
        f = None
    _record(out, f, "G2fovera", list(FE), FE)
    dz = dfo.copy()
    dnu = (c1_fit.nu_from_colour(dz["C_G"].to_numpy()) - st["nu_used"]) * 1e-3
    dz["cz1"], dz["cz2"] = dnu * (dz["fov"] == 1), dnu * (dz["fov"] == 2)
    f = _try(lambda: c1_fit.fit_model(dz, st["flux"], st["nu_used"], st["eps_agis"], ("b", "k", "g"),
                                      colour_col="C_G", window=True, g_groups="fov", k_split=True,
                                      extra_cols=("cz1", "cz2")))
    _record(out, f, "G2fovcz", [str(v) for v in FOVS], FOVS)
    for c in ("cz1", "cz2"):
        i = f["names"].index(f"x:{c}") if f is not None else None
        out[f"{c}_G2fovcz"] = float(f["est"][i]) if i is not None else np.nan
        out[f"{c}_G2fovcz_se"] = float(np.sqrt(f["cov"][i, i])) if i is not None else np.nan
    dsp = gsplit_columns(dfo, st["nu_used"])
    f = _try(lambda: c1_fit.fit_model(dsp, st["flux"], st["nu_used"], st["eps_agis"], ("b", "k"), colour_col="C_G",
                                      window=True, g_groups="fov", k_split=True,
                                      extra_cols=("gw1", "gw2", "gt1", "gt2", "cz1", "cz2")))
    nm = f["names"] if f is not None else []
    for lab, n in GS_NAMES.items():
        i = nm.index(n) if n in nm else None
        out[f"g_G2gsplit_{lab}"] = float(f["est"][i]) if i is not None else np.nan
        out[f"g_G2gsplit_{lab}_se"] = float(np.sqrt(f["cov"][i, i])) if i is not None else np.nan
    for lab, m, a, b, _ in CONTRASTS:
        if m == "G2gsplit":
            ok = f is not None
            out[f"cov_g_{lab}"] = float(f["cov"][nm.index(GS_NAMES[a]), nm.index(GS_NAMES[b])]) if ok else np.nan
    return out


def _record(out, f, model, labels, vals):
    names = f["names"] if f is not None else []
    for n in ("g", "k"):
        for lab, v in zip(labels, vals):
            nm = f"{n}@{v}"
            i = names.index(nm) if nm in names else None
            out[f"{n}_{model}_{lab}"] = float(f["est"][i]) if i is not None else np.nan
            out[f"{n}_{model}_{lab}_se"] = float(np.sqrt(f["cov"][i, i])) if i is not None else np.nan
    for lab, m, a, b, _ in CONTRASTS:
        if m != model:
            continue
        for n in ("g", "k"):
            if f is not None and f"{n}@{a}" in names and f"{n}@{b}" in names:
                out[f"cov_{n}_{lab}"] = float(f["cov"][names.index(f"{n}@{a}"), names.index(f"{n}@{b}")])
            else:
                out[f"cov_{n}_{lab}"] = np.nan


def _run_star(args):
    # 2026-12-18: the gate setting travels with each job; a worker started by "spawn" (Windows) re-imports this
    # module and would otherwise see the default EXCLUDE_GATED = False
    meta, seed, n_draws, exclude_gated = args
    rng = np.random.default_rng(seed)
    try:
        st, truths = inj.star_setup(meta, exclude_gated=exclude_gated)
    except c1_fit.FitError:
        return [{"source_id": meta.source_id, "band": meta.band, "setup_failed": 1}]
    rows = []
    for truth, noise, gt, kl in SCENARIOS:
        for k in range(n_draws):
            row = {"source_id": meta.source_id, "band": meta.band, "truth": truth, "noise": noise,
                   "g_true": gt, "kfov": kl or "", "draw": k}
            try:                        # review 005 r3: a draw whose simulated colours cannot be fitted counts as failed
                d = inj.simulate(st, truths[truth], noise, gt, rng, fourier=False, k_fov=KPM if kl == "kpm" else None)
            except c1_fit.FitError:
                rows.append({**row, "sim_failed": 1})
                continue
            rows.append({**row, **fits(st, d)})
    return rows


def _pair_diff(sd, n, lab, model, a, b):
    dd = sd[f"{n}_{model}_{a}"] - sd[f"{n}_{model}_{b}"]
    v = sd[f"{n}_{model}_{a}_se"] ** 2 + sd[f"{n}_{model}_{b}_se"] ** 2 - 2 * sd[f"cov_{n}_{lab}"]
    m = np.isfinite(dd) & np.isfinite(v) & (v > 0)
    w = 1 / v[m]
    return float((w * dd[m]).sum() / w.sum()), dd[m], np.sqrt(v[m])


def summarise(df):
    bad = df["setup_failed"].fillna(0) == 1 if "setup_failed" in df else pd.Series(False, index=df.index)
    s = {"c1_injfov_n_stars_skipped": int(df.loc[bad, "source_id"].nunique()), "c1_injfov_exclude_gated": int(EXCLUDE_GATED)}
    df = df[~bad]
    s.update({"c1_injfov_n_stars": int(df.source_id.nunique()), "c1_injfov_n_draws": int(df.draw.nunique())})
    for (truth, noise, gt, kl), sub in df.groupby(["truth", "noise", "g_true", "kfov"]):
        tag = f"{truth}_{noise}_g{gt:g}" + (f"_{kl}" if kl else "")
        for band, sb in [("all", sub)] + list(sub.groupby("band")):
            for est, gcol, kcol in PARAMS:
                key = f"c1_injfov_{tag}_{est}_{band}"
                s[key + "_n_fail"] = int((~np.isfinite(sb[gcol])).sum())
                for par, col in (("g", gcol), ("k", kcol)):
                    if col is None:
                        continue
                    per = np.array([inj._ivs(sd, col)[0] for _, sd in sb.groupby("draw")])
                    kk = key if par == "g" else key + "_k"
                    s[kk + "_mean"] = float(per.mean())
                    s[kk + "_sd"] = float(per.std(ddof=1))
                    s[kk + "_mc_se"] = float(per.std(ddof=1) / np.sqrt(len(per)))
                    x = sb[[col, col + "_se"]].dropna()
                    s[kk + "_pull_sd_centred"] = float(((x[col] - s[kk + "_mean"]) / x[col + "_se"]).std())
            for (lab, model, a, b, _), n in [(c, n) for c in CONTRASTS for n in c[4]]:
                key = f"c1_injfov_{tag}_{lab}_{n}diff_{band}"
                per = [_pair_diff(sd, n, lab, model, a, b) for _, sd in sb.groupby("draw")]
                m = np.array([p[0] for p in per])
                s[key + "_mean"] = float(m.mean())
                s[key + "_sd"] = float(m.std(ddof=1))
                s[key + "_mc_se"] = float(m.std(ddof=1) / np.sqrt(len(m)))
                dd = pd.concat([p[1] for p in per]); se = pd.concat([p[2] for p in per])
                s[key + "_pull_sd_centred"] = float(((dd - s[key + "_mean"]) / se).std())
    return s


def main(n_draws=inj.N_DRAWS, stars=None, n_proc=inj.N_PROC, sample_csv="data/raw/c1_rrl_pilot_sample.csv",
         exclude_gated=False, suffix=""):
    global EXCLUDE_GATED
    EXCLUDE_GATED = bool(exclude_gated)
    sample = pd.read_csv(ROOT / sample_csv, dtype={"source_id": "int64"})
    if stars is not None:
        sample = sample.head(stars)
    seeds = np.random.SeedSequence(inj.SEED).spawn(len(sample))
    jobs = [(SimpleNamespace(**m._asdict()), sd, n_draws, EXCLUDE_GATED)
            for m, sd in zip(sample.itertuples(index=False), seeds)]
    if n_proc > 1:
        import multiprocessing as mp
        method = "fork" if "fork" in mp.get_all_start_methods() else "spawn"     # Windows has no fork
        with mp.get_context(method).Pool(n_proc) as pool:
            parts = pool.map(_run_star, jobs, chunksize=1)
    else:
        parts = [_run_star(j) for j in jobs]
    df = pd.DataFrame([r for part in parts for r in part])
    s = summarise(df)
    if stars is None:
        df.to_csv(ROOT / f"data/derived/c1_injection_fov_draws{suffix}.csv", index=False)
        (ROOT / f"results/c1_injection_fov{suffix}.json").write_text(json.dumps(s, indent=2))
    return df, s


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", default="data/raw/c1_rrl_pilot_sample.csv")
    ap.add_argument("--exclude-gated", action="store_true")
    ap.add_argument("--suffix", default="")
    a = ap.parse_args()
    main(sample_csv=a.sample, exclude_gated=a.exclude_gated, suffix=a.suffix)
