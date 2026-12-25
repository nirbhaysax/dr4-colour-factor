"""c1_impact.py: how large the chromatic AL signal measured by C1 is on the sky (descriptive, added 2026-12-18 after
the freeze; not a pre-registered test and no pass/fail).

Per star (same cleaning and colour as the primary model of src/c1_fov_tests.py: c1_fit.prepare, colour vs G "C_G"),
the predicted chromatic AL shift of AF CCD j in transit i is s_ij = cf_ij (nu(C_G,i) - nu_used) 1e-3 [mas], i.e.
what colour_factor_al gives for the change of colour away from the colour DR4 assumed. The true shift is g_v s_ij,
with g_v the population g of the star's FoV v in its G bin (results/c1_fov<S>.json, c1_fov_fov_<v>_<bin>_g; bin
"all" where the bin has none). Two signals are projected on DR4's five-parameter model (columns of
pc1_refit.design, weights 1 / (sigma^2 + eps_agis^2)):
  "dr4":  g_v s_ij       left in DR4's epoch astrometry, which applies one colour per source
  "corr": (g_v - 1) s_ij  left after a user corrects each epoch with colour_factor_al and the epoch colour
For each: shift of parallax [uas] and proper motion [uas/yr] caused by the signal alone, that shift over the star's
formal parallax error from the same fit, and the rms of the signal left after the 5-parameter fit [uas] (the part
that would look like extra noise or an orbit). Also the rms of s itself.
Writes data/derived/c1_impact_stars<S>.csv and results/c1_impact<S>.json (per bin and all: n, median and 95th
percentile of each quantity's absolute value). Stars that c1_fit.prepare or the colour model reject are skipped
and counted.
Run from the repo root:  python src/c1_impact.py [--sample CSV] [--exclude-gated] [--suffix _full]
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
import pc1_refit  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
MIN_COLOURS = 10                       # as src/c1_fov_tests.py
QUANT = ("s_rms", "dr4_plx", "dr4_plx_over_err", "dr4_pm", "dr4_resid_rms", "corr_plx", "corr_plx_over_err",
         "corr_pm", "corr_resid_rms")


def project(A, y, wt):
    """Weighted LS of y on A: estimates, covariance, residual."""
    Aw = A * np.sqrt(wt)[:, None]
    cov = np.linalg.inv(Aw.T @ Aw)
    p = cov @ (A.T @ (wt * y))
    return p, cov, y - A @ p


def wrms(x, wt):
    return float(np.sqrt(np.sum(wt * x ** 2) / np.sum(wt)))


def one_star(meta, gpop, exclude_gated):
    tr, ph = c1_pilot.load_star(meta.source_id)
    d, flux, nu_used, eps = c1_fit.prepare(tr, ph, exclude_gated=exclude_gated)
    dg, fitg = c1_colour.add_g_colour(d, ph, transits=flux.index)
    if fitg["n"] < MIN_COLOURS:
        raise c1_fit.FitError(f"only {fitg['n']} usable epoch colours")
    dg = dg[np.isfinite(dg["C_G"])].reset_index(drop=True)
    if dg["transit_id"].nunique() < 6:
        raise c1_fit.FitError("fewer than 6 transits")
    A = pc1_refit.design(dg)[:, :5]
    wt = 1.0 / (dg["sigma"].to_numpy() ** 2 + eps ** 2)
    s = dg["cf"].to_numpy() * (c1_fit.nu_from_colour(dg["C_G"].to_numpy()) - nu_used) * 1e-3     # mas
    gv = np.where(dg["fov"].to_numpy() == 1, gpop[1], gpop[2])
    r = {"source_id": meta.source_id, "band": meta.band, "n_obs": len(dg), "s_rms": 1e3 * wrms(s, wt)}
    for lab, y in (("dr4", gv * s), ("corr", (gv - 1.0) * s)):
        p, cov, res = project(A, y, wt)
        r[f"{lab}_plx"] = 1e3 * p[2]
        r[f"{lab}_plx_over_err"] = p[2] / np.sqrt(cov[2, 2])
        r[f"{lab}_pm"] = 1e3 * float(np.hypot(p[3], p[4]))
        r[f"{lab}_resid_rms"] = 1e3 * wrms(res, wt)
    return r


def g_by_band(fv, band):
    out = {}
    for v in (1, 2):
        k = f"c1_fov_fov_{v}_{band}_g"
        out[v] = fv[k] if k in fv and np.isfinite(fv[k]) else fv[f"c1_fov_fov_{v}_all_g"]
    return out


def summarise(df):
    s = {"c1_imp_n_stars_skipped": int(df["skipped"].sum())}
    ok = df[df["skipped"] == 0]
    for b in ["all"] + sorted(ok["band"].unique(), key=lambda x: float(x.split("-")[0])):
        sub = ok if b == "all" else ok[ok["band"] == b]
        s[f"c1_imp_n_{b}"] = int(len(sub))
        for q in QUANT:
            a = np.abs(sub[q].to_numpy(float))
            s[f"c1_imp_{q}_{b}_median"] = float(np.median(a)) if len(a) else float("nan")
            s[f"c1_imp_{q}_{b}_p95"] = float(np.percentile(a, 95)) if len(a) else float("nan")
    return s


def main(sample_csv="data/raw/c1_rrl_pilot_sample.csv", exclude_gated=False, suffix=""):
    fv = json.loads((ROOT / f"results/c1_fov{suffix}.json").read_text(encoding="utf-8"))
    sample = pd.read_csv(ROOT / sample_csv, dtype={"source_id": "int64"})
    rows = []
    for m in sample.itertuples(index=False):
        gp = g_by_band(fv, m.band)
        try:
            rows.append({**one_star(m, gp, exclude_gated), "g1": gp[1], "g2": gp[2], "skipped": 0})
        except c1_fit.FitError as e:
            rows.append({"source_id": m.source_id, "band": m.band, "skipped": 1, "skip_reason": str(e)})
    df = pd.DataFrame(rows)
    s = summarise(df)
    df.to_csv(ROOT / f"data/derived/c1_impact_stars{suffix}.csv", index=False)
    (ROOT / f"results/c1_impact{suffix}.json").write_text(json.dumps(s, indent=2), encoding="utf-8")
    print(f"c1_impact{suffix}: {s['c1_imp_n_all']} stars, {s['c1_imp_n_stars_skipped']} skipped", flush=True)
    return df, s


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", default="data/raw/c1_rrl_pilot_sample.csv")
    ap.add_argument("--exclude-gated", action="store_true")
    ap.add_argument("--suffix", default="")
    a = ap.parse_args()
    main(a.sample, a.exclude_gated, a.suffix)
