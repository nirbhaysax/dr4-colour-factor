"""c1_impact_pf17b.py: do the numbers offered in paragraph 4c survive when the TRUE shift is the one the paper measures? (check of sheet version 4, 23 Dec 2026; descriptive, no pass / fail)

results/c1_impact_full.json and results/c1_postfreeze_impact.json took as truth ONE factor g per field and magnitude bin times the column. The paper's main result rejects that picture, so 4c must not lean on it.
Here the true factor of an observation is
    column + (measured - column)[field, time block] + (measured - column)[field, CCD row]          (results/c1_pf17b.json)
The mean level cannot be measured; it is taken from the column ("L1") and, to see how much hangs on that, as 0.7 of the column's mean in each field ("L07").
Colours: the smooth colour C_G (colour-magnitude relation) through each star's own dust-map relation, as in PF17. Three signals, each projected on DR4's 5-parameter model with the fit's weights:
    none    true shift, nothing corrected
    smooth  true shift - column x smooth colour change
    single  true shift - column x colour change measured on the single visit (no colour that visit: not corrected, as in PF6)
    smoothn as smooth, with the error that the smooth colour itself has (used in the paper since 24 Dec 2026)
Saved per star and signal: shift of the parallax [uas], the same over its formal error, rms left after the 5-parameter fit [uas]. "helps_*" = share of stars whose rms gets smaller by the correction.
Usage: python src/c1_impact_pf17b.py run [--procs 4] [--seconds 150]  (repeat until it says complete) ; python src/c1_impact_pf17b.py summary
-> data/derived/c1_impact_pf17b.csv, results/c1_impact_pf17b.json"""
import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import c1_fit  # noqa: E402
import c1_injection as inj  # noqa: E402
import c1_pf15 as p15  # noqa: E402
import c1_pf17 as c  # noqa: E402
import c1_postfreeze as pf  # noqa: E402
import c1_synth_star as ss  # noqa: E402
import c1_v4_spec as vs  # noqa: E402
import pc1_refit  # noqa: E402
from c1_pf14 import ccd_row  # noqa: E402

CSV, OUT = c.ROOT / "data/derived/c1_impact_pf17b.csv", c.ROOT / "results/c1_impact_pf17b.json"
B = json.loads((c.ROOT / "results/c1_pf17b.json").read_text())
D = {(lab, v): np.array(B[f"c1_pf17b_{lab}{v}_measured"]) - np.array(B[f"c1_pf17b_{lab}{v}_column"]) for lab in ("time", "row") for v in (1, 2)}   # mas um, unit of colour_factor_al


N_NOISY = 12                                               # simulated sets of single-visit colours per star


def one(args):
    meta, e = args
    base = {"source_id": meta.source_id, "band": meta.band}
    try:
        dg, _, _, nu_used, eps = pf.prep(meta)
    except c1_fit.FitError as err:
        return {**base, "skipped": 1, "reason": str(err)}
    dg = dg[np.isfinite(dg["C_G"])].reset_index(drop=True)
    if not np.isfinite(e) or dg["transit_id"].nunique() < 6:
        return {**base, "skipped": 1, "reason": "no dust value or fewer than 6 transits"}
    fn, _ = ss.relation(*vs.nodes(vs.nearest_meta(meta.metallicity)[0], max(vs.RV_FACTOR * e, 0.0)))
    ok = dg.groupby("transit_id")["C_G"].first().to_numpy()
    delta = float(np.mean(fn(ok) - vs.NU_L(ok)))
    nu = lambda x: fn(x) - delta
    A = pc1_refit.design(dg)[:, :5]
    w = 1 / (dg["sigma"].to_numpy() ** 2 + eps ** 2)
    cf, fov = dg["cf"].to_numpy(), dg["fov"].to_numpy()                                   # cf = -1e3 colour_factor_al
    blk = np.clip(np.digitize(dg["t_yr"], np.linspace(*c.EDGE, c.NT + 1)) - 1, 0, c.NT - 1)
    row = ccd_row(dg["transit_id"]) - c.row_min
    dt = np.where(fov == 1, D["time", 1][blk], D["time", 2][blk])
    dr = np.where(fov == 1, D["row", 1][row], D["row", 2][row])
    lev = np.zeros(len(dg))
    for v in (1, 2):
        m = fov == v
        if m.any():
            lev[m] = np.average(cf[m], weights=w[m])
    dnu = (nu(dg["C_G"].to_numpy()) - nu_used) * 1e-3
    Ce = dg["C"].to_numpy(float)
    has = np.isfinite(Ce)
    dep = np.where(has, nu(np.where(has, Ce, 0.7)) - nu_used, 0.0) * 1e-3
    true = {"L1": cf - 1e3 * (dt + dr)}
    true["L07"] = true["L1"] - 0.3 * lev
    cov = np.linalg.inv((A * w[:, None]).T @ A)
    r = {**base, "skipped": 0, "n_obs": len(dg)}
    for L, t in true.items():
        for lab, y in (("none", t * dnu), ("smooth", t * dnu - cf * dnu), ("single", t * dnu - cf * dep)):
            p = cov @ (A.T @ (w * y))
            r[f"{L}_{lab}_plx"] = 1e3 * p[2]
            r[f"{L}_{lab}_plx_over_err"] = p[2] / np.sqrt(cov[2, 2])
            r[f"{L}_{lab}_rms"] = 1e3 * float(np.sqrt(np.average((y - A @ p) ** 2, weights=w)))
    # "smooth" takes the smooth colour as exact. "smoothn" adds its own error: single-visit colours simulated N_NOISY times with the star's own residuals (as in the injections of PF17, truth = its colour-G
    # relation), the relation fitted again each time; root mean square over the simulated sets (audit of 24 Dec 2026)
    r["L1_smoothn_rms"] = r["L1_smoothn_plx_over_err"] = np.nan
    try:
        st, tr = inj.star_setup(meta, exclude_gated=True)
    except c1_fit.FitError:
        return r
    e2, p2 = [], []
    for s in np.random.SeedSequence([20261224, int(meta.source_id) % 2 ** 32]).spawn(N_NOISY):
        Cn = inj.simulate(st, tr["TG"], "resamp", 1.0, np.random.default_rng(s), fourier=False).groupby("transit_id")["C_G"].first()
        y = true["L1"] * dnu - cf * (nu(Cn.reindex(dg["transit_id"]).to_numpy()) - nu_used) * 1e-3
        p = cov @ (A.T @ (w * y))
        e2.append(np.average((y - A @ p) ** 2, weights=w))
        p2.append(p[2] ** 2)
    r["L1_smoothn_rms"], r["L1_smoothn_plx_over_err"] = 1e3 * float(np.sqrt(np.mean(e2))), float(np.sqrt(np.mean(p2) / cov[2, 2]))
    return r


def run(procs, seconds):
    t0 = time.time()
    s = pd.read_csv(c.ROOT / pf.SAMPLE, dtype={"source_id": "int64"})
    ebv, _ = vs.ebv_table(s)
    done = pd.read_csv(CSV, dtype={"source_id": "int64"}) if CSV.exists() else pd.DataFrame({"source_id": np.array([], dtype="int64")})   # an empty float column turned the star numbers into rounded floats (found 24 Dec 2026)
    todo = [(m, ebv[m.source_id][0]) for m in p15._ns(s) if m.source_id not in set(done["source_id"])]
    while todo and time.time() - t0 < seconds:
        now, todo = todo[:80], todo[80:]
        done = pd.concat([done, pd.DataFrame(pf._pool(one, now, procs))], ignore_index=True)
        done.to_csv(CSV, index=False)
    print("complete" if not todo else f"{len(todo)} stars left, run again", len(done), flush=True)


def summary():
    d = pd.read_csv(CSV, dtype={"source_id": "int64"})
    ok = d[d["skipped"] == 0]
    o = {"n_stars": int(len(ok)), "n_skipped": int(len(d) - len(ok))}
    for b in ("all",) + pf.BANDS:
        x = ok if b == "all" else ok[ok["band"] == b]
        for q in [k for k in ok.columns if k.endswith(("_plx", "_plx_over_err", "_rms"))]:
            a = x[q].abs().dropna()
            o[f"{q}_{b}_median"], o[f"{q}_{b}_p95"] = float(a.median()), float(np.percentile(a, 95))
        for L in ("L1", "L07"):
            for lab in ("smooth", "single") + (("smoothn",) if L == "L1" else ()):
                o[f"{L}_helps_{lab}_{b}"] = float((x[f"{L}_{lab}_rms"] < x[f"{L}_none_rms"]).mean())
            o[f"{L}_plx_shift_above_error_{b}"] = float((x[f"{L}_none_plx_over_err"].abs() > 1).mean())
    x = ok[ok["band"].isin(["12-13", "13-14.5"])]
    o["L1_plx_shift_above_error_bright"] = float((x["L1_none_plx_over_err"].abs() > 1).mean())      # G < 14.5
    OUT.write_text(json.dumps(o, indent=1), encoding="utf-8")
    print(o["n_stars"], "stars,", o["n_skipped"], "skipped")
    for L in ("L1", "L07"):
        print(L, "| rms left none / smooth / single | parallax shift none, uas ; over error none / smooth / single | helps smooth / single | shift > error")
        for b in ("all",) + pf.BANDS:
            g = lambda k: o[f"{L}_{k}_{b}_median"]
            print(f"  {b:8s} {g('none_rms'):6.1f} {g('smooth_rms'):6.1f} {g('single_rms'):6.1f} | {g('none_plx'):5.1f} ; {g('none_plx_over_err'):.2f} {g('smooth_plx_over_err'):.2f} {g('single_plx_over_err'):.2f} |"
                  f" {o[f'{L}_helps_smooth_{b}']:.2f} {o[f'{L}_helps_single_{b}']:.2f} | {o[f'{L}_plx_shift_above_error_{b}']:.2f}")
        print("  p95 of the parallax shift, all:", round(o[f"{L}_none_plx_all_p95"], 1))


if __name__ == "__main__":
    a = argparse.ArgumentParser()
    a.add_argument("step", choices=["run", "summary"])
    a.add_argument("--procs", type=int, default=4)
    a.add_argument("--seconds", type=float, default=150)
    a = a.parse_args()
    run(a.procs, a.seconds) if a.step == "run" else summary()
