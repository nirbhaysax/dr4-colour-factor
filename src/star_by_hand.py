"""star_by_hand.py: the numbers for Nirbhay's own check of ONE star (paper/star_by_hand.xlsx). The simplest method that keeps the idea: one plain average per transit, unweighted least squares, 9 unknowns:
position (2), parallax, proper motion (2), Gaia's assumed colour (1), brightness in each field of view (2), and g = the number by which Gaia's column has to be multiplied (1 = the column is right).
The star is chosen by a rule, not by its result: the RR Lyrae of the sample with the smallest error on g in this method.
Usage: python src/star_by_hand.py pick [--procs 4]   -> results/star_by_hand_pick.csv (all stars)
       python src/star_by_hand.py table              -> data/derived/star_by_hand_{transits,colours}.csv, results/star_by_hand.json"""
import argparse
import csv
import json
import multiprocessing as mp
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
PARTS = ROOT / "data/raw/c1_full_epoch_parts"
MASYR = 365.25 * 86400e9
COLS = ["transit_id", "year", "scan_angle_deg", "parallax_factor", "column_mas_um", "position_mas", "G_mag", "field", "nu_assumed_by_gaia", "ccds_used"]


def arr(s):
    return np.array([np.nan if x.strip() in ("null", "", "NaN") else float({"true": 1, "false": 0}.get(x.strip(), x)) for x in s.strip("()[] ").split(",")])


def fl(x):
    return float(x) if x not in ("", "null", "NaN") else np.nan


def tables(sid):
    """-> transits (list of tuples in COLS order), colours (G, BP-RP, kept?), (slope, intercept) of BP-RP on G"""
    A = list(csv.DictReader(open(PARTS / f"{sid}_astrometry.csv")))
    P = {r["transit_id"]: r for r in csv.DictReader(open(PARTS / f"{sid}_photometry.csv"))}
    q = np.array([(fl(r["g_mag"]), fl(r["bp_mag"]) - fl(r["rp_mag"])) for r in P.values()])
    q = q[np.isfinite(q).all(1)]
    if len(q) < 15:
        return None
    w = np.ones(len(q), bool)
    for _ in range(20):
        k = np.polyfit(q[w, 0], q[w, 1], 1)
        r = q[:, 1] - np.polyval(k, q[:, 0])
        w2 = np.abs(r) < 4 * 1.4826 * np.median(np.abs(r[w])) + 1e-3
        if (w2 == w).all():
            break
        w = w2
    T = []
    for r in A:
        p = P.get(r["transit_id"])
        if p is None or r["multipeak"].lower() == "true" or r["blended"].lower() == "true" or not np.isfinite(fl(p["g_mag"])):
            continue
        t, th, cf, y, u, gate = (arr(r[c]) for c in ("obs_time_tcb", "scan_pos_angle", "colour_factor_al", "centroid_pos_al", "used_by_agis_al", "gates"))
        ok = np.arange(len(y)) > 0                                                   # the first number is the sky mapper, not an astrometric CCD
        ok &= (u == 1) & np.isfinite(y) & np.isfinite(cf) & (np.nan_to_num(gate[:len(y)], nan=0) == 0)
        if ok.sum() < 6:
            continue
        T.append((r["transit_id"], 2010 + (t[ok].mean() + fl(r["obs_time_bary_corr"])) / MASYR, np.unwrap(th, period=360)[ok].mean(), fl(r["parallax_factor_al"]), cf[ok].mean(), y[ok].mean(), fl(p["g_mag"]),
                  1 + ((int(r["transit_id"]) >> 15) & 3), fl(r["nu_eff_used_in_astrometry"]), int(ok.sum())))
    T = [t for t in T if np.isfinite(np.array(t[1:], float)).all()]
    return T, np.column_stack([q, w]), k


def fit(T, k, Gm=None):
    yr, th, pf, cf, y, G, fov, nu0 = (np.array([t[j] for t in T], float) for j in range(1, 9))
    th, dt, dG = np.deg2rad(th), yr - 2017.5, G - (G.mean() if Gm is None else Gm)
    nu = 1.76 - 1.61 / np.pi * np.arctan(0.531 * np.polyval(k, G))
    X = np.column_stack([np.sin(th), np.cos(th), pf, dt * np.sin(th), dt * np.cos(th), -cf, dG * (fov == 1), dG * (fov == 2), -cf * (nu - nu0)])
    b, *_ = np.linalg.lstsq(X, y, rcond=None)
    r = y - X @ b
    V = np.linalg.inv(X.T @ X) * (r @ r) / (len(y) - 9)
    return b, np.sqrt(np.diag(V)), r


def clean(T, k):
    keep = np.ones(len(T), bool)
    for _ in range(8):
        _, _, r = fit([t for t, q in zip(T, keep) if q], k)
        s = 1.4826 * np.median(np.abs(r))
        bad = np.abs(r) > 4 * s
        if not bad.any():
            break
        keep[np.flatnonzero(keep)[bad]] = False
    return keep


def one(sid):
    try:
        q = tables(sid)
    except FileNotFoundError:
        return None
    if q is None or len(q[0]) < 30:
        return None
    T, _, k = q
    keep = clean(T, k)
    if keep.sum() < 30:
        return None
    b, e, r = fit([t for t, z in zip(T, keep) if z], k)
    return sid, int(keep.sum()), int((~keep).sum()), float(np.mean([t[6] for t in T])), float(b[8]), float(e[8]), float(b[2]), float(e[2])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("what", choices=("pick", "table"))
    ap.add_argument("--procs", type=int, default=4)
    a = ap.parse_args()
    pick = ROOT / "results/star_by_hand_pick.csv"
    if a.what == "pick":
        ids = [r["source_id"] for r in csv.DictReader(open(ROOT / "data/derived/c1_full_analysis_sample.csv"))]
        with mp.get_context("fork").Pool(a.procs) as pool:
            o = sorted((x for x in pool.map(one, ids, chunksize=8) if x), key=lambda x: x[5])
        with open(pick, "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["source_id", "n_transits", "n_left_out", "mean_G", "g", "g_err", "parallax", "parallax_err"])
            w.writerows([x[:3] + tuple(round(v, 4) for v in x[3:]) for x in o])
        g = np.array([x[4] for x in o])
        print(len(o), "stars; median g", round(float(np.median(g)), 3), "; smallest errors:", *o[:4], sep="\n")
        return
    P = list(csv.DictReader(open(pick)))
    sid = P[0]["source_id"]
    T, C, k = tables(sid)
    keep = clean(T, k)
    use = [t for t, z in zip(T, keep) if z]
    b, e, r = fit(use, k)
    with open(ROOT / "data/derived/star_by_hand_transits.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(COLS + ["left_out"])
        w.writerows([[t[0], f"{t[1]:.6f}", f"{t[2]:.4f}", f"{t[3]:.6f}", f"{t[4]:.4f}", f"{t[5]:.4f}", f"{t[6]:.4f}", t[7], f"{t[8]:.4f}", t[9], "" if z else "yes"] for t, z in zip(T, keep)])
    with open(ROOT / "data/derived/star_by_hand_colours.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["G_mag", "BP_minus_RP", "left_out"])
        w.writerows([[f"{x[0]:.4f}", f"{x[1]:.4f}", "" if x[2] else "yes"] for x in C])
    names = ["d_ra", "d_dec", "parallax", "pm_ra", "pm_dec", "assumed_colour", "bright_f1", "bright_f2", "g"]
    out = {"source_id": sid, "n": len(use), "n_left_out": int((~keep).sum()), "colour_slope": float(k[0]), "colour_intercept": float(k[1]), "scatter_mas": float(np.sqrt(r @ r / (len(use) - 9))),
           **{n: float(x) for n, x in zip(names, b)}, **{n + "_err": float(x) for n, x in zip(names, e)}, "median_g_all_stars": float(np.median([float(p["g"]) for p in P])), "n_all_stars": len(P)}
    (ROOT / "results/star_by_hand.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
