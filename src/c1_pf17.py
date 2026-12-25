"""c1_pf17.py: PF17 of notes/c1-postfreeze-checks.md (EXPLORATORY): the colour factor measured per time block (20) and per CCD row (7), per field,
from all RR Lyrae at once, against DR4's colour_factor_al put through the same fit.

Per star: the frozen "gs" fit gives its noise values and kept observations. Its own terms N (astrometry, pseudo-colour with prior, bE, bN, k per field, window
offsets, CCD-to-CCD part gw, constant colour term cz) are projected out: with M = V^-1 - V^-1 N (N' V^-1 N + prior)^-1 N' V^-1 and shared columns
S = change in nu_eff x [field, block], the star adds F = S' M S, b = S' M y (positions) and p = S' M (column's transit-to-transit part). Sums over stars give
c_measured = F^+ b and c_column = F^+ p. cz makes the level of each curve free. Covariance: sandwich over stars.
Usage: python src/c1_pf17.py reduce|summary [--procs 4] [--n N] -> data/derived/c1_pf17.npz, results/c1_pf17.json"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2

sys.path.insert(0, str(Path(__file__).resolve().parent))
import c1_fit  # noqa: E402
import c1_fov_tests as ft  # noqa: E402
import c1_injection as inj  # noqa: E402
import c1_pf15 as p15  # noqa: E402
import c1_postfreeze as pf  # noqa: E402
import c1_synth_star as ss  # noqa: E402
import c1_v4_spec as vs  # noqa: E402
from c1_pf14 import ccd_row  # noqa: E402
from flare_fit import COLOUR_COL, COLOUR_PRIOR_SIGMA  # noqa: E402

ROOT = pf.ROOT
NPZ, OUT = ROOT / "data/derived/c1_pf17.npz", ROOT / "results/c1_pf17.json"
NT, NR, EDGE, N_DRAWS, SEED = 20, 7, (-2.95, 2.57), 8, 20261231
NS = 2 * NT + 2 * NR                                   # columns: field 1 blocks, field 2 blocks, field 1 rows, field 2 rows
T = {1: slice(0, NT), 2: slice(NT, 2 * NT)}
ROW = {1: slice(2 * NT, 2 * NT + NR), 2: slice(2 * NT + NR, NS)}


def reduce_fit(f):
    """f: result of gsplit_fit -> F, b, p (all in the units of cf = -1e3 colour_factor_al) and the star's own g_t from the same projection."""
    q = f["_null"]
    d, var, tau2, st = q["d"], q["var"], q["tau2"], q["starts"]
    xv = pd.Series(c1_fit.normalised_inverse_flux(q["flux"].loc[np.unique(q["g"])]), index=np.unique(q["g"])).reindex(q["g"]).to_numpy()
    cols, _ = c1_fit._extras(q["terms"], xv, d["C_G"].to_numpy(), d, q["nu_used"], q["win_cols"], q["g_groups"], q["g_vals"], q["k_split"])
    N = np.column_stack([q["A0"]] + cols + [d[c].to_numpy(float) for c in ("gw1", "gw2", "cz1", "cz2")])
    dnu = (d["cz1"] + d["cz2"]).to_numpy(float)
    fov = d["fov"].to_numpy()
    blk = np.clip(np.digitize(d["t_yr"], np.linspace(*EDGE, NT + 1)) - 1, 0, NT - 1)
    row = ccd_row(d["transit_id"])
    row = row - row_min
    S = np.zeros((len(d), NS))
    i = np.arange(len(d))
    S[i, (fov - 1) * NT + blk] = dnu
    S[i, 2 * NT + (fov - 1) * NR + row] = dnu
    G = d[["gt1", "gt2"]].to_numpy(float)
    X = np.column_stack([N, S, G, q["y"]])
    w = 1 / var
    a = np.add.reduceat(X * w[:, None], st)
    k = tau2 / (1 + tau2 * np.add.reduceat(w, st))
    Q = (X * w[:, None]).T @ X - (a * k[:, None]).T @ a
    n = N.shape[1]
    Q[COLOUR_COL, COLOUR_COL] += 1 / COLOUR_PRIOR_SIGMA ** 2
    R = Q[n:, n:] - Q[n:, :n] @ np.linalg.solve(Q[:n, :n], Q[:n, n:])
    s, g, y = slice(0, NS), slice(NS, NS + 2), NS + 2
    return R[s, s], R[s, y], R[s, g].sum(axis=1), np.linalg.solve(R[g, g], R[g, y])


row_min = 1


def one(args):
    meta, (e, _, _), seed = args
    try:
        dg, dfo, flux, nu_used, eps = pf.prep(meta)
    except c1_fit.FitError:
        return None
    if not np.isfinite(e):
        return None
    Ct = dg.groupby("transit_id")["C_G"].first()
    ok = Ct[np.isfinite(Ct)].to_numpy()
    fn, _ = ss.relation(*vs.nodes(vs.nearest_meta(meta.metallicity)[0], max(vs.RV_FACTOR * e, 0.0)))
    delta = float(np.mean(fn(ok) - vs.NU_L(ok)))
    c1_fit.nu_from_colour = lambda c: fn(c) - delta
    ss_ = seed.spawn(N_DRAWS + 1)
    try:
        f = ft.gsplit_fit(dfo, flux, nu_used, eps)
        if f is None or not {"x:gt1", "x:gt2"} <= set(f["names"]):
            return None
        F, b, p, gt = reduce_fit(f)
        dev = max(abs(gt[v - 1] - f["est"][f["names"].index(f"x:gt{v}")]) for v in (1, 2))
        sh = dfo.copy()
        sh["C_G"] = sh["transit_id"].map(pd.Series(np.random.default_rng(ss_[0]).permutation(Ct.to_numpy()), index=Ct.index))
        fs = ft.gsplit_fit(sh, flux, nu_used, eps)
        shuf = reduce_fit(fs)[:2] if fs is not None else (np.zeros((NS, NS)), np.zeros(NS))
        sd = float(np.std(c1_fit.nu_from_colour(ok)))
    finally:
        c1_fit.nu_from_colour = vs.NU_L
    I = []
    try:
        st, tr = inj.star_setup(meta, exclude_gated=True)
        for s in ss_[1:]:
            d = inj.simulate(st, tr["T3"], "resamp", 1.0, np.random.default_rng(s), fourier=False)
            d["g_class"] = d["fov"] * 10 + d["g_class"]
            fi = ft.gsplit_fit(d, st["flux"], st["nu_used"], st["eps_agis"])
            I.append(reduce_fit(fi)[:3] if fi is not None else (np.zeros((NS, NS)), np.zeros(NS), np.zeros(NS)))
    except c1_fit.FitError:
        I = [(np.zeros((NS, NS)), np.zeros(NS), np.zeros(NS))] * N_DRAWS
    return (meta.source_id, F, b, p, *shuf, np.array([x[0] for x in I], np.float32), np.array([x[1] for x in I]), np.array([x[2] for x in I]), dev, sd)


def reduce(procs, n):
    s = pd.read_csv(ROOT / pf.SAMPLE, dtype={"source_id": "int64"})
    s = s.head(n) if n else s
    ebv, _ = vs.ebv_table(s)
    r = [x for x in pf._pool(one, [(m, ebv[m.source_id], q) for m, q in zip(p15._ns(s), np.random.SeedSequence(SEED).spawn(len(s)))], procs) if x]
    k = ("sid", "F", "b", "p", "Fs", "bs", "Fi", "bi", "pi", "dev", "sd")
    np.savez_compressed(NPZ if not n else NPZ.with_name("c1_pf17_test.npz"), **{a: np.array([x[j] for x in r]) for j, a in enumerate(k)})
    print(len(r), "stars; largest |g_t(projection) - g_t(frozen fit)|", max(x[9] for x in r))


def solve(F, B, P, sl, g):
    """Curve b - g p for the columns sl (rest left out) -> (values, sandwich covariance), level fixed to weighted mean 0."""
    Fs = F[:, sl, sl] if isinstance(sl, slice) else F[np.ix_(range(len(F)), sl, sl)]
    A = np.linalg.pinv(Fs.sum(0), rcond=1e-10, hermitian=True)
    u = (B - g * P)[:, sl]
    c = A @ u.sum(0)
    s = u - Fs @ c
    return c, A @ (s.T @ s) @ A


def curve_stats(F, B, P, both, v, r):
    """Measured (divided by the attenuation r) against column for field v; both = columns of the two fields fitted together."""
    n = (both[1].stop - both[1].start)
    ix, own = slice(both[1].start, both[2].stop), slice((v - 1) * n, v * n)
    w = np.diag(F[:, ix, ix].sum(0))[own]
    w = w / w.sum()
    L = np.eye(n) - np.outer(np.ones(n), w)                # level removed
    cm, Cm = solve(F, B / r, P, ix, 0.0)
    cp = np.linalg.pinv(F[:, ix, ix].sum(0), rcond=1e-10, hermitian=True) @ P[:, ix].sum(0)
    m, p = L @ cm[own], L @ cp[own]
    V = L @ Cm[own, own] @ L.T
    W = np.linalg.pinv(V, rcond=1e-8, hermitian=True)
    g = float(p @ W @ m / (p @ W @ p))
    x = lambda h: float((m - h * p) @ W @ (m - h * p))
    sd = np.sqrt(np.diag(V))
    return {"m": m, "p": p, "sd": sd, "V": V, "g": g, "g_err": float((p @ W @ p) ** -0.5), "chi_right": x(1.0), "chi_scaled": x(g), "chi_flat": x(0.0), "dof": n - 1,
            "p_right": float(chi2.sf(x(1.0), n - 1)), "p_scaled": float(chi2.sf(x(g), n - 2)), "p_flat": float(chi2.sf(x(0.0), n - 1)), "z": (m - g * p) / sd}


def summary():
    z = np.load(NPZ)
    F, b, p = z["F"], z["b"], z["p"]
    out = {"c1_pf17_n_stars": len(F), "c1_pf17_check1_max_dev": float(z["dev"].max()), "c1_pf17_sd_dnu_median": float(np.median(z["sd"]))}
    n, k = z["bi"].shape[:2]
    Fi, bi, pi = z["Fi"].astype(float).reshape(n * k, NS, NS), z["bi"].reshape(n * k, NS), z["pi"].reshape(n * k, NS)
    for lab, B in (("time", T), ("row", ROW)):
        for v in (1, 2):
            i = curve_stats(Fi, bi, pi, B, v, 1.0)
            r = i["g"]
            i2 = curve_stats(Fi, bi, pi, B, v, r)
            q = curve_stats(F, b, p, B, v, r)
            sh = curve_stats(z["Fs"], z["bs"], p, B, v, 1.0)
            pre = f"c1_pf17_{lab}{v}_"
            read = "RIGHT" if q["p_right"] > 0.01 else "SCALED" if q["p_scaled"] > 0.01 else "SHAPE"
            out.update({pre + "ratio": r, pre + "ratio_err": i["g_err"], pre + "check2_p": i2["p_right"], pre + "check3_p": sh["p_flat"],
                        pre + "g": q["g"], pre + "g_err": q["g_err"], pre + "dof": q["dof"], pre + "reading": read,
                        pre + "off_blocks": [int(j) for j in np.where(np.abs(q["z"]) > 3)[0]] if read == "SHAPE" else [],
                        pre + "rms_diff_uas": float(np.sqrt(np.mean((q["m"] - q["p"]) ** 2)) * np.median(z["sd"])),
                        **{pre + a: q[a] for a in ("chi_right", "chi_scaled", "chi_flat", "p_right", "p_scaled")},
                        # in Gaia's own units and sign (colour_factor_al, mas um): cf = -1e3 colour_factor_al
                        pre + "measured": [float(-x / 1e3) for x in q["m"]], pre + "column": [float(-x / 1e3) for x in q["p"]],
                        pre + "sd": [float(x / 1e3) for x in q["sd"]], pre + "cov": (q["V"] / 1e6).tolist()})
    out["c1_pf17_block_edges"] = list(np.round(np.linspace(*EDGE, NT + 1) + 2017.5, 3))
    OUT.write_text(json.dumps(out, indent=1))
    for x, y in out.items():
        if not x.endswith("cov"):
            print(x[8:], [round(q, 3) for q in y] if isinstance(y, list) else round(y, 5) if isinstance(y, float) else y)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=("reduce", "summary"))
    ap.add_argument("--procs", type=int, default=4)
    ap.add_argument("--n", type=int, default=0)
    a = ap.parse_args()
    reduce(a.procs, a.n) if a.step == "reduce" else summary()
