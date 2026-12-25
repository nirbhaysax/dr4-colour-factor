"""c1_pf17b.py: PF17b of notes/c1-postfreeze-checks.md. Time blocks and CCD rows fitted together; exact errors-in-both slope; drift of the colour scale.
Functions joint(), slope_xy() are used by src/c1_v5c.py. Usage: python src/c1_pf17b.py [--procs 4] -> results/c1_pf17b.json"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import brentq, minimize_scalar
from scipy.stats import chi2

sys.path.insert(0, str(Path(__file__).resolve().parent))
import c1_colour  # noqa: E402
import c1_fit  # noqa: E402
import c1_pf15 as p15  # noqa: E402
import c1_pf17 as c  # noqa: E402
import c1_pilot  # noqa: E402
import c1_postfreeze as pf  # noqa: E402

OUT = c.ROOT / "results/c1_pf17b.json"
BLOCK = {("time", 1): slice(0, c.NT), ("time", 2): slice(c.NT, 2 * c.NT), ("row", 1): c.ROW[1], ("row", 2): c.ROW[2]}


def joint(F, b, p, r, which):
    """Measured (b / r) and column curves of block set `which`, all 54 columns fitted together -> dict as c1_pf17.curve_stats, in cf units."""
    H = F.sum(0)
    A = np.linalg.pinv(H, rcond=1e-9, hermitian=True)
    B = b / r
    cm, cp = A @ B.sum(0), A @ p.sum(0)
    s = B - F @ cm
    own = BLOCK[which]
    V = (A @ (s.T @ s) @ A)[own, own]
    n = own.stop - own.start
    w = np.diag(H)[own] / np.diag(H)[own].sum()
    L = np.eye(n) - np.outer(np.ones(n), w)
    m, q, V = L @ cm[own], L @ cp[own], L @ V @ L.T
    W = np.linalg.pinv(V, rcond=1e-8, hermitian=True)
    g = float(q @ W @ m / (q @ W @ q))
    x = lambda h: float((m - h * q) @ W @ (m - h * q))
    return {"m": m, "p": q, "V": V, "sd": np.sqrt(np.diag(V)), "g": g, "g_err": float((q @ W @ q) ** -0.5), "chi_right": x(1.0), "chi_scaled": x(g), "chi_flat": x(0.0), "dof": n - 1,
            "p_right": float(chi2.sf(x(1.0), n - 1)), "p_scaled": float(chi2.sf(x(g), n - 2)), "p_flat": float(chi2.sf(x(0.0), n - 1)), "z": (m - g * q) / np.sqrt(np.diag(V))}


def slope_xy(y, Vy, x, Vx):
    """y = s x + level with errors in both: minimum of chi2(s) = min_level r' (Vy + s^2 Vx)^-1 r (exact, no iteration) -> s, error (delta chi2 = 1), chi2."""
    n = len(x)
    K = 1e3 * (np.trace(Vy) + np.trace(Vx)) / n * np.ones((n, n))

    def f(s):
        r = y - s * x
        return float(r @ np.linalg.solve(Vy + s * s * Vx + K, r))
    grid = np.linspace(-3, 4, 71)
    j = int(np.argmin([f(s) for s in grid]))
    s = float(minimize_scalar(f, bounds=(grid[max(j - 1, 0)], grid[min(j + 1, 70)]), method="bounded", options={"xatol": 1e-6}).x)
    m = f(s)
    e = []
    for d in (1, -1):
        h = 0.02
        while f(s + d * h) < m + 1 and h < 20:
            h *= 1.5
        e.append(abs(brentq(lambda q: f(q) - m - 1, s, s + d * h) - s) if f(s + d * h) > m + 1 else np.inf)
    return s, float(np.mean(e)), m


def colour_scale(meta):
    """Per star: sums for the scale of epoch BP-RP against its own colour-G relation in each time block."""
    try:
        dg = pf.prep(meta)[0]
        _, ph = c1_pilot.load_star(meta.source_id)
    except c1_fit.FitError:
        return None
    t = dg.groupby("transit_id").first()
    ec = c1_colour.epoch_colour(ph).reindex(t.index)
    x = t.C_G - t.C_G.mean()
    ok = np.isfinite(ec.C) & np.isfinite(ec.sC) & (ec.sC > 0) & np.isfinite(x)
    r = (ec.C - t.C_G)[ok]
    s = 1.4826 * np.median(np.abs(r - r.median()))
    ok &= (ec.C - t.C_G - r.median()).abs() < 4 * max(s, 1e-3)
    k = np.clip(np.digitize(t.t_yr[ok], np.linspace(*c.EDGE, c.NT + 1)) - 1, 0, c.NT - 1)
    w = 1 / (ec.sC[ok] ** 2 + s ** 2)
    f = lambda q: np.bincount(k, q, c.NT)
    return f(w), f(w * x[ok]), f(w * (ec.C[ok] - t.C_G[ok].mean())), f(w * x[ok] ** 2), f(w * x[ok] * (ec.C[ok] - t.C_G[ok].mean()))


def main(procs):
    z, J = np.load(c.NPZ), json.loads(c.OUT.read_text())
    F, b, p = z["F"], z["b"], z["p"]
    n, k = z["bi"].shape[:2]
    Fi, bi, pi = z["Fi"].astype(float).reshape(n * k, c.NS, c.NS), z["bi"].reshape(n * k, c.NS), z["pi"].reshape(n * k, c.NS)
    o = {}
    for lab in ("time", "row"):
        for v in (1, 2):
            r = joint(Fi, bi, pi, 1.0, (lab, v))["g"]
            i, q = joint(Fi, bi, pi, r, (lab, v)), joint(F, b, p, r, (lab, v))
            pre = f"{lab}{v}_"
            read = "RIGHT" if q["p_right"] > 0.01 else "SCALED" if q["p_scaled"] > 0.01 else "SHAPE"
            o.update({pre + "ratio": r, pre + "reading": read, pre + "same_as_pf17": read == J[f"c1_pf17_{lab}{v}_reading"], pre + "injection_p": i["p_right"],
                      pre + "injection_rms": float(np.sqrt(np.mean(((i["m"] - i["p"]) / q["sd"]) ** 2))),
                      **{pre + a: q[a] for a in ("g", "g_err", "chi_right", "chi_scaled", "chi_flat", "dof")}, pre + "n_off": int((np.abs(q["z"]) > 3).sum()),
                      pre + "measured": (q["m"] / -1e3).tolist(), pre + "column": (q["p"] / -1e3).tolist(), pre + "sd": (q["sd"] / 1e3).tolist(), pre + "cov": (q["V"] / 1e6).tolist()})
    rng = np.random.default_rng(9)
    for v in (1, 2):                                       # slope_xy on simulated curves with Cepheid-like errors
        x = np.array(o[f"time{v}_measured"]) - np.array(o[f"time{v}_column"])
        Vx = np.array(o[f"time{v}_cov"])
        Lx = np.linalg.cholesky(Vx + 1e-12 * np.eye(c.NT))
        for s in (0.0, 0.5, 1.0, 1.5):
            a = np.array([slope_xy(s * x + 1.4 * Lx @ rng.normal(size=c.NT), 1.96 * Vx, x + Lx @ rng.normal(size=c.NT), Vx) for _ in range(300)])
            o[f"slope_test{v}_s{s}"] = [round(float(q), 3) for q in (a[:, 0].mean(), a[:, 0].std(), np.median(a[:, 1]))]
    s = pd.read_csv(c.ROOT / pf.SAMPLE, dtype={"source_id": "int64"})
    q = [u for u in pf._pool(colour_scale, p15._ns(s), procs) if u]
    w, sx, sy, xx, xy = (np.array([u[j] for u in q]) for j in range(5))
    with np.errstate(all="ignore"):
        Sxx, Sxy = np.nan_to_num(xx - sx ** 2 / w), np.nan_to_num(xy - sx * sy / w)   # an offset per star and block is free
    a = Sxy.sum(0) / Sxx.sum(0)
    e = np.sqrt(((Sxy - a * Sxx) ** 2).sum(0)) / Sxx.sum(0)
    o["colour_scale"], o["colour_scale_err"] = a.tolist(), e.tolist()
    o["colour_scale_max_dev"] = float(np.abs(a / np.average(a, weights=Sxx.sum(0)) - 1).max())
    o = {f"c1_pf17b_{a}": b for a, b in o.items()}
    OUT.write_text(json.dumps(o, indent=1))
    print(json.dumps({a[9:]: ([round(u, 3) for u in b] if isinstance(b, list) else round(b, 4) if isinstance(b, float) else b) for a, b in o.items() if not a.endswith("cov")}, default=str))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--procs", type=int, default=4)
    main(ap.parse_args().procs)
