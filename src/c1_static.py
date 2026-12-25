"""c1_static.py: Version 6 draft (QUESTION.md): do CONSTANT stars that DR4 measured with the default colour (nu_eff = 1.43) show the RR Lyrae mismatch with colour_factor_al?
Per star: AF CCDs used by AGIS, clean flags, ungated; positions w = star terms - C_true(t) (nu_true - 1.43). Star terms N: position, parallax, motion, the published colour column with a tight prior (nu_true known to
0.012 um^-1), one offset per field and window class (level free), the CCD-to-CCD part per field. Noise per CCD and per transit by REML with the column's transit part in the model. Shared columns as src/c1_pf17.py:
-(nu_true - 1.43) x [field, 20 time blocks] and x [field, 7 CCD rows]; the column goes through the same fit.
  reduce [--real DIR]   data/raw/static_epoch_parts/<source_id>_astrometry.csv -> data/derived/c1_static.npz
  simulate             the same chain on made data: scan geometry, errors and column of real RR Lyrae epochs, a constant star with nu_true - nu_used = +0.14 and s x (RR Lyrae mismatch) added to the column
  summary              results/c1_static.json with the reading of the draft
Usage: python src/c1_static.py STEP [--procs 4]"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2

sys.path.insert(0, str(Path(__file__).resolve().parent))
import c1_pf15 as p15  # noqa: E402
import c1_pf17 as c17  # noqa: E402
import pc1_refit  # noqa: E402
from c1_pf14 import ccd_row  # noqa: E402
from c1_pf17b import joint  # noqa: E402
from flare_fit import _block_gls, _fit_noise, _starts  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
PARTS, CAND = ROOT / "data/raw/static_epoch_parts", ROOT / "data/raw/static_candidates.csv"
NPZ, OUT = ROOT / "data/derived/c1_static.npz", ROOT / "results/c1_static.json"
NT, NR, EDGE, NS, NU_ERR = c17.NT, c17.NR, c17.EDGE, c17.NS, 0.012e-3        # um^-1 -> nm^-1, the unit of the colour column
NU_OF = lambda c: 1.76 - 1.61 / np.pi * np.arctan(0.531 * np.asarray(c, float)) - 0.010
CLIP = 5.0


def ccd(tr):
    d = pc1_refit.ccd_table(tr)
    t = tr.set_index("transit_id")
    gates = {tid: pc1_refit.parse_array(g) for tid, g in zip(tr["transit_id"], tr["gates"])}
    d["gate"] = [gates[a][k] if k < len(gates[a]) else np.nan for a, k in zip(d["transit_id"], d["ccd"])]
    d["wc"] = t["g_class"].reindex(d["transit_id"]).to_numpy()
    d["fov"] = 1 + ((d["transit_id"].to_numpy().astype(np.int64) >> 15) & 3)
    k = d["used"] & d["ccd_ok"] & d["transit_ok"] & np.isfinite(d["w"]) & np.isfinite(d["sigma"]) & np.isfinite(d["cf"]) & (d["gate"].fillna(0) == 0)
    return d[k].sort_values(["transit_id", "ccd"]).reset_index(drop=True)


def reduce_star(d, dnu):
    """d: clean CCD table; dnu = nu_true - nu_used (um^-1) -> F, b, p in cf units (cf = -1e3 colour_factor_al), as c1_pf17.reduce_fit."""
    x = dnu * 1e-3
    keep = np.ones(len(d), bool)
    for _ in range(8):
        q = d[keep]
        if q["transit_id"].nunique() < 30:
            return None
        cf, fov = q["cf"].to_numpy(), q["fov"].to_numpy()
        cfbar = q.groupby("transit_id")["cf"].transform("mean").to_numpy()
        N = [pc1_refit.design(q)] + [((cf - cfbar) * x * (fov == f))[:, None] for f in (1, 2)]
        for f in (1, 2):
            for w in np.unique(q["wc"]):
                m = (fov == f) & (q["wc"].to_numpy() == w)
                if q.loc[m, "transit_id"].nunique() >= 3:
                    N.append(m.astype(float)[:, None])
        N = np.hstack(N)
        G = np.column_stack([cfbar * x * (fov == f) for f in (1, 2)])
        A = np.column_stack([N, G])
        y, sig2, st = q["w"].to_numpy(), q["sigma"].to_numpy() ** 2, _starts(q["transit_id"].to_numpy())
        lin = [k for k in range(A.shape[1]) if np.any(A[:, k] != 0)]
        A = A[:, lin]
        eps, tau2 = _fit_noise(A, y, st, sig2, "free", 0.05)
        par = _block_gls(A, y, st, sig2 + eps ** 2, tau2, prior_sigma=NU_ERR)[0]
        z = np.abs(y - A @ par) / np.sqrt(sig2 + eps ** 2 + tau2)
        if (z < CLIP).all():
            break
        keep[np.flatnonzero(keep)[z >= CLIP]] = False
    blk = np.clip(np.digitize(q["t_yr"], np.linspace(*EDGE, NT + 1)) - 1, 0, NT - 1)
    row = ccd_row(q["transit_id"]) - c17.row_min
    S, i = np.zeros((len(q), NS)), np.arange(len(q))
    S[i, (fov - 1) * NT + blk] = x
    S[i, 2 * NT + (fov - 1) * NR + row] = x
    n0 = [k for k in range(N.shape[1]) if np.any(N[:, k] != 0)]
    X = np.column_stack([N[:, n0], S, G, y])
    w = 1 / (sig2 + eps ** 2)
    a = np.add.reduceat(X * w[:, None], st)
    k = tau2 / (1 + tau2 * np.add.reduceat(w, st))
    Q = (X * w[:, None]).T @ X - (a * k[:, None]).T @ a
    n = len(n0)
    Q[5, 5] += 1 / NU_ERR ** 2
    R = Q[n:, n:] - Q[n:, :n] @ np.linalg.solve(Q[:n, :n], Q[:n, n:])
    s = slice(0, NS)
    return R[s, s], R[s, NS + 2], R[s, NS:NS + 2].sum(1), float(eps), float(np.sqrt(tau2)), int(q["transit_id"].nunique())


def real(a):
    sid, bprp = a
    f = PARTS / f"{sid}_astrometry.csv"
    if not f.exists():
        return None
    tr = pd.read_csv(f, dtype={"source_id": "int64", "transit_id": "int64"})
    nu = pd.to_numeric(tr["nu_eff_used_in_astrometry"], errors="coerce").dropna()
    if len(nu) == 0 or abs(nu.median() - 1.43) > 1e-4 or nu.std() > 1e-4:
        return None
    dnu = float(NU_OF(bprp) - 1.43)
    try:
        r = reduce_star(ccd(tr), dnu)
    except np.linalg.LinAlgError:
        return None
    return None if r is None else (sid, dnu, *r)


def fake(a):
    """A constant star made from the epochs of a real RR Lyrae: its own scan geometry, errors and column; positions replaced."""
    sid, s, D, seed = a
    rng = np.random.default_rng(seed)
    f = ROOT / f"data/raw/c1_full_epoch_parts/{sid}_astrometry.csv"
    d = ccd(pd.read_csv(f, dtype={"source_id": "int64", "transit_id": "int64"}))
    dnu = 0.14
    blk = np.clip(np.digitize(d["t_yr"], np.linspace(*EDGE, NT + 1)) - 1, 0, NT - 1)
    extra = np.array([D[v - 1][b] for v, b in zip(d["fov"], blk)])                   # mas um
    tau = 0.05 * rng.normal(size=d["transit_id"].nunique())
    _, g = np.unique(d["transit_id"], return_inverse=True)
    th = np.deg2rad(d["theta_deg"])
    d["w"] = 0.3 * np.sin(th) - 0.2 * np.cos(th) + 0.5 * d["pal"] + d["t_yr"] * np.sin(th) + d["cf"] * 1e-3 * dnu - s * extra * dnu + tau[g] + rng.normal(size=len(d)) * np.hypot(d["sigma"], 0.05)
    r = reduce_star(d, dnu + 0.012 * rng.normal())
    return None if r is None else (sid, dnu, *r)


def rrl():
    J = json.loads((ROOT / "results/c1_pf17b.json").read_text())
    return {v: (np.array(J[f"c1_pf17b_time{v}_measured"]) - np.array(J[f"c1_pf17b_time{v}_column"]), np.array(J[f"c1_pf17b_time{v}_cov"])) for v in (1, 2)}


def fit_s(y, Vy, cols):
    """y = sum_k c_k cols_k + level -> estimates, errors, chi2 (errors of the reference curves not included)."""
    n = len(y)
    W = np.linalg.inv(Vy + 1e3 * np.trace(Vy) / n * np.ones((n, n)))
    A = np.column_stack(cols)
    C = np.linalg.inv(A.T @ W @ A)
    c = C @ A.T @ W @ y
    q = y - A @ c
    return c, np.sqrt(np.diag(C)), float(q @ W @ q)


def analyse(r, show=True, tag=""):
    F, b, p = (np.array([x[j] for x in r]) for j in (2, 3, 4))
    ref, o = rrl(), {"n_stars": len(r)}
    for v in (1, 2):
        q = joint(F, b, p, 1.0, ("time", v))
        m, col, V = q["m"] / -1e3, q["p"] / -1e3, q["V"] / 1e6
        D = m - col
        x, Vx = ref[v]
        Vt = V + Vx                                                             # reference error at s = 1
        c, e, x2 = fit_s(D, Vt, [x, col])
        jk = []
        for j in range(NT):
            k = np.arange(NT) != j
            jk.append(fit_s(D[k], Vt[np.ix_(k, k)], [x[k], col[k]])[0][0])
        jk = np.array(jk)
        ej = float(np.sqrt((NT - 1) / NT * ((jk - jk.mean()) ** 2).sum()))
        o.update({f"f{v}_measured": m.tolist(), f"f{v}_column": col.tolist(), f"f{v}_sd": np.sqrt(np.diag(V)).tolist(), f"f{v}_s": float(c[0]), f"f{v}_s_err_ls": float(e[0]), f"f{v}_s_err_jack": ej, f"f{v}_s_err": max(float(e[0]), ej),
                  f"f{v}_u": float(c[1]), f"f{v}_u_err": float(e[1]), f"f{v}_chi2": x2, f"f{v}_p": float(chi2.sf(x2, NT - 3)), f"f{v}_chi_right": q["chi_right"], f"f{v}_chi_scaled": q["chi_scaled"], f"f{v}_chi_flat": q["chi_flat"], f"f{v}_g": q["g"],
                  f"f{v}_corr_D_with_rrl": float(np.corrcoef(D, x)[0, 1])})
    s = [(o[f"f{v}_s"], o[f"f{v}_s_err"]) for v in (1, 2)]
    o["reading"] = ("COLUMN INCOMPLETE FOR ANY WRONG COLOUR" if all(a >= 3 * e and a + 2 * e >= 0.5 for a, e in s) else "ONLY VARYING STARS" if all(abs(a) <= 2 * e and e <= 0.15 for a, e in s) else "INCONCLUSIVE")
    if show:
        print(tag, {k: (np.round(x, 2).tolist() if isinstance(x, list) else round(x, 3) if isinstance(x, float) else x) for k, x in o.items()})
    return o


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=("simulate", "reduce", "summary"))
    ap.add_argument("--procs", type=int, default=4)
    ap.add_argument("--n", type=int, default=40, help="stars in the simulation")
    a = ap.parse_args()
    from c1_postfreeze import _pool  # noqa: E402
    if a.step == "simulate":
        S = pd.read_csv(ROOT / "data/derived/c1_full_analysis_sample.csv", dtype={"source_id": "int64"})
        S = S[(S.phot_g_mean_mag > 13.2) & (S.phot_g_mean_mag < 16.5)].sample(a.n, random_state=5)
        D = [rrl()[v][0] for v in (1, 2)]
        for s in (0.0, 1.0):
            r = [x for x in _pool(fake, [(i, s, D, 1000 + k) for k, i in enumerate(S.source_id)], a.procs) if x]
            analyse(r, tag=f"simulated, true s = {s}:")
    elif a.step == "reduce":
        c = pd.read_csv(CAND, dtype={"source_id": "int64"})
        c = c[c.passes]
        r = [x for x in _pool(real, list(zip(c.source_id, c.bp_rp)), a.procs) if x]
        np.savez_compressed(NPZ, **{k: np.array([x[j] for x in r]) for j, k in enumerate(("sid", "dnu", "F", "b", "p", "eps", "tau", "n_tr"))})
        print(len(r), "stars reduced")
    else:
        z = np.load(NPZ)
        r = [tuple(z[k][i] for k in ("sid", "dnu", "F", "b", "p")) for i in range(len(z["sid"]))]
        blue = [x for x in r if x[1] > 0]
        red = [x for x in r if x[1] < 0]
        o = {"blue": analyse(blue, tag="blue")}
        if len(red) >= 15:
            o["red"] = analyse(red, tag="red")
        OUT.write_text(json.dumps(o, indent=1))
