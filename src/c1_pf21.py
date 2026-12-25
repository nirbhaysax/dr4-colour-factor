"""c1_pf21.py: PF21 of notes/c1-postfreeze-checks.md: is measured - column of the constant stars (src/c1_static.py) equal to AGIS's colour term A (Hernandez et al. 2026, Fig. B.3)? EXPLORATORY.
Usage: python src/c1_pf21.py [--procs 4] [--sets 40] -> results/c1_pf21.json"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import c1_pf15 as p15  # noqa: E402
import c1_pf17 as c17  # noqa: E402
import c1_static as t  # noqa: E402
import pc1_refit  # noqa: E402
from c1_pf14 import ccd_row  # noqa: E402
from c1_pf17b import joint  # noqa: E402
from c1_postfreeze import _pool  # noqa: E402

ROOT, NT = t.ROOT, t.NT


def extra(d, dnu):
    """The projected 'positions' of term A alone for one star: d with w replaced by (A x) goes through the SAME weights and nuisance terms as the real data (noise values fixed from the real fit)."""
    a = np.full(len(d), 0.0)
    a[:] = p15.a_of(d, d["wc"].to_numpy())
    return -1e3 * a                                                          # cf units (cf = -1e3 colour_factor_al), as the column


def reduce_with_A(d, dnu):
    """c1_static.reduce_star, and beside it the same projection for the vector A in place of the column's transit part."""
    keep = {}
    orig = t._block_gls

    r = t.reduce_star(d, dnu)
    if r is None:
        return None
    # second pass with the noise values of the first: put A into the place of the positions
    q = d.copy()
    F, b, p, eps, tau, n = r
    x = dnu * 1e-3
    cf, fov = q["cf"].to_numpy(), q["fov"].to_numpy()
    cfbar = q.groupby("transit_id")["cf"].transform("mean").to_numpy()
    N = [pc1_refit.design(q)] + [((cf - cfbar) * x * (fov == f))[:, None] for f in (1, 2)]
    for f in (1, 2):
        for w in np.unique(q["wc"]):
            m = (fov == f) & (q["wc"].to_numpy() == w)
            if q.loc[m, "transit_id"].nunique() >= 3:
                N.append(m.astype(float)[:, None])
    N = np.hstack(N)
    st, sig2 = t._starts(q["transit_id"].to_numpy()), q["sigma"].to_numpy() ** 2
    blk = np.clip(np.digitize(q["t_yr"], np.linspace(*t.EDGE, NT + 1)) - 1, 0, NT - 1)
    row = ccd_row(q["transit_id"]) - c17.row_min
    S, i = np.zeros((len(q), t.NS)), np.arange(len(q))
    S[i, (fov - 1) * NT + blk] = x
    S[i, 2 * NT + (fov - 1) * t.NR + row] = x
    n0 = [k for k in range(N.shape[1]) if np.any(N[:, k] != 0)]
    X = np.column_stack([N[:, n0], S, extra(q, dnu) * x, cfbar * x])
    w = 1 / (sig2 + eps ** 2)
    a = np.add.reduceat(X * w[:, None], st)
    k = tau ** 2 / (1 + tau ** 2 * np.add.reduceat(w, st))
    Q = (X * w[:, None]).T @ X - (a * k[:, None]).T @ a
    m = len(n0)
    Q[5, 5] += 1 / t.NU_ERR ** 2
    R = Q[m:, m:] - Q[m:, :m] @ np.linalg.solve(Q[:m, :m], Q[:m, m:])
    s = slice(0, t.NS)
    return F, b, p, R[s, s], R[s, t.NS], R[s, t.NS + 1]


def real(a):
    sid, bprp = a
    tr = pd.read_csv(t.PARTS / f"{sid}_astrometry.csv", dtype={"source_id": "int64", "transit_id": "int64"})
    r = reduce_with_A(t.ccd(tr), float(t.NU_OF(bprp) - 1.43))
    return None if r is None else (sid, *r)


def fake(a):
    """as c1_static.fake with s = 0: a constant star made from the epochs of an RR Lyrae, the column is the truth"""
    sid, seed = a
    rng = np.random.default_rng(seed)
    d = t.ccd(pd.read_csv(ROOT / f"data/raw/c1_full_epoch_parts/{sid}_astrometry.csv", dtype={"source_id": "int64", "transit_id": "int64"}))
    dnu = 0.111
    _, g = np.unique(d["transit_id"], return_inverse=True)
    th = np.deg2rad(d["theta_deg"])
    d["w"] = 0.3 * np.sin(th) - 0.2 * np.cos(th) + 0.5 * d["pal"] + d["t_yr"] * np.sin(th) + d["cf"] * 1e-3 * dnu + 0.05 * rng.normal(size=g.max() + 1)[g] + rng.normal(size=len(d)) * np.hypot(d["sigma"], 0.13)
    r = reduce_with_A(d, dnu + 0.012 * rng.normal())
    return None if r is None else (sid, *r)


def curves(r):
    F, b, p, FA, bA, pA = (np.array([x[j] for x in r]) for j in range(1, 7))
    ref, o = t.rrl(), {}
    for v in (1, 2):
        q, qa = joint(F, b, p, 1.0, ("time", v)), joint(FA, bA, pA, 1.0, ("time", v))
        m, col, V, A = q["m"] / -1e3, q["p"] / -1e3, q["V"] / 1e6, qa["m"] / -1e3
        D, x = m - col, ref[v][0]
        sets = {"a": [A], "au": [A, col], "as": [A, x], "aus": [A, col, x], "u": [col], "s": [x]}
        e = {}
        for k, cols in sets.items():
            c, er, x2 = t.fit_s(D, V + 1e-6 * np.eye(NT), cols)
            jk = np.array([t.fit_s(D[z], V[np.ix_(z, z)] + 1e-6 * np.eye(NT - 1), [y[z] for y in cols])[0] for z in (np.arange(NT) != j for j in range(NT))])
            e[k] = {"est": c.tolist(), "jack": np.sqrt((NT - 1) / NT * ((jk - jk.mean(0)) ** 2).sum(0)).tolist(), "chi2": x2}
        o[v] = {"fits": e, "A": A.tolist(), "D": D.tolist(), "sd": np.sqrt(np.diag(V)).tolist(), "rms_A": float(A.std()), "corr_D_A": float(np.corrcoef(D, A)[0, 1]), "corr_A_column": float(np.corrcoef(A, col)[0, 1]),
                "corr_A_rrl": float(np.corrcoef(A, x)[0, 1])}
    return o


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--procs", type=int, default=4)
    ap.add_argument("--sets", type=int, default=40)
    a = ap.parse_args()
    c = pd.read_csv(t.CAND, dtype={"source_id": "int64"})
    c = c[c.passes & (c.bp_rp < 1)]
    o = curves([x for x in _pool(real, list(zip(c.source_id, c.bp_rp)), a.procs) if x])
    S = pd.read_csv(ROOT / "data/derived/c1_full_analysis_sample.csv", dtype={"source_id": "int64"})
    S = S[(S.phot_g_mean_mag > 15) & (S.phot_g_mean_mag < 16.5)].source_id.to_numpy()
    null = []
    for k in range(a.sets):
        pick = np.random.default_rng(900 + k).choice(S, len(c), replace=False)
        null.append(curves([x for x in _pool(fake, [(i, 10_000 * (k + 1) + j) for j, i in enumerate(pick)], a.procs) if x]))
    out = {"n_stars": len(c), "n_made_sets": len(null)}
    for v in (1, 2):
        for k in o[v]["fits"]:
            q = np.array([n[v]["fits"][k]["est"] for n in null])
            err = np.maximum(q.std(0, ddof=1), o[v]["fits"][k]["jack"])
            out[f"f{v}_{k}"] = [(round(float(e), 3), round(float(s), 3)) for e, s in zip(o[v]["fits"][k]["est"], err)]
            out[f"f{v}_{k}_chi2"] = round(o[v]["fits"][k]["chi2"], 1)
            out[f"f{v}_{k}_made_mean"] = np.round(q.mean(0), 3).tolist()
            out[f"f{v}_{k}_made_scatter"] = np.round(q.std(0, ddof=1), 3).tolist()
        out.update({f"f{v}_{k}": o[v][k] for k in ("rms_A", "corr_D_A", "corr_A_column", "corr_A_rrl", "A", "D", "sd")})
    q = [out[f"f{v}_a"][0] for v in (1, 2)]
    out["reading"] = "COLUMN LEAVES OUT TERM A" if all(x >= 3 * e and abs(x - 1) <= 2 * e for x, e in q) else "COLUMN CONTAINS TERM A" if all(x + 2 * e < 1 and abs(x) <= 2 * e for x, e in q) else "CANNOT TELL"
    (ROOT / "results/c1_pf21.json").write_text(json.dumps(out, indent=1))
    print(json.dumps({k: x for k, x in out.items() if not (isinstance(x, list) and len(x) > 6)}, indent=1))
