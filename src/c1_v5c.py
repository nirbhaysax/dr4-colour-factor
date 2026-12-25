"""c1_v5c.py: Version 5, third design (QUESTION.md): do Magellanic Cepheids show the RR Lyrae mismatch with colour_factor_al, time block by time block?
Changes from c1_v5b.py answer review 009 round 2. The per-star reduction is c1_v5b.reduce (unchanged).
  reduce   needs the freeze and the downloaded Cepheids -> data/derived/c1_v5b.npz (no result is printed)
  summary  needs the freeze -> results/c1_v5c.json with the pre-set reading
  standin  RR Lyrae with 14.5 <= G < 17 as "Cepheids", the other RR Lyrae as reference: test of the code
  power    how often each reading comes out for a true s of 0, 0.3, 0.5, 0.7, 1 and for a different pattern of equal size (simulated curves) -> results/c1_v5c_power.json
Usage: python src/c1_v5c.py STEP [--procs 4]"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2

sys.path.insert(0, str(Path(__file__).resolve().parent))
import c1_pf17 as c  # noqa: E402
import c1_postfreeze as pf  # noqa: E402
import c1_v5 as v5a  # noqa: E402
import c1_v5b as v5b  # noqa: E402
import v5_common as v5  # noqa: E402
from c1_pf17b import joint, slope_xy  # noqa: E402

ROOT, CONV = v5.ROOT, v5b.CONV
N_PATCH = (5, 2)                                         # sky patches per Cloud: 5 in RA x 2 in Dec, equal numbers of stars


def curve(F, b, p, ix, k, v, r):
    q = joint(F[ix, k], b[ix, k], p[ix, k], r, ("time", v))
    return (q["m"] - q["p"]) / -1e3, q["V"] / 1e6, q


def atten(F, b, p, ix, v):
    """Attenuation of the stars ix from their own injections."""
    f = lambda a: a[ix][:, 5:].reshape(-1, *a.shape[2:])
    r = joint(f(F), f(b), f(p), 1.0, ("time", v))["g"]
    return r, joint(f(F), f(b), f(p), r, ("time", v))


def jack(x):
    x = np.asarray(x, float)
    return float(np.sqrt((len(x) - 1) / len(x) * ((x - x.mean()) ** 2).sum()))


def jack_time(y, Vy, x, Vx):
    """s with each time block left out."""
    o = []
    for j in range(len(x)):
        k = np.arange(len(x)) != j
        o.append(slope_xy(y[k], Vy[np.ix_(k, k)], x[k], Vx[np.ix_(k, k)])[0])
    return jack(o)


def read(q):
    """q[v] = dict(s, e, p_shape, p_right). The rule of QUESTION.md, third design, for one conversion."""
    V = (1, 2)
    if all(q[v]["s"] >= 3 * q[v]["e"] and q[v]["e"] <= 0.25 for v in V):
        size = all(q[v]["s"] + 2 * q[v]["e"] >= 0.7 and q[v]["s"] - 2 * q[v]["e"] <= 1.3 for v in V)
        return "SAME MISMATCH" if size and all(q[v]["p_shape"] > 0.001 for v in V) else "RELATED MISMATCH"
    if all(abs(q[v]["s"]) <= 2 * q[v]["e"] and q[v]["e"] <= 0.15 and q[v]["p_right"] > 0.001 for v in V):
        return "COLUMN RIGHT FOR CEPHEIDS"
    if all(q[v]["p_right"] <= 0.001 and q[v]["p_shape"] <= 0.001 for v in V):
        return "OTHER MISMATCH"
    return "INCONCLUSIVE"


def summary(s, ref):
    z = np.load(v5b.npz())
    S = s.set_index("source_id").reindex(z["sid"])
    prim = (S.primary == 1).to_numpy()
    F, b, p = (z[k].astype(float) for k in "Fbp")
    m = np.where(prim)[0]
    n_cell = S[prim].groupby("band").size().reindex(sorted(s[s.primary == 1].band.unique())).fillna(0)
    o = {"n_planned": int(s.primary.sum()), "n_primary": len(m), "n_min_cell": int(n_cell.min())}
    enough = n_cell.min() >= v5a.MIN_CELL and len(m) >= v5a.MIN_FRAC * s.primary.sum()
    reg, gb = S.region.to_numpy(), S.gbin.to_numpy()
    patch = np.full(len(S), -1)
    for j, R in enumerate(sorted(set(reg[m]))):
        k = m[reg[m] == R]
        a = pd.qcut(S.ra.to_numpy()[k], N_PATCH[0], labels=False)
        for i in range(N_PATCH[0]):
            kk = k[a == i]
            patch[kk] = 100 * j + 10 * i + pd.qcut(S.dec.to_numpy()[kk], N_PATCH[1], labels=False)
    ex = S.excess_resid.to_numpy()
    hi = ex > S.band.map(S[prim].groupby("band").excess_resid.median()).to_numpy()
    ctl, Q = {}, {k: {} for k in CONV}
    for v in (1, 2):
        r, i = atten(F, b, p, m, v)
        x, Vx = ref(v)
        o[f"ratio{v}"] = r
        for k, name in enumerate(CONV):
            y, Vy, q = curve(F, b, p, m, k, v, r)
            sl, e0, x2 = slope_xy(y, Vy, x, Vx)
            if k == 0:                                     # extra error of stars that share scans; relative size taken over for the other conversions
                jt = jack_time(y, Vy, x, Vx)
                jp = jack([slope_xy(*curve(F, b, p, m[patch[m] != g], 0, v, r)[:2], x, Vx)[0] for g in sorted(set(patch[m]))])
                infl, infl_p = max(1.0, jt / e0, jp / e0), max(1.0, jp / e0)
                sd = q["sd"]
                # inflation for "measured = column", from the patch jackknife of the scale g of the column itself (no RR Lyrae in it; review 009 r3)
                gj = jack([curve(F, b, p, m[patch[m] != h], 0, v, r)[2]["g"] for h in sorted(set(patch[m]))])
                infl_c = max(1.0, gj / q["g_err"])
                o.update({f"s_err_gls{v}": e0, f"s_err_time_jack{v}": jt, f"s_err_patch_jack{v}": jp, f"D{v}": y.tolist(), f"D{v}_sd": np.sqrt(np.diag(Vy)).tolist(),
                          f"measured{v}": (q["m"] / -1e3).tolist(), f"column{v}": (q["p"] / -1e3).tolist(), f"g_scaled{v}": q["g"], f"g_scaled{v}_err": q["g_err"],
                          f"chi_right{v}": q["chi_right"], f"chi_scaled{v}": q["chi_scaled"], f"chi_flat{v}": q["chi_flat"]})
            Q[name][v] = {"s": sl, "e": e0 * infl, "p_shape": float(chi2.sf(x2 / infl_p ** 2, c.NT - 2)), "p_right": float(chi2.sf(q["chi_right"] / infl_c ** 2, c.NT - 1))}
            o.update({f"{a}_{name}{v}": u for a, u in Q[name][v].items()})
            o[f"chi2_{name}{v}"] = x2
        sh = joint(F[m, 4], b[m, 4], p[m, 0], 1.0, ("time", v))
        o[f"shuffle_p{v}"] = sh["p_flat"]
        w = np.abs(i["m"] - i["p"]) / sd
        o[f"injection_rms{v}"], o[f"injection_max{v}"] = float(np.sqrt((w ** 2).mean())), float(w.max())
        ctl[f"i_shuffle{v}"], ctl[f"ii_injection{v}"] = sh["p_flat"] > 0.001, o[f"injection_rms{v}"] <= 0.75 and w.max() <= 2.0
        # (iii), (iv): slope of the DIFFERENCE of two groups' curves on the RR Lyrae curve = s_a - s_b, so the reference's error cancels; own attenuation
        # per group; Clouds compared within each G bin
        for name, G, bins in (("iii_clouds", reg == "LMC", sorted(set(gb[m]))), ("iv_blend", hi, [None])):
            d, w = [], []
            for B in bins:
                h = prim & ((gb == B) if B is not None else True)
                ia, ib = np.where(h & G)[0], np.where(h & ~G)[0]
                ra, rb = atten(F, b, p, ia, v)[0], atten(F, b, p, ib, v)[0]

                def diff(g):                               # g: sky patch left out (None: all stars)
                    (ya, Va), (yb, Vb) = (curve(F, b, p, u[patch[u] != g] if g is not None else u, 0, v, t)[:2] for u, t in ((ia, ra), (ib, rb)))
                    return ya - yb, Va + Vb
                yd, Vd = diff(None)
                q = slope_xy(yd, Vd, x, 0 * Vx)
                e = max(q[1], jack_time(yd, Vd, x, 0 * Vx), jack([slope_xy(*diff(g), x, 0 * Vx)[0] for g in sorted(set(patch[np.r_[ia, ib]]))]))
                d.append(q[0]); w.append(e ** -2)
            d, w = np.array(d), np.array(w)
            o[f"{name}{v}"], o[f"{name}{v}_err"] = float((w * d).sum() / w.sum()), float(w.sum() ** -0.5)
            ctl[f"{name}{v}"] = abs(o[f"{name}{v}"]) < 3 * o[f"{name}{v}_err"]
    R = {k: read(Q[k]) for k in CONV}
    o.update({f"control_{k}": int(u) for k, u in ctl.items()}, **{f"reading_{k}": u for k, u in R.items()})
    o["reading"] = ("NO READING (too few stars)" if not enough else "INCONCLUSIVE (control failed)" if not all(ctl.values()) else
                    R["map"] if len(set(R.values())) == 1 else "INCONCLUSIVE (depends on the colour conversion)")
    o = {f"c1_v5c_{k}": u for k, u in o.items()}
    (ROOT / f"results/c1_v5c{v5b.SUF['s']}.json").write_text(json.dumps(o, indent=1))
    return o


def rrl_ref(ix=None):
    """PF17b: all 54 columns together. ix(sid) -> indices of the stars to use."""
    z, J = np.load(c.NPZ), json.loads((ROOT / "results/c1_pf17b.json").read_text())
    ix = np.arange(len(z["sid"])) if ix is None else ix(z["sid"])
    F, b, p = z["F"][ix], z["b"][ix], z["p"][ix]

    def f(v):
        q = joint(F, b, p, J[f"c1_pf17b_time{v}_ratio"], ("time", v))
        return (q["m"] - q["p"]) / -1e3, q["V"] / 1e6
    return f


def power(n=400):
    """Curves only: Cepheid covariance = that of RR Lyrae with 14.5 <= G < 17 (stand-in) x (expected Cepheid / RR Lyrae error)^2 of results/c1_v5_power.json."""
    rng = np.random.default_rng(11)
    S = json.loads((ROOT / "results/c1_v5_power.json").read_text())
    z = np.load(ROOT / "data/derived/c1_v5b_standin.npz")
    F, b, p = (z[k].astype(float) for k in "Fbp")
    ix, ref, o = np.arange(len(F)), rrl_ref(), {}
    D = {}
    for v in (1, 2):
        x, Vx = ref(v)
        Vy = curve(F, b, p, ix, 0, v, 1.0)[1] * S[f"c1_v5p_scale{v}"] ** 2
        D[v] = (x, Vx, Vy, *(np.linalg.cholesky(M + 1e-12 * np.eye(c.NT)) for M in (Vx, Vy)))
    for lab, tr in [(f"s={s}", s) for s in (0.0, 0.3, 0.5, 0.7, 1.0)] + [("other pattern", None)]:
        cnt, se = {}, []
        for _ in range(n):
            q = {}
            for v in (1, 2):
                x, Vx, Vy, Lx, Ly = D[v]
                t = tr * x if tr is not None else rng.permutation(x)
                xo, y = x + Lx @ rng.normal(size=c.NT), t + Ly @ rng.normal(size=c.NT)
                s, e, x2 = slope_xy(y, Vy, xo, Vx)
                e = max(e, jack_time(y, Vy, xo, Vx))
                K = 1e3 * np.trace(Vy) / c.NT * np.ones((c.NT, c.NT))
                q[v] = {"s": s, "e": e, "p_shape": float(chi2.sf(x2, c.NT - 2)), "p_right": float(chi2.sf(y @ np.linalg.solve(Vy + K, y), c.NT - 1))}
                se.append(e)
            k = read(q)
            cnt[k] = cnt.get(k, 0) + 1
        o[f"c1_v5cp_{lab}"] = {k: round(u / n, 3) for k, u in sorted(cnt.items(), key=lambda t: -t[1])}
        o[f"c1_v5cp_{lab}_median_err"] = round(float(np.median(se)), 3)
    (ROOT / "results/c1_v5c_power.json").write_text(json.dumps(o, indent=1))
    print(json.dumps(o, indent=1))


def show(o):
    print(json.dumps({k[7:]: (round(x, 3) if isinstance(x, float) else x) for k, x in o.items() if not isinstance(x, list)}))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=("reduce", "summary", "standin", "power"))
    ap.add_argument("--procs", type=int, default=4)
    a = ap.parse_args()
    if a.step == "standin":
        v5b.SUF["s"] = "_standin"
        s = pd.read_csv(ROOT / pf.SAMPLE, dtype={"source_id": "int64"})
        s = s[(s.phot_g_mean_mag >= 14.5) & (s.phot_g_mean_mag < 17)].reset_index(drop=True)
        s["region"], s["primary"] = np.where(s.index % 2, "LMC", "SMC"), 1
        s["gbin"] = np.where(s.phot_g_mean_mag < 16, "14.5-16", "16-17")
        s["band"], s["excess_resid"] = s.region + "_" + s.gbin, np.random.default_rng(1).normal(size=len(s))
        used = set(s.source_id)
        if not v5b.npz().exists():
            v5b.reduce(s, a.procs)
        show(summary(s, rrl_ref(lambda sid: np.array([j for j, q in enumerate(sid) if q not in used]))))
    elif a.step == "power":
        power()
    else:
        v5.require_frozen()
        S = pd.read_csv(ROOT / v5.SAMPLE, dtype={"source_id": "int64"})
        v5b.reduce(S, a.procs) if a.step == "reduce" else show(summary(S, rrl_ref()))
