"""c1_v5b.py: Version 5, second design (QUESTION.md): do Magellanic Cepheids show the RR Lyrae mismatch with colour_factor_al, time block by time block?
  reduce   per star: PF17's reduced matrices for the conversions map, L, av0, av2 (real data), shuffled colours (map) and N_DRAWS injections (L)
           -> data/derived/c1_v5b.npz
  summary  -> results/c1_v5b.json with the pre-set reading
  standin  the same chain with RR Lyrae of 14.5 <= G < 17 as "Cepheids" and RR Lyrae outside that range as the reference (code test; no freeze needed)
reduce and summary refuse to run before the FROZEN VERSION 5 line. No result is printed by reduce.
Usage: python src/c1_v5b.py STEP [--procs 4]"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import c1_fit  # noqa: E402
import c1_fov_tests as ft  # noqa: E402
import c1_injection as inj  # noqa: E402
import c1_pf15 as p15  # noqa: E402
import c1_pf17 as c  # noqa: E402
import c1_pilot  # noqa: E402
import c1_postfreeze as pf  # noqa: E402
import c1_v4_spec as vs  # noqa: E402
import c1_v5 as v5a  # noqa: E402
import v5_common as v5  # noqa: E402

ROOT, SEED, CONV = v5.ROOT, 20270101, ("map", "L", "av0", "av2")
BIAS = 0.97                                              # mean s at s = 1 in results/c1_v5_power.json (both fields 0.972 / 0.973)
SUF = {"s": ""}
npz = lambda: ROOT / f"data/derived/c1_v5b{SUF['s']}.npz"
Z3 = lambda: (np.zeros((c.NS, c.NS)), np.zeros(c.NS), np.zeros(c.NS))


def one(args):
    meta, seed = args
    if not c1_pilot.has_star(meta.source_id):
        return None
    try:
        dg, dfo, flux, nu_used, eps = pf.prep(meta)
    except c1_fit.FitError:
        return None
    Ct = dg.groupby("transit_id")["C_G"].first()
    ok, av = Ct[np.isfinite(Ct)].to_numpy(), v5a.av_of(meta.region)
    NU = {"map": v5a.relation(av, ok), "L": vs.NU_L, "av0": v5a.relation(0.0, ok), "av2": v5a.relation(2 * av, ok)}
    sd = seed.spawn(c.N_DRAWS + 1)
    sh = dfo.copy()
    sh["C_G"] = sh["transit_id"].map(pd.Series(np.random.default_rng(sd[0]).permutation(Ct.to_numpy()), index=Ct.index))

    def fit(frame, nu, a=(flux, nu_used, eps)):
        c1_fit.nu_from_colour = nu
        try:
            f = ft.gsplit_fit(frame, *a)
            return Z3() if f is None or not {"x:gt1", "x:gt2"} <= set(f["names"]) else c.reduce_fit(f)[:3]
        finally:
            c1_fit.nu_from_colour = vs.NU_L
    R = [fit(dfo, NU[k]) for k in CONV] + [fit(sh, NU["map"])]
    if not R[0][0].any():
        return None
    try:
        st, tr = inj.star_setup(meta, exclude_gated=True)
        for s in sd[1:]:
            d = inj.simulate(st, tr["T3"], "resamp", 1.0, np.random.default_rng(s), fourier=False)
            d["g_class"] = d["fov"] * 10 + d["g_class"]
            R.append(fit(d, vs.NU_L, (st["flux"], st["nu_used"], st["eps_agis"])))
    except c1_fit.FitError:
        R = R[:5] + [Z3()] * c.N_DRAWS
    return (meta.source_id, *(np.array([x[j] for x in R], np.float32 if j == 0 else float) for j in range(3)))


def reduce(s, procs):
    r = [x for x in pf._pool(one, list(zip(p15._ns(s), np.random.SeedSequence(SEED).spawn(len(s)))), procs) if x]
    np.savez_compressed(npz(), **{k: np.array([x[j] for x in r]) for j, k in enumerate(("sid", "F", "b", "p"))})
    print(f"{len(r)} of {len(s)} stars reduced", flush=True)


def slope(y, Vy, x, Vx):
    """y = s x + level, both with errors -> (s / BIAS, error / BIAS, chi2)."""
    n = len(x)
    K, s = 1e3 * (np.trace(Vy) + np.trace(Vx)) / n * np.ones((n, n)), 1.0
    for _ in range(50):
        W = np.linalg.inv(Vy + s * s * Vx + K)
        A = np.column_stack([x, np.ones(n)])
        C = np.linalg.inv(A.T @ W @ A)
        s, lev = C @ A.T @ W @ y
    r = y - s * x - lev
    return float(s / BIAS), float(C[0, 0] ** 0.5 / BIAS), float(r @ W @ r)


def summary(s, ref):
    """ref(v) -> (D, covariance) of the RR Lyrae reference in mas um."""
    z = np.load(npz())
    S = s.set_index("source_id").reindex(z["sid"])
    prim = (S.primary == 1).to_numpy()
    n_cell = S[prim].groupby("band").size().reindex(sorted(s[s.primary == 1].band.unique())).fillna(0)
    F, b, p = (z[k].astype(float) for k in "Fbp")
    out = {"n_planned": int(s.primary.sum()), "n_primary": int(prim.sum()), "n_min_cell": int(n_cell.min())}
    enough = n_cell.min() >= v5a.MIN_CELL and prim.sum() >= v5a.MIN_FRAC * s.primary.sum()
    ctl, ok = {}, {k: {} for k in CONV}
    hi = (S.excess_resid > S.band.map(S[prim].groupby("band").excess_resid.median())).to_numpy()
    for v in (1, 2):
        m = np.where(prim)[0]
        fl = lambda a: a[m][:, 5:].reshape(-1, *a.shape[2:])
        i = c.curve_stats(fl(F), fl(b), fl(p), c.T, v, 1.0)
        r = i["g"]
        i = c.curve_stats(fl(F), fl(b), fl(p), c.T, v, r)

        def D(ix, k):
            q = c.curve_stats(F[ix, k], b[ix, k], p[ix, k], c.T, v, r)
            return (q["m"] - q["p"]) / -1e3, q["V"] / 1e6, q
        x, Vx = ref(v)
        for k, name in enumerate(CONV):
            y, Vy, q = D(m, k)
            sl, e, x2 = slope(y, Vy, x, Vx)
            ok[name][v] = (sl, e)
            out.update({f"s_{name}{v}": sl, f"s_{name}{v}_err": e, f"s_{name}{v}_chi2": x2})
            if name == "map":
                out.update({f"D{v}": y.tolist(), f"D{v}_sd": np.sqrt(np.diag(Vy)).tolist(), f"column{v}": (q["p"] / -1e3).tolist(), f"measured{v}": (q["m"] / -1e3).tolist(),
                            f"g_scaled{v}": q["g"], f"g_scaled{v}_err": q["g_err"], f"chi_right{v}": q["chi_right"], f"chi_scaled{v}": q["chi_scaled"], f"chi_flat{v}": q["chi_flat"]})
                sd = q["sd"]
        sh = c.curve_stats(F[m, 4], b[m, 4], p[m, 0], c.T, v, 1.0)
        out[f"ratio{v}"], out[f"shuffle_p{v}"] = r, sh["p_flat"]
        out[f"injection_rms{v}"] = float(np.sqrt(np.mean(((i["m"] - i["p"]) / sd) ** 2)))
        ctl[f"i_shuffle{v}"], ctl[f"ii_injection{v}"] = sh["p_flat"] > 0.001, out[f"injection_rms{v}"] <= 1
        for name, a in (("iii_clouds", (S.region == "LMC").to_numpy()), ("iv_blend", hi)):
            q1, q2 = (slope(*D(np.where(prim & t)[0], 0)[:2], x, Vx) for t in (a, ~a))
            out[f"{name}{v}_a"], out[f"{name}{v}_b"], out[f"{name}{v}_z"] = q1[:2], q2[:2], (q1[0] - q2[0]) / float(np.hypot(q1[1], q2[1]))
            ctl[f"{name}{v}"] = abs(out[f"{name}{v}_z"]) < 3

    def read(k):
        q = ok[k]
        above = all(q[v][0] >= 3 * q[v][1] for v in (1, 2))
        if above:
            return "SAME MISMATCH" if all(0.5 <= q[v][0] <= 1.5 for v in (1, 2)) else "PARTLY"
        return "COLUMN RIGHT FOR CEPHEIDS" if all(abs(q[v][0]) <= 2 * q[v][1] and q[v][1] <= 0.15 for v in (1, 2)) else "INCONCLUSIVE"
    R = {k: read(k) for k in CONV}
    out.update({f"control_{k}": int(x) for k, x in ctl.items()}, **{f"reading_{k}": x for k, x in R.items()})
    out["reading"] = ("NO READING (too few stars)" if not enough else "INCONCLUSIVE (control failed)" if not all(ctl.values()) else
                      R["map"] if len(set(R.values())) == 1 else "INCONCLUSIVE (depends on the colour conversion)")
    out = {f"c1_v5b_{k}": x for k, x in out.items()}
    (ROOT / f"results/c1_v5b{SUF['s']}.json").write_text(json.dumps(out, indent=1))
    return out


def rrl_ref(ix=None):
    z, J = np.load(c.NPZ), json.loads(c.OUT.read_text())
    ix = np.arange(len(z["sid"])) if ix is None else ix(z["sid"])

    def f(v):
        q = c.curve_stats(z["F"][ix], z["b"][ix], z["p"][ix], c.T, v, J[f"c1_pf17_time{v}_ratio"])
        return (q["m"] - q["p"]) / -1e3, q["V"] / 1e6
    return f


def show(o):
    print(json.dumps({k[7:]: (round(x, 3) if isinstance(x, float) else x) for k, x in o.items() if not isinstance(x, list) or len(x) < 3}))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=("reduce", "summary", "standin"))
    ap.add_argument("--procs", type=int, default=4)
    a = ap.parse_args()
    if a.step == "standin":
        SUF["s"] = "_standin"
        s = pd.read_csv(ROOT / pf.SAMPLE, dtype={"source_id": "int64"})
        s = s[(s.phot_g_mean_mag >= 14.5) & (s.phot_g_mean_mag < 17)].reset_index(drop=True)
        s["region"], s["primary"] = np.where(s.index % 2, "LMC", "SMC"), 1
        s["band"], s["excess_resid"] = s.region + "_x", np.random.default_rng(1).normal(size=len(s))
        used = set(s.source_id)
        reduce(s, a.procs)
        show(summary(s, rrl_ref(lambda sid: np.array([j for j, q in enumerate(sid) if q not in used]))))
    else:
        v5.require_frozen()
        S = pd.read_csv(ROOT / v5.SAMPLE, dtype={"source_id": "int64"})
        if a.step == "reduce":
            reduce(S, a.procs)
        else:
            show(summary(S, rrl_ref()))
