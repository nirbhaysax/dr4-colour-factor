"""c1_pf18.py: PF18 of notes/c1-postfreeze-checks.md (EXPLORATORY): is the mismatch with colour_factor_al a leftover BRIGHTNESS term of AGIS?

Per star: frozen "gs" fit ("map" conversion) as src/c1_pf17.py; the star's own terms are projected out and the cross-products of the shared columns
and the positions are kept. Shared columns (all as they enter the positions w; units mas):
  C  -d nu x [field, 20 time blocks] and x [field, 7 CCD rows]      coefficient = colour factor (mas um), the sign of colour_factor_al (Eq. D.5)
  B  -dG   x [field, 20 time blocks] and x [field, 7 CCD rows]      coefficient = AGIS-type magnitude coefficient M (mas per mag); dG = transit G - phot_g_mean_mag
  PM -M dG and PA -A d nu per field x window class                  M, A = medians over the 62 CCDs, digitised from Figs. B.2 / B.3 (Hernandez et al. 2026)
  controls: the other field's M / A; M / A with the time order reversed
  K  -colour_factor_al (transit-to-transit part) d nu per field     DR4's own column; true coefficient 1 if the column is right
Usage: python src/c1_pf18.py reduce|summary [--procs 4] [--n N] -> data/derived/c1_pf18.npz, results/c1_pf18.json"""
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
import c1_pf15 as p15  # noqa: E402
import c1_pf17 as c17  # noqa: E402
import c1_pilot  # noqa: E402
import c1_postfreeze as pf  # noqa: E402
import c1_synth_star as ss  # noqa: E402
import c1_v4_spec as vs  # noqa: E402
from c1_pf14 import ccd_row  # noqa: E402
from flare_fit import COLOUR_COL, COLOUR_PRIOR_SIGMA  # noqa: E402

ROOT = pf.ROOT
NPZ, OUT = ROOT / "data/derived/c1_pf18.npz", ROOT / "results/c1_pf18.json"
TAB = {"M": ROOT / "data/derived/c1_pf18_b2.csv", "A": ROOT / p15.B3}
NT, NR, EDGE = c17.NT, c17.NR, c17.EDGE
COLS, _n = {}, 0
for _name, _k in (("Ct", 2 * NT), ("Cr", 2 * NR), ("Bt", 2 * NT), ("Br", 2 * NR), ("PM", 6), ("PA", 6), ("PMswap", 2), ("PAswap", 2), ("PMrev", 2), ("PArev", 2), ("K", 2), ("y", 1)):
    COLS[_name] = slice(_n, _n + _k)
    _n += _k
NC = _n
_T = {}


def table(which):
    if which not in _T:
        b = pd.read_csv(TAB[which])
        m = b.groupby(["part", "fov", "block"]).agg(o0=("obmt0", "mean"), a=("coef", "median")).reset_index()
        _T[which] = {k: (g.sort_values("o0").o0.to_numpy(), g.sort_values("o0").a.to_numpy()) for k, g in m.groupby(["part", "fov"])}
    return _T[which]


def coef(which, o, fov, wc, swap=False):
    T, out = table(which), np.full(len(o), np.nan)
    for w, p in p15.PART.items():
        for f in (1, 2):
            m = (wc == w) & (fov == f)
            if m.any():
                o0, a = T[p, 3 - f if swap else f]
                out[m] = a[np.clip(np.searchsorted(o0, o[m], side="right") - 1, 0, len(a) - 1)]
    return out


def one(args):
    meta, (e, _, _) = args
    try:
        dg, dfo, flux, nu_used, eps = pf.prep(meta)
        _, ph = c1_pilot.load_star(meta.source_id)
    except c1_fit.FitError:
        return None
    if not np.isfinite(e):
        return None
    Ct = dg.groupby("transit_id")["C_G"].first()
    ok = Ct[np.isfinite(Ct)].to_numpy()
    fn, _ = ss.relation(*vs.nodes(vs.nearest_meta(meta.metallicity)[0], max(vs.RV_FACTOR * e, 0.0)))
    delta = float(np.mean(fn(ok) - vs.NU_L(ok)))
    c1_fit.nu_from_colour = lambda c: fn(c) - delta
    try:
        f = ft.gsplit_fit(dfo, flux, nu_used, eps)
        if f is None or not {"x:gt1", "x:gt2"} <= set(f["names"]):
            return None
        q = f["_null"]
        d, var, tau2, st = q["d"], q["var"], q["tau2"], q["starts"]
        ug = np.unique(q["g"])
        xv = pd.Series(c1_fit.normalised_inverse_flux(q["flux"].loc[ug]), index=ug).reindex(q["g"]).to_numpy()
        ex, _ = c1_fit._extras(q["terms"], xv, d["C_G"].to_numpy(), d, q["nu_used"], q["win_cols"], q["g_groups"], q["g_vals"], q["k_split"])
        N = np.column_stack([q["A0"]] + ex + [d[c].to_numpy(float) for c in ("gw1", "gw2", "cz1", "cz2")])
        dnu = (d["cz1"] + d["cz2"]).to_numpy(float) * 1e3                      # um^-1
        gm = pd.to_numeric(ph["g_mag"], errors="coerce").reindex(d["transit_id"]).to_numpy(float)
        dG = gm - meta.phot_g_mean_mag
        if not np.isfinite(dG).all():
            return None
        fov, wc = d["fov"].to_numpy(), (d["g_class"].to_numpy() % 10).astype(int)
        blk = np.clip(np.digitize(d["t_yr"], np.linspace(*EDGE, NT + 1)) - 1, 0, NT - 1)
        row = ccd_row(d["transit_id"]) - c17.row_min
        o = p15.obmt(d["t_yr"])
        orev = p15.obmt(EDGE[0]) + p15.obmt(EDGE[1]) - o
        S, i = np.zeros((len(d), NC)), np.arange(len(d))
        S[i, COLS["Ct"].start + (fov - 1) * NT + blk] = -dnu
        S[i, COLS["Cr"].start + (fov - 1) * NR + row] = -dnu
        S[i, COLS["Bt"].start + (fov - 1) * NT + blk] = -dG
        S[i, COLS["Br"].start + (fov - 1) * NR + row] = -dG
        for nm, w, x in (("PM", "M", dG), ("PA", "A", dnu)):
            S[i, COLS[nm].start + (fov - 1) * 3 + wc - 1] = -coef(w, o, fov, wc) * x
            S[i, COLS[nm + "swap"].start + fov - 1] = -coef(w, o, fov, wc, swap=True) * x
            S[i, COLS[nm + "rev"].start + fov - 1] = -coef(w, orev, fov, wc) * x
        S[:, COLS["K"]] = d[["gt1", "gt2"]].to_numpy(float)                      # = -(colour_factor_al - star mean) d nu
        S[:, COLS["y"]] = q["y"][:, None]
        X = np.column_stack([N, S])
        w = 1 / var
        a = np.add.reduceat(X * w[:, None], st)
        k = tau2 / (1 + tau2 * np.add.reduceat(w, st))
        Q = (X * w[:, None]).T @ X - (a * k[:, None]).T @ a
        n = N.shape[1]
        Q[COLOUR_COL, COLOUR_COL] += 1 / COLOUR_PRIOR_SIGMA ** 2
        R = Q[n:, n:] - Q[n:, :n] @ np.linalg.solve(Q[:n, :n], Q[:n, n:])
        t = d.assign(dnu=dnu, dG=dG).groupby("transit_id")[["dnu", "dG"]].first()
        sl = float(np.cov(t.dG, t.dnu)[0, 1] / np.var(t.dG, ddof=1))
        gt = [f["est"][f["names"].index(f"x:gt{v}")] for v in (1, 2)]
    finally:
        c1_fit.nu_from_colour = vs.NU_L
    return meta.source_id, meta.phot_g_mean_mag, R.astype(np.float64), sl, float(t.dnu.std()), float(t.dG.std()), gt


def reduce(procs, n):
    s = pd.read_csv(ROOT / pf.SAMPLE, dtype={"source_id": "int64"})
    s = s.head(n) if n else s
    ebv, _ = vs.ebv_table(s)
    r = [x for x in pf._pool(one, [(m, ebv[m.source_id]) for m in p15._ns(s)], procs) if x]
    np.savez_compressed(NPZ if not n else NPZ.with_name("c1_pf18_test.npz"), **{a: np.array([x[j] for x in r]) for j, a in enumerate(("sid", "G", "R", "slope", "sd_dnu", "sd_dG", "gt"))})
    # check: projection returns the frozen g_t
    k = COLS["K"]
    dev = max(np.abs(np.linalg.solve(x[2][k, k], x[2][k, COLS["y"]])[:, 0] - x[6]).max() for x in r)
    print(len(r), "stars; largest |g_t(projection) - g_t(frozen fit)|", dev)


def pinv(H):
    """Pseudo-inverse with unit diagonal scaling (colour and brightness columns have different units); near-null directions (levels) cut."""
    h = np.sqrt(np.where(np.diag(H) > 0, np.diag(H), 1.0))
    return np.linalg.pinv(H / np.outer(h, h), rcond=1e-7, hermitian=True) / np.outer(h, h)


class Fit:
    """All stars (or the stars m) with the known part (columns with fixed coefficients) taken off the positions."""

    def __init__(self, R, known, m=None):
        self.R = R if m is None else R[m]
        v = np.zeros(NC)
        v[COLS["y"]] = 1
        for c, a in known.items():
            v[c] -= a
        self.v = v
        self.b = self.R @ v                                   # star x column: cross-products with the reduced positions
        self.chi0 = float((self.b @ v).sum())

    def gain(self, ix):
        """chi2 taken up by the free shared columns ix."""
        ix = np.asarray(ix)
        b = self.b[:, ix].sum(0)
        return float(b @ pinv(self.R[:, ix][:, :, ix].sum(0)) @ b)

    def est(self, ix):
        """Estimates of columns ix, errors from the scatter between stars (sandwich)."""
        ix = np.asarray(ix)
        F = self.R[:, ix][:, :, ix]
        A = pinv(F.sum(0))
        c = A @ self.b[:, ix].sum(0)
        s = self.b[:, ix] - F @ c
        return c, A @ (s.T @ s) @ A


def rng(name, v=None, n=None):
    s = COLS[name]
    if v is None:
        return list(range(s.start, s.stop))
    return list(range(s.start + (v - 1) * n, s.start + v * n))


def level_free(m, V, w):
    L = np.eye(len(m)) - np.outer(np.ones(len(m)), w / w.sum())
    m, V = L @ m, L @ V @ L.T
    return m, V, float(m @ np.linalg.pinv(V, rcond=1e-8, hermitian=True) @ m)


def summary():
    z = np.load(NPZ)
    R, G = z["R"], z["G"]
    J = json.loads((ROOT / "results/c1_pf17b.json").read_text())
    r = {v: J[f"c1_pf17b_time{v}_ratio"] for v in (1, 2)}
    K = {rng("K")[v - 1]: r[v] for v in (1, 2)}
    o = {"n_stars": len(R), "slope_dnu_dG_median": float(np.median(z["slope"])), "slope_dnu_dG_p16_p84": np.percentile(z["slope"], [16, 84]).tolist(),
         "sd_dG_median": float(np.median(z["sd_dG"])), "sd_dnu_median": float(np.median(z["sd_dnu"]))}
    groups = {"all": np.ones(len(G), bool), "G<13": G < 13, "13-16": (G >= 13) & (G < 16), ">=16": G >= 16}
    # Test 1: one free factor per block, on colour or on brightness; both models also have an overall level of the other kind (in the star terms or added)
    for v, lab in ((None, "both"), (1, "f1"), (2, "f2")):
        tot = np.zeros(3)
        for gname, m in groups.items():
            f = Fit(R, K, m)
            c = rng("Ct") + rng("Cr") if v is None else rng("Ct", v, NT) + rng("Cr", v, NR)
            b = rng("Bt") + rng("Br") if v is None else rng("Bt", v, NT) + rng("Br", v, NR)
            g = np.array([f.gain(c), f.gain(b), f.gain(c + b)])
            o[f"t1_{lab}_{gname}_gain_colour"], o[f"t1_{lab}_{gname}_gain_bright"], o[f"t1_{lab}_{gname}_gain_joint"] = g.tolist()
            o[f"t1_{lab}_{gname}_dchi2"] = float(g[1] - g[0])                       # > 0: brightness fits better
            if gname != "all":
                tot += g
        o[f"t1_{lab}_groups_dchi2"] = float(tot[1] - tot[0])
        o[f"t1_{lab}_groups_gains"] = tot.tolist()
    # what the test could show: the same Delta chi2 for data made with the fitted colour curve, and with the fitted brightness curve
    f = Fit(R, K)
    c, b = rng("Ct") + rng("Cr"), rng("Bt") + rng("Br")
    H = R.sum(0)
    for lab, t in (("colour", c), ("bright", b)):
        e = pinv(H[np.ix_(t, t)]) @ f.b[:, t].sum(0)
        q = lambda ix: float((H[np.ix_(ix, t)] @ e) @ pinv(H[np.ix_(ix, ix)]) @ (H[np.ix_(ix, t)] @ e))
        o[f"t1_expected_if_{lab}"] = q(b) - q(c)
    # Test 2: the published coefficients
    pm, pa = rng("PM"), rng("PA")
    by_f = lambda cols, a: {k: a for k in cols}

    def mismatch(known, extra=()):
        """Level-free chi2 of measured - column in the time blocks, rows free too; extra: further free columns."""
        g = Fit(R, {**K, **known})
        ix = rng("Ct") + rng("Cr") + list(extra)
        e, V = g.est(ix)
        out = []
        for v in (1, 2):
            own = np.arange((v - 1) * NT, v * NT)
            w = np.diag(H)[rng("Ct", v, NT)]
            m, VV, x = level_free(e[own], V[np.ix_(own, own)], w)
            out.append((x, float(chi2.sf(x, NT - 1)), (m / r[v]).tolist(), (np.sqrt(np.diag(VV)) / r[v]).tolist()))
        return out
    ra = {k: r[1 if j < 3 else 2] for j, k in enumerate(pa)}
    cases = {"none": {}, "M": by_f(pm, 1.0), "A": ra, "MA": {**by_f(pm, 1.0), **ra},
             "M_rev_sign": by_f(pm, -1.0), "A_rev_sign": {k: -a for k, a in ra.items()}, "MA_rev_sign": {**by_f(pm, -1.0), **{k: -a for k, a in ra.items()}},
             "M_swap": by_f(rng("PMswap"), 1.0), "A_swap": {k: r[v] for v, k in zip((1, 2), rng("PAswap"))}, "M_trev": by_f(rng("PMrev"), 1.0), "A_trev": {k: r[v] for v, k in zip((1, 2), rng("PArev"))}}
    cases["MA_swap"] = {**cases["M_swap"], **cases["A_swap"]}
    cases["MA_trev"] = {**cases["M_trev"], **cases["A_trev"]}
    for n, kn in cases.items():
        q = mismatch(kn)
        o[f"t2_{n}_chi2"], o[f"t2_{n}_p"] = [x[0] for x in q], [x[1] for x in q]
        if n in ("none", "M", "A", "MA"):
            o[f"t2_{n}_curve"], o[f"t2_{n}_sd"] = [x[2] for x in q], [x[3] for x in q]
        g = Fit(R, {**K, **kn})
        o[f"t2_{n}_dchi2_total"] = Fit(R, K).chi0 - g.chi0                            # > 0: the positions fit better with the fixed terms
    # with a free brightness factor in every block (and row): is the colour factor then equal to the column?
    q = mismatch({}, extra=rng("Bt") + rng("Br"))
    o["t3_colour_with_bright_free_chi2"], o["t3_colour_with_bright_free_p"] = [x[0] for x in q], [x[1] for x in q]
    o["t3_curve"], o["t3_sd"] = [x[2] for x in q], [x[3] for x in q]
    # fitted scale of the published coefficients (one q per field; and per field and window class)
    red = np.zeros((NC, 4))
    for j, (cols, sc) in enumerate(((pm[:3], 1.0), (pm[3:], 1.0), (pa[:3], r[1]), (pa[3:], r[2]))):
        red[cols, j] = sc
    f = Fit(R, K)
    F4 = np.einsum("ka,skl,lb->sab", red, R, red)
    b4 = f.b @ red
    A = np.linalg.inv(F4.sum(0))
    c4 = A @ b4.sum(0)
    s4 = b4 - np.einsum("sab,b->sa", F4, c4)
    V4 = A @ (s4.T @ s4) @ A
    for j, n in enumerate(("qM1", "qM2", "qA1", "qA2")):
        o[f"t2_{n}"], o[f"t2_{n}_err"] = float(c4[j]), float(np.sqrt(V4[j, j]))
    e, V = f.est(pm + pa)
    o["t2_q_by_wc"], o["t2_q_by_wc_err"] = e.tolist(), np.sqrt(np.diag(V)).tolist()
    # and the column's own scale left free with them
    e, V = f.est(rng("K") + pm + pa)
    o["t2_column_extra_scale_with_MA"], o["t2_column_extra_scale_err"] = e[:2].tolist(), np.sqrt(np.diag(V))[:2].tolist()
    OUT.write_text(json.dumps({f"c1_pf18_{a}": b for a, b in o.items()}, indent=1))
    for a, b in o.items():
        if not a.endswith(("curve", "_sd")):
            print(a, np.round(b, 4).tolist() if isinstance(b, list) else round(b, 4) if isinstance(b, float) else b)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=("reduce", "summary"))
    ap.add_argument("--procs", type=int, default=4)
    ap.add_argument("--n", type=int, default=0)
    a = ap.parse_args()
    reduce(a.procs, a.n) if a.step == "reduce" else summary()
