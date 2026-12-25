"""c1_v5.py: Version 5 (QUESTION.md): does colour_factor_al over-predict the colour shifts of Magellanic Cepheids too?
Model: the frozen "gs" fit (c1_fov_tests.gsplit_fit), gated observations cut. Same per-star code as src/c1_pf15.py real_star, variant "old".
Revised after review 009 round 1 (reviews/009-c1-v5/response.md).

  inj      N_INJ stars per cell (cloud x G bin; first in random_index order), N_DRAWS draws, g_true = 1, colour noise resampled from the star's own
           residuals about its Fourier colour curve. Truth T3 (order 3; calibrates) and T6 (order 6; hold-out) with THE SAME random numbers. Each data
           set is fitted with colour vs G ("G") and, for T3, with an order-3 Fourier curve refitted to the noisy colours ("F").
  real     every star, colour-to-nu_eff relations: map (A_V of the cloud), av0 (none), av2 (twice), L (Lindegren et al. 2021);
           map with the Fourier colour curve (mapF); map with the colours shuffled between the star's transits (shuf); era split (era, L); map with one
           of N_BLOCK equal time blocks left out (jk0 ...), for the common-mode error of stars that share their scans.
  summary  calibrated stacks, controls and the pre-set reading -> results/c1_v5.json
  standin  the whole chain on RR Lyrae already analysed (G 14.5 - 17, --n per cell, labelled as cells) to test the code; compares the per-star L
           values with data/derived/c1_pf15_real.csv. Writes only *_standin files. Needs no freeze and no Cepheid data.
inj, real and summary refuse to run before QUESTION.md carries the FROZEN VERSION 5 line. No g value is printed by inj or real.
Usage: python src/c1_v5.py STEP [--procs 4] [--n 6]"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import c1_colour  # noqa: E402
import c1_fit  # noqa: E402
import c1_fov_tests as ft  # noqa: E402
import c1_injection as inj  # noqa: E402
import c1_pf15 as p15  # noqa: E402
import c1_pilot  # noqa: E402
import c1_postfreeze as pf  # noqa: E402
import c1_synth_nu as sn  # noqa: E402
import c1_synth_star as ss  # noqa: E402
import c1_v4_spec as vs  # noqa: E402
import v5_common as v5  # noqa: E402

ROOT = v5.ROOT
N_INJ, N_DRAWS, SEED = 50, 100, 20261230
N_BLOCK, T_EDGE = 10, (-2.95, 2.57)                      # equal time blocks; TCB years from J2017.5 (DR4 observations)
MIN_CELL, MIN_FRAC = 50, 0.60                            # stars per primary cell, share of the primary sample: below this, no reading
CONV = ("map", "L", "av0", "av2")
EVI = {"LMC": 0.100, "SMC": 0.047}                       # mean E(V-I), Skowron et al. 2021 (ApJS 252, 23)
LAM_V, LAM_I, META = 547.0, 805.0, -0.5                  # nm; [M/H] grid value nearest to both clouds
SUF = {"s": ""}


def path(kind):
    return ROOT / {"inj": f"data/derived/c1_v5_inj{SUF['s']}.csv", "real": f"data/derived/c1_v5_real{SUF['s']}.csv",
                   "summary": f"results/c1_v5{SUF['s']}.json"}[kind]


def av_of(cloud):
    """A_V from E(V-I) with the CCM89 (R_V 3.1) curve used everywhere else in the project."""
    ai = float(sn.ccm89(np.array([LAM_I]), 1.0)[0] / sn.ccm89(np.array([LAM_V]), 1.0)[0])
    return EVI[cloud] / (1 - ai)


def relation(av, Ct):
    """Synthetic BP-RP -> nu_eff, shifted to Lindegren's mean over the star's transits (as V4-3)."""
    fn, _ = ss.relation(*vs.nodes(META, av))
    d = float(np.mean(fn(Ct) - vs.NU_L(Ct)))
    return lambda c: fn(c) - d


def fit_with(nu, row, tag, frame, flux, nu_used, eps):
    c1_fit.nu_from_colour = nu
    try:
        ft.rx(row, ft.gsplit_fit(frame, flux, nu_used, eps), tag, ft.GS_NAMES, ft.GS_PAIRS)
    finally:
        c1_fit.nu_from_colour = vs.NU_L


def inj_star(args):
    meta, seed = args
    try:
        st, truths = inj.star_setup(meta, exclude_gated=True)
    except c1_fit.FitError:
        return []
    rows = []
    for k, sd in enumerate(seed.spawn(N_DRAWS)):
        for tr in ("T3", "T6"):
            row = {"source_id": meta.source_id, "band": meta.band, "truth": tr, "draw": k}
            try:
                d = inj.simulate(st, truths[tr], "resamp", 1.0, np.random.default_rng(sd), fourier=tr == "T3")
            except c1_fit.FitError:
                continue
            d["g_class"] = d["fov"] * 10 + d["g_class"]
            ft.rx(row, ft.gsplit_fit(d, st["flux"], st["nu_used"], st["eps_agis"]), "G", ft.GS_NAMES, ft.GS_PAIRS)
            if tr == "T3":
                dF = d.copy()
                dF["C_G"] = d["C_model"]
                ft.rx(row, ft.gsplit_fit(dF, st["flux"], st["nu_used"], st["eps_agis"]), "F", ft.GS_NAMES, ft.GS_PAIRS)
            rows.append(row)
    return rows


def real_star(args):
    meta, seed = args
    row = {k: getattr(meta, k) for k in ("source_id", "band", "region", "gbin", "primary", "centre_deg", "excess_resid", "phot_g_mean_mag", "bp_rp")}
    if not c1_pilot.has_star(meta.source_id):
        return {**row, "star_skipped": 2}
    try:
        dg, dfo, flux, nu_used, eps = pf.prep(meta)
    except c1_fit.FitError:
        return {**row, "star_skipped": 1}
    row["star_skipped"] = 0
    Ct = dg.groupby("transit_id")["C_G"].first()
    ok = Ct[np.isfinite(Ct)].to_numpy()
    av = av_of(meta.region)
    a = (flux, nu_used, eps)
    nu_map = relation(av, ok)
    fit_with(vs.NU_L, row, "L", dfo, *a)
    fit_with(nu_map, row, "map", dfo, *a)
    fit_with(relation(0.0, ok), row, "av0", dfo, *a)
    fit_with(relation(2 * av, ok), row, "av2", dfo, *a)
    blk = np.clip(np.digitize(dfo["t_yr"], np.linspace(*T_EDGE, N_BLOCK + 1)) - 1, 0, N_BLOCK - 1)
    for k in range(N_BLOCK):
        fit_with(nu_map, row, f"jk{k}", dfo[blk != k].reset_index(drop=True), *a)
    sh = dfo.copy()                                        # control (i)
    sh["C_G"] = sh["transit_id"].map(pd.Series(np.random.default_rng(seed).permutation(Ct.to_numpy()), index=Ct.index))
    fit_with(nu_map, row, "shuf", sh, *a)
    period = meta.pf if np.isfinite(meta.pf) else meta.p1_o  # control (iii)
    try:
        _, ph = c1_pilot.load_star(meta.source_id)
        dF, _ = c1_colour.add_model_colour(dfo, ph, period, order=3, col="C_G", transits=flux.index)
        fit_with(nu_map, row, "mapF", dF, *a)
    except (c1_fit.FitError, c1_colour.FitError):
        row["skip_mapF"] = 1
    p15.gse_fit(dfo, *a, row, "era")
    return row


def step_inj(s, procs, n_inj=N_INJ):
    s = s[[c1_pilot.has_star(i) for i in s.source_id]]
    s = s.sort_values(["band", "random_index"]).groupby("band", sort=False).head(n_inj)
    jobs = list(zip(p15._ns(s), np.random.SeedSequence(SEED).spawn(len(s))))
    df = pd.DataFrame([r for part in pf._pool(inj_star, jobs, procs) for r in part])
    df.to_csv(path("inj"), index=False)
    print(f"inj: {df.source_id.nunique()} of {len(s)} stars, {len(df)} rows", flush=True)


def step_real(s, procs):
    df = pd.DataFrame(pf._pool(real_star, list(zip(p15._ns(s), np.random.SeedSequence(SEED + 1).spawn(len(s)))), procs))
    df.to_csv(path("real"), index=False)
    print(f"real: {len(df)} stars; no data {int((df.star_skipped == 2).sum())}, fit impossible {int((df.star_skipped == 1).sum())}", flush=True)


def ratios(D, tag, v):
    """Per cell: (mean stacked g_t at g = 1, MC error of that mean, pull SD)."""
    c, out = f"{tag}_g_t{v}", {}
    for b, sb in D.groupby("band"):
        x = sb[[c, c + "_se", "draw"]].dropna()
        per = np.array([pf._ivs(q, c) for _, q in x.groupby("draw")])
        out[b] = (float(per.mean()), float(per.std(ddof=1) / np.sqrt(len(per))), float(((x[c] - per.mean()) / x[c + "_se"]).std()))
    return out


def stack(x, tag, v, R):
    """Calibrated inverse-variance mean -> (g, statistical error, calibration error, n). Calibration error: each cell's own MC error with
    that cell's share of the weight, taken at g = 1."""
    c = f"{tag}_g_t{v}"
    x = x[np.isfinite(x[c]) & np.isfinite(x[c + "_se"]) & (x[c + "_se"] > 0)]
    r = x.band.map({b: q[0] for b, q in R.items()})
    y, w = x[c] / r, (r / x[c + "_se"]) ** 2
    W = float(w.sum())
    m = float((w * y).sum() / W)
    share = (w.groupby(x.band).sum() / W).to_dict()
    pull = np.sqrt(sum(s * R[b][2] ** 2 for b, s in share.items()))
    infl = max(1.0, pull, np.sqrt(float((w * (y - m) ** 2).sum()) / max(len(y) - 1, 1)))
    return m, infl / np.sqrt(W), float(np.sqrt(sum((s * R[b][1] / R[b][0]) ** 2 for b, s in share.items()))), int(len(y))


def matched_diff(x, y, tag, v, R, shared):
    """x minus y, matched in G bin, inverse-variance mean over the bins -> (difference, error). shared: same calibration cells (it cancels)."""
    d, e2 = [], []
    for b in sorted(set(x.gbin) & set(y.gbin)):
        p, q = stack(x[x.gbin == b], tag, v, R), stack(y[y.gbin == b], tag, v, R)
        d.append(p[0] - q[0])
        e2.append(p[1] ** 2 + q[1] ** 2 + (0 if shared else p[2] ** 2 + q[2] ** 2))
    w = 1 / np.array(e2)
    return float((w * d).sum() / w.sum()), float(w.sum() ** -0.5)


def jack(fn):
    """Delete-one-time-block jackknife error of fn(tag)."""
    x = np.array([fn(f"jk{k}") for k in range(N_BLOCK)])
    return float(np.sqrt((N_BLOCK - 1) / N_BLOCK * ((x - x.mean()) ** 2).sum()))


def step_summary(s):
    A = pd.read_csv(path("real"), dtype={"source_id": "int64"})
    out = {"n_planned_primary": int(s.primary.sum()), "n_no_data": int((A.star_skipped == 2).sum()), "n_unfit": int((A.star_skipped == 1).sum())}
    A = A[A.star_skipped == 0]
    P = A[A.primary == 1]
    D = pd.read_csv(path("inj"), dtype={"source_id": "int64"})
    prim = set(s[s.primary == 1].band)
    D3, D6 = D[D.truth == "T3"], D[(D.truth == "T6") & D.band.isin(prim)]
    n_cell = P.groupby("band").size().reindex(sorted(prim)).fillna(0)
    out.update({"n_primary": int(len(P)), "n_min_cell": int(n_cell.min()), **{f"av_{k}": av_of(k) for k in EVI}})
    enough = n_cell.min() >= MIN_CELL and len(P) >= MIN_FRAC * s.primary.sum()
    rr = json.loads((ROOT / "results/c1_pf15.json").read_text())
    ctl, low, at1, same, above = {}, {}, {}, {}, {}
    for v in (1, 2):
        R, RF = ratios(D3, "G", v), ratios(D3, "F", v)
        for b in R:
            out[f"ratio{v}_{b}"], out[f"ratio{v}_{b}_mc"] = R[b][:2]
        jk = jack(lambda t: stack(P, t, v, R)[0])
        G = {}
        for t in CONV:
            g, es, mc, n = stack(P, t, v, R)
            G[t] = (g, float(np.hypot(max(es, jk), mc)))
            out.update({f"{t}{v}": g, f"{t}{v}_err": G[t][1], f"{t}{v}_err_stat": es, f"{t}{v}_err_cal": mc, f"{t}{v}_n": n})
        out[f"err_jackknife{v}"] = jk
        # RR Lyrae in the same G bins (PF15 "map", published factor), with the Cepheids' own weights per bin
        w = {b: float((1 / P.loc[P.gbin == b, f"map_g_t{v}_se"] ** 2).sum()) for b in ("14.5-16", "16-17")}
        ref = sum(w[b] * rr[f"c1_pf15_map_old{v}_{b}"] for b in w) / sum(w.values())
        re_ = float(np.sqrt(sum((w[b] * rr[f"c1_pf15_map_old{v}_{b}_err"]) ** 2 for b in w)) / sum(w.values()))
        out[f"rrl_ref{v}"], out[f"rrl_ref{v}_err"] = ref, re_
        out[f"z_vs_rrl{v}"] = float((G["map"][0] - ref) / np.hypot(G["map"][1], re_))
        low[v] = all(g <= 1 - 3 * e for g, e in G.values())
        at1[v] = all(abs(g - 1) <= 2 * e and e <= 0.05 for g, e in G.values())
        same[v], above[v] = abs(out[f"z_vs_rrl{v}"]) < 3, out[f"z_vs_rrl{v}"] >= 3
        # (i) shuffled colours
        g, es, _, _ = stack(P, "shuf", v, R)
        out[f"shuf{v}"], out[f"shuf{v}_err"] = g, es
        ctl[f"i_shuffle{v}"] = abs(g) < 3 * es
        # (ii) hold-out: same random numbers, sharper true colour curve, T3 calibration
        k3, k6 = ([pf._ivs(pd.DataFrame({"x": q[f"G_g_t{v}"] / q.band.map({b: r[0] for b, r in R.items()}),
                                         "x_se": q[f"G_g_t{v}_se"] / q.band.map({b: r[0] for b, r in R.items()})}), "x")
                   for _, q in z.groupby("draw")] for z in (D3[D3.band.isin(prim)], D6))
        d = np.array(k6) - np.array(k3)
        h, he = float(d.mean()), float(d.std(ddof=1) / np.sqrt(len(d)))
        out[f"holdout{v}"], out[f"holdout{v}_err"] = 1 + h, he
        ctl[f"ii_holdout{v}"] = he <= 0.01 and abs(h) <= 0.03 + 2 * he
        # (iii) Fourier colour curve, same stars, paired
        q = P[np.isfinite(P[f"map_g_t{v}"]) & np.isfinite(P[f"mapF_g_t{v}"]) & (P[f"map_g_t{v}_se"] > 0)]
        dd = q[f"mapF_g_t{v}"] / q.band.map({b: r[0] for b, r in RF.items()}) - q[f"map_g_t{v}"] / q.band.map({b: r[0] for b, r in R.items()})
        w_ = (q.band.map({b: r[0] for b, r in R.items()}) / q[f"map_g_t{v}_se"]) ** 2
        m = float((w_ * dd).sum() / w_.sum())
        me = float(np.sqrt((w_ ** 2 * (dd - m) ** 2).sum()) / w_.sum())
        out[f"fourier_diff{v}"], out[f"fourier_diff{v}_err"], out[f"fourier_n{v}"] = m, me, int(len(q))
        ctl[f"iii_fourier{v}"] = abs(m) - 2 * me <= 0.07
        # (iv) clouds and (v) blending, matched in G; error with the jackknife of the same difference
        hi = P.excess_resid > P.band.map(P.groupby("band").excess_resid.median())
        for name, x, y, sh in (("clouds", P[P.region == "LMC"], P[P.region == "SMC"], False), ("blend", P[hi], P[~hi], True)):
            f = lambda t: matched_diff(x, y, t, v, R, sh)[0]
            m, e = matched_diff(x, y, "map", v, R, sh)
            e = max(e, jack(f))
            out[f"{name}_diff{v}"], out[f"{name}_diff{v}_err"] = m, e
            ctl[f"{'iv' if name == 'clouds' else 'v'}_{name}{v}"] = abs(m) < 3 * e
        # reported, no claim
        for b in sorted(A.band.unique()):
            g, es, mc, n = stack(A[A.band == b], "map", v, R)
            out[f"cell_{b}_{v}"], out[f"cell_{b}_{v}_err"] = g, float(np.hypot(es, mc))
        rb = P.band.map({b: r[0] for b, r in R.items()})
        c = pf.deatt_contrast(P, f"era_g_gt{v}DR3", f"era_g_gt{v}post", P[f"era_t{v}_cov_g"], rb, rb, 0.0, 0.0, np.nan)
        out.update({f"era{v}{k}": x for k, x in c.items()})
        out[f"bprp{v}"], out[f"bprp{v}_err"], out[f"bprp{v}_z"], _ = vs.regress(P, f"map_g_t{v}", {b: r[0] for b, r in R.items()})
    out.update({f"control_{k}": int(x) for k, x in ctl.items()})
    # FoV 2 carries the test: its controls void the reading; a control that fails in FoV 1 alone makes FoV 1 undecided
    ok2, ok1 = all(x for k, x in ctl.items() if k.endswith("2")), all(x for k, x in ctl.items() if k.endswith("1"))
    low1 = low[1] and ok1
    out["reading"] = ("NO READING (too few stars)" if not enough else "INCONCLUSIVE (control failed)" if not ok2 else
                      "REPLICATED" if low1 and low[2] else "LOW IN FoV 2, FoV 1 UNDECIDED" if low[2] and (same[1] or not ok1) else
                      "LOW IN FoV 2 ONLY" if low[2] else
                      "NOT SEEN IN CEPHEIDS" if at1[1] and at1[2] and above[2] and ok1 else "INCONCLUSIVE")
    out["size"] = "; ".join(f"FoV {v}: " + ("same size as RR Lyrae" if same[v] else "smaller shortfall" if above[v] else "larger shortfall") for v in (1, 2))
    out = {f"c1_v5_{k}": x for k, x in out.items()}
    path("summary").write_text(json.dumps(out, indent=1))
    return out


def standin(n, procs):
    SUF["s"] = "_standin"
    s = pd.read_csv(ROOT / pf.SAMPLE, dtype={"source_id": "int64"})
    s = s[s.band.isin(["14.5-16", "16-17"])].sort_values("random_index").reset_index(drop=True)
    s["gbin"], s["primary"] = s.band, 1
    s["region"] = np.where(s.index % 2, "LMC", "SMC")
    s["band"] = s.region + "_" + s.gbin
    s["centre_deg"], s["excess_resid"] = np.random.default_rng(1).uniform(0, 5, (2, len(s)))
    s = s.groupby("band").head(n).reset_index(drop=True)
    step_inj(s, procs, n_inj=max(3, n // 3))
    step_real(s, procs)
    out = step_summary(s)
    a, b = (pd.read_csv(p, dtype={"source_id": "int64"}).set_index("source_id") for p in (path("real"), ROOT / p15.OUT["real"]))
    b = b.reindex(a.index)
    for v in (1, 2):
        d = (a[f"L_g_t{v}"] - b[f"L_old_g_t{v}"]).abs()
        print(f"stand-in FoV {v}: {int(d.notna().sum())} stars, largest |difference| from PF15's per-star L value {d.max():.2e}")
    print(f"stand-in: {len(out)} keys written; reading function returned: {out['c1_v5_reading']} (meaningless for so few stars)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=("inj", "real", "summary", "standin"))
    ap.add_argument("--procs", type=int, default=4)
    ap.add_argument("--n", type=int, default=6)
    a = ap.parse_args()
    if a.step == "standin":
        standin(a.n, a.procs)
    else:
        v5.require_frozen()
        S = pd.read_csv(ROOT / v5.SAMPLE, dtype={"source_id": "int64"})
        if a.step == "summary":
            o = step_summary(S)
            print(o["c1_v5_reading"], "|", o["c1_v5_size"])
        else:
            globals()[f"step_{a.step}"](S, a.procs)
