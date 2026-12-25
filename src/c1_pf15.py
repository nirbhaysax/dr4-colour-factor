"""c1_pf15.py: PF15 of notes/c1-postfreeze-checks.md (EXPLORATORY; plan committed 1368ed2 before anything was computed).
Does AGIS's own linear colour term A (Hernandez et al. 2026, Fig. B.3; src/digitise_b3.py), if colour_factor_al leaves it
out, explain g_t < 1?   total factor = C_w + A.

Variants of the factor: "old" C_w; "new" C_w + A; "rev" C_w - A (control); "swap" C_w + A of the OTHER field (control).
A = median over the 62 CCDs per field, window class and time block; time -> OBMT by Eq. 2 of the paper.
  inj      PF1 subset (50 stars per bin), paired noise: attenuation ratio of each variant (truth = fit = variant; 20 draws, controls
           10), and the PREDICTION "pred": truth C_w + A fitted with C_w (what the frozen fit returns if the term is left out).
           Implemented as an injection instead of the plan's noiseless fit: same quantity, with the fit's own noise weights.
           -> data/derived/c1_pf15_inj.csv
  predict  -> results/c1_pf15_prediction.json (written before step real is run)
  real     V4-3 "map" colour relation, frozen gs model, all variants; Lindegren relation "L" and the era split "gse" (PF9), old and new
           -> data/derived/c1_pf15_real.csv
  summary  -> results/c1_pf15.json
Usage: python src/c1_pf15.py STEP [--procs 4]
"""
import json
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import c1_fit  # noqa: E402
import c1_fov_tests as ft  # noqa: E402
import c1_injection as inj  # noqa: E402
import c1_postfreeze as pf  # noqa: E402
import c1_synth_star as ss  # noqa: E402
import c1_t7ccd as t7  # noqa: E402
import c1_v4_spec as vs  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
B3 = "data/derived/c1_pf15_b3.csv"
OUT = {"inj": "data/derived/c1_pf15_inj.csv", "pred": "results/c1_pf15_prediction.json", "real": "data/derived/c1_pf15_real.csv",
       "summary": "results/c1_pf15.json"}
VARIANTS = ("old", "new", "rev", "swap")
N_DRAWS, N_CTRL, SEED = 20, 10, 20261223
PART = {1: "wc0g0", 2: "wc1", 3: "wc2"}
_A = {}


def obmt(t_yr):
    """t_yr = TCB Julian years from J2017.5 (pc1_refit.ccd_table) -> OBMT revolutions (Eq. 2 of the paper)."""
    jd = 2451545.0 + (np.asarray(t_yr) + 2017.5 - 2000.0) * 365.25
    return 1717.6256 + 4.0 * (jd - 2457023.75)


def a_table():
    if not _A:
        b = pd.read_csv(ROOT / B3)
        m = b.groupby(["part", "fov", "block"]).agg(o0=("obmt0", "mean"), o1=("obmt1", "mean"), a=("coef", "median")).reset_index()
        for (p, f), g in m.groupby(["part", "fov"]):
            g = g.sort_values("o0")
            _A[p, f] = (g.o0.to_numpy(), g.a.to_numpy())
    return _A


def a_of(d, wc, swap=False):
    """A (mas um) for each observation; a time inside a gap takes the block before it."""
    T, o = a_table(), obmt(d["t_yr"])
    out = np.full(len(d), np.nan)
    for w, p in PART.items():
        for f in (1, 2):
            m = (np.asarray(wc) == w) & (d["fov"].to_numpy() == f)
            if m.any():
                o0, a = T[p, 3 - f if swap else f]
                out[m] = a[np.clip(np.searchsorted(o0, o[m], side="right") - 1, 0, len(a) - 1)]
    if not np.isfinite(out).all():
        raise ValueError("observation without a term A")
    return out


def with_variant(d, wc, v):
    """cf = -1e3 colour_factor_al, so C_w + A -> cf - 1e3 A."""
    if v == "old":
        return d
    d = d.copy()
    d["cf"] = d["cf"] - 1e3 * {"new": 1, "rev": -1, "swap": 1}[v] * a_of(d, wc, v == "swap")
    return d


def inj_star(args):
    meta, seed = args
    try:
        st, truths = inj.star_setup(meta, exclude_gated=True)
    except c1_fit.FitError:
        return []
    wc = st["d"]["g_class"].to_numpy()
    sts = {v: {**st, "d": with_variant(st["d"], wc, v)} for v in VARIANTS}
    rows = []
    for k, sd in enumerate(seed.spawn(N_DRAWS)):
        row = {"source_id": meta.source_id, "band": meta.band, "draw": k}
        for v in VARIANTS if k < N_CTRL else ("old", "new"):
            try:
                d = inj.simulate(sts[v], truths["T3"], "resamp", 1.0, np.random.default_rng(sd), fourier=False)
            except c1_fit.FitError:
                continue
            d["g_class"] = d["fov"] * 10 + d["g_class"]
            ft.rx(row, ft.gsplit_fit(d, st["flux"], st["nu_used"], st["eps_agis"]), v, ft.GS_NAMES, ft.GS_PAIRS)
            if v == "new":                  # the same simulated data fitted with the published factor
                dp = d.copy()
                dp["cf"] = st["d"]["cf"].to_numpy()
                ft.rx(row, ft.gsplit_fit(dp, st["flux"], st["nu_used"], st["eps_agis"]), "pred", ft.GS_NAMES, ft.GS_PAIRS)
        rows.append(row)
    return rows


def gse_fit(dfo, flux, nu_used, eps, row, tag):
    ds = ft.gsplit_columns(dfo, nu_used)
    xc = []
    for e in ("DR3", "post"):
        m = (ds["era"] == e).to_numpy()
        for v in (1, 2):
            for p in ("gw", "gt", "cz"):
                ds[f"{p}{v}{e}"] = ds[f"{p}{v}"].to_numpy() * m
                xc.append(f"{p}{v}{e}")
    keep = [c for c in xc if (ds[c] != 0).any() and ds.loc[ds[c] != 0, "transit_id"].nunique() >= c1_fit.MIN_WIN_TRANSITS]
    f = pf._try(lambda: c1_fit.fit_model(ds, flux, nu_used, eps, ("b", "k"), window=True, colour_col="C_G", g_groups="fov",
                                         k_split=True, extra_cols=tuple(keep)))
    ft.rx(row, f, tag, t7.GSE, t7.GSE_PAIRS)


def real_star(args):
    meta, (e, _, _) = args
    row = {"source_id": meta.source_id, "band": meta.band, "phot_g_mean_mag": meta.phot_g_mean_mag, "bp_rp": meta.bp_rp}
    try:
        dg, dfo, flux, nu_used, eps = pf.prep(meta)
    except c1_fit.FitError:
        return {**row, "star_skipped": 1}
    row["star_skipped"] = 0
    wc = dg["g_class"].to_numpy()
    D = {v: with_variant(dfo, wc, v) for v in VARIANTS}
    for v in ("old", "new"):
        ft.rx(row, ft.gsplit_fit(D[v], flux, nu_used, eps), f"L_{v}", ft.GS_NAMES, ft.GS_PAIRS)
        gse_fit(D[v], flux, nu_used, eps, row, f"era_{v}")
    if np.isfinite(e):                      # V4-3 case "map", as src/c1_v4_spec.py dust_star
        Ct = dg.groupby("transit_id")["C_G"].first().to_numpy()
        Ct = Ct[np.isfinite(Ct)]
        fn, _ = ss.relation(*vs.nodes(vs.nearest_meta(meta.metallicity)[0], max(vs.RV_FACTOR * e, 0.0)))
        delta = float(np.mean(fn(Ct) - vs.NU_L(Ct)))
        c1_fit.nu_from_colour = lambda c: fn(c) - delta
        try:
            for v in VARIANTS:
                ft.rx(row, ft.gsplit_fit(D[v], flux, nu_used, eps), f"map_{v}", ft.GS_NAMES, ft.GS_PAIRS)
        finally:
            c1_fit.nu_from_colour = vs.NU_L
    return row


def _ns(df):
    return [SimpleNamespace(**m._asdict()) for m in df.itertuples(index=False)]


def step_inj(procs):
    s = pf.inj_sample()
    jobs = list(zip(_ns(s), np.random.SeedSequence(SEED).spawn(len(s))))
    df = pd.DataFrame([r for part in pf._pool(inj_star, jobs, procs) for r in part])
    df.to_csv(ROOT / OUT["inj"], index=False)
    print(f"inj: {df.source_id.nunique()} stars, {len(df)} rows", flush=True)


def step_real(procs, n=None):
    if not (ROOT / OUT["pred"]).exists() and n is None:
        raise SystemExit("write the prediction first (step predict)")
    s = pd.read_csv(ROOT / pf.SAMPLE, dtype={"source_id": "int64"})
    s = s.head(n) if n else s
    ebv, src = vs.ebv_table(s)
    df = pd.DataFrame(pf._pool(real_star, [(m, ebv[m.source_id]) for m in _ns(s)], procs))
    if n is None:
        df.to_csv(ROOT / OUT["real"], index=False)
    print(f"real: {len(df)} stars ({src}), {int(df.star_skipped.sum())} skipped", flush=True)
    return df


def ratios(D, tag):
    """(ratio, MC error, pull SD) per band and overall of <tag>_g_t<v>, as PF1."""
    out = {}
    for v in (1, 2):
        c = f"{tag}_g_t{v}"
        for b, sb in [("all", D)] + list(D.groupby("band")):
            x = sb[[c, c + "_se", "draw"]].dropna()
            per = np.array([pf._ivs(q, c) for _, q in x.groupby("draw")])
            out[v, b] = (float(per.mean()), float(per.std(ddof=1) / np.sqrt(len(per))), float(((x[c] - per.mean()) / x[c + "_se"]).std()))
    return out


def step_predict(_):
    """Expected calibrated g_t of the frozen fit if the published factor leaves A out: pred / ratio(old), per band; overall = the
    bands weighted with the full sample's own weights in the frozen fit (no new fit of real positions)."""
    D = pd.read_csv(ROOT / OUT["inj"], dtype={"source_id": "int64"})
    P, O = ratios(D, "pred"), ratios(D, "old")
    F = pd.read_csv(ROOT / pf.FITS, dtype={"source_id": "int64"})
    s = {"c1_pf15_n_inj_stars": int(D.source_id.nunique())}
    for v in (1, 2):
        w = (1 / F[f"gs_g_t{v}_se"] ** 2).groupby(F.band).sum()
        num = 0.0
        for b in pf.BANDS:
            g = P[v, b][0] / O[v, b][0]
            s[f"c1_pf15_pred{v}_{b}"] = g
            s[f"c1_pf15_pred{v}_{b}_err"] = float(np.hypot(P[v, b][1], P[v, b][0] / O[v, b][0] * O[v, b][1]) / O[v, b][0])
            num += w[b] * O[v, b][0] ** 2 * g
        s[f"c1_pf15_pred{v}_all"] = float(num / sum(w[b] * O[v, b][0] ** 2 for b in pf.BANDS))
    (ROOT / OUT["pred"]).write_text(json.dumps(s, indent=1))
    for v in (1, 2):
        print(f"predicted g_t FoV{v}: all {s[f'c1_pf15_pred{v}_all']:.3f} |", *[f"{b} {s[f'c1_pf15_pred{v}_{b}']:.2f}" for b in pf.BANDS])


def step_summary(_):
    s = json.loads((ROOT / OUT["pred"]).read_text())
    A = pd.read_csv(ROOT / OUT["real"], dtype={"source_id": "int64"})
    A = A[A.star_skipped == 0]
    D = pd.read_csv(ROOT / OUT["inj"], dtype={"source_id": "int64"})
    pj = json.loads((ROOT / "results/c1_postfreeze.json").read_text())
    s["c1_pf15_n_stars"] = int(len(A))
    for rel in ("map", "L"):
        for var in VARIANTS if rel == "map" else ("old", "new"):
            R = ratios(D, var)
            for v in (1, 2):
                rm = {b: R[v, b][0] for b in pf.BANDS}
                for b in ("all",) + tuple(pf.BANDS):
                    x = A if b == "all" else A[A.band == b]
                    g, e, n = ss.stack_deatt(x, f"{rel}_{var}_g_t{v}", rm, R[v, b][1], R[v, b][2])
                    k = f"c1_pf15_{rel}_{var}{v}_{b}"
                    s[k], s[k + "_err"], s[k + "_z1"], s[k + "_ratio"] = g, e, float((g - 1) / e), R[v, b][0]
                sl, se, z, _ = vs.regress(A, f"{rel}_{var}_g_t{v}", rm)
                s[f"c1_pf15_{rel}_{var}{v}_bprp"], s[f"c1_pf15_{rel}_{var}{v}_bprp_err"], s[f"c1_pf15_{rel}_{var}{v}_bprp_z"] = sl, se, z
    # the change with time (PF9 "gse"), same calibration as src/c1_t7ccd.py
    Q = lambda grp, b, q="mean": pj[f"c1_pf_inj_resamp_g1_fecz_g_{grp}_{b}_{q}"]
    for var in ("old", "new"):
        for v in (1, 2):
            ga, gb = f"era_{var}_g_gt{v}DR3", f"era_{var}_g_gt{v}post"
            c = pf.deatt_contrast(A, ga, gb, A[f"era_{var}_t{v}_cov_g"], A.band.map(lambda z: Q(f"{v}DR3", z)),
                                  A.band.map(lambda z: Q(f"{v}post", z)), Q(f"{v}DR3", "all", "mc_se"), Q(f"{v}post", "all", "mc_se"), np.nan)
            s.update({f"c1_pf15_era_{var}{v}{k}": x for k, x in c.items()})
    G = lambda var, v: s[f"c1_pf15_map_{var}{v}_all"]
    E = lambda var, v: s[f"c1_pf15_map_{var}{v}_all_err"]
    for var in ("new", "rev", "swap"):
        for v in (1, 2):
            s[f"c1_pf15_removed_{var}{v}"] = float(1 - (1 - G(var, v)) / (1 - G("old", v)))
    Rm = lambda var: [s[f"c1_pf15_removed_{var}{v}"] for v in (1, 2)]
    # a control "works as well" if it brings g_t as close to 1 as the real term in either field
    fail = all(abs(1 - G(c, v)) > abs(1 - G("new", v)) for c in ("rev", "swap") for v in (1, 2))
    near = all(abs(1 - G("new", v)) <= max(0.10, 3 * E("new", v)) for v in (1, 2))
    s["c1_pf15_controls_fail"] = int(fail)
    s["c1_pf15_reading"] = ("YES, EXPLAINED" if near and fail else "PARTLY" if min(Rm("new")) >= 0.5 and fail else
                            "NO" if max(Rm("new")) < 0.25 else "UNCLEAR")
    (ROOT / OUT["summary"]).write_text(json.dumps(s, indent=1))
    print("reading:", s["c1_pf15_reading"], "| controls fail:", bool(fail), "| removed new/rev/swap:", *[np.round(Rm(c), 2) for c in ("new", "rev", "swap")])


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=("inj", "predict", "real", "summary"))
    ap.add_argument("--procs", type=int, default=4)
    a = ap.parse_args()
    globals()[f"step_{a.step}"](a.procs)
