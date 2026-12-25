"""c1_pf14.py: PF14 of notes/c1-postfreeze-checks.md (EXPLORATORY; plan committed before any g was computed).
Could noise in DR4's published colour_factor_al (cf), or missing / gated CCDs, cause g_t < 1? Which part of cf carries it?

  cf      colour factors and transit metadata of the 1,447 stars (frozen cleaning, gate cut; no positions kept)
          -> $PF14_CACHE/c1_pf14_cf.pkl (default: the system temp folder; rebuildable)
  noise   (A) structure function of the transit-mean cf between transits of different stars, per FoV x window class x
          CCD row; upper bound f on the noise fraction -> results/c1_pf14_noise.json
  ref     reference tables R (FoV x window class x row x CCD) and S (same per 30-day bin; >= 5 transits)
          -> data/derived/c1_pf14_ref.csv
  real    (B) frozen "gs" fit with g_t split into row / comp / slow / fast -> data/derived/c1_pf14_real.csv
  inj     the same fits on injections g_true = 1 (T3, resampled; PF1 subset, 20 draws) -> data/derived/c1_pf14_inj.csv
  summary -> results/c1_pf14.json (includes the noise bound)
Usage: python src/c1_pf14.py STEP [--procs 4]   (steps in this order; "all" runs them all)
"""
import json
import os
import sys
import tempfile
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import c1_fit  # noqa: E402
import c1_fov_tests as ft  # noqa: E402
import c1_injection as inj  # noqa: E402
import c1_pilot  # noqa: E402
import c1_postfreeze as pf  # noqa: E402
import c1_synth_star as ss  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
CF_PKL = Path(os.environ.get("PF14_CACHE", tempfile.gettempdir())) / "c1_pf14_cf.pkl"
OUT = {"noise": "results/c1_pf14_noise.json", "ref": "data/derived/c1_pf14_ref.csv", "real": "data/derived/c1_pf14_real.csv",
       "inj": "data/derived/c1_pf14_inj.csv", "summary": "results/c1_pf14.json"}
LAGS = ((0, .5), (.5, 5), (5, 20), (20, 40), (40, 80))
BIN_D, MIN_CELL, COMP_RMS, N_DRAWS, SEED = 30.0, 5, 0.05, 20, 20261222
PARTS = ("row", "comp", "slow", "fast")
KEY = ["fov", "wc", "row", "ccd"]
_REF = {}


def ccd_row(tid):
    return (np.asarray(tid).astype(np.int64) >> 12) & 7


def cf_star(sid):
    try:
        tr, ph = c1_pilot.load_star(sid)
        d = c1_fit.prepare(tr, ph, exclude_gated=True)[0]
    except c1_fit.FitError:
        return None
    z = pd.to_numeric(tr.set_index("transit_id")["zeta"], errors="coerce")
    return pd.DataFrame({"source_id": sid, "transit_id": d.transit_id, "ccd": d.ccd, "fov": d.fov, "wc": d.g_class,
                         "t": d.t_obs, "cf": d.cf / 1e3, "zeta": z.reindex(d.transit_id).to_numpy(), "row": ccd_row(d.transit_id)})


def sample():
    return pd.read_csv(ROOT / pf.SAMPLE, dtype={"source_id": "int64"})


def step_cf(procs):
    C = pd.concat([x for x in pf._pool(cf_star, list(sample().source_id), procs) if x is not None], ignore_index=True)
    C.to_pickle(CF_PKL)
    print(f"cf: {len(C)} observations, {C.source_id.nunique()} stars", flush=True)


def step_noise(_):
    C = pd.read_pickle(CF_PKL)
    s = {}
    zr = C.drop_duplicates("transit_id").groupby(["fov", "row"]).zeta
    q = zr.quantile([.05, .95]).unstack()                  # check of the row bits: zeta ranges of rows must not overlap
    s["c1_pf14_row_zeta_overlaps"] = int(sum((g.sort_values(.05)[.05].to_numpy()[1:] < g.sort_values(.05)[.95].to_numpy()[:-1]).sum()
                                             for _, g in q.groupby("fov")))
    s["c1_pf14_n_rows"] = int(C.row.nunique())
    T = C.groupby(["source_id", "transit_id", "fov", "wc", "row", "t"], as_index=False).agg(m=("cf", "mean"), n=("cf", "size"))
    s["c1_pf14_n_transits"], s["c1_pf14_n_transits_full"] = int(len(T)), int((T.n == 9).sum())
    T = T[(T.n == 9) & np.isfinite(T.t)]
    for f in (1, 2):
        pool = {}
        for wc, sw in T[T.fov == f].groupby("wc"):
            ns = sw.groupby("source_id").m.transform("size")
            x = sw[ns >= 5]
            v_in = float((x.m - x.groupby("source_id").m.transform("mean")).pow(2).sum() / (len(x) - x.source_id.nunique()))
            acc = {lag: [0.0, 0] for lag in LAGS}
            for _, g in sw.groupby("row"):
                g = g.sort_values("t")
                t, m, sid = g.t.to_numpy(), g.m.to_numpy(), g.source_id.to_numpy()
                for i in range(len(t)):
                    j = np.arange(i + 1, np.searchsorted(t, t[i] + LAGS[-1][1], side="right"))
                    j = j[sid[j] != sid[i]]
                    dt, d2 = t[j] - t[i], (m[j] - m[i]) ** 2
                    for lag in LAGS:
                        k = (dt > lag[0]) & (dt <= lag[1])
                        acc[lag][0] += float(d2[k].sum()); acc[lag][1] += int(k.sum())
            p = f"c1_pf14_fov{f}_wc{int(wc)}"
            s[p + "_n"], s[p + "_sd_within"] = int(len(sw)), float(np.sqrt(v_in))
            for (lo, hi), (a, n) in acc.items():
                s[f"{p}_sf_{lo:g}_{hi:g}"] = float(np.sqrt(0.5 * a / n)) if n else np.nan
                s[f"{p}_npairs_{lo:g}_{hi:g}"] = n
            v40 = s[p + "_sf_20_40"] ** 2
            s[p + "_f"] = v40 / v_in
            pool[wc] = (len(x), v40, v_in)
        w = np.array([a[0] for a in pool.values()], float)
        s[f"c1_pf14_fov{f}_f"] = float((w * [a[1] for a in pool.values()]).sum() / (w * [a[2] for a in pool.values()]).sum())
    (ROOT / OUT["noise"]).write_text(json.dumps(s, indent=1))
    for k, v in s.items():
        print(k, round(v, 4) if isinstance(v, float) else v)


def step_ref(_):
    C = pd.read_pickle(CF_PKL)
    R = C.groupby(KEY).cf.agg(["mean", "size"]).reset_index().assign(tb=-1)
    C = C[np.isfinite(C.t)].copy()
    C["tb"] = np.floor(C.t / BIN_D).astype(int)
    S = C.groupby(KEY + ["tb"]).cf.agg(["mean", "size"]).reset_index()
    out = pd.concat([R, S[S["size"] >= MIN_CELL]], ignore_index=True)
    out.to_csv(ROOT / OUT["ref"], index=False)
    print(f"ref: {len(R)} mean cells, {int((S['size'] >= MIN_CELL).sum())} of {len(S)} time cells kept", flush=True)


def ref():
    if not _REF:
        T = pd.read_csv(ROOT / OUT["ref"])
        R = T[T.tb == -1].set_index(KEY)["mean"]
        _REF.update(R=R, S=T[T.tb != -1].set_index(KEY + ["tb"])["mean"], R9=R.groupby(level=KEY[:3]).mean())
    return _REF


def split_columns(dfo, nu_used):
    """The frozen gs columns plus gt_v split into PARTS (they add up to gt_v); returns table and the part names used."""
    d = ft.gsplit_columns(dfo, nu_used)
    r = ref()
    dnu = (c1_fit.nu_from_colour(d["C_G"].to_numpy()) - nu_used) * 1e-3
    wc, row = d["g_class"].to_numpy() % 10, ccd_row(d["transit_id"])
    k4 = pd.MultiIndex.from_arrays([d["fov"], wc, row, d["ccd"]])
    k5 = pd.MultiIndex.from_arrays([d["fov"], wc, row, d["ccd"], np.floor(d["t_obs"].fillna(-1e9) / BIN_D).astype(int)])
    R = 1e3 * r["R"].reindex(k4).to_numpy()
    S = 1e3 * r["S"].reindex(k5).to_numpy()
    S = np.where(np.isfinite(S), S, R)
    g = d["transit_id"].to_numpy()
    mean = lambda x: pd.Series(x).groupby(g).transform("mean").to_numpy()
    rowp = 1e3 * r["R9"].reindex(pd.MultiIndex.from_arrays([d["fov"], wc, row])).to_numpy()
    full = mean(R)
    raw = {"row": rowp, "comp": full - rowp, "slow": mean(S) - full}
    raw["fast"] = mean(d["cf"].to_numpy()) - full - raw["slow"]
    names = {}
    for f in (1, 2):
        m = (d["fov"] == f).to_numpy()
        c = {p: np.where(m, x - x[m].mean(), 0.0) for p, x in raw.items()} if m.any() else {}
        if not c:
            continue
        if np.sqrt(np.mean(c["comp"][m] ** 2)) < COMP_RMS * 1e3:
            c["row"] = c["row"] + c.pop("comp")
        tot = sum(c.values()) * dnu
        assert np.allclose(tot, d[f"gt{f}"], atol=1e-6 * max(np.abs(d[f"gt{f}"]).max(), 1e-12)), "parts do not add up to gt"
        for p, x in c.items():
            d[f"p_{p}{f}"] = x * dnu
            names[f"{p}{f}"] = f"x:p_{p}{f}"
    return d, names


def split_fit(dfo, flux, nu_used, eps):
    d, names = split_columns(dfo, nu_used)
    ex = ("gw1", "gw2", "cz1", "cz2") + tuple(n[2:] for n in names.values())
    ok = tuple(c for c in ex if d[c].abs().max() > 0)
    f = pf._try(lambda: c1_fit.fit_model(d, flux, nu_used, eps, ("b", "k"), window=True, colour_col="C_G", g_groups="fov",
                                         k_split=True, extra_cols=ok))
    return f, names


def record(r, f, names):
    pairs = [(f"sr{v}", f"slow{v}", f"row{v}") for v in (1, 2) if f"slow{v}" in names and f"row{v}" in names]
    ft.rx(r, f, "p", {**names, "w1": "x:gw1", "w2": "x:gw2"}, pairs)


def real_star(meta):
    row = {"source_id": meta.source_id, "band": meta.band}
    try:
        _, dfo, flux, nu_used, eps = pf.prep(meta)
    except c1_fit.FitError:
        return {**row, "star_skipped": 1}
    row["star_skipped"] = 0
    record(row, *split_fit(dfo, flux, nu_used, eps))
    ft.rx(row, ft.gsplit_fit(dfo, flux, nu_used, eps), "gs", ft.GS_NAMES, ft.GS_PAIRS)      # must equal the frozen fit
    return row


def inj_star(args):
    meta, seed = args
    rng = np.random.default_rng(seed)
    try:
        st, truths = inj.star_setup(meta, exclude_gated=True)
    except c1_fit.FitError:
        return []
    rows = []
    for k in range(N_DRAWS):
        row = {"source_id": meta.source_id, "band": meta.band, "draw": k}
        try:
            d = inj.simulate(st, truths["T3"], "resamp", 1.0, rng, fourier=False)
        except c1_fit.FitError:
            continue
        d["g_class"] = d["fov"] * 10 + d["g_class"]
        record(row, *split_fit(d, st["flux"], st["nu_used"], st["eps_agis"]))
        rows.append(row)
    return rows


def _ns(df):
    return [SimpleNamespace(**m._asdict()) for m in df.itertuples(index=False)]


def step_real(procs, n=None):
    df = pd.DataFrame(pf._pool(real_star, _ns(sample().head(n) if n else sample()), procs))
    if n is None:
        df.to_csv(ROOT / OUT["real"], index=False)
    print(f"real: {len(df)} stars, {int(df.star_skipped.sum())} skipped, {int(df.skip_p.sum())} without a split fit", flush=True)
    return df


def step_inj(procs):
    s = pf.inj_sample()
    jobs = list(zip(_ns(s), np.random.SeedSequence(SEED).spawn(len(s))))
    df = pd.DataFrame([r for part in pf._pool(inj_star, jobs, procs) for r in part])
    df.to_csv(ROOT / OUT["inj"], index=False)
    print(f"inj: {df.source_id.nunique()} stars, {len(df)} rows", flush=True)


def step_summary(_):
    s = json.loads((ROOT / OUT["noise"]).read_text())
    A = pd.read_csv(ROOT / OUT["real"], dtype={"source_id": "int64"})
    A = A[A.star_skipped == 0]
    D = pd.read_csv(ROOT / OUT["inj"], dtype={"source_id": "int64"})
    fz = pd.read_csv(ROOT / pf.FITS, dtype={"source_id": "int64"})
    m = A.merge(fz[["source_id", "gs_g_t1", "gs_g_t2"]], on="source_id", suffixes=("", "_fz"))
    s["c1_pf14_check_gs_maxdiff"] = float(max((m[f"gs_g_t{v}"] - m[f"gs_g_t{v}_fz"]).abs().max() for v in (1, 2)))
    s["c1_pf14_n_stars"], s["c1_pf14_n_inj_stars"] = int(len(A)), int(D.source_id.nunique())
    # (A) reading
    du = json.loads((ROOT / "results/c1_v4_dust.json").read_text())
    ok = True
    for v in (1, 2):
        g, e = du[f"c1_v4d_all_map_t{v}_g"], du[f"c1_v4d_all_map_t{v}_g_err"]
        for lab, f in (("", s[f"c1_pf14_fov{v}_f"]), ("_wc1", s[f"c1_pf14_fov{v}_wc1_f"])):
            z = (1 - f - g) / e
            s[f"c1_pf14_fov{v}{lab}_max_attenuation"], s[f"c1_pf14_fov{v}{lab}_noise_z"] = float(1 - f), float(z)
            ok &= z >= 3
    s["c1_pf14_reading_noise"] = "NOISE CANNOT EXPLAIN" if ok else "NOT EXCLUDED"
    # (B)
    res = {}
    for v in (1, 2):
        for p in PARTS:
            col = f"p_g_{p}{v}"
            rat, mc, pull = {}, {}, {}
            for b, sb in [("all", D)] + list(D.groupby("band")):
                x = sb[[col, col + "_se", "draw"]].dropna()
                if x.empty or x.draw.nunique() < 2 or len(x) < 5 * N_DRAWS:
                    continue
                per = np.array([pf._ivs(q, col) for _, q in x.groupby("draw")])
                rat[b], mc[b] = float(per.mean()), float(per.std(ddof=1) / np.sqrt(len(per)))
                pull[b] = float(((x[col] - per.mean()) / x[col + "_se"]).std())
            for b, sb in [("all", A[A.band.isin(rat)])] + list(A.groupby("band")):
                if b not in rat or sb[col].notna().sum() < 5:
                    continue
                g, e, n = ss.stack_deatt(sb, col, rat, mc[b], pull[b])
                k = f"c1_pf14_{p}{v}_{b}"
                s[k + "_ratio"], s[k + "_g"], s[k + "_g_err"], s[k + "_n"] = rat[b], g, e, n
                s[k + "_z1"] = float((g - 1) / e)
            if "all" in rat:
                res[p, v] = (rat, mc["all"], pull["all"])
        if ("slow", v) in res and ("row", v) in res:
            (rs, ms, ps), (rr, mr, pr) = res["slow", v], res["row", v]
            q = A[A.band.isin([b for b in rs if b in rr])]
            c = pf.deatt_contrast(q, f"p_g_slow{v}", f"p_g_row{v}", q[f"p_sr{v}_cov_g"], q.band.map(rs), q.band.map(rr),
                                  ms, mr, max(ps, pr))
            s.update({f"c1_pf14_slow_minus_row{v}_all{k}": x for k, x in c.items()})
    lo = lambda p, v: s[f"c1_pf14_{p}{v}_all_z1"] <= -3
    near = lambda p, v: abs(s[f"c1_pf14_{p}{v}_all_z1"]) < 3
    zz = [s[f"c1_pf14_slow_minus_row{v}_all_z"] for v in (1, 2)]
    if all(lo("comp", v) and near("row", v) and near("slow", v) for v in (1, 2)):
        rd = "MISSING CCDS"
    elif max(zz) <= -3:
        rd = "LOCALISED IN TIME CHANGE"
    elif min(zz) >= 3:
        rd = "LOCALISED IN THE ROW PATTERN"
    else:
        rd = "NOT LOCALISED"
    s["c1_pf14_reading_split"] = rd
    (ROOT / OUT["summary"]).write_text(json.dumps(s, indent=1))
    print("reading noise:", s["c1_pf14_reading_noise"], "| split:", rd)


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=("cf", "noise", "ref", "real", "inj", "summary", "all"))
    ap.add_argument("--procs", type=int, default=4)
    a = ap.parse_args()
    for st_ in (("cf", "noise", "ref", "real", "inj", "summary") if a.step == "all" else (a.step,)):
        globals()[f"step_{st_}"](a.procs)
