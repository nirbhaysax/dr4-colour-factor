"""c1_pf_v4x.py: post-Version-4 checks PF10-PF13 (EXPLORATORY). Plans and readings fixed in
notes/c1-postfreeze-checks.md ("Checks after Version 4", written 2026-12-19 ~15:50 IST before any was computed).
Uses the 1,447 stars that produced the brightness-split hint, so nothing here confirms anything for Version 5.

PF10: across-star (real) and estimator (injection, per-star-centred draws) correlation of the control contrasts
      Delta g_t and Delta g_w (c1_v4_readout outputs), per control split and FoV.
PF11: per control star, mean C_G of the brighter ("a") minus fainter ("b") transits at the matched fraction, per FoV;
      predicted calibrated Delta g_t = V4-3 case-L BP-RP slope x weighted mean dC, against the observed control contrast.
PF12: model "gs" plus st_v = gt_v (C_G - Cbar_v), sw_v = gw_v (C_G - Cbar_v), czs_v = cz_v (C_G - Cbar_v) on the control
      stars; injections (T3 resampled, 20 paired draws): A g_true = 1, B g_true = 1 + S_INJ (C_true - mean C_true).
PF13: RVS epoch Teff stacked in 10 phase bins per star (counts only; no g).
Outputs: data/derived/c1_pf_v4x_real.csv, c1_pf_v4x_inj.csv, c1_pf_v4x_rvs.csv; results/c1_pf_v4x.json.
Usage: python src/c1_pf_v4x.py [real|inj|rvs|summary|all] [--procs 4]
"""
import json
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import c1_colour  # noqa: E402
import c1_fit  # noqa: E402
import c1_fov_tests as ft  # noqa: E402
import c1_injection as inj  # noqa: E402
import c1_pilot  # noqa: E402
import c1_postfreeze as pf  # noqa: E402
import c1_v4_readout as ro  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
S_INJ, N_DRAWS, SEED, N_BINS, T_PREC = 0.4, 20, 20261221, 10, 125.0
CTRLS = ("ctrl_wc13", "ctrl_wc16", "ctrl_gate")
OUT = {"real": "data/derived/c1_pf_v4x_real.csv", "inj": "data/derived/c1_pf_v4x_inj.csv",
       "rvs": "data/derived/c1_pf_v4x_rvs.csv", "json": "results/c1_pf_v4x.json"}
COEF = tuple(f"{p}{v}" for p in ("gt", "gw", "st", "sw") for v in (1, 2))


# ---------------------------------------------------------------- PF12 model
def slope_cols(d, nu_used):
    ds = ft.gsplit_columns(d, nu_used)
    C = ds["C_G"].to_numpy(float)
    for v in (1, 2):
        m = (ds["fov"] == v).to_numpy()
        if not m.any():
            continue
        cbar = float(ds[m].groupby("transit_id")["C_G"].first().mean())
        dc = np.where(m, C - cbar, 0.0)
        for p, q in (("gt", "st"), ("gw", "sw"), ("cz", "czs")):
            ds[f"{q}{v}"] = ds[f"{p}{v}"].to_numpy() * dc
    return ds


def slope_fit(d, flux, nu_used, eps):
    d = d[np.isfinite(d["C_G"])].reset_index(drop=True)
    if d["g_class"].nunique() != 1:
        return None
    ds = slope_cols(d, nu_used)
    cols = [c for c in ("gw1", "gw2", "gt1", "gt2", "cz1", "cz2", "st1", "st2", "sw1", "sw2", "czs1", "czs2")
            if c in ds and (ds[c] != 0).any()]
    return pf._try(lambda: c1_fit.fit_model(ds, flux, nu_used, eps, ("b", "k"), window=True, colour_col="C_G",
                                            g_groups="fov", k_split=True, extra_cols=tuple(cols)))


def coefs(f, row, prefix):
    row[f"{prefix}_skip"] = int(f is None)
    if f is None:
        return
    for c in COEF:
        n = "x:" + c
        if n in f["names"]:
            i = f["names"].index(n)
            row[f"{prefix}_{c}"], row[f"{prefix}_{c}_se"] = float(f["est"][i]), float(np.sqrt(f["cov"][i, i]))


def is_ctrl(m):
    return ro.CTRL_G[0] <= m.phot_g_mean_mag < ro.CTRL_G[1]


# ---------------------------------------------------------------- real pass (PF11 + PF12)
def real_star(args):
    meta, fr = args
    row = {"source_id": meta.source_id, "band": meta.band}
    try:
        tr, ph = c1_pilot.load_star(meta.source_id)
        d, flux, nu_used, eps = c1_fit.prepare(tr, ph, exclude_gated=True)
        dg, fitg = c1_colour.add_g_colour(d, ph, transits=flux.index)
        if fitg["n"] < ft.MIN_COLOURS:
            raise c1_fit.FitError("few colours")
    except c1_fit.FitError:
        row["star_skipped"] = 1
        return row
    row["star_skipped"] = 0
    dg = dg[np.isfinite(dg["C_G"])].reset_index(drop=True)
    G_tr = ro.g_of_transits(ph, dg["transit_id"].unique())
    for s in CTRLS:                                     # PF11: colour difference of the halves per FoV
        grp = ro.groups(dg, s, G_tr, fr.get(s))
        x = dg.assign(grp=grp)
        for v in (1, 2):
            t = x[(x["fov"] == v) & x["grp"].isin(["a", "b"])].groupby("transit_id").agg(C=("C_G", "first"),
                                                                                       g=("grp", "first"))
            ca, cb = t.loc[t.g == "a", "C"], t.loc[t.g == "b", "C"]
            if len(ca) and len(cb):
                row[f"{s}_dC{v}"] = float(ca.mean() - cb.mean())
    coefs(slope_fit(dg, flux, nu_used, eps), row, "real")
    return row


def inj_star(args):
    meta, seed = args
    rows = []
    try:
        st, truths = inj.star_setup(meta, exclude_gated=True)
    except c1_fit.FitError:
        return rows
    truth = truths["T3"]
    C_true = c1_colour.predict(truth["curve"], st["t_tr"])
    g_arr = 1.0 + S_INJ * (C_true[st["seg"]] - np.nanmean(C_true))
    for k, sd in enumerate(seed.spawn(N_DRAWS)):
        for scen, g in (("A", 1.0), ("B", g_arr)):
            rng = np.random.default_rng(sd)             # paired: the same noise for A and B
            try:
                d = inj.simulate(st, truth, "resamp", g, rng, fourier=False)
            except c1_fit.FitError:
                continue
            r = {"source_id": meta.source_id, "draw": k, "scen": scen}
            coefs(slope_fit(d, st["flux"], st["nu_used"], st["eps_agis"]), r, "x")
            rows.append(r)
    return rows


def step_real(procs):
    fr = json.loads((ROOT / ro.FRAC_JSON).read_text())
    jobs = [(SimpleNamespace(**m._asdict()), fr) for m in ro._sample().itertuples(index=False) if is_ctrl(m)]
    pd.DataFrame(pf._pool(real_star, jobs, procs)).to_csv(ROOT / OUT["real"], index=False)


def step_inj(procs):
    real = pd.read_csv(ROOT / OUT["real"], dtype={"source_id": "int64"})
    keep = set(real.loc[real.get("real_skip", pd.Series(1, index=real.index)) == 0, "source_id"])
    smp = [m for m in ro._sample().itertuples(index=False) if m.source_id in keep]
    seeds = np.random.SeedSequence(SEED).spawn(len(smp))
    jobs = [(SimpleNamespace(**m._asdict()), sd) for m, sd in zip(smp, seeds)]
    pd.DataFrame([r for part in pf._pool(inj_star, jobs, procs) for r in part]).to_csv(ROOT / OUT["inj"], index=False)


# ---------------------------------------------------------------- PF13
def rvs_star(args):
    meta, rv = args
    import c1_v4_spec as vs
    row = {"source_id": meta.source_id}
    period = vs.star_period(meta)
    tr, ph = c1_pilot.load_star(meta.source_id)
    r = rv[rv.transit_id.isin(ph.index)]
    t = pd.to_numeric(ph.loc[r.transit_id, "g_obs_time"], errors="coerce").to_numpy(float)
    y = r.teff_gspspec.to_numpy(float)
    s = 0.5 * (r.teff_gspspec_upper - r.teff_gspspec_lower).to_numpy(float)
    sl = 0.5 * (r.logg_gspspec_upper - r.logg_gspspec_lower).to_numpy(float)
    ok = np.isfinite(t) & np.isfinite(y) & np.isfinite(s) & (s > 0)
    row["n_epochs"] = int(ok.sum())
    if not np.isfinite(period) or ok.sum() == 0:
        row["no_period_or_epochs"] = 1
        return row
    phimax, _ = vs.hot_coverage(ph, period, t[ok])
    hot = int(np.floor(phimax * N_BINS)) % N_BINS if np.isfinite(phimax) else -1
    row["hot_bin"] = hot
    for cut, m in (("a", ok), ("b", ok & (sl < 0.25))):
        b = np.floor(((t[m] / period) % 1.0) * N_BINS).astype(int)
        ws = pd.Series(1 / s[m] ** 2).groupby(b).sum()
        sig = 1 / np.sqrt(ws)
        good = set(sig.index[sig < T_PREC])
        row[f"{cut}_n_epochs"] = int(m.sum())
        row[f"{cut}_n_good_bins"] = len(good)
        row[f"{cut}_hot_good"] = int(hot in good)
        row[f"{cut}_hot_sigma"] = float(sig.get(hot, np.nan))
        row[f"{cut}_median_bin_sigma"] = float(sig.median()) if len(sig) else np.nan
    return row


def step_rvs(procs):
    import c1_v4_spec as vs
    rv = vs.load_rv()
    smp = ro._sample().set_index("source_id")
    jobs = [(SimpleNamespace(source_id=sid, **smp.loc[sid].to_dict()), g) for sid, g in rv.items() if sid in smp.index]
    pd.DataFrame(pf._pool(rvs_star, jobs, procs)).to_csv(ROOT / OUT["rvs"], index=False)


# ---------------------------------------------------------------- summary
def wcorr(x, y, w):
    m = np.isfinite(x) & np.isfinite(y) & np.isfinite(w)
    x, y, w = x[m], y[m], w[m]
    mx, my = np.average(x, weights=w), np.average(y, weights=w)
    return float(np.sum(w * (x - mx) * (y - my)) / np.sqrt(np.sum(w * (x - mx) ** 2) * np.sum(w * (y - my) ** 2))), \
        int(m.sum())


def stack(df, col):
    x = df[[col, col + "_se"]].dropna()
    x = x[x[col + "_se"] > 0]
    w = 1 / x[col + "_se"] ** 2
    g = float((w * x[col]).sum() / w.sum())
    chi = float((w * (x[col] - g) ** 2).sum() / max(len(x) - 1, 1))
    return g, float(np.sqrt(1 / w.sum()) * max(1.0, np.sqrt(chi))), int(len(x))


def summary():
    s = {}
    ctrl = pd.read_csv(ROOT / ro.CTRL_CSV, dtype={"source_id": "int64"})
    rinj = pd.read_csv(ROOT / ro.INJ_CSV, dtype={"source_id": "int64"})
    v4ro = json.loads((ROOT / ro.OUT_JSON).read_text())
    dust = json.loads((ROOT / "results/c1_v4_dust.json").read_text())
    # PF10
    for sp in CTRLS:
        for v in (1, 2):
            k = f"c1_pf10_{sp}_fov{v}"
            wt = 1 / (ctrl[f"{sp}_t{v}_gdiff_se"] ** 2 + ctrl[f"{sp}_w{v}_gdiff_se"] ** 2).to_numpy()
            s[k + "_corr_real"], s[k + "_n_stars"] = wcorr(ctrl[f"{sp}_t{v}_gdiff"].to_numpy(),
                                                            ctrl[f"{sp}_w{v}_gdiff"].to_numpy(), wt)
            D = rinj[rinj.split == sp].copy()
            D["dt"], D["dw"] = D[f"x_g_gt{v}a"] - D[f"x_g_gt{v}b"], D[f"x_g_gw{v}a"] - D[f"x_g_gw{v}b"]
            D = D[np.isfinite(D.dt) & np.isfinite(D.dw)]
            for c in ("dt", "dw"):
                D[c + "0"] = D[c] - D.groupby("source_id")[c].transform("mean")
            var = D.groupby("source_id").dt0.transform("var") + D.groupby("source_id").dw0.transform("var")
            s[k + "_corr_estimator"], s[k + "_n_draw_rows"] = wcorr(D.dt0.to_numpy(), D.dw0.to_numpy(),
                                                                    (1 / var).to_numpy())
    s["c1_pf10_reading"] = "TRADE-OFF" if s["c1_pf10_ctrl_wc13_fov1_corr_estimator"] <= -0.3 else \
        "NO TRADE-OFF of this kind"
    # PF11
    real = pd.read_csv(ROOT / OUT["real"], dtype={"source_id": "int64"})
    m = real.merge(ctrl, on="source_id", how="inner", suffixes=("", "_c"))
    for sp in CTRLS:
        for v in (1, 2):
            k = f"c1_pf11_{sp}_fov{v}"
            x = m[np.isfinite(m[f"{sp}_dC{v}"]) & np.isfinite(m[f"{sp}_t{v}_gdiff"]) & (m[f"{sp}_t{v}_gdiff_se"] > 0)]
            w = 1 / x[f"{sp}_t{v}_gdiff_se"] ** 2
            dC = float((w * x[f"{sp}_dC{v}"]).sum() / w.sum())
            sl, sle = dust[f"c1_v4d_all_L_t{v}_bprp"], dust[f"c1_v4d_all_L_t{v}_bprp_err"]
            pred, pred_e = sl * dC, abs(sle * dC)
            obs, obs_e = v4ro[f"c1_v4ro_{sp}_t{v}"], v4ro[f"c1_v4ro_{sp}_t{v}_err"]
            z = (obs - pred) / np.hypot(obs_e, pred_e)
            s.update({k + "_mean_dC": dC, k + "_median_dC": float(x[f"{sp}_dC{v}"].median()), k + "_n_stars": int(len(x)),
                      k + "_pred": pred, k + "_pred_err": pred_e, k + "_obs": obs, k + "_obs_err": obs_e,
                      k + "_obs_minus_pred_z": float(z), k + "_obs_over_pred": float(obs / pred) if pred else np.nan})
    zz = [s[f"c1_pf11_ctrl_wc13_fov{v}_obs_minus_pred_z"] for v in (1, 2)]
    s["c1_pf11_reading"] = ("CONSISTENT (one colour effect could explain both)" if all(abs(z) < 3 for z in zz) else
                            "LARGER THAN THE COLOUR TREND" if any(z <= -3 for z in zz) else "UNCLEAR")
    # PF12
    ok = real[real.get("real_skip", 1) == 0]
    s["c1_pf12_n_stars"] = int(len(ok))
    D = pd.read_csv(ROOT / OUT["inj"], dtype={"source_id": "int64"})
    D = D[(D.x_skip == 0) & D.source_id.isin(ok.source_id)]
    reads = {}
    for v in (1, 2):
        k = f"c1_pf12_fov{v}"
        S, Se, n = stack(ok, f"real_st{v}")
        G, Ge, _ = stack(ok, f"real_gt{v}")
        Sw, Swe, _ = stack(ok, f"real_sw{v}")
        per = {}
        for scen in ("A", "B"):
            sub = D[D.scen == scen]
            per[scen] = pd.DataFrame({d: {"xst": pf._ivs(g, f"x_st{v}"), "xgt": pf._ivs(g, f"x_gt{v}"),
                                          "xsw": pf._ivs(g, f"x_sw{v}")} for d, g in sub.groupby("draw")}).T
        nd = len(per["A"])
        rt, rt_e = float(per["A"].xgt.mean()), float(per["A"].xgt.std(ddof=1) / np.sqrt(nd))
        leak, leak_e = float(per["A"].xst.mean()), float(per["A"].xst.std(ddof=1) / np.sqrt(nd))
        dd = (per["B"].xst - per["A"].xst).dropna() / S_INJ
        rs, rs_e = float(dd.mean()), float(dd.std(ddof=1) / np.sqrt(len(dd)))
        g_cal = G / rt
        s_cal = (S - g_cal * leak) / rs
        s_cal_e = float(np.sqrt((Se / rs) ** 2 + (g_cal * leak_e / rs) ** 2 + (s_cal * rs_e / rs) ** 2))
        sl, sle = dust[f"c1_v4d_all_L_t{v}_bprp"], dust[f"c1_v4d_all_L_t{v}_bprp_err"]
        s.update({k + "_st_raw": S, k + "_st_raw_err": Se, k + "_n": n, k + "_gt_raw": G, k + "_gt_raw_err": Ge,
                  k + "_sw_raw": Sw, k + "_sw_raw_err": Swe, k + "_ratio_gt": rt, k + "_ratio_gt_mc_se": rt_e,
                  k + "_leak_st": leak, k + "_leak_st_mc_se": leak_e, k + "_ratio_st": rs, k + "_ratio_st_mc_se": rs_e,
                  k + "_gt_cal": g_cal, k + "_gt_cal_err": float(Ge / rt), k + "_st_cal": float(s_cal),
                  k + "_st_cal_err": s_cal_e, k + "_st_cal_z": float(s_cal / s_cal_e),
                  k + "_cross_star_slope_L": sl, k + "_cross_star_slope_L_err": sle,
                  k + "_st_minus_cross_z": float((s_cal - sl) / np.hypot(s_cal_e, sle)), k + "_n_draws": int(nd),
                  # stars needed (same kind) for the cross-star slope to reach 3 sigma: n x (err / (slope_L / 3))^2
                  k + "_n_stars_for_3sigma_at_cross_slope": float(n * (s_cal_e / (sl / 3)) ** 2)})
        reads[v] = (s_cal / s_cal_e, (s_cal - sl) / np.hypot(s_cal_e, sle))
    s["c1_pf12_reading_slope"] = "WITHIN-STAR SLOPE" if any(reads[v][0] >= 3 for v in reads) else "NO WITHIN-STAR SLOPE (< 3 sigma)"
    s["c1_pf12_reading_match"] = "MATCHES THE CROSS-STAR SLOPE" if all(abs(reads[v][1]) < 3 for v in reads) else \
        "DIFFERS FROM THE CROSS-STAR SLOPE"
    # PF13
    rv = pd.read_csv(ROOT / OUT["rvs"], dtype={"source_id": "int64"})
    s["c1_pf13_n_stars_with_rvs"] = int(len(rv))
    for cut in ("a", "b"):
        if f"{cut}_n_good_bins" not in rv:
            continue
        g = rv[f"{cut}_n_good_bins"].fillna(0)
        hot = rv[f"{cut}_hot_good"].fillna(0) == 1
        for nb in (4, 6, 8):
            s[f"c1_pf13_{cut}_n_stars_ge{nb}_bins_hot"] = int(((g >= nb) & hot).sum())
            s[f"c1_pf13_{cut}_n_stars_ge{nb}_bins"] = int((g >= nb).sum())
        s[f"c1_pf13_{cut}_median_hot_sigma"] = float(rv[f"{cut}_hot_sigma"].median())
        s[f"c1_pf13_{cut}_median_bin_sigma"] = float(rv[f"{cut}_median_bin_sigma"].median())
    s["c1_pf13_reading"] = "LOOKS FEASIBLE" if s.get("c1_pf13_a_n_stars_ge6_bins_hot", 0) >= 50 else \
        "NOT FEASIBLE THIS WAY"
    (ROOT / OUT["json"]).write_text(json.dumps(s, indent=2))
    for k in ("c1_pf10_reading", "c1_pf11_reading", "c1_pf12_reading_slope", "c1_pf12_reading_match", "c1_pf13_reading"):
        print(k, ":", s[k], flush=True)


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=("real", "inj", "rvs", "summary", "all"), nargs="?", default="all")
    ap.add_argument("--procs", type=int, default=4)
    a = ap.parse_args()
    if a.step in ("real", "all"):
        step_real(a.procs)
        print("real done", flush=True)
    if a.step in ("rvs", "all"):
        step_rvs(a.procs)
        print("rvs done", flush=True)
    if a.step in ("inj", "all"):
        step_inj(a.procs)
        print("inj done", flush=True)
    if a.step in ("summary", "all"):
        summary()
