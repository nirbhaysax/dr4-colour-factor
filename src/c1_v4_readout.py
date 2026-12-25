"""c1_v4_readout.py: V4-4 of QUESTION.md "Version 4, revised after review 007 round 2" (bright-star readout).
Run only after Version 4 is FROZEN. Model "gs" (g_w, g_t and chromatic zero-point cz per FoV x group, k per FoV) with the
frozen fitting code; AL offsets per FoV x window class (frozen) and, for gating, per FoV x window class x gate ID.
Splits (group "a" = brighter / gated, "b" = fainter / ungated):
  wc13: window classes 1 vs 2 (G ~ 13), gated observations removed as frozen;
  wc16: classes 2 vs 3 (G ~ 16), gated observations removed as frozen;
  gate: gating is set per AF CCD (in practice mostly AF1 alone); gated vs ungated observations of the SAME FoV x AF CCD,
        on each FoV x CCD that is gated in >= MIN_CELL and ungated in >= MIN_CELL of the star's transits (other CCDs left
        out; gated observations kept), stars in [12,13) and [13,14.5);
  ctrl_<split>: control for each split: stars with 13.5 <= G < 16 and a single window class, ungated; each star's
        transits split at the f_<split> quantile of its transit G (brighter = "a"), f_<split> = the median over the
        stars of that split of their fraction of "a" transits (split-fraction matched; computed from transit counts only).
Cells: an offset cell (FoV x window class [x gate ID]) with < MIN_CELL transits is dropped; a FoV enters a star's split
only if both its "a" and "b" cells have >= MIN_CELL transits (else that FoV's observations are left out of the fit).
Per-star contrasts Delta g_t = g_t(a) - g_t(b) per FoV with covariance. Injection (c1_injection.simulate, T3 resampled,
g_true = 1, 20 draws per star and split, seeded) of the same split model gives the ratio of EACH group (a, b) of EACH
split, controls included; each group is de-attenuated by its own ratio before differencing (pf.deatt_contrast), and the
calibrated control contrast is then subtracted from the calibrated split contrast.
Reading per split (fixed in QUESTION.md): D_v = calibrated Delta g_t(split) - calibrated Delta g_t(control), per FoV v,
err_v = hypot of the two errors; D_c = inverse-variance mean of the available FoVs.
  READOUT EFFECT if D_v / err_v <= -3 in either FoV or D_c / err_c <= -3.35;
  else NO READOUT EFFECT if both FoVs are available, err_v <= 0.10 in both, and (D_c + 0.12) / err_c >= 3;
  else INCONCLUSIVE (underpowered); INFEASIBLE if no FoV has >= 5 stars.
Overall: READOUT EFFECT if any split shows it or (D_c(wc13) + D_c(wc16)) / hypot <= -3; NO READOUT EFFECT only if all
three splits show it AND (D_c(wc13) + D_c(wc16) + 0.25) / hypot >= 3; otherwise INCONCLUSIVE (review 007 r3).
Gate (review 007 r3): observations not in the gated/ungated cells stay in the fit as group "c" (not contrasted).
Outputs data/derived/c1_v4_readout.csv, c1_v4_readout_ctrl.csv, c1_v4_readout_fracs.json, c1_v4_readout_inj.csv,
results/c1_v4_readout.json.
Usage: python src/c1_v4_readout.py [fit|ctrl|inj|summary|all] [--procs 4]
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
from c1_pilot_colour import _stack  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
REAL = ("wc13", "wc16", "gate")
CTRL = tuple("ctrl_" + x for x in REAL)
SPLITS = REAL + CTRL
MIN_CELL = 6
MIN_STARS = 5
Z_EITHER, Z_COMB = -3.0, -3.35
POWER_DELTA, POWER_SUM, MAX_ERR = -0.12, -0.25, 0.10     # review 007 r3
CTRL_G = (13.5, 16.0)
N_DRAWS, SEED = 20, 20261220
OUT_CSV, CTRL_CSV, FRAC_JSON, INJ_CSV, OUT_JSON = (
    "data/derived/c1_v4_readout.csv", "data/derived/c1_v4_readout_ctrl.csv", "data/derived/c1_v4_readout_fracs.json",
    "data/derived/c1_v4_readout_inj.csv", "results/c1_v4_readout.json")


def groups(d, split, G_tr, frac=None):
    """Array of 'a' / 'b' / None per observation."""
    none = np.array([None] * len(d), dtype=object)
    if split == "wc13":
        return d["g_class"].map({1: "a", 2: "b"}).to_numpy(dtype=object)
    if split == "wc16":
        return d["g_class"].map({2: "a", 3: "b"}).to_numpy(dtype=object)
    if split == "gate":
        # gating is set per AF CCD (mostly AF1 only): compare gated with ungated observations of the SAME FoV x CCD,
        # on each FoV x CCD gated in >= MIN_CELL and ungated in >= MIN_CELL of the star's transits; other CCDs left out
        gv = d["gate"].fillna(0).astype(int).to_numpy()
        key = (d["fov"] * 10 + d["ccd"]).to_numpy()
        ga = gv != 0
        tid = d["transit_id"].to_numpy()
        ng = pd.Series(tid[ga]).groupby(key[ga]).nunique()
        nn = pd.Series(tid[~ga]).groupby(key[~ga]).nunique()
        ok = [k for k in ng.index if ng[k] >= MIN_CELL and nn.get(k, 0) >= MIN_CELL]
        on = np.isin(key, ok)
        # review 007 r3: all other observations stay in the fit as group "c" (own g_w, g_t, cz; not contrasted)
        return np.where(~on, "c", np.where(ga, "a", "b")).astype(object)
    if d["g_class"].nunique() != 1 or frac is None or not np.isfinite(frac):
        return none
    G = d["transit_id"].map(G_tr).to_numpy(float)
    q = np.nanquantile(G_tr.reindex(d["transit_id"].unique()).to_numpy(float), frac)
    return np.where(~np.isfinite(G), None, np.where(G < q, "a", "b")).astype(object)


def split_fit(d, flux, nu_used, eps, split, G_tr, frac=None):
    """(fit or None, info). info: FoVs used, transit counts of a / b over those FoVs, mixed-gate transits dropped."""
    d = d[np.isfinite(d["C_G"])].copy()
    d["grp"] = groups(d, split, G_tr, frac)
    ab = d["grp"].isin(["a", "b"])
    info = {"n_gate_ccds": int((d.loc[ab, "fov"] * 10 + d.loc[ab, "ccd"]).nunique()) if split == "gate" else 0}
    d = d[d["grp"].isin(["a", "b", "c"])].copy()
    wc = d["fov"] * 10 + d["g_class"]
    d["g_class"] = wc * 100 + d["gate"].fillna(0).astype(int) if split == "gate" else wc
    n_off = d.groupby("g_class")["transit_id"].nunique()
    d = d[d["g_class"].isin(n_off.index[n_off >= MIN_CELL])]
    cnt = d.groupby(["fov", "grp"])["transit_id"].nunique()
    fovs = [v for v in (1, 2) if cnt.get((v, "a"), 0) >= MIN_CELL and cnt.get((v, "b"), 0) >= MIN_CELL]
    info.update({"fovs": "".join(map(str, fovs)),
                 "n_a": int(sum(cnt.get((v, "a"), 0) for v in fovs)), "n_b": int(sum(cnt.get((v, "b"), 0) for v in fovs))})
    if not fovs:
        return None, info
    d = d[d["fov"].isin(fovs)].reset_index(drop=True)
    ds = ft.gsplit_columns(d, nu_used)
    cols = []
    for gname in ("a", "b", "c"):
        m = (ds["grp"] == gname).to_numpy()
        if not m.any():
            continue
        for v in fovs:
            for p in ("gw", "gt", "cz"):
                c = f"{p}{v}{gname}"
                ds[c] = ds[f"{p}{v}"].to_numpy() * m
                if (ds[c] != 0).any():
                    cols.append(c)
    f = pf._try(lambda: c1_fit.fit_model(ds, flux, nu_used, eps, ("b", "k"), window=True, colour_col="C_G",
                                         g_groups="fov", k_split=True, extra_cols=tuple(cols)))
    return f, info


NAMES = {f"{p}{v}{g}": f"x:{p}{v}{g}" for p in ("gw", "gt") for v in (1, 2) for g in ("a", "b")}
PAIRS = tuple((f"{p[1]}{v}", f"{p}{v}a", f"{p}{v}b") for p in ("gt", "gw") for v in (1, 2))


def in_split(meta, split):
    if split == "gate":
        return meta.band in ("12-13", "13-14.5")
    if split.startswith("ctrl_"):
        return CTRL_G[0] <= meta.phot_g_mean_mag < CTRL_G[1]
    return True


def g_of_transits(ph, tids):
    return pd.to_numeric(ph["g_mag"], errors="coerce").reindex(tids)


def real_star(args):
    meta, splits, fr = args
    row = {"source_id": meta.source_id, "band": meta.band}
    tr, ph = c1_pilot.load_star(meta.source_id)
    for split in splits:
        if not in_split(meta, split):
            continue
        try:
            d, flux, nu_used, eps = c1_fit.prepare(tr, ph, exclude_gated=(split != "gate"))
            dg, fitg = c1_colour.add_g_colour(d, ph, transits=flux.index)
            if fitg["n"] < ft.MIN_COLOURS:
                continue
        except c1_fit.FitError:
            continue
        f, info = split_fit(dg, flux, nu_used, eps, split, g_of_transits(ph, dg["transit_id"].unique()),
                            (fr or {}).get(split))
        for k, v in info.items():
            row[f"{split}_{k}"] = v
        if f is not None:
            ft.rx(row, f, split, NAMES, PAIRS)
    return row


def inj_star(args):
    meta, seed, splits, fr = args
    rng = np.random.default_rng(seed)
    rows = []
    tr, ph = c1_pilot.load_star(meta.source_id)
    setups = {}
    for split in splits:
        gated = split == "gate"
        if gated not in setups:
            try:
                setups[gated] = inj.star_setup(meta, exclude_gated=not gated)
            except c1_fit.FitError:
                setups[gated] = None
        if setups[gated] is None:
            continue
        st, truths = setups[gated]
        G_tr = g_of_transits(ph, st["tids"])
        for k in range(N_DRAWS):
            try:
                d = inj.simulate(st, truths["T3"], "resamp", 1.0, rng, fourier=False)
            except c1_fit.FitError:
                continue
            f, _ = split_fit(d, st["flux"], st["nu_used"], st["eps_agis"], split, G_tr, (fr or {}).get(split))
            if f is None:
                continue
            r = {"source_id": meta.source_id, "band": meta.band, "split": split, "draw": k}
            ft.rx(r, f, "x", NAMES, PAIRS)
            rows.append(r)
    return rows


def _sample():
    return pd.read_csv(ROOT / pf.SAMPLE, dtype={"source_id": "int64"})


def step_fit(procs):
    jobs = [(SimpleNamespace(**m._asdict()), REAL, None) for m in _sample().itertuples(index=False)]
    pd.DataFrame(pf._pool(real_star, jobs, procs)).to_csv(ROOT / OUT_CSV, index=False)


def fractions():
    real = pd.read_csv(ROOT / OUT_CSV, dtype={"source_id": "int64"})
    out = {}
    for x in REAL:
        if f"skip_{x}" not in real:
            continue
        ok = real[(real[f"skip_{x}"] == 0) & (real[f"{x}_n_a"] + real[f"{x}_n_b"] > 0)]
        fa = ok[f"{x}_n_a"] / (ok[f"{x}_n_a"] + ok[f"{x}_n_b"])
        out["ctrl_" + x] = float(np.median(fa)) if len(fa) else float("nan")
        out[f"n_stars_{x}"] = int(len(ok))
    return out


def step_ctrl(procs):
    fr = fractions()
    (ROOT / FRAC_JSON).write_text(json.dumps(fr, indent=2))
    jobs = [(SimpleNamespace(**m._asdict()), CTRL, fr) for m in _sample().itertuples(index=False)
            if CTRL_G[0] <= m.phot_g_mean_mag < CTRL_G[1]]
    cdf = pd.DataFrame(pf._pool(real_star, jobs, procs))
    cdf.to_csv(ROOT / CTRL_CSV, index=False)
    for x in CTRL:                                      # review 007 r3: surviving control stars per split
        fr[f"n_ctrl_stars_{x}"] = int((cdf[f"skip_{x}"] == 0).sum()) if f"skip_{x}" in cdf else 0
    (ROOT / FRAC_JSON).write_text(json.dumps(fr, indent=2))
    print("ctrl:", fr, flush=True)


def _real_all():
    a = pd.read_csv(ROOT / OUT_CSV, dtype={"source_id": "int64"})
    b = pd.read_csv(ROOT / CTRL_CSV, dtype={"source_id": "int64"})
    return a.merge(b.drop(columns=["band"]), on="source_id", how="outer").merge(
        _sample()[["source_id", "band"]].rename(columns={"band": "band_s"}), on="source_id", how="left").assign(
        band=lambda q: q["band"].fillna(q["band_s"])).drop(columns=["band_s"])


def step_inj(procs):
    real = _real_all()
    fr = json.loads((ROOT / FRAC_JSON).read_text())
    smp = _sample().set_index("source_id")
    jobs, ids = [], []
    for _, r in real.iterrows():
        splits = tuple(x for x in SPLITS if r.get(f"skip_{x}") == 0 and any(np.isfinite(r.get(f"{x}_g_gt{v}a", np.nan))
                                                                           for v in (1, 2)))
        if splits:
            ids.append(r.source_id)
            jobs.append([SimpleNamespace(source_id=r.source_id, **smp.loc[r.source_id].to_dict()), None, splits, fr])
    seeds = np.random.SeedSequence(SEED).spawn(len(jobs))
    for j, sd in zip(jobs, seeds):
        j[1] = sd
    pd.DataFrame([r for part in pf._pool(inj_star, [tuple(j) for j in jobs], procs) for r in part]).to_csv(
        ROOT / INJ_CSV, index=False)


def calibrated(real, D, split, comp, v, s):
    a, b = f"{split}_g_g{comp}{v}a", f"{split}_g_g{comp}{v}b"
    cc = f"{split}_{comp}{v}_cov_g"
    k = f"c1_v4ro_{split}_{comp}{v}"
    if a not in real or b not in real or cc not in real:
        s[k + "_n_stars"] = 0
        return
    x = real[np.isfinite(real[a]) & np.isfinite(real[b]) & np.isfinite(real[cc])]
    Ds = D[D.split == split]
    ratio = {}
    for gname in ("a", "b"):
        col = f"x_g_g{comp}{v}{gname}"
        per = np.array([pf._ivs(sd, col) for _, sd in Ds.groupby("draw")]) if (len(Ds) and col in Ds) else np.array([])
        per = per[np.isfinite(per)]
        ratio[gname] = (float(per.mean()), float(per.std(ddof=1) / np.sqrt(len(per)))) if len(per) > 1 else (np.nan, np.nan)
    s[k + "_n_stars"] = int(len(x))
    s[k + "_ratio_a"], s[k + "_ratio_b"] = ratio["a"][0], ratio["b"][0]
    s[k + "_ratio_a_mc_se"], s[k + "_ratio_b_mc_se"] = ratio["a"][1], ratio["b"][1]
    if len(x) < MIN_STARS or not (np.isfinite(ratio["a"][0]) and np.isfinite(ratio["b"][0])):
        return
    res = pf.deatt_contrast(x, a, b, x[cc], pd.Series(ratio["a"][0], index=x.index),
                            pd.Series(ratio["b"][0], index=x.index), ratio["a"][1], ratio["b"][1], np.nan)
    s[k], s[k + "_err"], s[k + "_z"] = res[""], res["_err"], res["_z"]
    y = x.assign(d=x[a] - x[b], d_se=np.sqrt(x[a + "_se"] ** 2 + x[b + "_se"] ** 2 - 2 * x[cc]))
    st = _stack(y[np.isfinite(y.d_se) & (y.d_se > 0)], "d")
    s[k + "_raw"], s[k + "_raw_err"] = st[""], st["_err"] * max(1, np.sqrt(st["_chi2dof"]))


def reading(s, x):
    """Per-split reading from the calibrated contrasts minus the calibrated control (QUESTION.md V4-4)."""
    Dv, Ev = {}, {}
    for v in (1, 2):
        k, c = f"c1_v4ro_{x}_t{v}", f"c1_v4ro_ctrl_{x}_t{v}"
        if k in s and c in s:
            Dv[v] = s[k] - s[c]
            Ev[v] = float(np.hypot(s[k + "_err"], s[c + "_err"]))
            s[k + "_minus_ctrl"], s[k + "_minus_ctrl_err"] = Dv[v], Ev[v]
            s[k + "_minus_ctrl_z"] = Dv[v] / Ev[v]
    if not Dv:
        return "INFEASIBLE"
    w = {v: 1 / Ev[v] ** 2 for v in Dv}
    Dc = sum(w[v] * Dv[v] for v in Dv) / sum(w.values())
    Ec = float(np.sqrt(1 / sum(w.values())))
    s[f"c1_v4ro_{x}_t_comb_minus_ctrl"], s[f"c1_v4ro_{x}_t_comb_minus_ctrl_err"] = float(Dc), Ec
    s[f"c1_v4ro_{x}_t_comb_minus_ctrl_z"] = float(Dc / Ec)
    s[f"c1_v4ro_{x}_t_comb_power_z"] = float((Dc - POWER_DELTA) / Ec)
    if any(Dv[v] / Ev[v] <= Z_EITHER for v in Dv) or Dc / Ec <= Z_COMB:
        return "READOUT EFFECT"
    if len(Dv) == 2 and all(Ev[v] <= MAX_ERR for v in Dv) and (Dc - POWER_DELTA) / Ec >= 3:
        return "NO READOUT EFFECT"
    return "INCONCLUSIVE (underpowered)" if len(Dv) == 2 else "INCONCLUSIVE (one FoV only)"


def step_summary():
    real = _real_all()
    D = pd.read_csv(ROOT / INJ_CSV, dtype={"source_id": "int64"})
    s = {"c1_v4ro_fractions": json.loads((ROOT / FRAC_JSON).read_text())}
    for split in SPLITS:
        if split == "gate" and "gate_n_gate_ccds" in real:
            s["c1_v4ro_gate_n_ccd_cells"] = int(real["gate_n_gate_ccds"].fillna(0).sum())
        for comp in ("t", "w"):
            for v in (1, 2):
                calibrated(real, D, split, comp, v, s)
    rd = {x: reading(s, x) for x in REAL}
    for x in REAL:
        s[f"c1_v4ro_{x}_reading"] = rd[x]
    eff = [x for x in REAL if rd[x] == "READOUT EFFECT"]
    # review 007 r3: the two window-class boundaries together (a step split across G ~ 13 and G ~ 16)
    kk = [f"c1_v4ro_{x}_t_comb_minus_ctrl" for x in ("wc13", "wc16")]
    sum_ok = False
    if all(k in s for k in kk):
        S, E = s[kk[0]] + s[kk[1]], float(np.hypot(s[kk[0] + "_err"], s[kk[1] + "_err"]))
        s["c1_v4ro_wcsum_t"], s["c1_v4ro_wcsum_t_err"], s["c1_v4ro_wcsum_t_z"] = float(S), E, float(S / E)
        s["c1_v4ro_wcsum_t_power_z"] = float((S - POWER_SUM) / E)
        if S / E <= Z_EITHER:
            eff.append("wc13+wc16")
        sum_ok = (S - POWER_SUM) / E >= 3
    if eff:
        s["c1_v4ro_reading"] = "READOUT EFFECT (" + ", ".join(eff) + ")"
    elif all(rd[x] == "NO READOUT EFFECT" for x in REAL) and sum_ok:
        s["c1_v4ro_reading"] = "NO READOUT EFFECT"
    else:
        s["c1_v4ro_reading"] = "INCONCLUSIVE (" + ", ".join(f"{x}: {rd[x]}" for x in REAL) + ")"
    (ROOT / OUT_JSON).write_text(json.dumps(s, indent=2))
    print(f"summary: {s['c1_v4ro_reading']}", flush=True)


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=("fit", "ctrl", "inj", "summary", "all"), nargs="?", default="all")
    ap.add_argument("--procs", type=int, default=4)
    a = ap.parse_args()
    if a.step in ("fit", "all"):
        step_fit(a.procs)
    if a.step in ("ctrl", "all"):
        step_ctrl(a.procs)
    if a.step in ("inj", "all"):
        step_inj(a.procs)
    if a.step in ("summary", "all"):
        step_summary()
