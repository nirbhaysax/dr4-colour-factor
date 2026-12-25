"""c1_t7ccd.py: PF9 of notes/c1-postfreeze-checks.md (EXPLORATORY; written down before computing). Is T7 (g changes
between the DR3 span and after, in both FoVs) robust to (a) a chromatic zero-point per FoV x AF CCD x era ("feccz"),
(b) AL offsets per FoV x era x window class with a zero-point per FoV x era ("feocz"), (c) the g_w / g_t split per FoV x
era ("gse")? Per-star fits with the frozen code; era contrasts stacked raw and de-attenuated with the PF1 subset ratios
of "fecz" (results/c1_postfreeze.json). Outputs data/derived/c1_t7ccd.csv, results/c1_t7ccd.json.
Usage: python src/c1_t7ccd.py [fit|summary|all] [--procs 4]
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
import c1_postfreeze as pf  # noqa: E402
from c1_pilot_colour import _stack  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
FE, FEP = pf.FE, pf.FEP
OUT_CSV, OUT_JSON = "data/derived/c1_t7ccd.csv", "results/c1_t7ccd.json"
GSE = {f"{p}{v}{e}": f"x:{p}{v}{e}" for p in ("gw", "gt") for v in (1, 2) for e in ("DR3", "post")}
GSE_PAIRS = tuple((f"t{v}", f"gt{v}DR3", f"gt{v}post") for v in (1, 2)) + \
    tuple((f"w{v}", f"gw{v}DR3", f"gw{v}post") for v in (1, 2))


def one(args):
    meta, _ = args
    row = {"source_id": meta.source_id, "band": meta.band}
    try:
        dg, dfo, flux, nu_used, eps = pf.prep(meta)
    except c1_fit.FitError as e:
        return {**row, "star_skipped": 1, "skip_reason": str(e)}
    fit = lambda dd, **kw: pf._try(lambda: c1_fit.fit_model(dd, flux, nu_used, eps, ft.TERMS, window=True,
                                                            colour_col="C_G", **kw))
    dnu = pf.dnu_of(dfo, nu_used)
    # (a) feccz
    d = dfo.copy()
    d["fe"] = d["fov"].astype(str) + d["era"]
    cols = []
    for v in (1, 2):
        for c in range(1, 10):
            for e in ("DR3", "post"):
                m = ((d["fov"] == v) & (d["ccd"] == c) & (d["era"] == e)).to_numpy()
                if d.loc[m, "transit_id"].nunique() >= c1_fit.MIN_WIN_TRANSITS:
                    d[f"z{v}{c}{e}"] = dnu * m
                    cols.append(f"z{v}{c}{e}")
    f = fit(d, g_groups="fe", k_split=True, extra_cols=tuple(cols))
    row["skip_feccz"] = int(f is None)
    ft.rec(row, f, "feccz", FE, FEP)
    # (b) feocz: window-class offsets per FoV x era, zero-point per FoV x era
    de, zec = pf.fecz_frame(dfo, nu_used)
    de["g_class"] = de["g_class"] * 10 + (de["era"] == "post")
    f = fit(de, g_groups="fe", k_split=True, extra_cols=zec)
    row["skip_feocz"] = int(f is None)
    ft.rec(row, f, "feocz", FE, FEP)
    # (c) gse: g_w / g_t per FoV x era, cz per FoV x era
    ds = ft.gsplit_columns(dfo, nu_used)
    xc = []
    for e in ("DR3", "post"):
        m = (ds["era"] == e).to_numpy()
        for v in (1, 2):
            for p in ("gw", "gt", "cz"):
                ds[f"{p}{v}{e}"] = ds[f"{p}{v}"].to_numpy() * m
                xc.append(f"{p}{v}{e}")
    keep = [c for c in xc if (ds[c] != 0).any() and ds.loc[ds[c] != 0, "transit_id"].nunique() >= c1_fit.MIN_WIN_TRANSITS]
    f = pf._try(lambda: c1_fit.fit_model(ds, flux, nu_used, eps, ("b", "k"), window=True, colour_col="C_G",
                                         g_groups="fov", k_split=True, extra_cols=tuple(keep)))
    ft.rx(row, f, "gse", GSE, GSE_PAIRS)
    row["star_skipped"] = 0
    return row


def step_fit(procs):
    sample = pd.read_csv(ROOT / pf.SAMPLE, dtype={"source_id": "int64"})
    jobs = [(SimpleNamespace(**m._asdict()), i) for i, m in enumerate(sample.itertuples(index=False))]
    df = pd.DataFrame(pf._pool(one, jobs, procs))
    df.to_csv(ROOT / OUT_CSV, index=False)
    print(f"fit: {len(df)} stars, {int(df.star_skipped.sum())} skipped", flush=True)


def step_summary():
    df = pd.read_csv(ROOT / OUT_CSV, dtype={"source_id": "int64"}, low_memory=False)
    df = df[df.star_skipped == 0]
    pj = json.loads((ROOT / "results/c1_postfreeze.json").read_text())
    s = {"c1_t7c_n_stars": int(len(df))}
    for m in ("feccz", "feocz"):
        s[f"c1_t7c_nskip_{m}"] = int(df[f"skip_{m}"].sum())
    s["c1_t7c_nskip_gse"] = int(df["skip_gse"].sum())
    R = lambda grp, b, q="mean": pj[f"c1_pf_inj_resamp_g1_fecz_g_{grp}_{b}_{q}"]
    specs = [(m, e, f"{m}_g_{a}", f"{m}_g_{b_}", f"{m}_{e}_cov_g", a, b_) for m in ("feccz", "feocz")
             for e, a, b_ in (("era1", "1DR3", "1post"), ("era2", "2DR3", "2post"))]
    specs += [("gse", f"{p}{v}", f"gse_g_g{p}{v}DR3", f"gse_g_g{p}{v}post", f"gse_{p}{v}_cov_g", f"{v}DR3", f"{v}post")
              for p in ("t", "w") for v in (1, 2)]
    for m, e, ga, gb, cc, ra_g, rb_g in specs:
        if ga not in df or cc not in df:
            continue
        for b in ("all",) + pf.BANDS:
            sb = df if b == "all" else df[df.band == b]
            x = sb[np.isfinite(sb[ga]) & np.isfinite(sb[gb])].copy()
            x["d"], x["d_se"] = x[ga] - x[gb], np.sqrt(x[ga + "_se"] ** 2 + x[gb + "_se"] ** 2 - 2 * x[cc])
            x = x[np.isfinite(x["d_se"]) & (x["d_se"] > 0)]
            st = _stack(x, "d")
            k = f"c1_t7c_{m}_{e}_{b}"
            s[k + "_raw"], s[k + "_raw_err"] = st[""], st["_err"] * max(1, np.sqrt(st["_chi2dof"]))
            s[k + "_raw_z"] = s[k + "_raw"] / s[k + "_raw_err"]
            ra = sb.band.map(lambda z: R(ra_g, z)); rb = sb.band.map(lambda z: R(rb_g, z))
            res = pf.deatt_contrast(sb, ga, gb, sb[cc], ra, rb, R(ra_g, b, "mc_se"), R(rb_g, b, "mc_se"), np.nan)
            s[k], s[k + "_err"], s[k + "_z"] = res[""], res["_err"], res["_z"]
    both = lambda z1, z2: (z1 >= 3 and z2 >= 3) or (z1 <= -3 and z2 <= -3)
    for b in ("all",) + pf.BANDS:
        for m, e1, e2 in (("feccz", "era1", "era2"), ("feocz", "era1", "era2"), ("gse", "t1", "t2"), ("gse", "w1", "w2")):
            z1, z2 = s.get(f"c1_t7c_{m}_{e1}_{b}_z", np.nan), s.get(f"c1_t7c_{m}_{e2}_{b}_z", np.nan)
            s[f"c1_t7c_rule_{m}_{e1[0] if m == 'gse' else 'g'}_{b}"] = int(both(z1, z2))
    s["c1_t7c_reading_all"] = "ROBUST" if all(s[f"c1_t7c_rule_{k}_all"] for k in ("feccz_g", "feocz_g", "gse_t")) \
        else "BROKEN BY " + ", ".join(k for k in ("feccz_g", "feocz_g", "gse_t") if not s[f"c1_t7c_rule_{k}_all"])
    (ROOT / OUT_JSON).write_text(json.dumps(s, indent=2))
    print(f"summary: {len(s)} keys; reading {s['c1_t7c_reading_all']}", flush=True)


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=("fit", "summary", "all"), nargs="?", default="all")
    ap.add_argument("--procs", type=int, default=4)
    a = ap.parse_args()
    if a.step in ("fit", "all"):
        step_fit(a.procs)
    if a.step in ("summary", "all"):
        step_summary()
