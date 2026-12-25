"""audit_cf_colour.py: audit 2026-12-23. Does DR4's colour_factor_al depend on the star's own colour (nu_eff_used_in_astrometry)? Positions are not used.
Transit means over 9 ungated CCDs; compared within cells of field x CCD row x window class x 5 days. -> results/audit_cf_colour.json"""
import json
import multiprocessing as mp
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent


def arr(s):
    return np.array([np.nan if x.strip() in ("null", "NaN", "") else float(x) for x in s.strip("()").split(",")])


def star(sid):
    try:
        t = pd.read_csv(ROOT / f"data/raw/c1_full_epoch_parts/{sid}_astrometry.csv", usecols=["transit_id", "obs_time_tcb", "colour_factor_al", "gates", "g_class", "nu_eff_used_in_astrometry"])
    except FileNotFoundError:
        return None
    out = []
    for r in t.itertuples(index=False):
        if not isinstance(r.colour_factor_al, str):
            continue
        c, g = arr(r.colour_factor_al), arr(r.gates)
        if len(c) < 10 or not np.isfinite(c[1:10]).all() or np.nansum(g[1:10]) > 0:
            continue
        o = float(r.obs_time_tcb.strip("()").split(",")[1])
        out.append((o / (86400e9 * 365.25) + 2010, 1 + ((int(r.transit_id) >> 15) & 3), (int(r.transit_id) >> 12) & 7, r.g_class, r.nu_eff_used_in_astrometry, c[1:10].mean()))
    return np.array(out, float) if out else None


if __name__ == "__main__":
    S = pd.read_csv(ROOT / "data/derived/c1_full_analysis_sample.csv", dtype={"source_id": "int64"})
    with mp.get_context("fork").Pool(4) as p:
        q = [x for x in p.map(star, S.source_id, chunksize=8) if x is not None]
    c = pd.DataFrame(np.vstack(q), columns=["t", "fov", "row", "wc", "nu", "cf"])
    o = {"n_transits": len(c), "nu_used_percentiles_1_16_50_84_99": np.percentile(S.nu_eff_used_in_astrometry, [1, 16, 50, 84, 99]).round(4).tolist()}
    c["bin"] = (c.t * 365.25 / 5).astype(int)
    for wc in (1, 2, 3):
        d = c[c.wc == wc].copy()
        k = ["fov", "row", "bin"]
        d = d[d.groupby(k).cf.transform("size") >= 3]
        y, x = d.cf - d.groupby(k).cf.transform("mean"), d.nu - d.groupby(k).nu.transform("mean")
        b = float((x * y).sum() / (x * x).sum())
        o[f"wc{wc}"] = {"n": len(d), "slope_mas_um2": b, "err": float(np.sqrt(((y - b * x) ** 2).mean() / (x * x).sum())), "scatter_in_cell_mas_um": float(y.std()), "column_sd_all_mas_um": float(d.cf.std())}
    (ROOT / "results/audit_cf_colour.json").write_text(json.dumps(o, indent=1))
    print(json.dumps(o, indent=1))
