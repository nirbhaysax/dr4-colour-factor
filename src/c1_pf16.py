"""c1_pf16.py: PF16 of notes/c1-postfreeze-checks.md (EXPLORATORY): delete-one-time-block jackknife of the RR Lyrae g_t.
Usage: python src/c1_pf16.py real|summary [--procs 4]  -> data/derived/c1_pf16_real.csv, results/c1_pf16.json"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import c1_fit  # noqa: E402
import c1_fov_tests as ft  # noqa: E402
import c1_pf15 as p15  # noqa: E402
import c1_postfreeze as pf  # noqa: E402
import c1_synth_star as ss  # noqa: E402
import c1_v4_spec as vs  # noqa: E402

ROOT, NS, EDGE = pf.ROOT, (10, 5, 20), (-2.95, 2.57)
CSV, OUT = ROOT / "data/derived/c1_pf16_real.csv", ROOT / "results/c1_pf16.json"


def one(args):
    meta, (e, _, _) = args
    row = {"source_id": meta.source_id, "band": meta.band}
    try:
        dg, dfo, flux, nu_used, eps = pf.prep(meta)
    except c1_fit.FitError:
        return row
    if not np.isfinite(e):
        return row
    Ct = dg.groupby("transit_id")["C_G"].first().to_numpy()
    Ct = Ct[np.isfinite(Ct)]
    fn, _ = ss.relation(*vs.nodes(vs.nearest_meta(meta.metallicity)[0], max(vs.RV_FACTOR * e, 0.0)))
    delta = float(np.mean(fn(Ct) - vs.NU_L(Ct)))
    c1_fit.nu_from_colour = lambda c: fn(c) - delta
    try:
        ft.rx(row, ft.gsplit_fit(dfo, flux, nu_used, eps), "all", ft.GS_NAMES, ft.GS_PAIRS)
        for n in NS:
            blk = np.clip(np.digitize(dfo["t_yr"], np.linspace(*EDGE, n + 1)) - 1, 0, n - 1)
            for k in range(n):
                ft.rx(row, ft.gsplit_fit(dfo[blk != k].reset_index(drop=True), flux, nu_used, eps), f"d{n}_{k}", ft.GS_NAMES, ft.GS_PAIRS)
    finally:
        c1_fit.nu_from_colour = vs.NU_L
    return {k: v for k, v in row.items() if k in ("source_id", "band") or "_g_t1" in k or "_g_t2" in k}


def real(procs):
    s = pd.read_csv(ROOT / pf.SAMPLE, dtype={"source_id": "int64"})
    ebv, _ = vs.ebv_table(s)
    df = pd.DataFrame(pf._pool(one, [(m, ebv[m.source_id]) for m in p15._ns(s)], procs))
    df.to_csv(CSV, index=False)
    print(len(df), "stars written")


def summary(_):
    A = pd.read_csv(CSV, dtype={"source_id": "int64"})
    D = pd.read_csv(ROOT / p15.OUT["inj"], dtype={"source_id": "int64"})
    R, out = p15.ratios(D, "old"), {}
    for v in (1, 2):
        rm = {b: R[v, b][0] for b in pf.BANDS}
        f = lambda t: ss.stack_deatt(A, f"{t}_g_t{v}", rm, R[v, "all"][1], R[v, "all"][2])
        g, e, n = f("all")
        out.update({f"c1_pf16_g_t{v}": g, f"c1_pf16_g_t{v}_err_stars": e, f"c1_pf16_n{v}": n})
        for N in NS:
            x = np.array([f(f"d{N}_{k}")[0] for k in range(N)])
            out[f"c1_pf16_jack{N}_{v}"] = float(np.sqrt((N - 1) / N * ((x - x.mean()) ** 2).sum()))
            out[f"c1_pf16_left_out{N}_{v}"] = [round(float(q), 4) for q in x]
        out[f"c1_pf16_z{v}"] = (1 - g) / out[f"c1_pf16_jack10_{v}"]
    ed = np.linspace(*EDGE, 11) + 2017.5
    out["c1_pf16_block_edges"] = [round(float(q), 2) for q in ed]
    out["c1_pf16_named_blocks"] = [f"FoV {v}, block {k}" for v in (1, 2) for k, q in enumerate(out[f"c1_pf16_left_out10_{v}"]) if q > 0.9]
    ok = all(out[f"c1_pf16_z{v}"] >= 3 and max(out[f"c1_pf16_left_out10_{v}"]) < 1 for v in (1, 2))
    out["c1_pf16_reading"] = "STABLE" if ok else "PERIOD-DEPENDENT"
    OUT.write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=("real", "summary"))
    ap.add_argument("--procs", type=int, default=4)
    a = ap.parse_args()
    globals()[a.step](a.procs)
