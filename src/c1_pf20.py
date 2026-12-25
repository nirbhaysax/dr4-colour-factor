"""c1_pf20.py: PF20 of notes/c1-postfreeze-checks.md: PF18's test 1 (is the mismatch linked to colour or to brightness?) for the Cepheids of Version 5, and for Cepheids and RR Lyrae together.
Needs the freeze, the complete download and results/c1_v5c.json (the frozen reading comes first). Usage: python src/c1_pf20.py [--procs 4] -> data/derived/c1_pf20.npz, results/c1_pf20.json"""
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
import c1_pf17 as c17  # noqa: E402
import c1_pf18 as q  # noqa: E402
import c1_pilot  # noqa: E402
import c1_postfreeze as pf  # noqa: E402
import c1_v4_spec as vs  # noqa: E402
import c1_v5 as v5a  # noqa: E402
import v5_common as v5  # noqa: E402
from c1_pf14 import ccd_row  # noqa: E402
from flare_fit import COLOUR_COL, COLOUR_PRIOR_SIGMA  # noqa: E402

ROOT = pf.ROOT
NPZ, OUT = ROOT / "data/derived/c1_pf20.npz", ROOT / "results/c1_pf20.json"
KEEP = q.rng("Ct") + q.rng("Cr") + q.rng("Bt") + q.rng("Br") + q.rng("K") + q.rng("y")


def one(meta):
    if not c1_pilot.has_star(meta.source_id):
        return None
    try:
        dg, dfo, flux, nu_used, eps = pf.prep(meta)
        _, ph = c1_pilot.load_star(meta.source_id)
    except c1_fit.FitError:
        return None
    Ct = dg.groupby("transit_id")["C_G"].first()
    ok, av = Ct[np.isfinite(Ct)].to_numpy(), v5a.av_of(meta.region)
    c1_fit.nu_from_colour = v5a.relation(av, ok)
    try:
        f = ft.gsplit_fit(dfo, flux, nu_used, eps)
        if f is None or not {"x:gt1", "x:gt2"} <= set(f["names"]):
            return None
        n = f["_null"]
        d, var, tau2, st = n["d"], n["var"], n["tau2"], n["starts"]
        ug = np.unique(n["g"])
        xv = pd.Series(c1_fit.normalised_inverse_flux(n["flux"].loc[ug]), index=ug).reindex(n["g"]).to_numpy()
        ex, _ = c1_fit._extras(n["terms"], xv, d["C_G"].to_numpy(), d, n["nu_used"], n["win_cols"], n["g_groups"], n["g_vals"], n["k_split"])
        N = np.column_stack([n["A0"]] + ex + [d[c].to_numpy(float) for c in ("gw1", "gw2", "cz1", "cz2")])
        dnu = (d["cz1"] + d["cz2"]).to_numpy(float) * 1e3
        dG = pd.to_numeric(ph["g_mag"], errors="coerce").reindex(d["transit_id"]).to_numpy(float) - meta.phot_g_mean_mag
        if not np.isfinite(dG).all():
            return None
        fov = d["fov"].to_numpy()
        blk = np.clip(np.digitize(d["t_yr"], np.linspace(*q.EDGE, q.NT + 1)) - 1, 0, q.NT - 1)
        row = ccd_row(d["transit_id"]) - c17.row_min
        S, i = np.zeros((len(d), q.NC)), np.arange(len(d))
        for nm, x in (("C", dnu), ("B", dG)):
            S[i, q.COLS[nm + "t"].start + (fov - 1) * q.NT + blk] = -x
            S[i, q.COLS[nm + "r"].start + (fov - 1) * q.NR + row] = -x
        S[:, q.COLS["K"]] = d[["gt1", "gt2"]].to_numpy(float)
        S[:, q.COLS["y"]] = n["y"][:, None]
        X = np.column_stack([N, S[:, KEEP]])
        w = 1 / var
        a = np.add.reduceat(X * w[:, None], st)
        k = tau2 / (1 + tau2 * np.add.reduceat(w, st))
        Q = (X * w[:, None]).T @ X - (a * k[:, None]).T @ a
        m = N.shape[1]
        Q[COLOUR_COL, COLOUR_COL] += 1 / COLOUR_PRIOR_SIGMA ** 2
        R = np.zeros((q.NC, q.NC))
        R[np.ix_(KEEP, KEEP)] = Q[m:, m:] - Q[m:, :m] @ np.linalg.solve(Q[:m, :m], Q[:m, m:])
        t = d.assign(dnu=dnu, dG=dG).groupby("transit_id")[["dnu", "dG"]].first()
        return meta.source_id, meta.phot_g_mean_mag, R, float(np.cov(t.dG, t.dnu)[0, 1] / np.var(t.dG, ddof=1)), float(t.dnu.std()), float(t.dG.std())
    finally:
        c1_fit.nu_from_colour = vs.NU_L


def gains(R, K, lab, o):
    for v, f in ((None, "both"), (1, "f1"), (2, "f2")):
        F = q.Fit(R, K)
        c = q.rng("Ct") + q.rng("Cr") if v is None else q.rng("Ct", v, q.NT) + q.rng("Cr", v, q.NR)
        b = q.rng("Bt") + q.rng("Br") if v is None else q.rng("Bt", v, q.NT) + q.rng("Br", v, q.NR)
        g = [F.gain(c), F.gain(b), F.gain(c + b)]
        o[f"{lab}_{f}_gains_colour_bright_joint"], o[f"{lab}_{f}_dchi2"] = g, g[1] - g[0]


def main(procs):
    v5.require_frozen()
    if not (ROOT / "results/c1_v5c.json").exists():
        raise SystemExit("read the frozen Version 5 result first")
    s = pd.read_csv(ROOT / v5.SAMPLE, dtype={"source_id": "int64"})
    s = s[s.primary == 1].reset_index(drop=True)
    r = [x for x in pf._pool(one, p15._ns(s), procs) if x]
    R = np.array([x[2] for x in r])
    np.savez_compressed(NPZ, sid=np.array([x[0] for x in r]), G=np.array([x[1] for x in r]), slope=np.array([x[3] for x in r]), R=R.astype(np.float32))
    V, J = json.loads((ROOT / "results/c1_v5c.json").read_text()), json.loads((ROOT / "results/c1_pf17b.json").read_text())
    kc = {q.rng("K")[v - 1]: V[f"c1_v5c_ratio{v}"] for v in (1, 2)}
    kr = {q.rng("K")[v - 1]: J[f"c1_pf17b_time{v}_ratio"] for v in (1, 2)}
    o = {"n_cepheids": len(r), "slope_dnu_dG_median_cepheids": float(np.median([x[3] for x in r])), "sd_dnu_median": float(np.median([x[4] for x in r])), "sd_dG_median": float(np.median([x[5] for x in r]))}
    gains(R, kc, "cepheids", o)
    z = np.load(q.NPZ)
    # together: one colour curve or one brightness curve for both kinds of stars (the column of each kind taken off with its own attenuation)
    A, B = q.Fit(z["R"], kr), q.Fit(R, kc)
    c, b = q.rng("Ct") + q.rng("Cr"), q.rng("Bt") + q.rng("Br")

    def gain(ix):
        F = A.R[:, ix][:, :, ix].sum(0) + B.R[:, ix][:, :, ix].sum(0)
        h = A.b[:, ix].sum(0) + B.b[:, ix].sum(0)
        return float(h @ q.pinv(F) @ h)
    o["together_gain_colour"], o["together_gain_bright"] = gain(c), gain(b)
    o["together_dchi2"] = o["together_gain_bright"] - o["together_gain_colour"]
    o["separate_curves_gain_colour"], o["separate_curves_gain_bright"] = A.gain(c) + B.gain(c), A.gain(b) + B.gain(b)
    d = [o[f"cepheids_{f}_dchi2"] for f in ("both", "f1", "f2")]
    o["reading"] = "COLOUR" if d[0] <= -12 and max(d[1:]) < 0 else "BRIGHTNESS" if d[0] >= 12 and min(d[1:]) > 0 else "CANNOT TELL"
    OUT.write_text(json.dumps({f"c1_pf20_{a}": x for a, x in o.items()}, indent=1))
    print(json.dumps(o, indent=1))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--procs", type=int, default=4)
    main(ap.parse_args().procs)
