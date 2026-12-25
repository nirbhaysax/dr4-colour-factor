"""c1_v5_reported.py: the numbers that the frozen Version 5 plan (QUESTION.md, "Version 5, third design") lists under "Reported, no claim" and that had not been reported (found in the audit of 24 December 2026).
They decide nothing. Same samples, conversion ("map"), 19 time blocks and errors as src/c1_v5c_19.py:
  row curves        mismatch of the Cepheids between the 7 CCD rows, relative to that of the RR Lyrae (1 = the same); error: largest of the fit, leaving out a sky patch, leaving out a CCD row
  same magnitude    s against the RR Lyrae with 14.5 <= G < 17 only
  bright Cepheids   the 62 with 12 <= G < 14.5 (too few for sky patches: error from the fit and from leaving out time blocks)
  g_t               one scale factor for the column (curves in time), error from leaving out time blocks
  "s without the first, short block" is the main result itself since deviation 1.
Also: p of the shape test without the division by the patch inflation, and correlations of measured and column.
Usage: python src/c1_v5_reported.py -> results/c1_v5_reported.json"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2

sys.path.insert(0, str(Path(__file__).resolve().parent))
import c1_pf17 as c  # noqa: E402
import c1_v5b as v5b  # noqa: E402
import c1_v5c as t  # noqa: E402
import v5_common as v5  # noqa: E402
from c1_pf17b import joint, slope_xy  # noqa: E402
from c1_v5c_19 import repair  # noqa: E402

repair(True)
s = pd.read_csv(v5.ROOT / v5.SAMPLE, dtype={"source_id": "int64"})
z = np.load(v5b.npz())
S = s.set_index("source_id").reindex(z["sid"])
F, b, p = (z[k].astype(float) for k in "Fbp")
prim = (S.primary == 1).to_numpy()
m, hell = np.where(prim)[0], np.where(~prim & (S.phot_g_mean_mag < 14.5).to_numpy())[0]
Z = np.load(c.NPZ)
RF, Rb, Rp = (Z[k].astype(float) for k in "Fbp")
G = pd.read_csv(c.ROOT / c.pf.SAMPLE, dtype={"source_id": "int64"}).set_index("source_id").phot_g_mean_mag.reindex(Z["sid"]).to_numpy()
J = json.loads((v5.ROOT / "results/c1_pf17b.json").read_text())
V5 = json.loads((v5.ROOT / "results/c1_v5c.json").read_text())
# sky patches as in c1_v5c.summary
reg, patch = S.region.to_numpy(), np.full(len(S), -1)
for j, R in enumerate(sorted(set(reg[m]))):
    k = m[reg[m] == R]
    a = pd.qcut(S.ra.to_numpy()[k], t.N_PATCH[0], labels=False)
    for i in range(t.N_PATCH[0]):
        kk = k[a == i]
        patch[kk] = 100 * j + 10 * i + pd.qcut(S.dec.to_numpy()[kk], t.N_PATCH[1], labels=False)
D = lambda q: ((q["m"] - q["p"]) / -1e3, q["V"] / 1e6)
inj = lambda ix, f=F, y=b, x=p: [a[ix][:, 5:].reshape(-1, *a.shape[2:]) for a in (f, y, x)]
o = {"n_primary": len(m), "n_bright": len(hell)}
for v in (1, 2):
    # rows
    w = ("row", v)
    r = joint(*inj(m), 1.0, w)["g"]
    C = lambda ix: joint(F[ix, 0], b[ix, 0], p[ix, 0], r, w)
    x = D(joint(RF, Rb, Rp, J[f"c1_pf17b_row{v}_ratio"], w))
    q = C(m)
    s0, e0, x2 = slope_xy(*D(q), *x)
    jp = t.jack([slope_xy(*D(C(m[patch[m] != g])), *x)[0] for g in sorted(set(patch[m]))])
    jr = t.jack_time(*D(q), *x)                       # here: one CCD row left out at a time
    o.update({f"row_s{v}": s0, f"row_s{v}_err": max(e0, jp, jr), f"row_s{v}_err_fit": e0, f"row_s{v}_err_patch": jp, f"row_s{v}_err_rows": jr, f"row_chi_right{v}": q["chi_right"], f"row_chi_flat{v}": q["chi_flat"], f"row_ratio{v}": float(r),
              f"row_measured{v}": (q["m"] / -1e3).tolist(), f"row_column{v}": (q["p"] / -1e3).tolist(), f"row_sd{v}": (q["sd"] / 1e3).tolist()})
    # RR Lyrae of the same magnitude as the reference
    same = np.where((G >= 14.5) & (G < 17))[0]
    f = lambda a: a[same].astype(float).reshape(-1, *a.shape[2:])
    rr = joint(f(Z["Fi"]), f(Z["bi"]), f(Z["pi"]), 1.0, ("time", v))["g"]
    x = D(joint(RF[same], Rb[same], Rp[same], rr, ("time", v)))
    rc = V5[f"c1_v5c_ratio{v}"]
    y = t.curve(F, b, p, m, 0, v, rc)[:2]
    s0, e0, x2 = slope_xy(*y, *x)
    jt, jp = t.jack_time(*y, *x), t.jack([slope_xy(*t.curve(F, b, p, m[patch[m] != g], 0, v, rc)[:2], *x)[0] for g in sorted(set(patch[m]))])
    o.update({f"same_mag_s{v}": s0, f"same_mag_s{v}_err": max(e0, jt, jp), f"same_mag_s{v}_err_fit": e0, f"same_mag_s{v}_err_time": jt, f"same_mag_s{v}_err_patch": jp, f"same_mag_p_shape{v}": float(chi2.sf(x2 / max(1.0, jp / e0) ** 2, c.NT - 2))})
    # bright Cepheids against all RR Lyrae
    x = t.rrl_ref()(v)
    rb = joint(*inj(hell), 1.0, ("time", v))["g"]
    y = t.curve(F, b, p, hell, 0, v, rb)[:2]
    s0, e0, x2 = slope_xy(*y, *x)
    o.update({f"bright_s{v}": s0, f"bright_s{v}_err": max(e0, t.jack_time(*y, *x)), f"bright_s{v}_err_fit": e0, f"bright_ratio{v}": float(rb), f"bright_p_shape{v}": float(chi2.sf(x2, c.NT - 2))})
    # one scale factor for the column
    q = t.curve(F, b, p, m, 0, v, rc)[2]
    a = (q["m"] / -1e3, q["V"] / 1e6, q["p"] / -1e3, 0 * q["V"])
    s0, e0, x2 = slope_xy(*a)
    o.update({f"g_t{v}": s0, f"g_t{v}_err": max(e0, t.jack_time(*a)), f"g_t{v}_err_fit": e0})
    o[f"corr_time{v}"], o[f"corr_row{v}"] = float(np.corrcoef(q["m"], q["p"])[0, 1]), float(np.corrcoef(o[f"row_measured{v}"], o[f"row_column{v}"])[0, 1])
    o[f"p_shape_undivided{v}"] = float(chi2.sf(V5[f"c1_v5c_chi2_map{v}"], c.NT - 2))
o = {f"c1_v5r_{k}": x for k, x in o.items()}
(v5.ROOT / "results/c1_v5_reported.json").write_text(json.dumps(o, indent=1))
for k, x in o.items():
    if not isinstance(x, list):
        print(k[7:], round(x, 4) if isinstance(x, float) else x)
