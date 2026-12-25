"""c1_pf22.py: PF22 of notes/c1-postfreeze-checks.md (audit of 24 December 2026; EXPLORATORY: the numbers had been seen in the audit's own code before this script was written).
How sure are the statements about brightness in Sect. 5 of the paper?
  1. Size of the mismatch of stars with 14.5 <= G < 17 and with G >= 17 relative to those with G < 14.5. Curves from the joint fit of time blocks and CCD rows (as Figure 1), each group divided by its own
     attenuation (its own injections). Before (src/c1_v5_power.py): time blocks alone and one attenuation for all. Error: the larger of the fit's and the one from leaving out one time block at a time.
     The same rule for the reddest against the bluest third of the stars (before: src/c1_pf19.py, fit error only).
  2. Scale factor of the column by magnitude (the estimator of PF15 / PF16): error from leaving out one tenth of the time span at a time, as for the whole sample, and the same for the DIFFERENCE between two ranges.
  3. How many free values the brightness terms of PF18 add (rank of the normal matrices).
Usage: python src/c1_pf22.py -> results/c1_pf22.json"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2

sys.path.insert(0, str(Path(__file__).resolve().parent))
import c1_pf15 as p15  # noqa: E402
import c1_pf16 as p16  # noqa: E402
import c1_pf17 as c  # noqa: E402
import c1_pf18 as p18  # noqa: E402
import c1_postfreeze as pf  # noqa: E402
import c1_synth_star as ss  # noqa: E402
from c1_pf17b import joint, slope_xy  # noqa: E402
from c1_v5c import jack, jack_time  # noqa: E402

NEIGHBOUR = 6724789797578306176
o = {}
# 1. groups of brightness, and of mean colour
z = np.load(c.NPZ)
T = pd.read_csv(c.ROOT / pf.SAMPLE, dtype={"source_id": "int64"}).set_index("source_id").reindex(z["sid"])
G, nu = T.phot_g_mean_mag.to_numpy(), T.nu_eff_used_in_astrometry.to_numpy()
q1, q2 = np.quantile(nu, [1 / 3, 2 / 3])                                         # thirds of the mean colour, as src/c1_pf19.py
A = {k: z[k] for k in ("F", "b", "p", "Fi", "bi", "pi")}
P = {"bright": G < 14.5, "mid": (G >= 14.5) & (G < 17), "faint": G >= 17, "blue": nu >= q2, "red": nu < q1}
o.update({f"n_{n}": int(m.sum()) for n, m in P.items()})
for v in (1, 2):
    C = {}
    for n, m in P.items():
        inj = [A[k][m].astype(float).reshape(-1, *A[k].shape[2:]) for k in ("Fi", "bi", "pi")]
        r = joint(*inj, 1.0, ("time", v))["g"]
        q = joint(A["F"][m], A["b"][m], A["p"][m], r, ("time", v))
        C[n] = ((q["m"] - q["p"]) / -1e3, q["V"] / 1e6)
        o[f"ratio_{n}{v}"] = float(r)
    for n, k in (("mid", "bright"), ("faint", "bright"), ("red", "blue")):
        s, e, x2 = slope_xy(*C[n], *C[k])
        j = jack_time(*C[n], *C[k])
        h = f"{n}_on_{k}{v}"
        o.update({h: s, f"{h}_err_fit": e, f"{h}_err_time": j, f"{h}_err": max(e, j), f"{h}_p_shape": float(chi2.sf(x2, c.NT - 2))})
    # the star with a neighbour of G = 20.8 at 2.4 arcsec, found after the fact (results/c1_rrl_neighbours_recheck.json): largest change of any block when it is left out, in error bars
    r = json.loads((c.ROOT / "results/c1_pf17b.json").read_text())[f"c1_pf17b_time{v}_ratio"]
    full, less = (joint(A["F"][k], A["b"][k], A["p"][k], r, ("time", v)) for k in (np.ones(len(G), bool), z["sid"] != NEIGHBOUR))
    o[f"without_neighbour_star{v}_max_change"] = float(np.abs(((less["m"] - less["p"]) - (full["m"] - full["p"])) / full["sd"]).max())
# 2. scale factor of the column by magnitude
S = pd.read_csv(p16.CSV, dtype={"source_id": "int64"})
R = p15.ratios(pd.read_csv(c.ROOT / p15.OUT["inj"], dtype={"source_id": "int64"}), "old")
for v in (1, 2):
    X = {}
    for b in pf.BANDS:
        f = lambda t: ss.stack_deatt(S[S.band == b], f"{t}_g_t{v}", {b: R[v, b][0]}, R[v, b][1], R[v, b][2])[:2]
        g, e = f("all")
        X[b] = (g, e, {N: np.array([f(f"d{N}_{k}")[0] for k in range(N)]) for N in (10, 20)})
        o.update({f"scale{v}_{b}": g, f"scale{v}_{b}_err_stars": e, f"scale{v}_{b}_err_time": jack(X[b][2][10])})
    for a, b in (("17-18", "12-13"), ("14.5-16", "12-13")):
        d, es, jt = X[a][0] - X[b][0], float(np.hypot(X[a][1], X[b][1])), {N: jack(X[a][2][N] - X[b][2][N]) for N in (10, 20)}
        o.update({f"diff{v}_{a}_{b}": d, f"diff{v}_{a}_{b}_err_stars": es, f"diff{v}_{a}_{b}_err_time10": jt[10], f"diff{v}_{a}_{b}_err_time20": jt[20], f"diff{v}_{a}_{b}_err": max(es, *jt.values())})
# 3. free values of the colour and brightness terms of PF18
H = np.load(p18.NPZ)["R"].sum(0)
for n, ix in (("colour", p18.rng("Ct") + p18.rng("Cr")), ("bright", p18.rng("Bt") + p18.rng("Br"))):
    o[f"rank_{n}"] = ix
o["rank_both"] = o["rank_colour"] + o["rank_bright"]
for n in ("colour", "bright", "both"):
    M = H[np.ix_(o[f"rank_{n}"], o[f"rank_{n}"])]
    d = np.sqrt(np.diag(M))
    w = np.linalg.eigvalsh(M / np.outer(d, d))
    o[f"rank_{n}"] = int((w > 1e-7 * w.max()).sum())                             # the cut of c1_pf18.pinv
o = {f"c1_pf22_{k}": x for k, x in o.items()}
(c.ROOT / "results/c1_pf22.json").write_text(json.dumps(o, indent=1))
for k, x in o.items():
    print(k[8:], round(x, 3) if isinstance(x, float) else x)
