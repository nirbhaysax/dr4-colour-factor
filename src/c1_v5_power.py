"""c1_v5_power.py: design numbers for the block-by-block Cepheid test (Version 5, second design). RR Lyrae and catalogue data only.

D = measured minus column curve (PF17, 20 time blocks, level removed) of a sample. Test: D_Cepheids = s x D_RRLyrae + level. s = 1: Cepheids show the RR Lyrae
pattern; s = 0: the column is right for Cepheids. Covariance of the Cepheid curve = that of the RR Lyrae with 14.5 <= G < 17, scaled by (expected Cepheid g_t error /
same quantity for these RR Lyrae)^2 (results/c1_v5_sizing.json). s and its error by generalised least squares including the error of D_RRLyrae; bias from the noise in
D_RRLyrae and coverage from 2,000 simulations. Also: the same statistic between bright and faint RR Lyrae, and split halves. Output: results/c1_v5_power.json"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import c1_pf17 as c  # noqa: E402

z = np.load(c.NPZ)
S = pd.read_csv(c.ROOT / c.pf.SAMPLE, dtype={"source_id": "int64"}).set_index("source_id").reindex(z["sid"])
J = json.loads(c.OUT.read_text())
siz = json.loads((c.ROOT / "results/c1_v5_sizing.json").read_text())
out, rng = {}, np.random.default_rng(5)


def D(ix, v):
    q = c.curve_stats(z["F"][ix], z["b"][ix], z["p"][ix], c.T, v, J[f"c1_pf17_time{v}_ratio"])
    return (q["m"] - q["p"]) / -1e3, q["V"] / 1e6


def slope(y, Vy, x, Vx):
    """y = s x + level, level fitted. Each curve is centred with its own weights, so its covariance is blind to one direction and the centring of
    y and x differs by a constant: a large common variance (K) makes the level free. (First version left it out: wrong chi-square.)"""
    s, n = 1.0, len(x)
    K = 1e3 * (np.trace(Vy) + np.trace(Vx)) / n * np.ones((n, n))
    for _ in range(30):
        W = np.linalg.inv(Vy + s * s * Vx + K)
        A = np.column_stack([x, np.ones(n)])
        C = np.linalg.inv(A.T @ W @ A)
        s, lev = C @ A.T @ W @ y
    r = y - s * x - lev
    return float(s), float(C[0, 0] ** 0.5), float(r @ W @ r)


G = S.phot_g_mean_mag.to_numpy()
faint, bright = np.where((G >= 14.5) & (G < 17))[0], np.where(G < 14.5)[0]
halves = np.arange(len(G)) % 2 == 0
for v in (1, 2):
    x, Vx = D(np.arange(len(G)), v)
    for name, a, b in (("faint_on_bright", faint, bright), ("half_on_half", np.where(halves)[0], np.where(~halves)[0]), ("g17up_on_bright", np.where(G >= 17)[0], bright)):
        s, e, x2 = slope(*D(a, v), *D(b, v))
        out[f"c1_v5p_{name}{v}"], out[f"c1_v5p_{name}{v}_err"], out[f"c1_v5p_{name}{v}_chi2"] = s, e, x2
    hh = []                                             # 40 random splits in half: the error estimate must give chi2 / dof ~ 1
    for _ in range(40):
        k = rng.permutation(len(G))
        hh.append(slope(*D(k[: len(k) // 2], v), *D(k[len(k) // 2:], v)))
    out[f"c1_v5p_splits{v}_s_mean"], out[f"c1_v5p_splits{v}_chi2dof_median"] = float(np.mean([q[0] for q in hh])), float(np.median([q[2] for q in hh]) / (c.NT - 2))
    y, Vy = D(faint, v)
    b = {k: J2 for k, J2 in ((k, json.loads((c.ROOT / "results/c1_pf15.json").read_text())[f"c1_pf15_map_old{v}_{k}_err"]) for k in ("14.5-16", "16-17"))}
    e_rr = sum(q ** -2 for q in b.values()) ** -0.5
    Vc = Vy * (siz[f"c1_v5_err_fov{v}_both"] / e_rr) ** 2
    s1 = {}
    for true in (0.0, 1.0):
        L, Lx = (np.linalg.cholesky(M + 1e-12 * np.eye(len(x))) for M in (Vc, Vx))
        r = [slope(true * x + L @ rng.normal(size=len(x)), Vc, x + Lx @ rng.normal(size=len(x)), Vx) for _ in range(2000)]
        s1[true] = np.array(r)
        out[f"c1_v5p_sim_s{true:.0f}_{v}_mean"], out[f"c1_v5p_sim_s{true:.0f}_{v}_sd"] = float(s1[true][:, 0].mean()), float(s1[true][:, 0].std())
        out[f"c1_v5p_sim_s{true:.0f}_{v}_err"] = float(np.median(s1[true][:, 1]))
    out[f"c1_v5p_scale{v}"] = float(siz[f"c1_v5_err_fov{v}_both"] / e_rr)
    out[f"c1_v5p_D{v}"] = [round(float(q), 3) for q in x]
(c.ROOT / "results/c1_v5_power.json").write_text(json.dumps(out, indent=1))
for k, q in out.items():
    print(k[7:], round(q, 3) if isinstance(q, float) else q)
