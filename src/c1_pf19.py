"""c1_pf19.py: PF19 of notes/c1-postfreeze-checks.md (EXPLORATORY): is the chromatic shift curved in colour while colour_factor_al is one straight slope?
Uses the per-star matrices of src/c1_pf18.py (step reduce). Mismatch of star i in time block t and field f:  D_i = a_f(t) + b_f(t) (nu_i - 1.43), nu_i = nu_eff_used_in_astrometry;
the same for the 7 CCD rows. Usage: python src/c1_pf19.py -> results/c1_pf19.json"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2

sys.path.insert(0, str(Path(__file__).resolve().parent))
import c1_pf18 as q  # noqa: E402
from c1_pf17b import slope_xy  # noqa: E402

ROOT, NT, NR = q.ROOT, q.NT, q.NR
OUT = ROOT / "results/c1_pf19.json"
NU0 = 1.43


def load():
    z = np.load(q.NPZ)
    s = pd.read_csv(ROOT / "data/derived/c1_full_analysis_sample.csv", dtype={"source_id": "int64"}).set_index("source_id")
    return z["R"], z["G"], s.nu_eff_used_in_astrometry.reindex(z["sid"]).to_numpy(float)


def stars(R, x, ratio):
    """F, b per star for the 108 columns [colour blocks and rows] and [the same times x], the column (times the attenuation ratio) taken off."""
    ct = q.rng("Ct") + q.rng("Cr")
    k = q.rng("K")
    y = q.COLS["y"].start
    b0 = R[:, ct, y] - ratio[1] * R[:, ct, k[0]] - ratio[2] * R[:, ct, k[1]]
    F0 = R[:, ct][:, :, ct]
    n = len(ct)
    F = np.empty((len(R), 2 * n, 2 * n))
    F[:, :n, :n], F[:, :n, n:], F[:, n:, :n], F[:, n:, n:] = F0, F0 * x[:, None, None], F0 * x[:, None, None], F0 * x[:, None, None] ** 2
    return F, np.concatenate([b0, b0 * x[:, None]], axis=1)


def solve(F, b):
    H = F.sum(0)
    A = q.pinv(H)
    c = A @ b.sum(0)
    s = b - F @ c
    return c, A @ (s.T @ s) @ A, float(b.sum(0) @ A @ b.sum(0)), H


def free(m, V, w):
    L = np.eye(len(m)) - np.outer(np.ones(len(m)), w / w.sum())
    m, V = L @ m, L @ V @ L.T
    W = np.linalg.pinv(V, rcond=1e-8, hermitian=True)
    return m, V, W


def paper(which, v, weights):
    """Published coefficient per time block (mean over window classes 1 and 2 weighted with the stars' own weights; medians over CCDs)."""
    be = np.linspace(q.p15.obmt(q.EDGE[0]), q.p15.obmt(q.EDGE[1]), NT + 1)
    out = 0.0
    for p, w in weights.items():
        o, a = q.table(which)[p, v]
        out = out + w * np.array([a[np.clip(np.searchsorted(o, np.linspace(be[j], be[j + 1], 50), side="right") - 1, 0, 31)].mean() for j in range(NT)])
    return out


def main():
    R, G, nu = load()
    J = json.loads((ROOT / "results/c1_pf17b.json").read_text())
    ratio = {v: J[f"c1_pf17b_time{v}_ratio"] for v in (1, 2)}
    med = float(np.median(nu))
    o = {"n_all": len(nu), "nu_median": med, "n_nu_ge_143": int((nu >= NU0).sum())}
    m = nu >= NU0
    n0 = 2 * NT + 2 * NR
    F, b = stars(R[m], nu[m] - NU0, ratio)
    c, V, gain, H = solve(F, b)
    _, _, gain0, _ = solve(F[:, :n0, :n0], b[:, :n0])
    o["gain_curved_over_one_curve"], o["gain_dof"] = gain - gain0, n0 - 4
    # information shares of the window classes (AGIS partitions) for the published linear term
    for v in (1, 2):
        i = np.arange((v - 1) * NT, v * NT)
        w = np.diag(H)[i]
        a, Va, Wa = free(c[i] / ratio[v], V[np.ix_(i, i)] / ratio[v] ** 2, w)
        j = i + n0
        wb = np.diag(H)[j]
        B, Vb, Wb = free(c[j] / ratio[v], V[np.ix_(j, j)] / ratio[v] ** 2, wb)
        # the mismatch at the median colour
        T = np.hstack([np.eye(n0), (med - NU0) * np.eye(n0)])
        cm, Vm = T @ c, T @ V @ T.T
        D, Vd, Wd = free(cm[i] / ratio[v], Vm[np.ix_(i, i)] / ratio[v] ** 2, w)
        chi_b = float(B @ Wb @ B)
        A1 = {p: paper("A", v, {p: 1.0}) for p in ("wc0g0", "wc1", "wc2")}
        lv = lambda x, ww: x - (x * ww).sum() / ww.sum()
        chi_a0 = float(a @ Wa @ a)
        chi_aA = {p: float((a - lv(x, w)) @ Wa @ (a - lv(x, w))) for p, x in A1.items()}
        bp = (med - NU0) * lv(c[j] / ratio[v], w)
        o.update({f"f{v}_a": a.tolist(), f"f{v}_a_sd": np.sqrt(np.diag(Va)).tolist(), f"f{v}_b": B.tolist(), f"f{v}_b_sd": np.sqrt(np.diag(Vb)).tolist(), f"f{v}_D_median_star": D.tolist(), f"f{v}_D_sd": np.sqrt(np.diag(Vd)).tolist(),
                  f"f{v}_chi2_b_constant": chi_b, f"f{v}_p_b_constant": float(chi2.sf(chi_b, NT - 1)), f"f{v}_chi2_a_flat": chi_a0, f"f{v}_p_a_flat": float(chi2.sf(chi_a0, NT - 1)),
                  f"f{v}_chi2_a_is_A1": chi_aA, f"f{v}_p_a_is_A1": {p: float(chi2.sf(x, NT - 1)) for p, x in chi_aA.items()},
                  f"f{v}_share_of_variance_b_part": float(1 - np.mean((D - bp) ** 2) / np.mean(D ** 2)), f"f{v}_corr_D_bpart": float(np.corrcoef(D, bp)[0, 1]), f"f{v}_rms_D": float(np.sqrt(np.mean(D ** 2))), f"f{v}_rms_bpart": float(np.sqrt(np.mean(bp ** 2))),
                  f"f{v}_rms_a": float(np.sqrt(np.mean(a ** 2)))})
        # look-alike: is b a multiple of the whole measured curve (= column + D) or of the column, or of D?
        col = lv(np.array(J[f"c1_pf17b_time{v}_column"]), w)
        for name, x in (("column", col), ("measured", col + D), ("mismatch", D)):
            k = float(x @ Wb @ B / (x @ Wb @ x))
            o[f"f{v}_b_as_multiple_of_{name}"] = [k, float((x @ Wb @ x) ** -0.5), float((B - k * x) @ Wb @ (B - k * x))]
    # colour thirds, no model: the mismatch curve of the reddest and the bluest stars on the one of the middle ones
    q3 = np.quantile(nu, [0, 1 / 3, 2 / 3, 1])
    cur = {}
    for h in range(3):
        mm = (nu >= q3[h]) & (nu <= q3[h + 1])
        F1, b1 = stars(R[mm], nu[mm] * 0, ratio)
        c1, V1, _, H1 = solve(F1[:, :n0, :n0], b1[:, :n0])
        for v in (1, 2):
            i = np.arange((v - 1) * NT, v * NT)
            cur[h, v] = free(c1[i] / ratio[v], V1[np.ix_(i, i)] / ratio[v] ** 2, np.diag(H1)[i])
            o[f"third{h}_nu_mean"], o[f"third{h}_f{v}_D"], o[f"third{h}_f{v}_sd"], o[f"third{h}_f{v}_rms"] = float(nu[mm].mean()), cur[h, v][0].tolist(), np.sqrt(np.diag(cur[h, v][1])).tolist(), float(np.sqrt(np.mean(cur[h, v][0] ** 2)))
    for v in (1, 2):
        for h in (0, 1):
            s, e, x2 = slope_xy(cur[h, v][0], cur[h, v][1], cur[2, v][0], cur[2, v][1])
            o[f"slope_third{h}_on_bluest_f{v}"] = [s, e, x2]
    P1 = [o[f"f{v}_p_b_constant"] < 1e-4 for v in (1, 2)]
    P2 = all(o[f"f{v}_p_a_flat"] > 0.001 for v in (1, 2)) or any(all(o[f"f{v}_p_a_is_A1"][p] > 0.001 for v in (1, 2)) for p in ("wc1", "wc2", "wc0g0"))
    P3 = [o[f"f{v}_share_of_variance_b_part"] >= 0.5 for v in (1, 2)]
    o["P1"], o["P2"], o["P3"] = P1, bool(P2), P3
    o["reading"] = "CURVED" if all(P1) and P2 else "PARTLY" if all(P1) and all(P3) else "NO" if not any(P1) else "UNCLEAR"
    OUT.write_text(json.dumps({f"c1_pf19_{a_}": b_ for a_, b_ in o.items()}, indent=1, default=lambda x: bool(x) if isinstance(x, np.bool_) else float(x)))
    for k, x in o.items():
        print(k, np.round(x, 2).tolist() if isinstance(x, list) and x and isinstance(x[0], float) else x if not isinstance(x, float) else float(f"{x:.4g}"))


if __name__ == "__main__":
    main()
