"""verify_paper.py: recomputes the headline numbers of the paper from data/derived/reduced_rrl.npz (and reduced_cepheids.npz) and compares them with results/paper_numbers.json. Needs only numpy. ~2 s.
Method: c_measured = F^+ b / r, c_column = F^+ p (all stars summed; time blocks and CCD rows together), r = attenuation by noisy colours (from injected signals, results/c1_pf17b.json);
errors from the scatter between stars; the level of each curve is free, so curves are compared relative to their own weighted mean.
Cepheids: the first of the 20 blocks has no usable Cepheid data and is left out (19 blocks) for them and for the RR Lyrae curve they are compared with. s = mismatch of the Cepheids / mismatch of the RR Lyrae, errors of both curves
used; its error is the larger of least squares and a jackknife over the time blocks (the third error of the frozen rule, a jackknife over sky patches, is smaller; it needs the star list)."""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
J = lambda f: json.loads((ROOT / f"results/{f}.json").read_text(encoding="utf-8"))
N, IU = 20, np.triu_indices(54)


def curves(name, r, first=0, only=None):
    z = dict(np.load(ROOT / f"data/derived/reduced_{name}.npz"))
    if only is not None:
        u = np.array([str(x) in only for x in z["source_id"]])
        z = {k: x[u] for k, x in z.items()}
    F = np.zeros((len(z["b"]), 54, 54))
    F[:, IU[0], IU[1]] = z["F"]
    F = F + np.triu(F, 1).transpose(0, 2, 1)
    H = F.sum(0)
    A = np.linalg.pinv(H, rcond=1e-6, hermitian=True)
    out = {"n": len(F)}
    for v in (1, 2):
        b = z["b"] / r[v]
        m, c = A @ b.sum(0), A @ z["p"].sum(0)
        s = b - F @ m
        i = slice((v - 1) * N + first, v * N)
        w = np.diag(H)[i] / np.diag(H)[i].sum()
        L = np.eye(N - first) - np.outer(np.ones(N - first), w)
        m, c, V = L @ m[i], L @ c[i], L @ (A @ (s.T @ s) @ A)[i, i] @ L.T
        W = np.linalg.pinv(V, rcond=1e-8, hermitian=True)
        g = float(c @ W @ m / (c @ W @ c))
        x = lambda h: float((m - h * c) @ W @ (m - h * c))
        out[v] = {"measured": m, "column": c, "equal": x(1.0), "scaled": x(g), "flat": x(0.0), "g": g, "g_err": float((c @ W @ c) ** -0.5), "rms": float(np.sqrt(np.mean((m - c) ** 2))), "D": m - c, "V": V}
    return out


def ratio(y, Vy, x, Vx):
    """y = s x + level, errors in both -> s, error (chi2 + 1)"""
    n = len(x)
    K = 1e3 * (np.trace(Vy) + np.trace(Vx)) / n * np.ones((n, n))
    f = lambda s: float((y - s * x) @ np.linalg.solve(Vy + s * s * Vx + K, y - s * x))
    g = np.linspace(-1, 3, 401)
    c = np.array([f(s) for s in g])
    g = np.linspace(g[c.argmin()] - 0.02, g[c.argmin()] + 0.02, 401)
    c = np.array([f(s) for s in g])
    s, m = g[c.argmin()], c.min()
    e = []
    for d in (1, -1):
        a, b = 0.0, 5.0
        for _ in range(60):
            h = (a + b) / 2
            a, b = (h, b) if f(s + d * h) < m + 1 else (a, h)
        e.append(a)
    return s, sum(e) / 2


def with_jackknife(y, Vy, x, Vx):
    s, e = ratio(y, Vy, x, Vx)
    k = [np.arange(len(x)) != j for j in range(len(x))]
    q = np.array([ratio(y[i], Vy[np.ix_(i, i)], x[i], Vx[np.ix_(i, i)])[0] for i in k])
    return s, max(e, float(np.sqrt((len(q) - 1) / len(q) * ((q - q.mean()) ** 2).sum())))


if __name__ == "__main__":
    P = {k: v["value"] for k, v in J("paper_numbers").items()}
    B, bad = J("c1_pf17b"), 0

    def check(name, got, want):
        global bad
        ok = str(got) == str(want)
        bad += not ok
        print("PASS" if ok else "FAIL", f"{name}: recomputed {got}, paper {want}")
    q = curves("rrl", {v: B[f"c1_pf17b_time{v}_ratio"] for v in (1, 2)})
    check("stars", q["n"], P["nStars"])
    pm = lambda x, e: rf"\ensuremath{{{x:.2f} \pm {e:.2f}}}"
    for v, n in ((1, "Pre"), (2, "Fol")):
        r = q[v]
        for k, key in (("equal", "chiEqual"), ("scaled", "chiScaled"), ("flat", "chiFlat")):
            check(key + n, f"{r[k]:.0f}", P[key + n])
        check("best" + n, pm(r["g"], r["g_err"]), P["best" + n])
        check("rms" + n, f"{r['rms']:.2f}", P["rms" + n])
        check("spikeM" + n, f"{r['measured'][2]:.1f}", P["spikeM" + n])
        check("spikeC" + n, f"{r['column'][2]:.1f}", P["spikeC" + n])
    if "nCeph" in P:
        C = J("c1_v5c")
        import csv
        prim = {r["source_id"] for r in csv.DictReader(open(ROOT / "data/derived/c1_v5_sample.csv", encoding="utf-8")) if r["primary"] in ("1", "True")}
        k, q0 = curves("cepheids", {v: C[f"c1_v5c_ratio{v}"] for v in (1, 2)}, 1, prim), curves("rrl", {v: B[f"c1_pf17b_time{v}_ratio"] for v in (1, 2)}, 1)
        check("Cepheids", k["n"], P["nCeph"])
        for v, n in ((1, "Pre"), (2, "Fol")):
            check("chiCephEqual" + n, f"{k[v]['equal']:.0f}", P["chiCephEqual" + n])
            check("chiCephFlat" + n, f"{k[v]['flat']:.0f}", P["chiCephFlat" + n])
            check("sCeph" + n, pm(*with_jackknife(k[v]["D"], k[v]["V"], q0[v]["D"], q0[v]["V"])), P["sCeph" + n])
    print("ALL PASS" if not bad else f"{bad} FAILED")
    sys.exit(bool(bad))
