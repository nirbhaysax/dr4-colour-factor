"""audit_fresh_cepheids.py: audit of 2026-12-23. The Cepheid result of Version 5 measured AGAIN with the separate, simpler code of src/audit_fresh.py (nothing of the main analysis imported): one mean position per transit,
weights from each star's own scatter, colour from G by a robust quadratic, Lindegren's nu_eff formula, no dust. 19 time blocks (the first has no usable Cepheid data). Run after the frozen result was read; a check, not a test.
Usage: python src/audit_fresh_cepheids.py [--procs 4] -> results/audit_fresh_cepheids.json"""
import argparse
import csv
import json
import multiprocessing as mp

import numpy as np

import audit_fresh as a

ROOT, NB = a.ROOT, a.NB


def curve(q, v):
    F, b, p = (np.array([x[j] for x in q]) for j in range(3))
    H = F.sum(0)
    A = np.linalg.pinv(H, rcond=1e-7, hermitian=True)
    cm, cp = A @ b.sum(0), A @ p.sum(0)
    s = b - F @ cm
    i = slice((v - 1) * NB + 1, v * NB)
    w = np.diag(H)[i] / np.diag(H)[i].sum()
    L = np.eye(NB - 1) - np.outer(np.ones(NB - 1), w)
    V = L @ (A @ (s.T @ s) @ A)[i, i] @ L.T
    return L @ cm[i], L @ cp[i], V


def ratio(y, Vy, x, Vx):
    n = len(x)
    K = 1e3 * (np.trace(Vy) + np.trace(Vx)) / n * np.ones((n, n))
    g = np.linspace(-1, 3, 4001)
    c = np.array([float((y - s * x) @ np.linalg.solve(Vy + s * s * Vx + K, y - s * x)) for s in g])
    k = c <= c.min() + 1
    return float(g[c.argmin()]), float((g[k][-1] - g[k][0]) / 2), float(c.min())


def run(ids, parts, procs):
    a.PARTS = parts
    with mp.get_context("fork").Pool(procs) as pool:
        return [x for x in pool.map(a.star, ids, chunksize=4) if x]


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--procs", type=int, default=4)
    n = ap.parse_args().procs
    ceph = run([r["source_id"] for r in csv.DictReader(open(ROOT / "data/derived/c1_v5_sample.csv")) if r["primary"] == "1"], ROOT / "data/raw/v5_epoch_parts", n)
    rrl = run([r["source_id"] for r in csv.DictReader(open(ROOT / "data/derived/c1_full_analysis_sample.csv"))], ROOT / "data/raw/c1_full_epoch_parts", n)
    J = json.loads((ROOT / "results/c1_v5c.json").read_text())
    o = {"n_cepheids": len(ceph), "n_rrlyrae": len(rrl)}
    for v in (1, 2):
        (m, c, V), (mr, cr, Vr) = curve(ceph, v), curve(rrl, v)
        W = np.linalg.pinv(V, rcond=1e-8, hermitian=True)
        s, e, x2 = ratio(m - c, V, mr - cr, Vr)
        o.update({f"f{v}_chi_equal": float((m - c) @ W @ (m - c)), f"f{v}_chi_flat": float(m @ W @ m), f"f{v}_s": s, f"f{v}_s_err_least_squares": e, f"f{v}_s_chi2": x2,
                  f"f{v}_corr_mismatch_with_frozen_fit": float(np.corrcoef(m - c, J[f"c1_v5c_D{v}"])[0, 1]), f"f{v}_corr_mismatch_cepheids_rrlyrae": float(np.corrcoef(m - c, mr - cr)[0, 1]),
                  f"f{v}_D": (m - c).tolist(), f"f{v}_D_sd": np.sqrt(np.diag(V)).tolist()})
    (ROOT / "results/audit_fresh_cepheids.json").write_text(json.dumps(o, indent=1))
    print({k: (round(x, 3) if isinstance(x, float) else x) for k, x in o.items() if not isinstance(x, list)})
