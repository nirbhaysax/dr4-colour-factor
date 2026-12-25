"""audit_fresh.py: audit of 2026-12-23. The colour factor per time block measured AGAIN with separate code (nothing imported from the project), to check PF17b.
Deliberately different and simpler: one mean position per transit (not per CCD); weights from the scatter of the star's own residuals (no REML); BP-RP predicted from G by a
robust quadratic (Huber); Lindegren's nu_eff formula for every star, no dust, no models; window-class offsets; brightness term linear in G (not 1/F).
Per star the positions, the shared columns (-d nu x [field, block]) and the column's prediction are cleaned of the star's own terms by least squares; then one global solution.
Usage: python src/audit_fresh.py [--procs 4] -> results/audit_fresh.json"""
import argparse
import csv
import json
import multiprocessing as mp
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
PARTS = ROOT / "data/raw/c1_full_epoch_parts"
E0, E1, NB = 2014.55, 2020.07, 20
MASYR = 365.25 * 86400e9


def arr(s):
    return np.array([np.nan if x.strip() in ("null", "") else float({"true": 1, "false": 0}.get(x.strip(), x)) for x in s.strip("()[] ").split(",")])


def star(sid):
    try:
        A = list(csv.DictReader(open(PARTS / f"{sid}_astrometry.csv")))
        P = {r["transit_id"]: r for r in csv.DictReader(open(PARTS / f"{sid}_photometry.csv"))}
    except FileNotFoundError:
        return None
    fl = lambda x: float(x) if x not in ("", "null") else np.nan
    # colour from G: robust quadratic of BP - RP on G
    g, c, s = [], [], []
    for r in P.values():
        G, b, q = fl(r["g_mag"]), fl(r["bp_mag"]), fl(r["rp_mag"])
        eb, er = fl(r["bp_flux_error"]) / fl(r["bp_flux"]), fl(r["rp_flux_error"]) / fl(r["rp_flux"])
        if np.isfinite([G, b, q, eb, er]).all():
            g.append(G), c.append(b - q), s.append(1.0857 * np.hypot(eb, er))
    if len(g) < 15:
        return None
    g, c, s = map(np.array, (g, c, s))
    g0 = np.median(g)
    X = np.column_stack([np.ones_like(g), g - g0, (g - g0) ** 2])
    w = np.ones_like(g)
    for _ in range(30):
        k = np.linalg.lstsq(X * w[:, None] ** .5, c * w ** .5, rcond=None)[0]
        r_ = c - X @ k
        sc = 1.4826 * np.median(np.abs(r_ - np.median(r_))) + 1e-4
        w = 1 / np.maximum(1, np.abs(r_) / (1.5 * sc))
    T = []
    for r in A:
        p = P.get(r["transit_id"])
        if p is None or str(r["multipeak"]).lower() == "true" or str(r["blended"]).lower() == "true":
            continue
        G = fl(p["g_mag"])
        if not np.isfinite(G) or not (g.min() - .05 <= G <= g.max() + .05):
            continue
        t, th, cf, y, e, u, gate = (arr(r[k_]) for k_ in ("obs_time_tcb", "scan_pos_angle", "colour_factor_al", "centroid_pos_al", "centroid_pos_error_al", "used_by_agis_al", "gates"))
        ok = np.zeros(len(y), bool)
        ok[1:] = True
        ok &= (u == 1) & np.isfinite(y) & np.isfinite(e) & np.isfinite(cf) & (np.nan_to_num(gate[:len(y)], nan=0) == 0)
        if ok.sum() < 4:
            continue
        v = 1 / e[ok] ** 2
        a = lambda q: float((q[ok] * v).sum() / v.sum())
        yr = 2010.0 + (a(t) + fl(r["obs_time_bary_corr"])) / MASYR
        th_ = np.deg2rad(a(np.unwrap(th, period=360)))
        nu = 1.76 - 1.61 / np.pi * np.arctan(0.531 * (k @ [1, G - g0, (G - g0) ** 2])) - fl(r["nu_eff_used_in_astrometry"])
        one = (yr, th_, fl(r["parallax_factor_al"]), a(cf), a(y), G, nu, 1 + ((int(r["transit_id"]) >> 15) & 3), int(float(r["g_class"])))
        if np.isfinite(one).all():
            T.append(one)
    if len(T) < 25:
        return None
    yr, th, pf, cf, y, G, nu, fov, wc = map(np.array, zip(*T))
    S, C, t = np.sin(th), np.cos(th), yr - 2017.5
    dG = G - G.mean()
    N = [S, C, pf, t * S, t * C, cf] + [dG * (fov == f) for f in (1, 2)] + [nu * (fov == f) for f in (1, 2)] + [dG * S, dG * C]
    for f in (1, 2):
        for q in np.unique(wc):
            z = ((fov == f) & (wc == q)).astype(float)
            if z.sum() >= 3:
                N.append(z)
    N = np.column_stack(N)
    b = np.clip(((yr - E0) / (E1 - E0) * NB).astype(int), 0, NB - 1)
    U = np.zeros((len(y), 2 * NB))
    U[np.arange(len(y)), (fov - 1) * NB + b] = -nu
    D = np.column_stack([U, -cf * nu, y])                                 # Eq. D.5: positions carry -C_w x (nu - nu_used)
    keep = np.ones(len(y), bool)
    for _ in range(6):
        n = N[keep] / np.maximum(np.abs(N[keep]).max(0), 1e-12)
        q, sv, _ = np.linalg.svd(n, full_matrices=False)
        q = q[:, sv > 1e-9 * sv[0]]
        Z = D[keep] - q @ (q.T @ D[keep])
        sg = 1.4826 * np.median(np.abs(Z[:, -1])) * np.sqrt(keep.sum() / max(keep.sum() - q.shape[1], 1))
        bad = np.abs(Z[:, -1]) > 5 * sg
        if not bad.any():
            break
        keep[np.flatnonzero(keep)[bad]] = False
    dof = keep.sum() - q.shape[1]
    if dof < 8:
        return None
    sg2 = float((Z[:, -1] ** 2).sum() / dof)
    return Z[:, :-2].T @ Z[:, :-2] / sg2, Z[:, :-2].T @ Z[:, -1] / sg2, Z[:, :-2].T @ Z[:, -2] / sg2, float(G.mean())


def main(procs):
    ids = [r["source_id"] for r in csv.DictReader(open(ROOT / "data/derived/c1_full_analysis_sample.csv"))]
    with mp.get_context("fork").Pool(procs) as pool:
        q = [x for x in pool.map(star, ids, chunksize=4) if x]
    F, b, p = (np.array([x[j] for x in q]) for j in range(3))
    H = F.sum(0)
    A = np.linalg.pinv(H, rcond=1e-9, hermitian=True)
    cm, cp = A @ b.sum(0), A @ p.sum(0)
    s = b - F @ cm
    V = A @ (s.T @ s) @ A
    J = json.loads((ROOT / "results/c1_pf17b.json").read_text())
    o = {"n_stars": len(q)}
    for v in (1, 2):
        i = slice((v - 1) * NB, v * NB)
        w = np.diag(H)[i] / np.diag(H)[i].sum()
        L = np.eye(NB) - np.outer(np.ones(NB), w)
        m, c, VV = L @ cm[i], L @ cp[i], L @ V[i, i] @ L.T
        W = np.linalg.pinv(VV, rcond=1e-8, hermitian=True)
        g = float(c @ W @ m / (c @ W @ c))
        M, C_ = np.array(J[f"c1_pf17b_time{v}_measured"]), np.array(J[f"c1_pf17b_time{v}_column"])
        lv = lambda x: x - (x * w).sum()
        d1, d0 = m - c, lv(M - C_)
        o.update({f"f{v}_measured": m.tolist(), f"f{v}_column": c.tolist(), f"f{v}_sd": np.sqrt(np.diag(VV)).tolist(), f"f{v}_chi_equal": float((m - c) @ W @ (m - c)), f"f{v}_chi_scaled": float((m - g * c) @ W @ (m - g * c)),
                  f"f{v}_chi_flat": float(m @ W @ m), f"f{v}_best_multiple": g, f"f{v}_corr_measured_with_pf17b": float(np.corrcoef(m, lv(M))[0, 1]), f"f{v}_corr_column_with_pf17b": float(np.corrcoef(c, lv(C_))[0, 1]),
                  f"f{v}_corr_mismatch_with_pf17b": float(np.corrcoef(d1, d0)[0, 1]), f"f{v}_mismatch_slope_on_pf17b": float((d1 * d0).sum() / (d0 * d0).sum()), f"f{v}_rms_mismatch": float(np.sqrt((d1 ** 2).mean())), f"f{v}_rms_mismatch_pf17b": float(np.sqrt((d0 ** 2).mean()))})
    (ROOT / "results/audit_fresh.json").write_text(json.dumps(o, indent=1))
    for k, x in o.items():
        print(k, np.round(x, 2).tolist() if isinstance(x, list) else round(x, 3))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--procs", type=int, default=4)
    main(ap.parse_args().procs)
