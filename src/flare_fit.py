"""flare_fit.py: the kill-test estimator, its nulls and the kill rule (QUESTION.md v1.1 + amendments
2026-12-15b, 2026-12-15c and 2026-12-15d).

Along-scan model per AF CCD observation j in transit i:
    w_ij = sin(th) da* + cos(th) dd + Pal varpi + t sin(th) mu_a* + t cos(th) mu_d
           + cf_ij * dnu                                   (colour term, ESA's prior; cf scaled as ESA)
           + x_i * (sin(th) b_E + cos(th) b_N)              (flux-driven photocentre shift)
    x_i = (1/F_i - mean(1/F)) / (Q95(1/F) - Q5(1/F))        over the transits in the final fit
                                                            (b is "mas over the flux range")
Noise (per transit block): diag(sigma_ij^2 + eps^2) + tau^2 J
    noise="agis": eps fixed to agis_source_excess_noise (reproduces DR4; PC1)
    noise="free": eps and tau fitted per source by REML (boundaries eps = 0 / tau = 0 included exactly).
Clean-epoch rule (epoch_flags.py) unless clean=False. 5-sigma CCD clipping, iterated; x is
re-normalised over the transits that survive clipping; the returned fit belongs to the returned set.

Nulls for the kill test (amendment 2026-12-15b point 1 / 2026-12-15c):
  permutation: jet PAs shuffled among sources (kill_test).
  red-noise, per source (null_draws), with fixed (eps, tau):
    "drw":   1/F replaced by a damped-random-walk light curve with (sigma, tau_DRW) fitted to the
             source's own light curve (REML: mean marginalised), refit to the null residuals
             y_null = y - X_true (b_hat - b*), b* ~ N(0, C_b) (amendment d: removes the signal that would
             otherwise leak into the null along the same axis; review 002 r3 finding 1);
    "sim":   the astrometry replaced by simulated noise with the fitted per-CCD + per-transit covariance.
    ("shift", a circular time shift of the observed light curve, is kept for diagnostics but is not
     part of the null: anti-conservative at no signal, amendment d.)
  Sample level: each source's b replaced by one of its null draws (random combination), statistics
  recomputed with the real jet PAs; p = (1 + #(null >= observed)) / (M + 1); p_red = max over kinds.
  Final p = max(p_perm, p_red), for Z_V and for A; A's leave-one-source-out uses the same max.
Kill rule (amendment 2026-12-15c): survive if p(Z_V) < 0.04, or p(A) < 0.01 with every single
source dropped as well. Otherwise killed.
Error inflation (amendment d): for G < 17, sigma_b x 1.169 (cov_b x 1.169^2), applied consistently to the
observed b, to every null draw's covariance and to the "sim" noise (apply_err_scale).
"""
import numpy as np
import pandas as pd
from scipy.optimize import minimize, minimize_scalar

from pc1_refit import COLOUR_PRIOR_SIGMA, design

CLIP = 5.0
COLOUR_COL = 5
LOGV_MIN, LOGV_MAX = np.log(1e-8), np.log(400.0)     # variance bounds (mas^2): up to 20 mas
ALPHA_ZV, ALPHA_A = 0.04, 0.01
NULL_KINDS = ("drw", "sim")
ERR_SCALE_BRIGHT, G_BRIGHT_LIMIT = 1.169, 17.0     # amendment d (PC2 bright pool, bursty scenario)


def err_scale(G):
    """sigma_b inflation factor by G magnitude (amendment 2026-12-15d)."""
    return ERR_SCALE_BRIGHT if G < G_BRIGHT_LIMIT else 1.0


def apply_err_scale(b5, f, kind=None):
    """b5: array (..., 5) [bE, bN, cEE, cEN, cNN]. Covariance x f^2; for 'sim' draws (simulated noise
    at the model level) b is also scaled by f, i.e. the simulated noise is scaled by f."""
    b5 = np.array(b5, float, copy=True)
    b5[..., 2:5] *= f * f
    if kind == "sim":
        b5[..., 0:2] *= f
    return b5


def normalised_inverse_flux(flux):
    """x = (1/F - mean) / (Q95 - Q5) of 1/F over the transits given."""
    u = 1.0 / np.asarray(flux, float)
    return (u - u.mean()) / (np.percentile(u, 95) - np.percentile(u, 5))


def _block_gls(A, y, starts, var, tau2, prior_sigma=COLOUR_PRIOR_SIGMA, prior_col=COLOUR_COL):
    """GLS with block covariance diag(var) + tau2*J per transit (rows sorted by transit, block
    starts in `starts`). Returns params, cov, -2 log REML likelihood (+const), chi2."""
    Dinv = 1.0 / var
    S = np.add.reduceat(Dinv, starts)
    a = np.add.reduceat(A * Dinv[:, None], starts)
    c = np.add.reduceat(Dinv * y, starts)
    k = tau2 / (1.0 + tau2 * S)
    N = (A * Dinv[:, None]).T @ A - (a * k[:, None]).T @ a
    b = A.T @ (Dinv * y) - a.T @ (k * c)
    if prior_sigma is not None:
        N[prior_col, prior_col] += 1.0 / prior_sigma ** 2
    cov = np.linalg.inv(N)
    p = cov @ b
    r = y - A @ p
    rD = np.add.reduceat(Dinv * r, starts)
    chi2 = (Dinv * r * r).sum() - (k * rD * rD).sum()
    logdet_C = np.log(var).sum() + np.log1p(tau2 * S).sum()
    logdet_N = np.linalg.slogdet(N)[1]
    return p, cov, chi2 + logdet_C + logdet_N, chi2


def _fit_noise(A, y, starts, sig2, noise, eps_agis):
    """(eps, tau2): REML over tau (noise='agis') or over (eps, tau) ('free'); zero boundaries exact."""
    if noise == "agis":
        var = sig2 + eps_agis ** 2
        f = lambda lt: _block_gls(A, y, starts, var, np.exp(lt))[2]
        opt = minimize_scalar(f, bounds=(LOGV_MIN, LOGV_MAX), method="bounded")
        return eps_agis, (np.exp(opt.x) if opt.fun < _block_gls(A, y, starts, var, 0.0)[2] else 0.0)
    f = lambda v: _block_gls(A, y, starts, sig2 + np.exp(v[0]), np.exp(v[1]))[2]
    best = None
    for start in ((np.log(max(eps_agis, 0.01) ** 2), np.log(0.01)), (np.log(1e-4), np.log(1e-4))):
        opt = minimize(f, start, method="L-BFGS-B", bounds=[(LOGV_MIN, LOGV_MAX)] * 2)
        if best is None or opt.fun < best.fun:
            best = opt
    cands = [(best.fun, np.exp(best.x[0]), np.exp(best.x[1]))]
    # exact boundaries: eps = 0, tau = 0, both
    oe = minimize_scalar(lambda lt: _block_gls(A, y, starts, sig2, np.exp(lt))[2],
                         bounds=(LOGV_MIN, LOGV_MAX), method="bounded")
    cands.append((oe.fun, 0.0, np.exp(oe.x)))
    ot = minimize_scalar(lambda le: _block_gls(A, y, starts, sig2 + np.exp(le), 0.0)[2],
                         bounds=(LOGV_MIN, LOGV_MAX), method="bounded")
    cands.append((ot.fun, np.exp(ot.x), 0.0))
    cands.append((_block_gls(A, y, starts, sig2, 0.0)[2], 0.0, 0.0))
    _, eps2, tau2 = min(cands, key=lambda c: c[0])
    return float(np.sqrt(eps2)), float(tau2)


def _starts(g):
    return np.flatnonzero(np.r_[True, g[1:] != g[:-1]])


def fit(d, eps_agis, flux_by_transit=None, noise="free", clean=True, clip=CLIP, max_iter=8):
    """Fit one source. d: CCD table (pc1_refit.ccd_table; column 'w' may hold injected data).
    flux_by_transit: pd.Series of G flux indexed by transit_id, cleaned with epoch_flags.clean_flux
    (None = no flux terms). clean=False uses only used_by_agis_al (to reproduce DR4 in PC1)."""
    keep0 = d["used"] & np.isfinite(d["w"]) & np.isfinite(d["sigma"]) & np.isfinite(d["cf"])
    if clean:
        keep0 &= d["ccd_ok"] & d["transit_ok"]
    d = d[keep0]
    with_flux = flux_by_transit is not None
    if with_flux:
        f = flux_by_transit[np.isfinite(flux_by_transit) & (flux_by_transit > 0)]
        d = d[d["transit_id"].isin(f.index)]
    d = d.sort_values(["transit_id", "ccd"])
    A0 = design(d)
    s = np.sin(np.deg2rad(d["theta_deg"])).to_numpy()
    c = np.cos(np.deg2rad(d["theta_deg"])).to_numpy()
    y_all = d["w"].to_numpy()
    sig2_all = d["sigma"].to_numpy() ** 2
    g_all = d["transit_id"].to_numpy()

    def design_with_x(keep):
        if not with_flux:
            return A0, None
        tids = np.unique(g_all[keep])
        x = pd.Series(normalised_inverse_flux(f.loc[tids]), index=tids)
        xv = x.reindex(g_all).fillna(0.0).to_numpy()          # clipped-away transits get 0 (unused)
        return np.column_stack([A0, xv * s, xv * c]), x

    keep = np.ones(len(d), bool)
    converged = False
    for _ in range(max_iter):
        A_all, x = design_with_x(keep)
        A, y, sig2, g = A_all[keep], y_all[keep], sig2_all[keep], g_all[keep]
        starts = _starts(g)
        eps, tau2 = _fit_noise(A, y, starts, sig2, noise, eps_agis)
        p, cov, _, chi2 = _block_gls(A, y, starts, sig2 + eps ** 2, tau2)
        z = np.abs(y_all - A_all @ p) / np.sqrt(sig2_all + eps ** 2 + tau2)
        new_keep = z < clip
        if (new_keep == keep).all():
            converged = True
            break
        keep = new_keep
    if not converged:  # make the outputs belong to the final clip set
        A_all, x = design_with_x(keep)
        A, y, sig2, g = A_all[keep], y_all[keep], sig2_all[keep], g_all[keep]
        starts = _starts(g)
        eps, tau2 = _fit_noise(A, y, starts, sig2, noise, eps_agis)
        p, cov, _, chi2 = _block_gls(A, y, starts, sig2 + eps ** 2, tau2)
    out = {"params": p, "cov": cov, "eps": float(eps), "tau": float(np.sqrt(tau2)), "chi2": float(chi2),
           "n_obs": int(keep.sum()), "n_par": int(A.shape[1]), "n_transits": int(len(starts)),
           "converged": converged, "rchi2": float(chi2 / (keep.sum() - A.shape[1])),
           "n_clipped": int((~keep).sum())}
    if with_flux:
        bE, bN = p[6], p[7]
        C = cov[6:8, 6:8]
        out.update({"bE": float(bE), "bN": float(bN), "cov_b": C, "x_by_transit": x,
                    "b_amp": float(np.hypot(bE, bN)), "b_pa_deg": float(np.degrees(np.arctan2(bE, bN)) % 360),
                    "b_wald": float(np.sqrt(np.array([bE, bN]) @ np.linalg.solve(C, [bE, bN])))})
        # what null_draws needs: the final design without the flux columns, data, noise, flux, times
        tmid = d.groupby("transit_id")["t_yr"].mean()
        out["_null"] = {"A0": A0[keep], "y": y_all[keep], "sig2": sig2_all[keep], "g": g_all[keep],
                        "s": s[keep], "c": c[keep], "eps": eps, "tau2": tau2,
                        "flux": f.loc[x.index], "t_yr": tmid.loc[x.index]}
    return out


# ------------------------------------------------------------------ red-noise nulls (per source)
def _gls_b(A0, xv, s, c, y, starts, var, tau2):
    p, cov, _, _ = _block_gls(np.column_stack([A0, xv * s, xv * c]), y, starts, var, tau2)
    C = cov[6:8, 6:8]
    return p[6], p[7], C[0, 0], C[0, 1], C[1, 1]


def fit_drw(t_days, mag):
    """Damped random walk (Ornstein-Uhlenbeck) for a magnitude series: returns (sigma_mag, tau_days).
    Exact Markov likelihood for irregular sampling with the unknown mean marginalised (REML; amendment d,
    review 002 r3 finding 5: subtracting the sample mean biased tau low by ~2x)."""
    o = np.argsort(t_days)
    t, m = np.asarray(t_days, float)[o], np.asarray(mag, float)[o]
    m = m - m.mean()                      # numerical centring only; the mean is profiled below
    dt = np.diff(t)

    def nll(v):
        sig, tau = np.exp(v)
        a = np.exp(-dt / tau)
        var = np.r_[sig ** 2, sig ** 2 * (1 - a * a) + 1e-8]
        u = np.r_[m[0], m[1:] - a * m[:-1]]
        h = np.r_[1.0, 1 - a]
        w = 1.0 / var
        Hw = (w * h * h).sum()
        mu = (w * h * u).sum() / Hw
        e = u - mu * h
        return 0.5 * (np.log(2 * np.pi * var).sum() + (w * e * e).sum() + np.log(Hw))
    # bounded fit: tau in [1 d, 10 x baseline], sigma in [1e-3, 5] mag. Unbounded, a trend-dominated light
    # curve let tau and sigma run away together (tau -> cap, sigma -> 1e6 mag), overflowing the simulated
    # flux and giving NaN null draws (5 of 19,800 PC2 fits in the first amendment-d run).
    span = max(t[-1] - t[0], 10.0)
    bounds = [(np.log(1e-3), np.log(5.0)), (0.0, np.log(10 * span))]
    starts = [(np.clip(np.log(max(m.std(), 1e-3)), *bounds[0]), np.clip(np.log(t0), *bounds[1]))
              for t0 in (50.0, 300.0, 1000.0)]
    best = min((minimize(nll, x0, method="L-BFGS-B", bounds=bounds) for x0 in starts), key=lambda r: r.fun)
    sig, tau = np.exp(best.x)
    return float(sig), float(tau)


def simulate_drw(t_days, sig, tau, rng):
    o = np.argsort(t_days)
    t = np.asarray(t_days, float)[o]
    m = np.empty(len(t)); m[0] = rng.normal(0, sig)
    for k in range(1, len(t)):
        a = np.exp(-(t[k] - t[k - 1]) / tau)
        m[k] = a * m[k - 1] + sig * np.sqrt(1 - a * a) * rng.normal()
    out = np.empty(len(t)); out[o] = m
    return out


def null_draws(fit_result, n_per_kind=16, rng=None, kinds=NULL_KINDS):
    """Per-source red-noise null draws of b (fixed noise parameters). Returns {kind: array (n, 5)} with
    columns bE, bN, cEE, cEN, cNN (no error inflation: see apply_err_scale)."""
    rng = rng or np.random.default_rng(0)
    nd = fit_result["_null"]
    A0, y, sig2, g, s, c = nd["A0"], nd["y"], nd["sig2"], nd["g"], nd["s"], nd["c"]
    eps, tau2 = nd["eps"], nd["tau2"]
    var = sig2 + eps ** 2
    starts = _starts(g)
    tids = nd["flux"].index.to_numpy()
    flux = nd["flux"].to_numpy()
    t_days = nd["t_yr"].to_numpy() * 365.25
    order = np.argsort(t_days)
    pos = pd.Series(np.arange(len(tids)), index=tids).reindex(g).to_numpy()
    out = {}
    n = len(tids)
    xv_true = normalised_inverse_flux(flux)[pos]
    b_hat = np.array([fit_result["bE"], fit_result["bN"]])
    C_hat = fit_result["cov_b"]

    def y_null():
        """y with the fitted signal replaced by a draw from its own error (amendment d)."""
        bs = rng.multivariate_normal(np.zeros(2), C_hat)
        db = b_hat - bs
        return y - xv_true * (s * db[0] + c * db[1])
    if "shift" in kinds:
        res = []
        for _ in range(n_per_kind):
            k = int(rng.integers(max(1, int(0.1 * n)), max(2, int(0.9 * n))))
            fs = np.empty(n); fs[order] = np.roll(flux[order], k)
            xv = normalised_inverse_flux(fs)[pos]
            res.append(_gls_b(A0, xv, s, c, y_null(), starts, var, tau2))
        out["shift"] = np.array(res)
    if "drw" in kinds:
        mag = -2.5 * np.log10(flux)
        sig, tau = fit_drw(t_days, mag)
        res = []
        for _ in range(n_per_kind):
            fs = 10 ** (-0.4 * simulate_drw(t_days, sig, tau, rng))
            xv = normalised_inverse_flux(fs)[pos]
            res.append(_gls_b(A0, xv, s, c, y_null(), starts, var, tau2))
        out["drw"] = np.array(res)
        out["_drw_params"] = (sig, tau)
    if "sim" in kinds:
        xv = xv_true
        res = []
        for _ in range(n_per_kind):
            ysim = rng.normal(0, np.sqrt(var)) + np.sqrt(tau2) * rng.normal(size=len(starts))[np.cumsum(np.r_[0, np.diff(g) != 0])]
            res.append(_gls_b(A0, xv, s, c, ysim, starts, var, tau2))
        out["sim"] = np.array(res)
    return out


# ------------------------------------------------------------------ sample-level statistics
def project(bE, bN, C, jet_pa_deg):
    """Components of b along and across a jet axis (PA east of north), with their errors."""
    t = np.deg2rad(jet_pa_deg)
    u_par, u_perp = np.array([np.sin(t), np.cos(t)]), np.array([np.cos(t), -np.sin(t)])
    b = np.array([bE, bN])
    return (b @ u_par, np.sqrt(u_par @ C @ u_par), b @ u_perp, np.sqrt(u_perp @ C @ u_perp))


def _stats_vectorised(bE, bN, cEE, cEN, cNN, jet_deg):
    """Z_V and A for arrays of sources (last axis) and any leading axes."""
    det = cEE * cNN - cEN ** 2
    w = np.sqrt((cNN * bE ** 2 - 2 * cEN * bE * bN + cEE * bN ** 2) / det)       # 2D Wald SNR
    pa = np.arctan2(bE, bN)
    t = np.deg2rad(jet_deg)
    zv = (w * np.cos(2 * (pa - t))).sum(-1) / np.sqrt(0.5 * (w ** 2).sum(-1))
    s, c = np.sin(t), np.cos(t)
    bpar, bperp = bE * s + bN * c, bE * c - bN * s
    vpar = cEE * s * s + 2 * cEN * s * c + cNN * c * c
    vperp = cEE * c * c - 2 * cEN * s * c + cNN * s * s
    return zv, (bpar ** 2 / vpar - bperp ** 2 / vperp).sum(-1)


def kill_statistics(rows):
    """rows: iterable of (bE, bN, C, jet_pa_deg) -> (Z_V, A) as defined in QUESTION.md."""
    bE, bN, C, jet = zip(*rows)
    C = np.array(C)
    zv, A = _stats_vectorised(np.array(bE), np.array(bN), C[:, 0, 0], C[:, 0, 1], C[:, 1, 1], np.array(jet))
    return float(zv), float(A)


def _pvals(obs, null):
    """One-sided p; a non-finite null value counts as exceeding the observed one (conservative)."""
    return (1 + ((null >= obs) | ~np.isfinite(null)).sum(0)) / (len(null) + 1)


def kill_test(rows, draws=None, n_perm=2000, n_perm_loo=2000, n_comb=1000, seed=0, leave_one_out=True):
    """Kill-test p-values. rows: (bE, bN, C, jet_pa_deg) per source. draws: list (one per source) of
    {kind: (K, 5) array} from null_draws, or None (permutation null only).
    leave_one_out: True (always), False (never) or "if_needed" (only when p_A < ALPHA_A, the only case in
    which the kill rule reads it; otherwise p_A_loo_max is NaN). PC2 uses "if_needed" for speed."""
    rng = np.random.default_rng(seed)
    bE, bN, C, jet = zip(*rows)
    bE, bN, jet = np.array(bE, float), np.array(bN, float), np.array(jet, float)
    C = np.array(C, float)
    cEE, cEN, cNN = C[:, 0, 0], C[:, 0, 1], C[:, 1, 1]
    n = len(jet)
    zv0, a0 = _stats_vectorised(bE, bN, cEE, cEN, cNN, jet)
    perms = rng.permuted(np.tile(np.arange(n), (n_perm, 1)), axis=1)
    zvp, ap = _stats_vectorised(bE, bN, cEE, cEN, cNN, jet[perms])
    out = {"Z_V": float(zv0), "A": float(a0), "n": n,
           "p_ZV_perm": float(_pvals(zv0, zvp)), "p_A_perm": float(_pvals(a0, ap))}
    red = None
    if draws is not None:
        kinds = [k for k in NULL_KINDS if all(k in d for d in draws)]
        red = {}
        for k in kinds:
            K = min(len(d[k]) for d in draws)
            pick = rng.integers(0, K, size=(n_comb, n))
            arr = np.stack([np.asarray(d[k])[:K] for d in draws])          # (n, K, 5)
            sel = arr[np.arange(n)[None, :], pick]                         # (n_comb, n, 5)
            red[k] = sel
            zr, ar = _stats_vectorised(sel[..., 0], sel[..., 1], sel[..., 2], sel[..., 3], sel[..., 4], jet)
            out[f"p_ZV_{k}"], out[f"p_A_{k}"] = float(_pvals(zv0, zr)), float(_pvals(a0, ar))
        out["p_ZV_red"] = max(out[f"p_ZV_{k}"] for k in kinds)
        out["p_A_red"] = max(out[f"p_A_{k}"] for k in kinds)
    out["p_ZV"] = max(out["p_ZV_perm"], out.get("p_ZV_red", 0.0))
    out["p_A"] = max(out["p_A_perm"], out.get("p_A_red", 0.0))
    if leave_one_out == "if_needed" and not out["p_A"] < ALPHA_A:
        out["p_A_loo_max"] = float("nan")
    elif leave_one_out and n > 3:
        worst = 0.0
        base = rng.permuted(np.tile(np.arange(n - 1), (n_perm_loo, 1)), axis=1)
        for k in range(n):
            m = np.arange(n) != k
            a_k = _stats_vectorised(bE[m], bN[m], cEE[m], cEN[m], cNN[m], jet[m])[1]
            p_k = float(_pvals(a_k, _stats_vectorised(bE[m], bN[m], cEE[m], cEN[m], cNN[m], jet[m][base])[1]))
            if red is not None:
                for sel in red.values():
                    s2 = sel[:, m]
                    ar = _stats_vectorised(s2[..., 0], s2[..., 1], s2[..., 2], s2[..., 3], s2[..., 4], jet[m])[1]
                    p_k = max(p_k, float(_pvals(a_k, ar)))
            worst = max(worst, p_k)
        out["p_A_loo_max"] = float(worst)
    return out


def kill_avoided(kt, alpha_zv=ALPHA_ZV, alpha_a=ALPHA_A):
    """Kill rule (amendment 2026-12-15c): survive if p(Z_V) < 0.04, or p(A) < 0.01 and it stays < 0.01
    with any single source dropped."""
    a_ok = kt["p_A"] < alpha_a and kt.get("p_A_loo_max", 0.0) < alpha_a
    return bool(kt["p_ZV"] < alpha_zv or a_ok)
