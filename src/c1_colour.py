"""c1_colour.py: a per-transit colour less noisy than epoch BP-RP, for the C1 chromatic term g (STATE 2026-12-16
next step 1b).

Why: in the pilot, g falls from 0.56 (G 13.5-15.5) to 0.11 (G 16.5-18.5). Noise in the epoch colour C_i =
bp_mag - rp_mag is noise in the regressor of g (errors in variables), which pulls g towards 0, more so for faint stars.
Fix (regression calibration): replace C_i by an estimate of E[C | phase], a Fourier series in pulsation phase fitted
to the star's own epoch colours. Colour structure the series misses is Berkson-type error and does not bias g;
noise in C_i that the series fits back in does, so the order is kept low (ORDER = 3, my pick; 2 and 5 are checked).

Alternative ("G2", added after the order-3 refit left the faint band order-dependent): E[C | G] as a quadratic in the
transit's own G magnitude (G is measured far more precisely than BP-RP), fitted the same way (fit_vs_g / add_g_colour);
needs no period and follows cycle-to-cycle (Blazhko) changes that track brightness.

phase = frac((t - T_REF) / P), t = g_obs_time of the transit (days), P = vari_rrlyrae pf (RRab) or p1_o (RRc).
sigma_C from the epoch flux errors: 1.0857 sqrt((e_BP/F_BP)^2 + (e_RP/F_RP)^2).
Fit: weighted least squares with weight 1/(sigma_C^2 + s^2), s an extra scatter (model misfit + any unmodelled
noise) fitted so that chi2/dof = 1; iterative 4-sigma clipping from a robust (MAD) start; colours with the BP/RP cosmic
flag dropped (review 003 finding 1; epoch_flags.colour_ok).
"""
import numpy as np
import pandas as pd

import epoch_flags
from c1_fit import FitError

ORDER = 3
CLIP = 4.0
T_REF = 0.0
MAG = 2.5 / np.log(10)


def epoch_colour(ph, clean=True, extra_bits=0):
    """Epoch BP-RP and its error from the photometry table (indexed by transit_id). clean: drop colours with the BP/RP
    cosmic flag (epoch_flags.colour_ok; review 003 finding 1); extra_bits: further BP/RP flag bits to drop."""
    num = lambda c: pd.to_numeric(ph[c], errors="coerce")
    C = num("bp_mag") - num("rp_mag")
    if clean:
        C = C.where(epoch_flags.colour_ok(ph, extra_bits))
    sC = MAG * np.sqrt((num("bp_flux_error") / num("bp_flux")) ** 2 + (num("rp_flux_error") / num("rp_flux")) ** 2)
    t = num("g_obs_time")
    return pd.DataFrame({"t": t, "C": C, "sC": sC})


def design(phase, order):
    cols = [np.ones_like(phase)]
    for k in range(1, order + 1):
        cols += [np.cos(2 * np.pi * k * phase), np.sin(2 * np.pi * k * phase)]
    return np.column_stack(cols)


def _extra_scatter(r, s2, ndof):
    """s >= 0 such that sum r^2 / (s2 + s^2) = ndof (0 if already below)."""
    f = lambda e2: (r * r / (s2 + e2)).sum() - ndof
    if f(0.0) <= 0:
        return 0.0
    lo, hi = 0.0, max(1.0, (r * r).max())
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if f(mid) > 0 else (lo, mid)
    return float(np.sqrt(0.5 * (lo + hi)))


def fit_curve(t, C, sC, period, order=ORDER, clip=CLIP, max_iter=10):
    """Fourier fit of colour vs phase. Returns dict: coef, extra scatter s, rms, n used, n clipped, chi2/dof (with s=0)."""
    t, C, sC = (np.asarray(v, float) for v in (t, C, sC))
    ph = np.mod((t - T_REF) / period, 1.0)
    A = design(ph, order)
    ok = np.isfinite(t) & np.isfinite(C) & np.isfinite(sC) & (sC > 0)
    coef, s, keep = _wls(A, C, sC, clip=clip, max_iter=max_iter)
    r = C - A @ coef
    return {"coef": coef, "order": order, "period": period, "s": s, "n": int(keep.sum()),
            "n_clipped": int((ok & ~keep).sum()), "rms": float(np.std(r[keep])),
            "chi2dof_noise_only": float((r[keep] ** 2 / sC[keep] ** 2).sum() / (keep.sum() - A.shape[1])),
            "median_sC": float(np.median(sC[keep]))}


def predict(fit, t):
    ph = np.mod((np.asarray(t, float) - T_REF) / fit["period"], 1.0)
    return design(ph, fit["order"]) @ fit["coef"]


def add_model_colour(d, ph, period, order=ORDER, col="C_model", transits=None):
    """Add column `col` to the CCD table d (c1_fit.prepare, which sets d['t_obs']) with the model colour at each
    transit. The curve is fitted to the epoch colours of the transits in `transits` (default: all rows of ph; c1 code
    passes the clean-flux transits of c1_fit.prepare). Returns (d, fit)."""
    ec = epoch_colour(ph if transits is None else ph.loc[ph.index.intersection(transits)])
    fit = fit_curve(ec.t, ec.C, ec.sC, period, order=order)
    d = d.copy()
    d[col] = predict(fit, d["t_obs"].to_numpy())
    return d, fit


def _robust_start(A, C, sC, ok, clip=CLIP):
    """Robust first pass (review 003 finding 1): unweighted LSQ, scale from the MAD of the residuals, clip at clip x
    scale, refit; the extra scatter starts at sqrt(max(0, scale^2 - median sC^2)). Returns (keep, s0)."""
    keep = ok.copy()
    for _ in range(3):
        coef = np.linalg.lstsq(A[keep], C[keep], rcond=None)[0]
        r = C - A @ coef
        scale = 1.4826 * np.median(np.abs(r[keep] - np.median(r[keep])))
        keep = ok & (np.abs(r) < clip * max(scale, 1e-6))
    s0 = float(np.sqrt(max(0.0, scale ** 2 - np.median(sC[keep]) ** 2)))
    return keep, s0


def _wls(A, C, sC, clip=CLIP, max_iter=10):
    """Weighted LSQ with fitted extra scatter s and iterative clip-sigma clipping, from a robust start."""
    ok = np.isfinite(C) & np.isfinite(sC) & (sC > 0) & np.isfinite(A).all(axis=1)
    if ok.sum() < A.shape[1] + 1:       # review 005 r2: never fit (or crash on) fewer colours than coefficients + 1
        raise FitError(f"{int(ok.sum())} usable colours for {A.shape[1]} coefficients")
    keep, s = _robust_start(A, C, sC, ok, clip)
    if keep.sum() < A.shape[1] + 1:
        raise FitError(f"{int(keep.sum())} colours left after the robust start for {A.shape[1]} coefficients")
    for _ in range(max_iter):
        w = 1.0 / (sC[keep] ** 2 + s * s)
        coef = np.linalg.lstsq(A[keep] * np.sqrt(w)[:, None], C[keep] * np.sqrt(w), rcond=None)[0]
        r = C - A @ coef
        s = _extra_scatter(r[keep], sC[keep] ** 2, keep.sum() - A.shape[1])
        new = ok & (np.abs(r) < clip * np.sqrt(sC ** 2 + s * s))
        if (new == keep).all():
            break
        if new.sum() < A.shape[1] + 1:
            raise FitError(f"{int(new.sum())} colours left after clipping for {A.shape[1]} coefficients")
        keep = new
    return coef, s, keep


def g_design(G, G0, deg=2):
    return np.column_stack([(np.asarray(G, float) - G0) ** k for k in range(deg + 1)])


def fit_vs_g(G, C, sC, deg=2):
    """Colour as a polynomial in the epoch G magnitude. Returns dict: coef, G0, deg, s, n, G range."""
    G, C, sC = (np.asarray(v, float) for v in (G, C, sC))
    G0 = float(np.nanmean(G[np.isfinite(C)]))
    coef, s, keep = _wls(g_design(G, G0, deg), C, sC)
    return {"coef": coef, "G0": G0, "deg": deg, "s": s, "n": int(keep.sum()),
            "G_min": float(G[keep].min()), "G_max": float(G[keep].max())}


def predict_vs_g(fit, G):
    return g_design(G, fit["G0"], fit["deg"]) @ fit["coef"]


def add_g_colour(d, ph, deg=2, col="C_G", transits=None, extra_bits=0):
    """Add column `col` (colour from the quadratic colour-G relation at each transit's G) to the CCD table d.
    Fitted to the epoch colours of `transits` (as add_model_colour). Returns (d, fit)."""
    p = ph if transits is None else ph.loc[ph.index.intersection(transits)]
    ec = epoch_colour(p, extra_bits=extra_bits)
    G = pd.to_numeric(p["g_mag"], errors="coerce")
    fit = fit_vs_g(G.to_numpy(), ec.C.to_numpy(), ec.sC.to_numpy(), deg=deg)
    d = d.copy()
    d[col] = predict_vs_g(fit, pd.to_numeric(ph["g_mag"], errors="coerce").reindex(d["transit_id"]).to_numpy())
    return d, fit
