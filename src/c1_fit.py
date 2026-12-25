"""c1_fit.py: per-star fits and nulls for C1 (QUESTION.md version 2).

Along-scan model per AF CCD j of transit i (clean-epoch rule, per-transit REML noise as src/flare_fit.py):
    w_ij = 5 astrometric terms + ESA pseudo-colour term                                   (M0)
         + x_i (sin th b_E + cos th b_N)          "b": sky-fixed flux vector (a real companion or blend)
         + k x_i                                  "k": AL-locked flux term (instrument tied to the scan direction)
         + g cf_ij (nu_i - nu_used) 1e-3          "g": chromatic term; 1 if colour_factor_al calibrates it exactly
         [+ one AL offset per extra window class]  secondary model only
x_i = normalised 1/F over the transits in the fit (as version 1); nu_i = 1.76 - (1.61/pi) atan(0.531 C_i),
C_i = epoch bp_mag - rp_mag; cf_ij = -1e3 colour_factor_al (pc1_refit.ccd_table); the 1e-3 converts um^-1 to the
pseudo-colour parameter's nm^-1 (ESA prior 0.085e-3, i.e. 0.085 um^-1). Transits without finite C are dropped from
models with "g" only.
Nulls (fixed fitted noise): "perm" permutes (x_i, C_i) jointly among transits; "sim" replaces w by simulated noise.
"""
import numpy as np
import pandas as pd

import epoch_flags
import pc1_refit
from flare_fit import CLIP, COLOUR_COL, _block_gls, _fit_noise, _starts, normalised_inverse_flux

MIN_WIN_TRANSITS = 3


class FitError(ValueError):
    """Too few observations, or a group / offset column left without observations (review 004): skip the star or
    group and count it; never fit a singular system."""


def nu_from_colour(c):
    return 1.76 - (1.61 / np.pi) * np.arctan(0.531 * np.asarray(c, float))


def prepare(tr, ph, clean_colour=True, extra_colour_bits=0, exclude_gated=False):
    """Epoch astrometry (rows per transit) + photometry (indexed by transit_id) -> CCD table restricted to clean
    astrometry with clean flux, with transit colour, window class and nu_used. clean_colour=False reproduces the pilot
    (no BP/RP flag cut on the colour)."""
    d = pc1_refit.ccd_table(tr)
    ok_t = np.unique(d.loc[d["transit_ok"], "transit_id"])
    flux = epoch_flags.clean_flux(ph, ok_transits=ok_t)
    keep = (d["used"] & d["ccd_ok"] & d["transit_ok"] & np.isfinite(d["w"]) & np.isfinite(d["sigma"])
            & np.isfinite(d["cf"]) & d["transit_id"].isin(flux.index))
    d = d[keep].sort_values(["transit_id", "ccd"]).reset_index(drop=True)
    t = tr.set_index("transit_id")
    d["g_class"] = t["g_class"].reindex(d["transit_id"]).to_numpy()
    colour = pd.to_numeric(ph["bp_mag"], errors="coerce") - pd.to_numeric(ph["rp_mag"], errors="coerce")
    if clean_colour:
        colour = colour.where(epoch_flags.colour_ok(ph, extra_colour_bits))   # review 003 finding 1 (BP/RP flags)
    d["C"] = colour.reindex(d["transit_id"]).to_numpy()
    d["t_obs"] = pd.to_numeric(ph["g_obs_time"], errors="coerce").reindex(d["transit_id"]).to_numpy()
    # review 003 r3: field of view (1 preceding, 2 following; transit_id bits as in the DR3 datamodel) and the AF gate
    d["fov"] = 1 + ((d["transit_id"].to_numpy().astype(np.int64) >> 15) & 3)
    if not d["fov"].isin([1, 2]).all():                 # review 004: the decoding must give only 1 or 2
        raise ValueError(f"FoV decoding gave {sorted(d['fov'].unique())}")
    gates = {tid: pc1_refit.parse_array(g) for tid, g in zip(tr["transit_id"], tr["gates"])}
    d["gate"] = [gates[t][c] if c < len(gates[t]) else np.nan for t, c in zip(d["transit_id"], d["ccd"])]
    if exclude_gated:
        d = d[d["gate"].fillna(0) == 0].reset_index(drop=True)
    if len(d) == 0:                     # review 004 r3: e.g. every AF observation gated
        raise FitError("no observations left after the cuts")
    nu = pd.to_numeric(tr["nu_eff_used_in_astrometry"], errors="coerce").dropna()
    if len(nu) == 0:                    # review 004 r3: no 5-parameter (colour-calibrated) solution
        raise FitError("nu_eff_used_in_astrometry missing")
    nu_used = float(nu.iloc[0])
    eps_agis = float(tr["agis_source_excess_noise"].iloc[0])
    return d, flux, nu_used, eps_agis


def _extras(terms, xv, Cv, d, nu_used, win_cols, g_groups=None, g_vals=(), k_split=False):
    s = np.sin(np.deg2rad(d["theta_deg"].to_numpy()))
    c = np.cos(np.deg2rad(d["theta_deg"].to_numpy()))
    cols, names = [], []
    if "b" in terms:
        cols += [xv * s, xv * c]; names += ["bE", "bN"]
    if "k" in terms:
        if g_groups is None or not k_split:
            cols += [xv]; names += ["k"]
        else:                                   # one k per value of g_groups too (review 003 round 2)
            for v in g_vals:
                cols += [xv * (d[g_groups].to_numpy() == v)]; names += [f"k@{v}"]
    if "g" in terms:
        gcol = d["cf"].to_numpy() * (nu_from_colour(Cv) - nu_used) * 1e-3
        if g_groups is None:
            cols += [gcol]; names += ["g"]
        else:                                   # one g per value of column g_groups (e.g. g_class, era)
            for v in g_vals:
                cols += [gcol * (d[g_groups].to_numpy() == v)]; names += [f"g@{v}"]
    for wc in win_cols:
        cols += [(d["g_class"].to_numpy() == wc).astype(float)]; names += [f"win{wc}"]
    return cols, names


def fit_model(d, flux, nu_used, eps_agis, terms, window=False, clip=CLIP, max_iter=8, colour_col="C", g_groups=None,
              k_split=False, extra_cols=(), pc_split=False):
    """One model on one star. Returns dict with estimates, covariance of the extra terms, noise and what the nulls need.
    colour_col: column of d holding the transit colour used by "g" ("C" = epoch BP-RP; "C_model" = model colour of
    src/c1_colour.py). g_groups: column of d; if given, "g" is fitted separately for each of its values that has
    >= MIN_WIN_TRANSITS transits (names "g@<value>"; transits with other values are dropped). k_split: with g_groups,
    fit k separately for the same groups too (names "k@<value>"). extra_cols: names of columns of d added as further
    regressors (names "x:<col>"; review 004 tests). pc_split: the ESA pseudo-colour column split into one column per
    field of view (d["fov"]; the second column has no prior). Raises FitError when the fit would be degenerate."""
    if "g" in terms:
        d = d[np.isfinite(d[colour_col])].reset_index(drop=True)
    g_vals, win_cols = (), []
    for _ in range(5):                  # review 003 r3: group cut and window-class cut repeated until both hold
        n0 = len(d)
        if g_groups is not None:
            n_g = d.groupby(g_groups)["transit_id"].nunique()
            g_vals = tuple(sorted(n_g.index[n_g >= MIN_WIN_TRANSITS]))
            d = d[d[g_groups].isin(g_vals)].reset_index(drop=True)
        if window:
            win_cols = []               # review 004: no stale offset columns from an earlier pass
            n_tr = d.groupby("g_class")["transit_id"].nunique()
            ok = n_tr[n_tr >= MIN_WIN_TRANSITS]
            if len(ok) == 0:            # review 004 r2: never fit across window classes without offsets
                raise FitError("no window class with >= 3 transits")
            d = d[d["g_class"].isin(ok.index)].reset_index(drop=True)   # minor classes (< 3 transits) dropped
            win_cols = sorted(ok.index[ok.index != ok.idxmax()])        # most common class is the reference
        if len(d) == n0:
            break
    if d["transit_id"].nunique() < 2 * MIN_WIN_TRANSITS:
        raise FitError(f"only {d['transit_id'].nunique()} transits left")
    A0 = pc1_refit.design(d)
    if pc_split:
        c5 = A0[:, 5].copy()
        A0[:, 5] = c5 * (d["fov"].to_numpy() == 1)
        A0 = np.column_stack([A0, c5 * (d["fov"].to_numpy() == 2)])
    y_all, sig2_all, g_all = d["w"].to_numpy(), d["sigma"].to_numpy() ** 2, d["transit_id"].to_numpy()

    def build(keep):
        tids = np.unique(g_all[keep])
        x = pd.Series(normalised_inverse_flux(flux.loc[tids]), index=tids)
        xv = x.reindex(g_all).fillna(0.0).to_numpy()
        cols, names = _extras(terms, xv, d[colour_col].to_numpy(), d, nu_used, win_cols, g_groups, g_vals, k_split)
        for c in extra_cols:
            cols.append(d[c].to_numpy(float)); names.append(f"x:{c}")
        return np.column_stack([A0] + cols) if cols else A0, names, xv

    def guard(A, keep, names, g):
        # review 004 r2: checked before every noise fit / GLS (first pass and after each clipping), so a degenerate
        # system raises FitError instead of LinAlgError
        if len(np.unique(g)) < 2 * MIN_WIN_TRANSITS:
            raise FitError(f"only {len(np.unique(g))} transits left")
        if keep.sum() <= A.shape[1] + 2:
            raise FitError(f"{int(keep.sum())} observations for {A.shape[1]} parameters")
        if "k" in terms and np.ptp(flux.loc[np.unique(g)].to_numpy(float)) == 0:
            raise FitError("no flux range")
        empty = [n for n, col in zip(names, A[:, A0.shape[1]:].T) if not np.any(col != 0)]
        if empty:
            raise FitError(f"no observations left for {empty}")
        # review 004 r2 smoke test: collinear columns (few transits); the prior-constrained ESA pseudo-colour column
        # (flare_fit.COLOUR_COL) is left out of the test, as its prior keeps the system solvable
        Ar = np.delete(A, COLOUR_COL, axis=1)
        nrm = np.linalg.norm(Ar, axis=0)
        if not np.all(nrm > 0) or np.linalg.matrix_rank(Ar / nrm) < Ar.shape[1]:
            raise FitError(f"design matrix rank-deficient ({A.shape[1]} columns)")

    def solve(A, y, starts, sig2):
        try:
            eps, tau2 = _fit_noise(A, y, starts, sig2, "free", eps_agis)
            return (eps, tau2) + tuple(_block_gls(A, y, starts, sig2 + eps ** 2, tau2))
        except np.linalg.LinAlgError as e:          # safety net: never let a singular system through
            raise FitError(f"singular system: {e}") from None

    keep = np.ones(len(d), bool)
    for _ in range(max_iter):
        A_all, names, xv = build(keep)
        A, y, sig2, g = A_all[keep], y_all[keep], sig2_all[keep], g_all[keep]
        guard(A, keep, names, g)
        starts = _starts(g)
        eps, tau2, p, cov, _, chi2 = solve(A, y, starts, sig2)
        new_keep = np.abs(y_all - A_all @ p) / np.sqrt(sig2_all + eps ** 2 + tau2) < clip
        if (new_keep == keep).all():
            break
        keep = new_keep
    A_all, names, xv = build(keep)
    A, y, sig2, g = A_all[keep], y_all[keep], sig2_all[keep], g_all[keep]
    guard(A, keep, names, g)            # review 004 guards, again for the final keep
    starts = _starts(g)
    eps, tau2, p, cov, _, chi2 = solve(A, y, starts, sig2)
    k0 = A0.shape[1]
    out = {"names": names, "est": p[k0:], "cov": cov[k0:, k0:], "eps": float(eps), "tau": float(np.sqrt(tau2)),
           "rchi2": float(chi2 / (keep.sum() - A.shape[1])), "n_obs": int(keep.sum()),
           "n_transits": int(len(starts)), "n_clipped": int((~keep).sum()), "win_cols": win_cols, "g_vals": g_vals}
    out["_null"] = {"d": d[keep].reset_index(drop=True), "A0": A0[keep], "y": y, "var": sig2 + eps ** 2,
                    "tau2": tau2, "starts": starts, "g": g, "flux": flux, "nu_used": nu_used, "terms": terms,
                    "win_cols": win_cols, "colour_col": colour_col, "g_groups": g_groups, "g_vals": g_vals,
                    "k_split": k_split, "extra_cols": tuple(extra_cols), "pc_split": pc_split}
    return out


def wald(est, cov, names, which):
    idx = [names.index(n) for n in which]
    e, C = est[idx], cov[np.ix_(idx, idx)]
    return float(e @ np.linalg.solve(C, e))


def null_walds(fit, which_sets, n_draws=200, rng=None):
    """Wald statistics of each term set in `which_sets` (e.g. [["bE","bN"], ["k"], ["g"]]) under the perm and sim
    nulls, refitting the fit's own model with its noise fixed. Returns {kind: array (n_draws, n_sets)}."""
    rng = rng or np.random.default_rng(0)
    nd = fit["_null"]
    if nd.get("extra_cols") or nd.get("pc_split"):
        raise NotImplementedError("null_walds does not support extra_cols / pc_split")
    d, A0, y, var, tau2, starts, g = nd["d"], nd["A0"], nd["y"], nd["var"], nd["tau2"], nd["starts"], nd["g"]
    tids = np.unique(g)
    pos = pd.Series(np.arange(len(tids)), index=tids).reindex(g).to_numpy()
    x_t = normalised_inverse_flux(nd["flux"].loc[tids])
    C_t = pd.Series(d[nd.get("colour_col", "C")].to_numpy(), index=g).groupby(level=0).first().reindex(tids).to_numpy()
    seg = np.cumsum(np.r_[0, np.diff(g) != 0])

    def stats(xv, Cv, yy):
        cols, names = _extras(nd["terms"], xv, Cv, d, nd["nu_used"], nd["win_cols"], nd.get("g_groups"),
                              nd.get("g_vals", ()), nd.get("k_split", False))
        p, cov, _, _ = _block_gls(np.column_stack([A0] + cols), yy, starts, var, tau2)
        k0 = A0.shape[1]
        return [wald(p[k0:], cov[k0:, k0:], names, w) for w in which_sets]
    out = {"perm": [], "sim": []}
    for _ in range(n_draws):
        perm = rng.permutation(len(tids))
        out["perm"].append(stats(x_t[perm][pos], C_t[perm][pos], y))
        ysim = rng.normal(0, np.sqrt(var)) + np.sqrt(tau2) * rng.normal(size=len(starts))[seg]
        out["sim"].append(stats(x_t[pos], C_t[pos], ysim))
    return {k: np.array(v) for k, v in out.items()}


def pval(obs, null):
    return float((1 + (null >= obs).sum()) / (len(null) + 1))
