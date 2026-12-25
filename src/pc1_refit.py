"""pc1_refit.py: epoch-astrometry readers, the design matrix, ESA's reference fit and the
catalogue offsets used by Positive Control 1 (QUESTION.md v1.1, G2). The fitting itself and
the PC1 driver live in src/flare_fit.py and src/run_controls.py (since review 002).
Original description:

Refit the DR4 astrometry of the PC1 quasars from their epoch astrometry and compare with
the DR4 catalogue, in two ways:
  A. ESA's reference code (gaiasupdate, DR4-like 6p constrained-colour fit, AGIS excess
     noise, AGIS outlier downweighting).
  B. Our own estimator, the one the kill test will build on: AF CCDs used by AGIS in AL,
     6 parameters (5 astrometric + colour, same Gaussian prior on the colour term as ESA),
     generalised least squares with a block covariance per transit:
         C_transit = diag(sigma_i^2 + eps^2) + tau^2 * J
     sigma_i = centroid_pos_error_al, eps = agis_source_excess_noise (as AGIS), tau^2 a
     per-transit shared variance fitted by maximum likelihood (tau = 0 allowed); iterative
     5-sigma CCD rejection.
Tolerances (frozen in QUESTION.md): median |catalogue - refit| < 0.05 mas (position) and
< 0.01 mas/yr (proper motion). B must also give reduced chi^2 ~ 1.

Inputs: data/raw/pc1_sample.csv, data/raw/pc1_epoch_astrometry.csv (src/fetch_pc1_quasars.py).
Outputs: data/derived/pc1_refit.csv (one row per source), numbers returned by summarise().
"""
import logging

import numpy as np
import pandas as pd

MAS_PER_RAD = 180 / np.pi * 3.6e6
NS_PER_JYEAR = 365.25 * 86400e9
REF_EPOCH = 2017.5          # DR4 (gaia_source.ref_epoch; gaiasupdate constants)
TCB_ZERO_JYEAR = 2010.0     # obs_time_tcb is ns since 2010-01-01T00:00:00 TCB (= J2010.0)
COLOUR_PRIOR_SIGMA = 0.085e-3  # gaiasupdate's prior on the pseudocolour (design units)
# gaiasupdate multiplies the archive's colour_factor_al by -1e3 before fitting
# (gaiasupdate 1.1.2, epoch_astrometry.py: `ea_df.loc[:, 'colourFactorAl'] *= -1e3`).
# Missed until review 002 (finding 2): without it our fit was effectively 5-parameter.
COLOUR_FACTOR_SCALE = -1e3
CLIP = 5.0

ARRAY_COLS = ["obs_time_tcb", "scan_pos_angle", "colour_factor_al", "centroid_pos_al",
              "centroid_pos_error_al", "used_by_agis_al", "ccd_proc_flags", "gates"]


# ---------------------------------------------------------------- reading
def parse_array(s, kind=float):
    """'(1.0, 2.0, null)' -> np.array; booleans 'true'/'false'; missing -> nan / False."""
    if not isinstance(s, str):
        return np.array([])
    items = [x.strip() for x in s.strip("()[] ").split(",")]
    if kind is bool:
        return np.array([x.lower() == "true" for x in items])
    out = []
    for x in items:
        try:
            out.append(float(x))
        except ValueError:
            out.append(np.nan)
    return np.array(out)


def load_epoch(path):
    """Read the DataLink CSV (one row per transit) keeping array columns as strings."""
    return pd.read_csv(path, dtype={"source_id": "int64", "transit_id": "int64"})


def ccd_table(tr):
    """Explode one source's transits into AF-CCD rows (SM, index 0, dropped). Adds the clean-epoch
    flags of src/epoch_flags.py: ccd_ok (per CCD) and transit_ok (per transit)."""
    from epoch_flags import ccd_ok as _ccd_ok, transit_ok as _transit_ok, parse_int_array
    t_ok = _transit_ok(tr["transit_proc_flags"], tr["obs_time_bary_corr"], tr["multipeak"], tr["blended"])
    rows = []
    for (_, r), tok in zip(tr.iterrows(), t_ok):
        t_ns = parse_array(r["obs_time_tcb"])
        theta = parse_array(r["scan_pos_angle"])
        cf = parse_array(r["colour_factor_al"])
        w = parse_array(r["centroid_pos_al"])
        sw = parse_array(r["centroid_pos_error_al"])
        used = parse_array(r["used_by_agis_al"], bool)
        cflag = parse_int_array(r["ccd_proc_flags"])
        for k in range(1, len(t_ns)):          # 1..9 = AF1..AF9
            rows.append((r["transit_id"], k, t_ns[k], r["obs_time_bary_corr"], theta[k],
                         r["parallax_factor_al"], COLOUR_FACTOR_SCALE * cf[k] if k < len(cf) else np.nan,
                         w[k], sw[k], bool(used[k]) if k < len(used) else False,
                         bool(_ccd_ok(cflag[k])) if k < len(cflag) else False, bool(tok)))
    d = pd.DataFrame(rows, columns=["transit_id", "ccd", "t_ns", "bary_ns", "theta_deg", "pal",
                                    "cf", "w", "sigma", "used", "ccd_ok", "transit_ok"])
    d["t_yr"] = TCB_ZERO_JYEAR + (d["t_ns"] + d["bary_ns"]) / NS_PER_JYEAR - REF_EPOCH
    return d


def design(d):
    s, c = np.sin(np.deg2rad(d["theta_deg"])), np.cos(np.deg2rad(d["theta_deg"]))
    t = d["t_yr"].to_numpy()
    return np.column_stack([s, c, d["pal"], t * s, t * c, d["cf"]])


# ---------------------------------------------------------------- estimator A (ESA)
def fit_A(tr, source_id):
    from gaiasupdate.epoch_astrometry import GaiaEpochAstrometryArchive
    logging.getLogger().setLevel(logging.WARNING)
    res = GaiaEpochAstrometryArchive.supdate(tr.copy(), source_id)
    p, e = res["parameters"], res["parameters_formal_uncertainty"]
    return {"A_dra": p[0], "A_ddec": p[1], "A_plx": p[2], "A_pmra": p[3], "A_pmdec": p[4],
            "A_colour": p[5], "A_err_dra": e[0], "A_err_ddec": e[1], "A_err_plx": e[2],
            "A_err_pmra": e[3], "A_err_pmdec": e[4], "A_n_obs": res["n_measurements"],
            "A_n_outliers": res["n_outliers"]}


# ---------------------------------------------------------------- catalogue in the local plane
def catalogue_offsets(ra, dec, ra0, dec0):
    """Gnomonic offsets (mas) of the catalogue position from the reference point (ra0, dec0)."""
    a, d, a0, d0 = map(np.deg2rad, (ra, dec, ra0, dec0))
    cosc = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(a - a0)
    xi = np.cos(d) * np.sin(a - a0) / cosc
    eta = (np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(a - a0)) / cosc
    return xi * MAS_PER_RAD, eta * MAS_PER_RAD
