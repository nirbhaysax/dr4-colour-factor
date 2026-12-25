"""pc3_plavin.py: Positive Control 3 (QUESTION.md v1.1, G2), qualitative.

Plavin 2026 (doi:10.3847/2041-8213/ae84d1) Fig. 8 predicts, for J1058+0133 and J1824+5651, that the
optical centroid moves along the parsec-scale jet with 1/flux: fading -> downstream (his Eq. 3,
x = x_var + S^-1 F_const). In our parametrisation (src/flare_fit.py) that is b pointing DOWNSTREAM
(along +jet PA). His text says per-epoch excursions are "often on the order of ~1 mas" (not a
per-source prediction).
Windows: DR3 (2014-07-25 to 2017-05-28), full DR4, and post-DR3 (after 2017-05-28; out of sample
with respect to the DR3 data Plavin used; added after review 002 finding 10).
Per transit along-jet offsets (transits scanned within 60 deg of the jet axis):
    s_i = (r_i + A_b,i . b) / cos(theta_i - PA_jet)
r_i = transit-mean AL residual of the full fit, A_b,i . b = the fitted flux-term AL shift.
Flux: epoch_photometry g_flux joined on transit_id, cleaned with epoch_flags.clean_flux (clean-epoch
rule, amendment 2026-12-15c).
"""
import numpy as np
import pandas as pd

import epoch_flags
import flare_fit
import pc1_refit

TCB0 = 2010.0
DR3_WINDOW_JYEAR = (2014.5648, 2017.4041)   # 2014-07-25 .. 2017-05-28 (Gaia DR3 data span)
WINDOWS = {"DR3": DR3_WINDOW_JYEAR, "DR4": None, "postDR3": (DR3_WINDOW_JYEAR[1], 2100.0)}


def load_source(astro_csv, phot_csv):
    tr = pc1_refit.load_epoch(astro_csv)
    ph = pd.read_csv(phot_csv, dtype={"transit_id": "int64"}).set_index("transit_id")
    d = pc1_refit.ccd_table(tr)
    d["jyear"] = TCB0 + d["t_ns"] / pc1_refit.NS_PER_JYEAR
    eps = float(tr["agis_source_excess_noise"].iloc[0])
    return tr, ph, d, eps


def analyse(d, eps, ph, jet_pa, window=None, noise="free"):
    if window is not None:
        tmid = d.groupby("transit_id")["jyear"].mean()
        d = d[d["transit_id"].isin(tmid[(tmid >= window[0]) & (tmid <= window[1])].index)]
    flux = epoch_flags.clean_flux(ph, ok_transits=d.loc[d["transit_ok"], "transit_id"].unique())
    r = flare_fit.fit(d, eps, flux, noise=noise)
    x = r["x_by_transit"]
    bpar, spar, bperp, sperp = flare_fit.project(r["bE"], r["bN"], r["cov_b"], jet_pa)
    dd = d[d["used"] & d["ccd_ok"] & d["transit_ok"] & d["transit_id"].isin(x.index)
           & np.isfinite(d["w"]) & np.isfinite(d["cf"])].copy()
    A = flare_fit.design(dd)
    s, c = np.sin(np.deg2rad(dd["theta_deg"])), np.cos(np.deg2rad(dd["theta_deg"]))
    p = r["params"]
    model_b = x.reindex(dd["transit_id"]).to_numpy() * (s * p[6] + c * p[7])
    dd["res"] = dd["w"] - A @ p[:6] - model_b
    dd["wt"] = 1 / (dd["sigma"] ** 2 + r["eps"] ** 2)
    dd["shift"] = model_b
    dd["wres"] = dd["res"] * dd["wt"]
    g = dd.groupby("transit_id")
    wsum = g["wt"].sum()
    per = pd.DataFrame({"jyear": g["jyear"].mean(), "theta": g["theta_deg"].mean(),
                        "res": g["wres"].sum() / wsum, "shift": g["shift"].mean(),
                        "err": np.sqrt(1 / wsum + r["tau"] ** 2)})
    per["x"] = x.reindex(per.index)
    per["flux"] = flux.reindex(per.index)
    per["k"] = np.cos(np.deg2rad(per["theta"] - jet_pa))
    per = per[np.abs(per["k"]) > 0.5].copy()
    per["s_along"] = (per["res"] + per["shift"]) / per["k"]
    per["s_err"] = per["err"] / np.abs(per["k"])
    fl = flux.reindex(x.index)
    C = r["cov_b"]
    summary = {"n_transits": r["n_transits"], "b_par": bpar, "b_par_err": spar, "b_perp": bperp,
               "b_perp_err": sperp, "bE": r["bE"], "bN": r["bN"], "cEE": C[0, 0], "cEN": C[0, 1],
               "cNN": C[1, 1], "chi2": r["chi2"], "n_obs": r["n_obs"], "n_par": r["n_par"], "b_amp": r["b_amp"],
               "b_pa": r["b_pa_deg"], "wald": r["b_wald"],
               "dpa_to_downstream": float(((r["b_pa_deg"] - jet_pa + 180) % 360) - 180),
               "rchi2": r["rchi2"], "eps": r["eps"], "tau": r["tau"], "n_along_jet_transits": int(len(per)),
               "flux_ratio_q95_q5": float(np.percentile(fl, 95) / np.percentile(fl, 5))}
    return summary, per.reset_index()
