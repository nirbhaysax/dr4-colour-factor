"""c1_corrected.py: pilot g and k corrected for the attenuation and leakage measured by injection (review 003 rounds 1, 2).

g_corr = g_raw / ratio, ratio = mean stacked recovered g / injected g (g_true = 1) of src/c1_injection.py in REF_SCEN
(truth = order-3 colour curve, colour noise resampled from each star's own residuals). Errors:
  infl_g = max(sqrt(chi2/dof of the raw g stack), centred pull SD of g in the injection (that band), 1);
  err = sqrt((err_raw / ratio x infl_g)^2 + (g_raw x mc_se(ratio) / ratio^2)^2), mc_se = SD over draws / sqrt(N_DRAWS).
Range over the five g_true = 1 scenarios (incl. TG: truth = colour-vs-G relation): g_raw / max(ratio) .. / min(ratio).
k: injection with g_true = 1 and no k gives the chromatic leakage k_leak; k_corr = k_raw - g_corr x k_leak.
  [round 2] infl_k = max(sqrt(chi2/dof of the raw k stack), centred pull SD of k in the injection, 1);
  k_err = sqrt((k_err_raw x infl_k)^2 + (g_corr x mc_se(k_leak))^2).
Estimators: epoch, m3, m2, G2 (M_all) and [round 2] G2win (M_win, the draft rule's primary model).
Era [round 3, replaces the round-2 dg/dk below]: dg from per-star DE-ATTENUATED differences
  dg_i = g_DR3,i / r_DR3 - g_post,i / r_post (r per era and the star's G band, from the injection), var_i =
  se_DR3^2 / r_DR3^2 + se_post^2 / r_post^2 - 2 cov / (r_DR3 r_post); inverse-variance stack; error x max(sqrt(chi2/dof),
  centred pull SD of the raw per-star difference in the injection, 1), plus the MC error of the ratios
  (g_DR3 mc_DR3 / r_DR3^2 and g_post mc_post / r_post^2, stacked raw era values). dk: stacked per-star k_DR3 - k_post
  with covariance (c1_pc_G2eraW_kdiff) minus g_corr(G2win) x the injection's stacked dk at g_true = 1 (leakage), error
  x max(sqrt(chi2/dof), centred pull SD of dk in the injection, 1) combined with g_corr x MC SE of that leakage.
Era [round 2]: M_win with g and k per era (pilot "G2eraW", injection "G2era"): per era, g and k corrected as above
  with that era's injection ratio, leakage and pull SDs. Era difference of g: inverse-variance stack of per-star
  differences g_DR3 - g_post with var = se_DR3^2 + se_post^2 - 2 cov (c1_pc_G2eraW_gdiff), inflated by
  max(sqrt(chi2/dof), centred pull SD of the per-star difference in the injection, 1); the injection's mean stacked
  difference at no true difference (bias, g_true = 1 in both eras) times g_corr(G2win, all) is subtracted.
  Same for k (no injection term: the injection has no true k, leakage enters through g_corr x k_leak per era).
PHASE_OK subset [round 2]: G2 g corrected with the injection ratio of the same stars.
Also the headline 1/g and g rescaled by DR4's local nu slope ratio, for G2 and G2win.
Inputs: results/c1_pilot_colour.json, results/c1_injection.json. Output: results/c1_corrected.json.
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
REF_SCEN = "T3_resamp_g1"
SCENS = ("T3_gauss_g1", "T3_resamp_g1", "T6_gauss_g1", "T6_resamp_g1", "TG_resamp_g1")
EST = {"epoch": "epoch", "m3": "model", "m2": "model2", "G2": "G2", "G2win": "G2win"}   # pilot name -> injection name
BANDS = ("all", "13.5-15.5", "15.5-16.5", "16.5-18.5")
ERAS = ("DR3", "post")


def _correct(s, k, g, err, c2, kr, kre, kc2, inj, key, scen_keys):
    r, r_mc, pull = inj[key + "_mean"], inj[key + "_mc_se"], inj[key + "_pull_sd_centred"]
    rs = [inj[x] for x in scen_keys]
    s[k + "_ratio"], s[k + "_ratio_mc_se"] = r, r_mc
    s[k + "_ratio_min"], s[k + "_ratio_max"] = min(rs), max(rs)
    s[k + "_infl"] = float(max(np.sqrt(max(c2, 0.0)), pull, 1.0))
    s[k] = g / r
    s[k + "_err"] = float(np.hypot(err / r * s[k + "_infl"], g * r_mc / r ** 2))
    s[k + "_z1"] = (g / r - 1) / s[k + "_err"]
    s[k + "_min"], s[k + "_max"] = g / max(rs), g / min(rs)
    leak, leak_se = inj[key + "_k_mean"], inj[key + "_k_mc_se"]
    s[k + "_k_leak"], s[k + "_k_leak_mc_se"] = leak, leak_se
    s[k + "_k_infl"] = float(max(np.sqrt(max(kc2, 0.0)), inj[key + "_k_pull_sd_centred"], 1.0))
    s[k + "_k"] = kr - s[k] * leak
    s[k + "_k_err"] = float(np.hypot(kre * s[k + "_k_infl"], s[k] * leak_se))
    s[k + "_k_z"] = s[k + "_k"] / s[k + "_k_err"]


def main():
    pc = json.loads((ROOT / "results/c1_pilot_colour.json").read_text())
    inj = json.loads((ROOT / "results/c1_injection.json").read_text())
    s = {"c1_corr_reference_scenario": REF_SCEN}
    for e, ei in EST.items():
        for b in BANDS:
            p = f"c1_pc_{e}_"
            _correct(s, f"c1_corr_{e}_{b}", pc[p + f"g_{b}"], pc[p + f"g_{b}_err"], pc[p + f"g_{b}_chi2dof"],
                     pc[p + f"k_{b}"], pc[p + f"k_{b}_err"], pc[p + f"k_{b}_chi2dof"], inj,
                     f"c1_inj_{REF_SCEN}_{ei}_{b}", [f"c1_inj_{sc}_{ei}_{b}_mean" for sc in SCENS])
    for v in ERAS:
        for b in BANDS:
            p = "c1_pc_G2eraW_"
            _correct(s, f"c1_corr_G2era_{v}_{b}", pc[p + f"g_{v}_{b}"], pc[p + f"g_{v}_{b}_err"],
                     pc[p + f"g_{v}_{b}_chi2dof"], pc[p + f"k_{v}_{b}"], pc[p + f"k_{v}_{b}_err"],
                     pc[p + f"k_{v}_{b}_chi2dof"], inj, f"c1_inj_{REF_SCEN}_G2era_{v}_{b}",
                     [f"c1_inj_{sc}_G2era_{v}_{b}_mean" for sc in SCENS])
    fits = pd.read_csv(ROOT / "data/derived/c1_pilot_colour_fits.csv", dtype={"source_id": "int64"})
    for b in BANDS:
        sb = fits if b == "all" else fits[fits.band == b]
        sb = sb[np.isfinite(sb.G2eraW_g_DR3) & np.isfinite(sb.G2eraW_g_post) & np.isfinite(sb.G2eraW_cov_g)]
        r1 = sb.band.map(lambda x: inj[f"c1_inj_{REF_SCEN}_G2era_DR3_{x}_mean"])
        r2 = sb.band.map(lambda x: inj[f"c1_inj_{REF_SCEN}_G2era_post_{x}_mean"])
        dd = sb.G2eraW_g_DR3 / r1 - sb.G2eraW_g_post / r2
        v = (sb.G2eraW_g_DR3_se / r1) ** 2 + (sb.G2eraW_g_post_se / r2) ** 2 - 2 * sb.G2eraW_cov_g / (r1 * r2)
        w = 1 / v
        m = float((w * dd).sum() / w.sum())
        c2 = float((w * (dd - m) ** 2).sum() / max(len(dd) - 1, 1))
        k = f"c1_corr_G2era_gdiff_{b}"
        dkey = f"c1_inj_{REF_SCEN}_G2era_diff_{b}"
        s[k + "_n"] = int(len(dd))
        s[k + "_chi2dof"] = c2
        s[k + "_infl"] = float(max(np.sqrt(max(c2, 0.0)), inj[dkey + "_pull_sd_centred"], 1.0))
        rb1, rb2 = inj[f"c1_inj_{REF_SCEN}_G2era_DR3_{b}_mean"], inj[f"c1_inj_{REF_SCEN}_G2era_post_{b}_mean"]
        mc = float(np.hypot(pc[f"c1_pc_G2eraW_g_DR3_{b}"] * inj[f"c1_inj_{REF_SCEN}_G2era_DR3_{b}_mc_se"] / rb1 ** 2,
                            pc[f"c1_pc_G2eraW_g_post_{b}"] * inj[f"c1_inj_{REF_SCEN}_G2era_post_{b}_mc_se"] / rb2 ** 2))
        s[k] = m
        s[k + "_err"] = float(np.hypot(np.sqrt(1 / w.sum()) * s[k + "_infl"], mc))
        s[k + "_z"] = s[k] / s[k + "_err"]
        kk = f"c1_corr_G2era_kdiff_{b}"
        kkey = f"c1_inj_{REF_SCEN}_G2era_kdiff_{b}"
        kraw, kerr, kc2 = pc[f"c1_pc_G2eraW_kdiff_{b}"], pc[f"c1_pc_G2eraW_kdiff_{b}_err"], pc[f"c1_pc_G2eraW_kdiff_{b}_chi2dof"]
        g_ref = s[f"c1_corr_G2win_{b}"]
        s[kk + "_raw"], s[kk + "_inj_leak"] = kraw, inj[kkey + "_mean"]
        s[kk + "_infl"] = float(max(np.sqrt(max(kc2, 0.0)), inj[kkey + "_pull_sd_centred"], 1.0))
        s[kk] = kraw - g_ref * inj[kkey + "_mean"]
        s[kk + "_err"] = float(np.hypot(kerr * s[kk + "_infl"], g_ref * inj[kkey + "_mc_se"]))
        s[kk + "_z"] = s[kk] / s[kk + "_err"]
    for b in BANDS:
        k = f"c1_corr_G2_phaseok_{b}"
        r = inj[f"c1_inj_{REF_SCEN}_G2_phaseok_{b}_mean"]
        r_mc = inj[f"c1_inj_{REF_SCEN}_G2_phaseok_{b}_mc_se"]
        g, err, c2 = pc[f"c1_pc_G2_g_phaseok_{b}"], pc[f"c1_pc_G2_g_phaseok_{b}_err"], pc[f"c1_pc_G2_g_phaseok_{b}_chi2dof"]
        s[k + "_ratio"] = r
        s[k + "_infl"] = float(max(np.sqrt(max(c2, 0.0)), inj[f"c1_inj_{REF_SCEN}_G2_{b}_pull_sd_centred"], 1.0))
        s[k] = g / r
        s[k + "_err"] = float(np.hypot(err / r * s[k + "_infl"], g * r_mc / r ** 2))
        s[k + "_z1"] = (g / r - 1) / s[k + "_err"]
    for e in ("G2", "G2win"):
        s[f"c1_corr_{e}_all_inverse"] = 1.0 / s[f"c1_corr_{e}_all"]
        s[f"c1_corr_{e}_all_dr4_nu_slope"] = s[f"c1_corr_{e}_all"] / pc["c1_nu_slope_ratio_local"]
    (ROOT / "results/c1_corrected.json").write_text(json.dumps(s, indent=2))
    return s


if __name__ == "__main__":
    main()
