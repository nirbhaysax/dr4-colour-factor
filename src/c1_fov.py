"""c1_fov.py: field-of-view (FoV) and FoV x era results corrected for attenuation and leakage (reviews 003/004).

Inputs: data/derived/c1_fov_tests_fits.csv and results/c1_fov_tests.json (pilot: "fov" = g and k per FoV; "fe" = g
and k per FoV x era, both with AL offsets per FoV x window class, colour vs G, per-star covariances), and
results/c1_injection_fov.json (the same two models injected: "G2fov", "G2fovera"; REF_SCEN = T3_resamp_g1).
Per group v (FoV 1, 2; or 1DR3, 1post, 2DR3, 2post) and band b, as src/c1_corrected.py:
  g_corr = g_raw / r_v; err = sqrt((err_raw / r_v x infl_g)^2 + (g_raw x mc_se(r_v) / r_v^2)^2),
  infl_g = max(sqrt(chi2/dof of the raw stack), centred pull SD of g in the injection, 1); range over SCENS;
  k_corr = k_raw - g_corr x k_leak_v; k_err = sqrt((k_err_raw x infl_k)^2 + (g_corr x mc_se(k_leak))^2).
Contrasts (review 004, finding 2): per star, de-attenuated, with covariance:
  dg_i = g_a,i / r_a - g_b,i / r_b (r for the star's band), var_i = se_a^2/r_a^2 + se_b^2/r_b^2 - 2 cov/(r_a r_b);
  inverse-variance stack; error x max(sqrt(chi2/dof), centred pull SD of the contrast in the injection, 1), plus the
  ratios' MC errors (stacked raw g_a mc_a / r_a^2 and g_b mc_b / r_b^2). The injection's de-attenuated contrast at
  g_true = 1 is ~0 by construction; its raw contrast is reported as the method bias.
  dk: per-star k_a - k_b with covariance, stacked (from c1_fov_tests.json), minus g_corr x the injection's stacked dk
  at g_true = 1, k_true = 0 (leakage); error x max(sqrt(chi2/dof), centred pull SD of dk, 1) with its MC error.
Contrasts: "fov" (FoV 1 - FoV 2), "era1" / "era2" (DR3 span - after, within FoV 1 / 2), "fovDR3" / "fovpost" (FoV 1 -
FoV 2 within each era), [review 004 r2] "czfov" (FoV 1 - FoV 2 in model (c), "cz": per-FoV chromatic zero-points;
injection model G2fovcz), so the flux kill rule's statistic is calibrated like the others.
DR4 colour slope [review 004 r2, draft item 6(ii)]: every corrected g, g error and g contrast also divided by the
local DR4 / Lindegren nu-slope ratio (c1_pilot_colour.json c1_nu_slope_ratio_local): keys "..._g_dr4nu",
"..._g_dr4nu_err", "..._gdiff_<b>_dr4nu", "..._gdiff_<b>_dr4nu_err", and "c1_fov_nu_slope_ratio_local".
[review 004 r3] "gs": the g_within / g_transit split per FoV (groups w1, w2, t1, t2; g only, no k), contrasts
"gsfovw" (w1 - w2), "gsfovt" (t1 - t2), "gswt1" (w1 - t1), "gswt2" (w2 - t2); g formulas as above.
nu ratio: --nu-ratio-json PATH (default results/c1_pilot_colour.json; the full sample uses its own candidates' file).
Bands: "all" and those in the fits table. Options: --suffix S (reads c1_fov_tests<S>, c1_injection_fov<S>; writes
c1_fov<S>.json).
Output: results/c1_fov.json.
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
REF_SCEN = "T3_resamp_g1"
SCENS = ("T3_resamp_g1", "TG_resamp_g1", "T6_resamp_g1")
GROUPS = {"fov": ("G2fov", ("1", "2")), "fe": ("G2fovera", ("1DR3", "1post", "2DR3", "2post")),
          "cz": ("G2fovcz", ("1", "2")), "gs": ("G2gsplit", ("w1", "w2", "t1", "t2"))}
NO_K = ("gs",)
# (output label, model prefix, label in c1_fov_tests, group a, group b, injection contrast)
CONTRASTS = (("fov", "fov", "fov", "1", "2", "G2fov_fov"), ("era1", "fe", "era1", "1DR3", "1post", "G2fovera_era1"),
             ("era2", "fe", "era2", "2DR3", "2post", "G2fovera_era2"),
             ("fovDR3", "fe", "fovDR3", "1DR3", "2DR3", "G2fovera_fovDR3"),
             ("fovpost", "fe", "fovpost", "1post", "2post", "G2fovera_fovpost"),
             ("czfov", "cz", "fov", "1", "2", "G2fovcz_fov"),
             ("gsfovw", "gs", "fovw", "w1", "w2", "G2gsplit_fovw"), ("gsfovt", "gs", "fovt", "t1", "t2", "G2gsplit_fovt"),
             ("gswt1", "gs", "wt1", "w1", "t1", "G2gsplit_wt1"), ("gswt2", "gs", "wt2", "w2", "t2", "G2gsplit_wt2"))


def main(suffix="", nu_ratio_json="results/c1_pilot_colour.json"):
    ft = json.loads((ROOT / f"results/c1_fov_tests{suffix}.json").read_text())
    ij = json.loads((ROOT / f"results/c1_injection_fov{suffix}.json").read_text())
    pc = json.loads((ROOT / nu_ratio_json).read_text())
    fits = pd.read_csv(ROOT / f"data/derived/c1_fov_tests_fits{suffix}.csv", dtype={"source_id": "int64"})
    BANDS = ("all",) + tuple(sorted(fits.band.unique()))
    nr = pc["c1_nu_slope_ratio_local"]
    s = {"c1_fov_reference_scenario": REF_SCEN, "c1_fov_nu_slope_ratio_local": nr}
    ik = lambda model, v, b, sc=REF_SCEN: f"c1_injfov_{sc}_{model}_{v}_{b}"
    for pre, (model, groups) in GROUPS.items():
        for b in BANDS:
            for v in groups:
                p, key, k = f"c1_ft_{pre}_", ik(model, v, b), f"c1_fov_{pre}_{v}_{b}"
                g, err, c2 = ft[p + f"g_{v}_{b}"], ft[p + f"g_{v}_{b}_err"], ft[p + f"g_{v}_{b}_chi2dof"]
                r, rmc = ij[key + "_mean"], ij[key + "_mc_se"]
                rs = [ij[ik(model, v, b, sc) + "_mean"] for sc in SCENS]
                s[k + "_ratio"], s[k + "_ratio_mc_se"] = r, rmc
                s[k + "_infl"] = float(max(np.sqrt(max(c2, 0.0)), ij[key + "_pull_sd_centred"], 1.0))
                s[k + "_g"] = g / r
                s[k + "_g_err"] = float(np.hypot(err / r * s[k + "_infl"], g * rmc / r ** 2))
                s[k + "_g_z1"] = (g / r - 1) / s[k + "_g_err"]
                s[k + "_g_min"], s[k + "_g_max"] = g / max(rs), g / min(rs)
                s[k + "_g_dr4nu"], s[k + "_g_dr4nu_err"] = s[k + "_g"] / nr, s[k + "_g_err"] / nr
                s[k + "_g_dr4nu_z1"] = (s[k + "_g_dr4nu"] - 1) / s[k + "_g_dr4nu_err"]     # review 004 r4
                if pre in NO_K:
                    continue
                kr, kre, kc2 = ft[p + f"k_{v}_{b}"], ft[p + f"k_{v}_{b}_err"], ft[p + f"k_{v}_{b}_chi2dof"]
                leak, lse = ij[key + "_k_mean"], ij[key + "_k_mc_se"]
                s[k + "_k_leak"] = leak
                s[k + "_k_infl"] = float(max(np.sqrt(max(kc2, 0.0)), ij[key + "_k_pull_sd_centred"], 1.0))
                s[k + "_k"] = kr - s[k + "_g"] * leak
                s[k + "_k_err"] = float(np.hypot(kre * s[k + "_k_infl"], s[k + "_g"] * lse))
                s[k + "_k_z"] = s[k + "_k"] / s[k + "_k_err"]
    for lab, pre, flab, a, b_, ilab in CONTRASTS:
        model = GROUPS[pre][0]
        for b in BANDS:
            sb = fits if b == "all" else fits[fits.band == b]
            ca, cb, cc = f"{pre}_g_{a}", f"{pre}_g_{b_}", f"{pre}_{flab}_cov_g"
            sb = sb[np.isfinite(sb[ca]) & np.isfinite(sb[cb]) & np.isfinite(sb[cc])]
            ra = sb.band.map(lambda x: ij[ik(model, a, x) + "_mean"])
            rb = sb.band.map(lambda x: ij[ik(model, b_, x) + "_mean"])
            dd = sb[ca] / ra - sb[cb] / rb
            v = (sb[ca + "_se"] / ra) ** 2 + (sb[cb + "_se"] / rb) ** 2 - 2 * sb[cc] / (ra * rb)
            w = 1 / v
            m = float((w * dd).sum() / w.sum())
            c2 = float((w * (dd - m) ** 2).sum() / max(len(dd) - 1, 1))
            ck = f"c1_injfov_{REF_SCEN}_{ilab}"
            k = f"c1_fov_{lab}_gdiff_{b}"
            s[k + "_n"], s[k + "_chi2dof"] = int(len(dd)), c2
            s[k + "_infl"] = float(max(np.sqrt(max(c2, 0.0)), ij[f"{ck}_gdiff_{b}_pull_sd_centred"], 1.0))
            mc = float(np.hypot(ft[f"c1_ft_{pre}_g_{a}_{b}"] * ij[ik(model, a, b) + "_mc_se"] / ij[ik(model, a, b) + "_mean"] ** 2,
                                ft[f"c1_ft_{pre}_g_{b_}_{b}"] * ij[ik(model, b_, b) + "_mc_se"] / ij[ik(model, b_, b) + "_mean"] ** 2))
            s[k] = m
            s[k + "_err"] = float(np.hypot(np.sqrt(1 / w.sum()) * s[k + "_infl"], mc))
            s[k + "_z"] = m / s[k + "_err"]
            s[k + "_dr4nu"], s[k + "_dr4nu_err"] = m / nr, s[k + "_err"] / nr
            s[k + "_inj_raw_at_g1"] = ij[f"{ck}_gdiff_{b}_mean"]
            if pre in NO_K:
                continue
            kk = f"c1_fov_{lab}_kdiff_{b}"
            kraw, kerr, kc2 = (ft[f"c1_ft_{pre}_{flab}_kdiff_{b}"], ft[f"c1_ft_{pre}_{flab}_kdiff_{b}_err"],
                               ft[f"c1_ft_{pre}_{flab}_kdiff_{b}_chi2dof"])
            g_ref = (s[f"c1_fov_{pre}_{a}_{b}_g"] + s[f"c1_fov_{pre}_{b_}_{b}_g"]) / 2
            s[kk + "_raw"], s[kk + "_inj_leak"] = kraw, ij[f"{ck}_kdiff_{b}_mean"]
            s[kk + "_infl"] = float(max(np.sqrt(max(kc2, 0.0)), ij[f"{ck}_kdiff_{b}_pull_sd_centred"], 1.0))
            s[kk] = kraw - g_ref * ij[f"{ck}_kdiff_{b}_mean"]
            s[kk + "_err"] = float(np.hypot(kerr * s[kk + "_infl"], g_ref * ij[f"{ck}_kdiff_{b}_mc_se"]))
            s[kk + "_z"] = s[kk] / s[kk + "_err"]
    (ROOT / f"results/c1_fov{suffix}.json").write_text(json.dumps(s, indent=2))
    return s


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--suffix", default="")
    ap.add_argument("--nu-ratio-json", default="results/c1_pilot_colour.json")
    a = ap.parse_args()
    main(a.suffix, a.nu_ratio_json)
