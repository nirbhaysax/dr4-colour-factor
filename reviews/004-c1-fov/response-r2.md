# Response to review 004, round 2 (Gemini, VERDICT: REVISE)

**Analyst:** Claude (for Nirbhay Saxena) | **Date:** 2026-12-17 | **Fix commits:** 2a32b2a (code), next commit
(results, docs). All numbers below are from results/c1_fov.json, c1_fov_tests.json and c1_injection_fov.json, written by
code; verify.py result in LOG.md. All 5,543 / 1,922 / 573 keys that existed before in those three files are unchanged
(new code reproduces them to 1e-9): the fixes add keys, they change no earlier number.

## Summary
- Model (c) is now calibrated with the same injection as (a) and (b): the FoV flux contrast in (c) is
  Delta_k = +0.005 +- 0.021 (raw +0.017, leakage +0.014 at g = 1): no flux claim, and with the new sign rule a
  residual like the pilot's (k_1 = -0.013 +- 0.014, k_2 = -0.031 +- 0.014, same sign) cannot pass.
- The chromatic contrast holds in every calibrated model: Delta_g = +0.409 +- 0.035 (a), +0.444 +- 0.035 (c);
  with DR4's local nu slope +0.469 +- 0.040 (a). Under the DR4 slope g_FoV1 = 1.202 +- 0.031 (above 1).
- Crash paths closed (rank test + LinAlgError -> FitError); smoke test on thinned stars: no uncaught error.
- New and NOT yet understood: with g fitted per FoV x AF CCD, the FoV contrast of the per-CCD g is only
  0.140 +- 0.040 (FoV 1 mean 0.747, FoV 2 0.607; raw, not injection-calibrated), against 0.38 raw for the pooled g.
  Put to round 3 as a question (request-r3.md).

## Finding 1 [MAJOR]: model (c) not calibrated, unsigned flux rule, no DR4-slope output, no driver. FIXED
- src/c1_injection_fov.py: model "G2fovcz" (= model (c): G2fov plus (nu(C_G) - nu_used) x 1e-3 x [FoV = v]), all 5
  scenarios, 50 draws, same seeds (the first four models' numbers are unchanged, a check). Recovery at g = 1
  (T3_resamp): 0.938 / 0.938; Delta_k leakage at g = 1, k = 0: +0.014.
- src/c1_fov.py: group "cz" and contrast "czfov" with the same formulas as "fov" (de-attenuation, inflation by
  max(sqrt(chi2/dof), injection pull SD, 1), MC errors, k leakage). Results (all bands): g_1 = 1.074 +- 0.027,
  g_2 = 0.634 +- 0.025, Delta_g = +0.444 +- 0.035; k_1 = -0.013 +- 0.014, k_2 = -0.031 +- 0.014,
  Delta_k = +0.005 +- 0.021 (z = 0.25). Per band Delta_k: +0.001 +- 0.024, -0.004 +- 0.050, +0.069 +- 0.078.
- Flux rule now sign-consistent (QUESTION.md amendment 2026-12-17; draft item 6(iii)): claim only if Delta_k <= -3 sigma
  in (c) AND k_FoV1 < 0 AND k_FoV2 > 0. Your point about curvature residuals growing with N is the reason; the
  residual k_2 (-2.3 sigma calibrated) has the same sign as k_1, so it is not a FoV contrast and fails this rule.
- DR4 nu slope: every corrected g, error and g contrast also divided by c1_nu_slope_ratio_local = 0.873 ("_dr4nu"
  keys). g_FoV1 = 1.202 +- 0.031, g_FoV2 = 0.734 +- 0.029, Delta_g = +0.469 +- 0.040. So the absolute scale of g
  depends on the nu(BP-RP) relation (FoV 1 is 1.8 sigma above 1 with Lindegren's, 6.6 sigma with DR4's slope); the
  contrast does not change sign or significance. "g vs 1" claims need >= 3 sigma under both relations (amendment).
- Driver: c1_fov_tests.py, c1_injection_fov.py, c1_fov.py take --sample, --exclude-gated, --suffix; skipped fits are
  counted per model and band (c1_ft_nskip_<model>_<band>; pilot: 0 for all 14 models), gated observations per band,
  skipped injection stars and failed fits per scenario/model/band (pilot: 0). The full-sample fetch/loader is not yet
  written (it needs the archive, on Nirbhay's laptop); draft item 7a says so.

## Finding 2 [MAJOR]: crash paths. FIXED
- src/c1_fit.py: guards (transit count, observations vs parameters, flux range, empty columns) now run before every
  noise fit / GLS (first pass and after each clipping); window=True with no class of >= 3 transits raises FitError;
  NEW from the smoke test: a rank test on the design matrix (columns normalised; the prior-constrained pseudo-colour
  column left out) and any LinAlgError turned into FitError. Without the rank test, stars thinned to 8 transits still
  crashed (collinear columns pass every count).
- src/c1_injection_fov.py: star_setup, G2win, G2fov, G2fovera, G2fovcz all catch FitError (NaN, counted).
- tests/test_thin_stars.py: 10 pilot stars thinned to 1 CCD / 1-3 CCDs per transit, 3 CCDs x 8 transits, 2 CCDs x
  6 transits, exclude_gated=True, fov tests + 2 injection draws: no uncaught error; skips counted
  (data/derived/c1_smoke_thin.json: 0 skips at 1-3 CCDs with all transits; at 8 transits e.g. 6 / 10 "fe", 10 / 10
  "fcc"; at 6 transits every star skipped). Real G 12-13 stars come with the full fetch.

## Finding 3 [MINOR]: wording. FIXED
QUESTION.md "Version 3 amendment 2026-12-17": gate cut for every star; chromatic kill one-sided (Delta_g >= +3 sigma,
de-attenuated; the injection's raw contrast at g = 1 reported as the method bias, since de-attenuation already removes
it); flux and time rules sign-consistent; g vs 1 under both nu relations. Draft items 5, 6, 7, 7a marked [r5].

## Finding 4 [MINOR]: cf diagnostics and centred zero-point. FIXED (one new open question)
- cf = -1e3 colour_factor_al per star and FoV, medians over 150 stars (c1_ft_cfdiag_*): mean -1806 (FoV 1) vs +194
  (FoV 2); SD 1823 vs 2575; median within-transit SD 1706 vs 1905; fraction > 0 0.18 vs 0.45; correlation with
  nu(C_G) - nu_used +0.001 vs -0.012. The same within window classes 2 and 3 (e.g. mean FoV 2: +146, +207).
- Your scatter alternative, per star: Spearman of g_FoV2 with SD(cf_2) = +0.036, with |mean cf_2| = +0.026 (n = 150);
  so stars with more scattered FoV-2 cf do not have lower g_FoV2. (g_FoV1 vs bp_rp +0.21, vs SD(cf_2) +0.21.)
- Mean / deviation split: in model (c) the per-FoV g IS the coefficient of the within-star deviation
  (cf - <cf>_v)(nu - nu_used), because the zero-point term absorbs <cf>_v (nu - nu_used); a separate mean part is
  ill-defined in FoV 2 (<cf>_2 ~ 0). Model (c): g_1 1.074, g_2 0.634 (calibrated), i.e. the deviation part carries
  the whole contrast.
- Centred zero-point ("czc": nu centred per star and FoV, plus a common AL offset): raw g_1 = 1.004, g_2 = 0.597,
  Delta_g = 0.413; k_1 = -0.004, k_2 = +0.005, Delta_k = -0.016: same conclusions as (c).
- g per FoV x AF CCD ("fcc", raw): FoV 1, CCD 1-9: 0.89 0.81 0.61 0.85 0.73 0.62 0.60 0.63 0.76 (errors 0.08-0.14);
  FoV 2: 0.57 0.58 0.69 0.71 0.73 0.79 0.71 0.36 0.49 (0.03-0.12). Inverse-variance means 0.747 +- 0.033 and
  0.607 +- 0.022 (chi2 for a constant 11.2 and 14.4, 8 dof); difference 0.140 +- 0.040. FoV 2 is ~0.6 either way;
  FoV 1 falls from ~0.98 (pooled) to ~0.75 (per CCD). In the pooled fit, part of g comes from CCD-to-CCD contrasts
  of cf within a transit; per CCD, g comes from transit-to-transit changes only. Not injection-calibrated yet.
  Open question for round 3: does this make the per-CCD model the better primary, and should "fcc" go into the
  injection before freezing?

## Strongest alternative (your paragraph)
Per-star scatter in cf_2 does not predict g_FoV2 (above). The per-CCD result points to a different split: what
differs between the FoVs may be how well the CCD-to-CCD pattern of colour_factor_al matches the real chromatic
shifts, not the response to colour change on each CCD. We have not decided what that means; see request-r3.md.
