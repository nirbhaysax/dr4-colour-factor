# Response to review 004, round 1 (Gemini, VERDICT: REVISE)

**Analyst:** Claude (for Nirbhay Saxena) | **Date:** 2026-12-16 | **Fix commit:** 9b769eb (+ figures, docs in the
next commits). verify.py: ALL PASS (16,302 C1 keys).

## Summary
- Finding 1 CONFIRMED: the "time step" was mostly the change of FoV mix between eras. Within each FoV the era change
  is Delta_g +0.128 +- 0.058 (FoV 1), +0.105 +- 0.048 (FoV 2); Delta_k -0.002 +- 0.013, -0.027 +- 0.010
  (de-attenuated, per star). No time claim from the pilot.
- Finding 3: the chromatic FoV contrast survives every test (Delta_g 0.34-0.42 raw); the FoV contrast in k does NOT
  survive a chromatic zero-point term per FoV (Delta_k -0.153 -> +0.017 +- 0.020; c = +1.03 +- 0.15 and
  -1.30 +- 0.14 mas per um^-1), so the pilot shows no flux effect. The claim is now chromatic only.
- Headline (src/c1_fov.py v2): g = 1.049 +- 0.027 (preceding) vs 0.640 +- 0.025 (following);
  Delta_g = +0.409 +- 0.035 (11.7 sigma) from per-star de-attenuated differences with covariance.

## Finding 1 [MAJOR]: FoV-weight shift and the era step. CONFIRMED, FIXED
- Check (from c1_time_tests "fovera"): mixing the per-FoV era values by inverse variance gives k -0.0059 (DR3) vs
  +0.0235 (post), difference -0.0294 mas = the whole unsplit step (-0.0308); FoV 2's weight share 0.53 -> 0.61.
- New model "fe" (src/c1_fov_tests.py): g and k per FoV x era with AL offsets per FoV x window class, per-star
  covariances; variant "feo" with offsets per FoV x era x window class (same within errors: era1 Delta_g 0.138 +- 0.050,
  era2 0.102 +- 0.044). Within-FoV era contrasts above. Time bins and t0 scans within each FoV: FoV 1 g falls
  (1.17 -> 0.88; a line beats a constant, chi2 4.2 vs 11.9), FoV 2 g flat (0.61 -> 0.58); no localisation at 2017.69.
  results/figures/c1_time.png is now split by FoV.
- The injection now calibrates the FoV x era model (src/c1_injection_fov.py "G2fovera"): recovery 0.932 / 0.934 /
  0.945 / 0.931; era contrasts at g = 1: -0.009 / +0.006.

## Finding 2 [MAJOR]: rule contradictions, kill rule, code guards, gate cut. FIXED
- Draft items 4-7 rewritten as one specification: model (a) per FoV (primary), (b) FoV x era, (c) with per-FoV
  chromatic zero-points; one formula set (as src/c1_fov.py); separate kill rules: chromatic (|Delta_g| < 3 sigma),
  flux (|Delta_k| < 3 sigma in model c), time (>= 3 sigma within each FoV). QUESTION.md v3 amendment 2026-12-16b.
- Contrasts now from per-star de-attenuated differences with covariance, error inflated by max(sqrt(chi2/dof),
  injection pull SD, 1) plus the ratios' MC error (was: difference of stacks in quadrature): Delta_g 0.408 +- 0.037 ->
  0.409 +- 0.035.
- c1_fit.fit_model: win_cols reset on every pass; FitError for < 6 transits, observations <= parameters + 2, or a
  regressor without observations after clipping (the full-sample driver skips and counts). FoV decoding raises if
  anything but 1 or 2 appears (none on the pilot).
- Gate cut: for every star (not only G < 13.5), in data and injection alike (c1_fit.prepare / star_setup
  exclude_gated). The pilot is analysed without it, matching its injection; the cut drops 10 AF observations and
  changes Delta_g from 0.377 to 0.376.

## Finding 3 [MAJOR]: degeneracies. TESTED
Raw Delta_g / Delta_k (src/c1_fov_tests.py; n = 150 each):
- matched FoV 1 -> FoV 2 pairs (median 21.5 pairs per star): 0.336 +- 0.040 / -0.147 +- 0.010
- pseudo-colour split per FoV: 0.390 +- 0.033 / -0.155 +- 0.008
- AL offsets per FoV x 0.25-mag G bin: 0.384 +- 0.033 / -0.089 +- 0.020 -> no pure function of G per FoV makes Delta_g
- Fourier-2 colour: 0.360 +- 0.032 / -0.136; epoch colour: 0.231 +- 0.030 / -0.127 (attenuated, as expected)
- transit G instead of 1/F: 0.390 +- 0.030 / -0.158
- per-FoV chromatic zero-point (nu - nu_used, no cf): 0.416 +- 0.031 / +0.017 +- 0.020 -> your alternative (a) explains k
- injection with g = 1 and k = -0.08 / +0.08: Delta_k recovered (-0.153), g per FoV unchanged (0.932 / 0.941): an
  opposite-sign flux term does not move g; (b) linear-in-G k not injected (DEFERRED; the q25 test covers any f_v(G)).
- correlations of k_1, k_2, Delta_g, Delta_k with amplitude, colour, nu spread, flux spread: |rho| <= 0.22.
- Attack 3 (nu relation): agreed: the absolute g scale moves both FoVs together; only the contrast is claimed.

## Finding 4 [MINOR]. FIXED (FoV check; gate cut for all stars, above).
## Finding 5 [MINOR]. FIXED
Scenario range now T3_resamp, TG_resamp, T6_resamp (g_FoV1 range 0.974-1.049). c1_fov.png shows the corrected values
and the zero-point model; c1_time.png split by FoV, titles fixed.
