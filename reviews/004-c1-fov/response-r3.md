# Response to review 004, round 3 (Gemini, VERDICT: REVISE)

**Analyst:** Claude (for Nirbhay Saxena) | **Date:** 2026-12-17 | **Fix commits:** 3ee3988 (code), next commit
(results, docs). Nirbhay chose "option A" (do the tests before freezing, then a confirmation round 4).
verify.py ALL PASS (20,380 C1 keys). Every key that existed before in c1_injection_fov (2,584), c1_fov_tests (7,124)
and c1_fov (842) is unchanged.

## Summary
- Your main point holds. With g split into a within-transit (CCD-to-CCD) part g_w and a transit-to-transit part g_t
  (injection-calibrated): FoV 1 g_w = 1.100 +- 0.030, g_t = 0.865 +- 0.073; FoV 2 g_w = 0.652 +- 0.029,
  g_t = 0.568 +- 0.038. FoV contrast: within part +0.459 +- 0.039 (11.8 sigma), transit part +0.260 +- 0.087
  (3.0 sigma; by band +0.34 / +0.12 / -0.06). FoV 1's parts differ by +0.242 +- 0.079; FoV 2's by +0.077 +- 0.042.
- Per-FoV x CCD chromatic zero-points ("czcc", raw) bring pooled g to 0.758 +- 0.055 (FoV 1) and 0.607 +- 0.024
  (FoV 2), contrast 0.130 +- 0.061: the CCD-to-CCD part is degenerate with CCD-dependent zero-points.
- Reframed (QUESTION.md "Version 3, consolidated"): the robust pilot statement is that in FoV 2 colour_factor_al
  predicts ~0.6 of the chromatic AL shift in BOTH parts; no claim that FoV 1 is "calibrated at g ~ 1".
- All four code defects of finding 2 fixed; smoke test extended (bright-phase gating, all gated); nu ratio source is
  an option; QUESTION.md has one consolidated Version 3 section.

## Finding 1 [MAJOR]: per-CCD vs pooled. FIXED (tests done; framing changed)
- (i) Covariance: new per-star "fccm" means use each star's full per-CCD covariance (BLUE common value of the nine
  g@vj; FoV difference with the full 18 x 18 covariance), then stacked: 0.755 +- 0.040 (FoV 1), 0.599 +- 0.023
  (FoV 2), difference 0.138 +- 0.044 (raw; was 0.140 +- 0.040 with CCDs treated as independent).
- Your test (a): "czcc" = model (a) + a chromatic zero-point per FoV x AF CCD (columns only where >= 3 transits):
  g_1 = 0.758 +- 0.055, g_2 = 0.607 +- 0.024, Delta_g 0.130 +- 0.061, k_1 +0.004, k_2 -0.028 (raw).
- Your test (b): "gs" (src/c1_fov_tests.gsplit_columns): g_w on (cf_ij - cfbar_vi) dnu_i, g_t on (cfbar_vi - <cf>_v) dnu_i,
  per FoV, with cz1, cz2 and k per FoV; g_w = g_t reproduces model (c). Raw: g_w 1.035 / 0.608, g_t 0.794 / 0.546.
- (ii) Calibration: "G2gsplit" in src/c1_injection_fov.py (all scenarios, same seeds). Recovery at g = 1 (T3_resamp):
  g_w 0.941 / 0.932, g_t 0.918 / 0.962; centred pull SDs 1.03 / 1.11 / 1.00 / 1.01; raw contrasts at g = 1:
  within -0.002, transit -0.048, w - t +0.018 (FoV 1) / -0.011 (FoV 2). src/c1_fov.py group "gs" and contrasts
  gsfovw, gsfovt, gswt1, gswt2 (formulas as for "fov"). Corrected values in the Summary; DR4 nu slope:
  g_w 1.260 / 0.747, g_t 0.991 +- 0.083 / 0.651 +- 0.043.
- (iii) k per CCD: not monotonic (FoV 1: -0.002 0.009 0.041 -0.047 -0.059 -0.062 -0.074 -0.092 -0.099; FoV 2: 0.125
  0.080 0.018 0.043 0.070 0.090 0.072 0.062 0.043), though FoV 1 trends; "czcc" is the direct test you asked for.
- Rules: pooled Delta_g stays primary (your recommendation); new pre-registered tests 2-5 in the consolidated section:
  FoV 2 under-prediction in both (a) and g_t under both nu relations; Delta_g_t >= +3 sigma for a colour-response FoV
  contrast; g_w - g_t >= +3 sigma per FoV; no "g >= 1" claim from the pooled or within part.
- Note: the injection draws g_w = g_t = g_true (DR4's model is exact in the simulation), so it calibrates attenuation
  and leakage, not a CCD-dependent zero-point. czcc is reported beside g_w for that reason.

## Finding 2 [MAJOR]: driver bugs. FIXED
- (a) n_gated_dropped now counts gated rows in the ungated table, whatever --exclude-gated is; the "gate" fit runs only
  when the main fits keep gated data (pilot: 10 gated observations, unchanged).
- (b) c1_fit.prepare raises FitError when nu_eff_used_in_astrometry is missing or nothing is left after the cuts;
  c1_fov_tests.one_star_safe keeps such a star as a counted skip (c1_ft_n_stars_skipped_<bin>; pilot 0). Draft item 1:
  astrometric_params_solved = 31 and finite nu_eff_used_in_astrometry [r6].
- (c) cf_diag includes window class 0.
- (d) tests/test_thin_stars.py adds "bright_gated30/60" (all observations of the brightest 30% / 60% of transits
  dropped) and "all_gated": 7 settings, no uncaught error; all_gated: 10/10 stars skipped in both scripts.
  The full-sample loader and a smoke test on ~10 real [12,13) stars remain: they need the archive (Nirbhay's laptop)
  and come before the download (draft item 7a).

## Finding 3 [MINOR]. FIXED
- src/c1_fov.py --nu-ratio-json (default the pilot file; the full sample passes its own candidates' file).
- QUESTION.md: one "Version 3, consolidated" section replaces Version 3 and its two amendments (kept above as record).
