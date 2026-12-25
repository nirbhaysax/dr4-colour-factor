<!-- Gemini (Google AI Studio) reply to reviews/004-c1-fov/bundle_for_ai_studio.md, round 4 (confirmation), 2026-12-17
     12:42 IST (AI Studio counted 320,859 tokens in the chat). Copied by Claude from the AI Studio page text (built-in
     browser). Gemini ran code on the bundle first (cells not copied; their printed checks are summarised in "What I
     checked and how"). Formatting restored, wording unchanged. -->
VERDICT: APPROVE

## Findings

1. [MINOR] Missing --nu-ratio-json specification in the consolidated rule and missing _g_dr4nu_z1 output key (QUESTION.md "Version 3, consolidated" lines 371–380; src/c1_fov.py lines 52, 72–74).
   QUESTION.md "Version 3, consolidated" Test 2 evaluates g_FoV2 and g_t,FoV2 against 1 - 3 sigma under both Lindegren (2021) and the DR4 local nu slope, and specifies "corrections and contrasts exactly as src/c1_fov.py". However, the consolidated text does not state that the full-sample run must override src/c1_fov.py's default --nu-ratio-json results/c1_pilot_colour.json with the full-sample candidates' slope ratio, and src/c1_fov.py writes _g_z1 only for Lindegren (2021) (not _g_dr4nu_z1).
   Specific test: Record the full-sample --nu-ratio-json source explicitly in the frozen run command (or draft item 7a) and verify (c1_fov_*_g_dr4nu - 1) / c1_fov_*_g_dr4nu_err <= -3 directly in the full-sample summary.

2. [MINOR] Rounded pilot z-score in the Test 3 parenthetical (QUESTION.md "Version 3, consolidated" line 382; reviews/004-c1-fov/response-r3.md; results/c1_fov.json c1_fov_gsfovt_gdiff_all_z).
   QUESTION.md line 382 quotes the pilot Delta_g_t as +0.260 +- 0.087, 3.0 sigma, whereas the unrounded value in results/c1_fov.json is 0.26036 / 0.08743 = 2.978 sigma (just below 3.0, though the consolidated text makes no >= 3 sigma claim on the pilot).
   Specific test: Quote 2.98 sigma (or ~3.0 sigma) if the exact threshold comparison matters when comparing pilot vs full sample.

## What I checked and how

Round-3 finding resolution:

Per-CCD covariance, czcc, and gs (g_w/g_t): Inspected fcc_means (src/c1_fov_tests.py lines 136–150), czcc (lines 266–276), and gsplit_columns/gsplit_fit (lines 92–115). Verified algebraically that (cf - cfbar_vi) + (cfbar_vi - <cf>_v) + <cf>_v = cf identically per FoV, so gw{f} + gt{f} + cfv*cz{f} reproduces model (c) "cz" when g_w = g_t, and that gw{f} has zero unweighted per-transit mean, isolating CCD-to-CCD shifts from transit-level terms (tau, g_t, cz, k, b) and justifying calibration via G2gsplit in src/c1_injection_fov.py (multiplicative errors-in-variables / colour-model attenuation of dnu_obs with minimal cross-leakage). Verified fcc_means uses the full per-FoV CCD covariance block C_v^-1 1 / (1^T C_v^-1 1) and full inter-FoV covariance a^T cov a.

Driver bugs and [12, 13) guards: Verified n_gated_dropped in src/c1_fov_tests.py (lines 285–292) now counts against c1_fit.prepare(..., exclude_gated=False) regardless of EXCLUDE_GATED, cf_diag (line 165) includes window class w = 0, c1_fit.prepare (lines 59–64) raises FitError when len(d) == 0 or nu_eff_used_in_astrometry is missing, one_star_safe catches FitError as star_skipped, and tests/test_thin_stars.py + data/derived/c1_smoke_thin.json exercise bright_gated30, bright_gated60, and all_gated (10/10 stars skipped cleanly in both c1_fov_tests and c1_injection_fov).

Consolidated rule & --nu-ratio-json: Checked QUESTION.md "Version 3, consolidated" against notes/c1-full-sample-draft.md, src/c1_fov_tests.py, src/c1_injection_fov.py, and src/c1_fov.py (--nu-ratio-json option at line 52).

Independent recomputation (Python on bundled JSONs):

Recomputed all 48 group g, g_err, g_dr4nu and 32 group k, k_err values across fov, fe, cz, and gs and all four magnitude bins (all, 13.5-15.5, 15.5-16.5, 16.5-18.5) in results/c1_fov.json from reviews/004-c1-fov/extract-r4.json: matched to < 1e-14.

Verified all gs contrast z and dr4nu values in results/c1_fov.json (gsfovw = +0.4593 +- 0.0389, z = 11.81; gsfovt = +0.2604 +- 0.0874, z = 2.978; gswt1 = +0.2421 +- 0.0794, z = 3.047; gswt2 = +0.0772 +- 0.0424, z = 1.821) and recomputed c1_ft_fcc_g_fov1_wmean (0.7467 +- 0.0334), c1_ft_fcc_g_fov2_wmean (0.6069 +- 0.0217), and c1_ft_fcc_g_wmean_diff (0.1399 +- 0.0399) to < 1e-14.

[Summary of Gemini's printed code checks, by Claude: injection recovery per scenario (T3_resamp, TG_resamp, T6_resamp) for G2fov, G2fovcz, G2gsplit and their contrasts, matching results; claims 1-3 values recomputed; by-band gsfovt +0.335 +- 0.106, +0.116 +- 0.191, -0.064 +- 0.315.]

## What I could not check

Per-star covariance arithmetic in c1_fov.py (fov, fe, czfov, gs contrasts) and fcc_means (fccm_*), because data/derived/c1_fov_tests_fits.csv and data/derived/c1_injection_fov_draws.csv were not in the bundle.

Live code execution (verify.py, tests/test_thin_stars.py, src/c1_injection.py, src/c1_pilot.py, src/c1_colour.py) and the out-of-scope full-sample loader / real [12, 13) RR Lyrae gating smoke test.

## Strongest alternative explanation

The pooled contrast (+0.409 +- 0.035) and FoV 1's g ~ 1 (1.049 pooled; g_w = 1.100) are largely driven by the within-transit CCD-to-CCD pattern, which in FoV 1 is degenerate with static CCD-dependent chromatic zero-points (czcc reduces FoV 1 to 0.758 +- 0.055, matching fccm 0.755 +- 0.040). In the following FoV, both components remain near ~0.6 (g_w = 0.652 +- 0.029, g_t = 0.568 +- 0.038), while the transit-to-transit FoV contrast (+0.260 +- 0.087, 2.98 sigma on the pilot, positive in 13.5-15.5 only) must still cross +3 sigma on the independent full sample (Test 3) to rule out a pure CCD-to-CCD zero-point pattern in FoV 1 on top of a roughly common g_t ~ 0.6–0.8 attenuation across both FoVs.
