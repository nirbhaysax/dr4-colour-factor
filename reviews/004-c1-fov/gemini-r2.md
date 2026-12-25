<!-- Gemini (Google AI Studio) reply to reviews/004-c1-fov/bundle_for_ai_studio.md, round 2, 2026-12-17 05:27 IST
     (sent 05:23). Copied by Claude from the AI Studio page text (built-in browser). Gemini ran code on the bundle
     first (cells not copied). Formatting restored, wording unchanged. -->
VERDICT: REVISE

## Findings

1. [MAJOR] Specification mismatch on model (c) (cz), uncalibrated flux kill-rule statistic, and missing DR4 nu_eff-slope output before freezing the full-sample rule (notes/c1-full-sample-draft.md items 4–6; QUESTION.md Version 3 amendment 2026-12-16b; src/c1_injection_fov.py lines 47–66; src/c1_fov.py lines 24–78; results/c1_fov_tests.json).

   notes/c1-full-sample-draft.md item 4 defines models (a) fov, (b) fe, and (c) cz (per-FoV chromatic zero-points), item 5 states src/c1_injection_fov.py runs "with the same models" and "Formulas exactly as src/c1_fov.py", and item 6(iii) sets the flux kill rule on |Delta_k| < 3 sigma in model (c). However, src/c1_injection_fov.py and src/c1_fov.py only implement G2win, G2fov (a), and G2fovera (b)—neither includes cz (c). Consequently, cz's Delta_k (c1_ft_cz_fov_kdiff_all = +0.0173 +- 0.0205 in results/c1_fov_tests.json) has no injection leakage subtraction, no injection pull-SD check, and no max(sqrt(chi2/dof), pull_sd, 1) error inflation.

   Furthermore, in results/c1_fov_tests.json, cz leaves k_2_all = -0.0288 +- 0.0137 (-2.1 sigma; k_2_16.5-18.5 = -0.0836 +- 0.0478) while k_1_all = +0.0029 +- 0.0132, and cz_fov_kdiff_all = +0.0173 +- 0.0205 has the opposite sign to model (a) (-0.1560 +- 0.0080). Because nu(C_G) - nu_used and 1/F differ only by curvature within each star, any small non-linear chromaticity or 1/F-vs-nu curvature residual of 0.02-0.03 mas will grow to >= 3 sigma at N = 1,500 (3.2x smaller errors) and pass an unsigned |Delta_k| >= 3 sigma gate in model (c) with the opposite sign to model (a).

   src/c1_fov.py also lacks the DR4 local nu_eff-slope scaling required by item 6(ii) (0.873x in c1_pilot_colour.json, which shifts g_FoV1 from 1.049 +- 0.027 to 1.202 +- 0.030, 6.6 sigma above 1, and g_FoV2 to 0.734 +- 0.029), and src/c1_fov_tests.py, src/c1_injection_fov.py, and src/c1_fov.py still hardcode the pilot CSV, pilot bands, exclude_gated=False, and do not count skipped stars/groups per bin as required by item 4.

   Specific test: Either add cz (model c) to src/c1_injection_fov.py and src/c1_fov.py (with kdiff pull SD and leakage calibration) or explicitly state in item 5 that cz uses raw c1_fov_tests + sqrt(chi2/dof) inflation; require model (c)'s flux survival criterion to match model (a)'s sign (Delta_k <= -3 sigma and k_1 < 0, k_2 > 0 individually in cz, not just unsigned |Delta_k|); add the DR4-nu_eff-slope outputs to src/c1_fov.py; and commit/test the parameterised full-sample driver with per-bin skip and gate counts on the pilot before downloading the full sample.

2. [MAJOR] Unprotected LinAlgError / FitError crash paths and silent window=True bypass in src/c1_fit.py and src/c1_injection_fov.py for [12, 13) and sparse groups (src/c1_fit.py lines 106–113, 133–151; src/c1_injection_fov.py lines 48–65, 90).

   In src/c1_fit.py lines 133–151, the keep.sum() <= A.shape[1] + 2 and empty column checks (lines 147–151) sit after for _ in range(max_iter):. If a star starts with len(d) <= A.shape[1] + 2 (possible in [12, 13) after exclude_gated=True drops gated CCDs, or in q25/fe) or if 5-sigma clipping on iteration 0 drops all observations of a win_col or g@group column or leaves keep.sum() <= A.shape[1], the next pass calls _fit_noise and _block_gls (lines 138–139) on a singular or underdetermined matrix and crashes with LinAlgError instead of raising FitError.

   In src/c1_fit.py lines 106–112, when window=True and len(ok) == 0 (e.g., in q25 or [12, 13) when transits are spread across multiple bins/window classes with < 3 transits each), if len(ok) >= 1: is skipped without clearing d or raising FitError, silently fitting across mixed window classes/G bins with win_cols = [].

   In src/c1_injection_fov.py, only G2fovera (lines 60–64) catches c1_fit.FitError; inj.star_setup (line 90), G2win (line 49), and G2fov (line 55) do not catch FitError. A single [12, 13) star or clipped draw that fails any of those calls will abort the entire full-sample injection run.

   Specific test: Move the keep.sum() <= A.shape[1] + 2, < 2 transits (ptp(flux) == 0), and empty column FitError guards to the top of each iteration inside for _ in range(max_iter): (before _fit_noise) in src/c1_fit.py; raise FitError when window=True leaves len(ok) == 0; wrap inj.star_setup, G2win, and G2fov in try ... except c1_fit.FitError in src/c1_injection_fov.py; and smoke-test the full pipeline (data + exclude_gated=True + injection) on 5–10 real [12, 13) RR Lyrae (or simulated 1–3 CCD gated-cut stars) before downloading ~1,500 stars.

3. [MINOR] Directional kill-rule wording and stale G < 13.5 gate text in QUESTION.md Version 3 (QUESTION.md Version 3 and amendment 2026-12-16b).

   The Sample: line of QUESTION.md Version 3 still states gated AF observations cut for G < 13.5, contradicting notes/c1-full-sample-draft.md item 4 (exclude_gated=True for every star).

   The primary chromatic kill rule uses unsigned |Delta_g| < 3 sigma (Delta_g = g_FoV1 - g_FoV2) rather than requiring the pilot's direction (Delta_g >= +3 sigma), and "or the FoV-split injection reproduces it at g = 1" is imprecise because Delta_g is already de-attenuated by the injection (so at g = 1 the de-attenuated contrast is ~0 by construction). Similarly, the secondary time rule (>= 3 sigma within EACH FoV) does not require both FoVs to shift in the same direction.

   Specific test: Update the frozen Version 3 text to drop the G < 13.5 restriction on gating, make the chromatic, flux, and time survival criteria one-sided / sign-consistent with the pilot, and state the injection kill condition directly on the raw contrast or de-attenuated Delta_g.

4. [MINOR] Missing colour_factor_al (cf) per-FoV diagnostics and cz uncentred-intercept check (src/c1_fov_tests.py lines 115–119; notes/c1-full-sample-draft.md item 7).

   Neither c1_fov_tests.py nor draft item 7 reports the distribution of cf_ij (mean, SD, IQR, fraction positive/negative) separately in FoV 1 and FoV 2 (and per window class). Because extra uncorrelated scatter in cf_2 (Var(cf_2) > Var(cf_1)) attenuates g_2 just as a pure scale error in cf_2 does, checking SD(cf) and corr(cf, nu_i - nu_used) per FoV distinguishes the two mechanisms.

   Because pc1_refit.design(d) has no global constant AL offset 1 and win_cols omits the most common FoV x WC class (usually FoV 2), cz2 ((nu(C_G) - nu_used) * 1e-3 * [FoV == 2]) is uncentred if <nu(C_G)> != nu_used, allowing any common AL zero-point offset to couple to cz2. Adding a sensitivity check with nu(C_G) centred on each star's <nu(C_G)> (or a common AL offset column) isolates the pulsational colour slope cleanly.

   Specific test: Add per-FoV/WC cf summary statistics and a <nu(C_G)>-centred cz variant to src/c1_fov_tests.py (and draft item 7).

## What I checked and how

Code and specification audit: Read reviews/004-c1-fov/gemini.md, reviews/004-c1-fov/response.md, QUESTION.md (Versions 2, 3 DRAFT, and amendment 2026-12-16b), notes/c1-full-sample-draft.md, LOG.md, src/c1_fit.py, src/c1_injection.py, src/c1_injection_fov.py, src/c1_fov_tests.py, src/c1_fov.py, verify.py, and inspected results/figures/c1_fov.png (input_file_1.png) and results/figures/c1_time.png (input_file_0.png).

Independent Python recomputations on input_file_2.md:

Recomputed all group g, g_err, k, k_err and all kdiff, kdiff_err values in results/c1_fov.json from results/c1_fov_tests.json and results/c1_injection_fov.json across all, 13.5-15.5, 15.5-16.5, and 16.5-18.5: matched to 0.0 (exact floating-point agreement; e.g., fov_1_all: g = 1.0488 +- 0.0266, k = -0.0805 +- 0.0060; fov_2_all: g = 0.6405 +- 0.0251, k = +0.0770 +- 0.0052; fov_gdiff_all = 0.4092 +- 0.0349; fov_kdiff_all = -0.1560 +- 0.0080).

Recomputed ftb constant vs linear chi2 and slopes in results/c1_fov_tests.json (fov1 g: chi2_const = 11.90, chi2_line = 4.16, slope = -0.04901/yr; fov2 g: chi2_const = 1.44, chi2_line = 0.62, slope = -0.01346/yr), matching to < 1e-12.

Checked all 15 bundled rows of data/derived/c1_fov_tests_fits.csv: confirmed per-star gdiff and gdiff_se from cov_g for fov, fe_era1, and fe_era2 to < 7e-16, and verified that c1_fov.png and c1_time.png match results/c1_fov.json and results/c1_fov_tests.json (ftb and cz).

## What I could not check

Raw Gaia DR4 epoch tables (epoch_astrometry, epoch_photometry), src/flare_fit.py, src/pc1_refit.py, src/c1_colour.py, data/derived/c1_injection_fov_draws.csv, and rows 16–150 of data/derived/c1_fov_tests_fits.csv were not in this bundle, so I could not inspect the colour_factor_al (cf) distribution per FoV/WC, execute verify.py end-to-end, or check real [12, 13) RR Lyrae gate fractions and FitError rates.

## Strongest alternative explanation

Round-1's primary confounders are largely settled on the pilot: the unsplit era step in k (and most of g) was indeed a FoV-weight shift (FoV 2 weight share 0.53 -> 0.61), and k_FoV is fully absorbed by a per-FoV linear chromatic zero-point c_v (nu - nu_used) (+1.03 / -1.30 mas/um^-1), though cz leaves a -2.1 sigma residual in k_2 (-0.029 +- 0.014 mas) from curvature between 1/F and nu(C_G). For Delta_g = +0.409 +- 0.035, matched FoV pairs (0.336 +- 0.040) and per-FoV 0.25-mag G offsets (0.384 +- 0.033) rule out epoch/scan-angle differences and any pure function of G; the strongest remaining non-scale alternative for g_2 = 0.640 across both WC1 and WC2 is unmodelled random scatter (rather than a pure multiplicative scale factor) in the Following FoV's colour_factor_al values, or a FoV-2-specific residual coupled to cf_ij * dnu, which checking SD(cf) and g_2 vs bp_rp/|cf| per FoV in the full sample will separate.
