<!-- Gemini (Google AI Studio) reply to reviews/004-c1-fov/bundle_for_ai_studio.md, round 1, 2026-12-16 21:30 IST
     (sent 21:25). Copied by Claude from the AI Studio page text (built-in browser). Gemini ran code on the bundle
     first (outputs on the page: per-star fovoff columns of the 15 bundled rows; fovera stacks per band; a grep of the
     sources); those code cells are not copied. Formatting restored, wording unchanged. Footnote sources as shown:
     [1] arXiv (Gaia DR4 astrometric solution), [2] csic.es, [3] arxiv.org, [4] esa.int. -->
VERDICT: REVISE

## Findings

1. [MAJOR] Unmodelled FoV-weight shift confounds the claimed mission-time ("era") step, and the proposed primary M_win-FoV-era model has not been tested or calibrated (QUESTION.md Version 3; notes/c1-full-sample-draft.md items 4–7; src/c1_time_tests.py lines 97–98; src/c1_injection_fov.py; results/c1_time_tests.json).

   All time-step numbers cited in QUESTION.md Version 3 (dg = 0.18 +- 0.04, k ~ 0 in DR3 vs +0.03 mas after), the 22-epoch t0 scan (t2016.5..t2018.6), the 10-bin ramp/step test (b10), and results/figures/c1_time.png come from fits without a FoV split.

   In c1_time_tests.json, the FoV-unsplit k standard error ratio between FoV 2 and FoV 1 shifts across eras: in fovera (band = all), (se(k_1DR3)/se(k_2DR3))^2 = (0.00774/0.00728)^2 = 1.13, whereas (se(k_1post)/se(k_2post))^2 = (0.00874/0.00696)^2 = 1.58. Weighting the fovera FoV-1 and FoV-2 values (k_1DR3 = -0.0849, k_2DR3 = +0.0641; k_1post = -0.0780, k_2post = +0.0878) by 1/se^2 gives -0.0059 (DR3) vs +0.0235 (post), difference -0.0294 mas, reproducing nearly the entire FoV-unsplit eraC/G2eraW k step (-0.0305 mas) even though k_1 itself changed by only 0.0069 +- 0.0117 mas (0.6 sigma) and k_2 by 0.0237 +- 0.0101 mas (2.3 sigma). Similarly, g in fovera drops by 0.114 +- 0.045 in FoV 1 and 0.073 +- 0.041 in FoV 2 (rather than 0.176 +- 0.035).

   Moreover, src/c1_time_tests.py line 98 runs fovera on dg (shared window-class offsets across both FoVs) instead of dfo (FoV x window class offsets), omits per-star gdiff/kdiff covariances between eras within each FoV, and does not include FoV x era constant AL offsets (so any mission-time basic-angle or refocus step—e.g. Hernandez et al. 2026 Table 2[1]—can project onto k_DR3 - k_post because x_i has zero mean globally, not within each era). Meanwhile src/c1_injection_fov.py calibrates only the 2-group G2fov model, not the 4-group M_win-FoV-era model proposed as primary in notes/c1-full-sample-draft.md item 4.

   Specific test: Run M_win-FoV-era on the pilot with FoV x WC offsets (and separately with FoV x era x WC offsets), compute per-star era differences g_1DR3 - g_1post, g_2DR3 - g_2post, k_1DR3 - k_1post, k_2DR3 - k_2post with covariances, run the t0 scan and b10 ramp/step test separately within FoV 1 and FoV 2, and extend c1_injection_fov.py to calibrate the 4-group M_win-FoV-era model.

2. [MAJOR] Specification contradictions and overly permissive kill rule in the Version 3 draft, plus stale-column / low-DOF / gate-mismatch bugs in the pipeline (QUESTION.md Version 3; notes/c1-full-sample-draft.md items 4–6; src/c1_fit.py lines 50, 99–103, 122–125; src/c1_fov.py lines 51–53; src/c1_injection.py line 52).

   Rule contradictions: notes/c1-full-sample-draft.md item 4 makes M_win-FoV-era (4 groups) primary, item 5 defines attenuation/leakage formulas "per era" (2 groups), and item 6 defines FoV contrasts from "an injection that splits by FoV" (2 groups). Furthermore, src/c1_fov.py lines 51–53 compute gdiff and kdiff by subtracting the two stacked means (g_corr,1 - g_corr,2) with errors added in quadrature (hypot), ignoring per-star pairing/covariance (fovoff_gdiff_se is up to 11% smaller than hypot(se_1, se_2) in the first 15 rows of c1_time_tests_fits.csv), chi2/dof, and contrast pull SD—contrary to c1_corrected.py and item 4's per-star contrast specification.

   Kill criterion (QUESTION.md Version 3): |g_FoV1 - g_FoV2| < 3 sigma and |k_FoV1 - k_FoV2| < 3 sigma uses AND, so a non-chromatic flux/magnitude contrast (k_1 != k_2) alone keeps the entire FoV claim alive even if g_FoV1 == g_FoV2; it also does not define how the four FoV x era terms combine into the test.

   Code bugs for the [12, 13) full-sample bin:

   In src/c1_fit.py lines 99–103, if len(ok) == 0 on a later iteration of the for _ in range(5): loop (after a g_groups cut shrinks the remaining transits), win_cols is not cleared to [], leaving stale offset columns that become all-zero (LinAlgError: Singular matrix). There is also no guard against len(d) == 0, n_obs <= n_par, or the clipping loop (lines 122–125) dropping all observations of a win_col or g_val.

   notes/c1-full-sample-draft.md item 4 sets exclude_gated=True only for G < 13.5 (even though bright phases of stars with int_average_g > 13.5 also trigger gates: c1_tt_n_gated_ccd = 10 in the pilot), while src/c1_injection.py line 52 (star_setup, reused by src/c1_injection_fov.py) calls c1_fit.prepare(tr, ph) with exclude_gated=False. Dropping gated CCDs selectively removes the brightest/bluest pulsation phases of [12, 13) stars, so the injection must apply the exact same gate cut.

   Specific test: Align notes/c1-full-sample-draft.md items 4–6 to one exact primary model and per-star contrast formula (including cov(1, 2) and contrast chi2/dof / pull SD); separate the chromatic (|g_FoV1 - g_FoV2|) and flux (|k_FoV1 - k_FoV2|) falsification criteria in QUESTION.md v3; reset win_cols = [] when len(ok) == 0 and guard empty/low-DOF groups in c1_fit.fit_model(); pass matching exclude_gated to star_setup() and test [12, 13)-like truncated phase sampling in injection.

3. [MAJOR] Unchecked degeneracies for k_FoV and g_FoV2 (c_v * dnu zero-point offset, non-linear G/CTI residuals, matched FoV pairs, and shared dnu) (src/c1_time_tests.py lines 90–116; src/c1_fit.py lines 70–75; src/pc1_refit.py line 82; reviews/003-c1-pilot/response-r3.md Finding 4).

   Both FoVs illuminate the same AF CCDs in the same TDI readout direction, and WC1 (13.5–15.5) and WC2 (16.5–18.5) have separate ELSF and AGIS calibrations. Yet k_1 ~ -0.08 mas and k_2 ~ +0.08 mas appear symmetrically across all three G bands (13.5–15.5: -0.081 vs +0.084; 15.5–16.5: -0.089 vs +0.046; 16.5–18.5: -0.059 vs +0.065).

   Because C_G(G) is a monotonic quadratic in G, (nu(C_G) - nu_used) is strongly anticorrelated with x_i (1/F_i). Consequently:
   (a) An uncalibrated FoV-dependent constant chromaticity offset c_v * (nu_i - nu_used) (independent of cf_ij, e.g. from breaking the PSF-origin / geometric degeneracy between PFoV and FFoV[2]) projects almost directly onto k_1 and k_2—and global basic-angle/frame constraints can force opposite signs between the two FoVs.
   (b) Conversely, if a magnitude/CTI/AC-rate residual f_v(G) (Hernandez et al. 2026 Appendix B.2[3]) is non-linear in G (or linear in G vs 1/F) and cf_ij has a non-zero mean within FoV 2, f_v(G) can project onto g_2 (which has not been tested in c1_injection_fov.py since only k_true = 0 was injected).

   Three basic pilot checks from Attack 1–2 also remain unrun: (i) restricting fovoff to matched FoV 1 -> FoV 2 transit pairs (1.6–1.95 h apart, isolating identical epochs, scan angles, and clean-flag selection); (ii) splitting pc1_refit.design(d) column 5 (cf, ESA pseudo-colour dnu) per FoV (g_1 != g_2 with <nu> != nu_used creates a constant cf residual between FoVs); (iii) running fovoff with Fourier-2 and epoch colours.

   Also note regarding Attack 3: LOG.md already finds DR4's nu_eff_used_in_astrometry(bp_rp) has a 0.873x shallower local slope than Lindegren et al. (2021), which shifts both FoVs upward together (g_1 ~ 1.20, g_2 ~ 0.73), so g_1 ~ 1.05 under Lindegren's nu(BP-RP) does not independently prove g_1 = 1; only a FoV-2-specific error in colour_factor_al (scale error or extra noise in cf_ij causing attenuation) or an unmodelled FoV-2 residual correlated with cf_ij * dnu can lower g_2 alone.

   Specific test (run on the pilot before freezing Version 3):
   - Run fovoff on matched FoV 1 -> FoV 2 transit pairs (1.6–1.95 h apart).
   - Run fovoff with A0 column 5 (cf) split into two FoV columns (cf * 1_{FoV1}, cf * 1_{FoV2}).
   - Run fovoff with per-FoV 0.25-mag G-bin AL offsets (fov * 100 + q25_bin): survival of g_1 - g_2 ~ 0.4 rules out any arbitrary pure function of G (including 1/F, CTI, or magnitude bias) causing the g contrast.
   - Test dG (G_i - <G>) vs 1/F vs unscaled (nu_i - nu_used) per FoV in fovoff, and correlate per-star |k_1|, |k_2| with Delta(1/F) vs Delta nu (and mean bp_rp).
   - Inject g_true = 1 together with k_true = (-0.08, +0.08) (and linear-in-G) in c1_injection_fov.py to check g_1, g_2 stability, and run fovoff with Fourier-2 and epoch colours.

4. [MINOR] c1_fit.prepare() FoV validation and inconsistent G < 13.5 gating cut (src/c1_fit.py lines 47–51; notes/c1-full-sample-draft.md item 4).

   1 + ((transit_id >> 15) & 3) can produce 3 or 4 if bits 15–16 ever deviate from {0, 1}; assert or count ~d["fov"].isin([1, 2]). Dropping gate != 0 CCDs across all stars (with gated vs ungated reported per bin) avoids an artificial sample split at int_average_g = 13.5 when stars fainter than 13.5 still trigger gates near peak light.

5. [MINOR] Incomplete scenario range in c1_fov.py and figure-caption mismatches (src/c1_fov.py line 23; results/figures/c1_fov.png; results/figures/c1_time.png).

   src/c1_fov.py varies attenuation only across T3_resamp_g1 and TG_resamp_g1 (omitting T3_gauss, T6_gauss, T6_resamp included in c1_corrected.py).

   c1_fov.png plots the uncorrected fovoff stacks (0.975 vs 0.600) rather than the attenuation-corrected c1_fov.json values (1.049 vs 0.640); c1_time.png titles say "after 2017.9" while the vertical dashed line labeled "end of DR3 data" sits at 2017.4 and the plotted bins do not separate FoVs.

## What I checked and how

Code audit: Read QUESTION.md (Versions 2 and 3 DRAFT), notes/c1-full-sample-draft.md, LOG.md (2026-12-16 entries), reviews/003-c1-pilot/response-r3.md, src/c1_fit.py, src/pc1_refit.py, src/flare_fit.py, src/c1_colour.py, src/c1_time_tests.py, src/c1_injection.py, src/c1_injection_fov.py, src/c1_fov.py, and verify.py.

Independent recomputation (Python on input_file_0.md):

Recomputed all g, g_err, g_z1, k, k_err, k_z, gdiff, gdiff_err, gdiff_z, kdiff, kdiff_err, and kdiff_z values in results/c1_fov.json from results/c1_time_tests.json and results/c1_injection_fov.json across all four bands (all, 13.5-15.5, 15.5-16.5, 16.5-18.5): matched to < 1e-12 (g_1 = 1.0488 +- 0.0266, g_2 = 0.6405 +- 0.0251, dg = 0.4084 +- 0.0365; k_1 = -0.0805 +- 0.0060, k_2 = +0.0770 +- 0.0052, dk = -0.1575 +- 0.0080).

Verified c1_tt_gdiff_best_t0 (2018.3, |z| = 7.3432) and c1_tt_kdiff_best_t0 (2017.6, |z| = 4.2460) in results/c1_time_tests.json to < 1e-12.

Checked the 15 bundled rows of data/derived/c1_time_tests_fits.csv: confirmed fovoff_gdiff == fovoff_g_1 - fovoff_g_2 and fovoff_kdiff == fovoff_k_1 - fovoff_k_2 to < 3e-16, fovoff_kdiff < 0 in 15/15 rows, and fovoff_g_1 > fovoff_g_2 in 14/15 rows, with per-star gdiff_se / hypot(se1, se2) in 0.89–1.01.

Computed the inverse-variance weighted averages of fovera k and g across FoV 1 and FoV 2 from results/c1_time_tests.json (k_DR3_avg = -0.0059, k_post_avg = +0.0235, diff = -0.0294 mas).

Literature / datamodel verification (Google Search / Browse): Confirmed transit_id FoV bit decoding 1 + ((transit_id >> 15) & 0x03) (1 = preceding, 2 = following) against ESA Gaia documentation[4]. Checked Hernández et al. (2026, arXiv:2612.03167) on Gaia DR4 colour_factor_al = C_w, Cycle 4 ELSF/PSF chromaticity derivation, unexported non-linear chromaticity and magnitude-dependent terms (Sect. 2.1, 2.3), refocus events (Table 2), and coupled magnitude/AC-rate/colour calibration residuals across CCDs/FoVs (Appendix B.2)[1][3], plus Rowell et al. (2026, A&A 708, A174) PSF origin constraints[2].

## What I could not check

Raw epoch tables and full derived CSVs: Raw Gaia DR4 epoch_astrometry / epoch_photometry files, data/derived/c1_injection_fov_draws.csv, and rows 16–150 of data/derived/c1_time_tests_fits.csv are not in the bundle, so I could not inspect the distribution of colour_factor_al (cf) per FoV, CCD row, or window class, check chi2/dof or corr(k, g) per FoV directly, run verify.py end-to-end, or execute the pilot sensitivity tests (q25 per FoV, matched pairs, split dnu, fovera with FoV x WC offsets).

Independent ADS novelty sweep: Only web/arXiv searches were available (no NASA ADS API).

## Strongest alternative explanation

For the chromatic contrast (g_1 = 1.05 vs g_2 = 0.64), no coding or simulation bug in the bundle accounts for it, though an unmodelled FoV-2-specific residual correlated with cf_ij * (nu_i - nu_used) (or extra noise in FoV 2's colour_factor_al) must be ruled out by running fovoff on matched FoV 1 -> FoV 2 transit pairs and with per-FoV 0.25-mag G-bin offsets (q25). For the opposite-sign flux terms (k_1 = -0.081 vs k_2 = +0.077 mas), the strongest alternative to a pure flux/magnitude effect (1/F or CTI) is an uncalibrated FoV-differential zero-point in linear chromaticity, c_v * (nu_i - nu_used) with c_1 ~ -c_2 ~ +0.8 mas / um^-1 (arising if the ELSF/PSF origin or basic-angle calibration ties the two FoVs together at the mean primary colour), which is ~95% collinear with 1/F within a single RR Lyrae star; and for the mission-time step in k (and part of g), the strongest alternative is the shift in relative FoV 2 vs FoV 1 statistical weight between the DR3 and post-DR3 spans when fitting models without a FoV split.
