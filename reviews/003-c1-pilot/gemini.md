<!-- Gemini (Google AI Studio) reply to reviews/003-c1-pilot/bundle_for_ai_studio.md, round 1, 2026-12-16 14:27 IST.
     Copied by Claude from the AI Studio page text (built-in browser) at Nirbhay's request; formatting (headings, list
     markers) restored, wording unchanged. -->
VERDICT: REVISE

## Findings

1. [MAJOR] Unfiltered BP/RP quality flags and non-robust outlier handling in colour-curve fitting explain the faint-m3 discrepancy and undercut confidence in the faint-end simulation (src/epoch_flags.py:63, src/c1_fit.py:32, src/c1_colour.py:33-94, src/c1_injection.py:45-60, data/derived/c1_pilot_colour_fits.csv)

   epoch_flags.clean_flux checks AF CCD photometry (phot_ccd_proc_flags[1:10] == 0), but neither c1_fit.prepare nor c1_colour.epoch_colour checks BP/RP flags (phot_ccd_proc_flags[10:12] or xp_ccd_info_flags). Consequently, c1_pilot_colour_fits.csv contains extreme outliers (chi2dof_noise_only up to 2475, sd_C_epoch up to 0.959 mag, s_extra up to 0.970 mag).

   In c1_colour.fit_curve and _wls, iteration 0 starts with s = 0.0 and fits unclipped WLS, then sets s = _extra_scatter(...) before clipping at 4 * sqrt(sC^2 + s^2). A single unflagged BP/RP outlier inflates s on iteration 0 and escapes clipping. With n_colour as small as 23 and 14/150 pilot stars failing PHASE_OK (rmsG_fourier6_over_amp >= 0.1, max 0.197), higher-order Fourier fits (m3, 7 parameters; m5, 11 parameters) overfit outliers or phase gaps (sd_C_model up to 0.690 mag).

   Larger fitted sd_C_model shrinks g_se, which gives those noise-dominated stars the largest weights 1 / g_se^2 in the inverse-variance stack and pulls g toward 0 while inflating chi2/dof (G 16.5-18.5: m2 0.577 +- 0.063, chi2/dof = 1.11; m3 0.366 +- 0.047, 1.28; m5 0.261 +- 0.040, 1.60). c1_injection.py does not reproduce this (0.834 for m3) because T3 bakes the smooth fit3 curve into C_true and signal. Choosing G2 after seeing m3 drop without fixing the cause leaves open whether faint T3_resamp (G2 ratio 0.830) omits real BP/RP outliers or period/Blazhko errors (particularly at G 18-19).

   Test to settle: (i) inspect the faint-band stars in c1_pilot_colour_fits.csv with top 1/g_m3_se^2 weights, sd_C_model > 0.25, s_extra > 0.2, or rmsG_fourier6_over_amp >= 0.1; (ii) filter BP/RP using DR4 BP/RP CCD flags, initialise s robustly (MAD-clipped before _extra_scatter), and compare unweighted/median g vs IVW g for m2, m3, m5, and G2.

2. [MAJOR] Claim 1 ("No excess of scan-locked (k) terms") and results/figures/c1_pilot.png panel b miss a positive stacked Mall_k, and c1_pilot_colour.py drops k and b when refitting with model colours (src/c1_pilot.py:88-93, src/c1_pilot_colour.py:39-67, data/derived/c1_pilot_fits.csv)

   c1_pilot.py evaluates g via its inverse-variance stacked mean (34 sigma), but evaluates k and b only via per-star p < 0.01 counts (4/150) and Spearman trends, never computing k_stack.

   In data/derived/c1_pilot_fits.csv, Mk_k is positive in all 15 of the first rows (overall mean +0.0671, median +0.0607), Mall_k has overall mean +0.0382, median +0.0325 (recomputing just the first 15 rows gives k_stack = +0.0248 +- 0.0093, 2.7 sigma), and c1_pilot.png panel b shows Mall_k / Mall_k_se visibly shifted positive relative to N(0, 1).

   Because RR Lyrae are bluer when brighter (C_i correlates with 1/F_i) and colour_factor_al has a non-zero mean per star, the attenuated epoch colour (g = 0.439) in Mall leaks unabsorbed chromatic shift into k. Conversely, if DR4 has a genuine flux-coupled AL bias k != 0, under G2 (C_G is a deterministic function of G, just like 1/F) g and k are separated only by transit/CCD variation in colour_factor_al. c1_pilot_colour.py discards k, b, corr(k, g), and Mg vs Mall comparisons.

   Test to settle: compute stacked Mall_k, Mall_b, corr(k, g), and Mg_g - Mall_g on the 150 pilot stars using G2 and m2. If k_stack vanishes under G2/m2, panel b was colour-attenuation leakage; if k_stack remains non-zero, DR4 has a real scan-locked flux shift that must remain jointly fitted and reported.

3. [MAJOR] g = 0.725 rests on a DR3 nu_eff(BP-RP) approximation and a misleading global OLS slope c1_nu_slope_ratio_dr4_over_lindegren, while the tight prior on p[5] can couple with nu_eff zero-point errors (src/c1_fit.py:21-22,52, src/flare_fit.py:46,78, src/c1_pilot_colour.py:77-88, src/c1_corrected.py:31)

   c1_fit.nu_from_colour uses the DR3 Lindegren et al. (2021) relation (g_corr = 0.725 +- 0.019, 14.5 sigma below 1), whereas c1_pilot_colour.nu_check() finds DR4's nu_eff_used_in_astrometry vs bp_rp has slope 0.862x Lindegren (g = 0.841), offset -0.0083 um^-1, and scatter 0.021 um^-1.

   nu_check() fits a single unweighted straight line across all 435 candidates despite naming the output *_slope_at_0p7 (-0.1843 vs the true analytic derivative of nu_from_colour at bp_rp = 0.7, which is -0.2391). Across candidates, bp_rp mixes intrinsic T_eff variation with Galactic dust reddening E(BP-RP), whereas within a single RR Lyrae star C_i varies via pulsation (T_eff and Balmer-jump changes at fixed dust extinction), so d(nu_eff)/d(BP-RP) along a pulsation cycle need not equal the across-star nu_eff_used vs bp_rp slope.

   In c1_fit.fit_model, column 5 (cf_ij, prior COLOUR_PRIOR_SIGMA = 0.085e-3) and column g (cf_ij * (nu_i - nu_used) * 1e-3) share the same cf_ij pattern. Any constant offset between nu_from_colour and DR4's true nu_eff (e.g. sd = 0.021) is partially resisted by the 0.085 prior on p[5] and can shift g.

   Test to settle: (i) refit pilot G2 with prior_sigma=None (or 100x looser) on p[5] to test Attack 1(b); (ii) compare g_G2 across low- vs high-extinction subsets (|b| > 30 deg vs |b| < 15 deg, or by mean bp_rp), fit a curved DR4 nu_eff_used(bp_rp) relation instead of a global line, and compute d(nu_eff_G)/d(BP-RP) by integrating DR4 passbands over stellar-atmosphere spectra across RRL temperatures (or DR4 xp_continuous_mean_spectrum) to isolate passband/relation mismatch from a genuine colour_factor_al error.

4. [MAJOR] Full-sample draft (notes/c1-full-sample-draft.md) omits Mwin from the primary model, relies on N_DRAWS = 10 T3 injections without MC/pull uncertainty propagation, and lacks controls/populations to make the result a clean DR4 calibration

   Window-class steps (Mwin) omitted from primary: 27.3% of pilot stars already span 2 g_class values (Mwin_n_offsets mean 0.273), and the draft bins [12, 13), [13, 14.5), [14.5, 16), [16, 17) straddle the WC0/WC1 (G = 13, 2D vs 1D windows) and WC1/WC2 (G = 16) transitions. Because RRLs vary by 0.5-1.2 mag, g_class correlates directly with G, 1/F_i, and C_i; leaving window=False (Mall) as primary lets any AL zero-point step between WC0/WC1 or WC1/WC2 bias k and g. Splitting g by g_class is listed only as secondary, yet WC-specific behaviour is central to interpreting colour_factor_al.

   Injection limitations (c1_injection.py:28, c1_corrected.py:24-27): N_DRAWS = 10 leaves sd / sqrt(10) up to 0.033 on ratio (~4% MC error in 16.5-18.5) ignored in c1_corrected.py. Moreover, in G 18-19 where pf/p1_o phasing fails more often, building T3 truth from period makes C_true flat/uncorrelated with G and can distort the G2 attenuation factor. c1_corrected.py inflates errors only by sqrt(chi2/dof) of the raw stack (1.044 at faint G), underestimating the pull_sd = 1.14-1.19 measured at g = 1 in c1_injection.json.

   Calibration interpretability & bin counts: [12, 13) will likely contain far fewer than 250 isolated RRLs with peak_to_peak_g > 0.5. Without a second, redder variable population covering G < 13 and overlapping 13-16 (e.g. isolated Classical Cepheids in vari_cepheid), plus DR3-era (<= 2017.5) vs post-DR3 splits (since nu_used comes from DR3), RRL-specific nu_eff(BP-RP) physics cannot be separated from DR4 colour_factor_al miscalibration or mission-time changes.

   Test to settle: (i) run Mwin vs Mall and joint per-g_class g fits on pilot stars crossing G = 16, plus DR3 vs post-DR3 time splits; (ii) raise N_DRAWS >= 50 in c1_injection.py, propagate MC SE and pull_sd, and verify G2 vs T3 injection agreement on PHASE_OK stars; (iii) query candidate counts in vari_rrlyrae ([12, 13)) and vari_cepheid (11-16) before freezing QUESTION.md.

5. [MINOR] Attenuation (~17% at faint G) and pull_sd = 1.14-1.19 at g = 1 in c1_injection.py are real statistical properties of noisy model regressors that are not propagated (src/c1_injection.py, src/c1_corrected.py)

   model, model2, and G2 all lose ~17-20% at 16.5-18.5 in c1_injection.py (T3_gauss_g1: 0.803, 0.803, 0.799) due to (a) finite-sample estimation variance ~(p/N) * (sC^2 + s^2) inside C_hat, (b) inverse-variance weight bias (draws/stars where noise inflates Var(C_hat) obtain smaller g_se -> larger weight 1/g_se^2 -> greater attenuation), and (c) bad-period stars where T3 is flat relative to G_tr, attenuating G2. At g = 1 (unlike g = 0, pull_sd = 1.02-1.03), the mismatch cf * (nu_true - nu_hat) enters the astrometric residuals and causes g_hat to fluctuate across colour-noise realisations beyond the conditional g_se, explaining pull_sd = 1.14-1.19.

   Test to settle: compare unweighted or true-weight stacks against IVW stacks in c1_injection.py, and stratify pull_sd by band so faint-end errors are scaled appropriately in c1_corrected.py.

6. [MINOR] Cause of 3-5x excess epoch BP-RP scatter at bright G (src/c1_colour.py:33-38, results/c1_pilot_colour.json)

   Answering Attack 4: this matches (i) ESA's documented DR4 Known Issue that epoch bp_flux_error and rp_flux_error are underestimated until ESA's magnitude-dependent error-renormalisation tables are applied; (ii) unapplied BP/RP quality flags (phot_ccd_proc_flags[10:12], xp_ccd_info_flags[0:2]); and (iii) larger BP/RP prism windows (~3.5" x 2.1" along scan vs ~0.7" AF) picking up orientation-dependent contamination from neighbours beyond the 3" gaia_source cut. Because G comes from the narrow AF window, G2 (E[C | G]) suppresses random BP/RP error and scan-dependent blending once outliers are robustly clipped.

   Test to settle: test whether (C - C_model)^2 correlates with scan_pos_angle mod 180 (blending) and check the residual ratio after applying ESA's DR4 error-renormalisation table and BP/RP CCD flags.

7. [MINOR] Minor reproducibility discrepancy and verify.py completeness (verify.py:153-208, results/c1_pilot.json, results/c1_pilot_colour.json)

   c1_pilot_g_stack (0.43867117) and c1_pc_g_epoch_all (0.43867096) differ by 2e-7 (different machine/BLAS order). verify.py recomputes C1 stacked means and ratios from the derived CSVs, but skips chi2dof, z1, spearman_*, c1_nu_*, and pull_sd (and does not fail if C1 keys are missed).

   Test to settle: add checks for chi2dof, z1, c1_nu_*, and pull_sd to verify.py, and verify A_colour sign against cat_pseudocolour - nu_eff_used on pc1_refit.csv to document the -1e3 convention explicitly.

## What I checked and how

Code audit: Read all listed files (QUESTION.md v2 + amendment 2026-12-16a, STATE.md, LOG.md 2026-12-16, notes/c1-full-sample-draft.md, src/c1_fit.py, src/c1_pilot.py, src/c1_colour.py, src/c1_pilot_colour.py, src/c1_injection.py, src/c1_corrected.py, src/flare_fit.py, src/pc1_refit.py, src/epoch_flags.py, src/fetch_c1_rrl_pilot.py, verify.py).

Independent recomputations from bundled tables/JSONs:

Recomputed c1_corrected.json headline G2 values from c1_pilot_colour.json and c1_injection.json: g_corr = 0.699704066 / 0.964780167 = 0.72524715 (matches 0.72524715), err_infl = (0.015617663 / 0.964780167) * sqrt(1.36142732) = 0.01888795 (matches 0.01888795), z1 = -14.546459 (matches), inverse = 1.3788403 (matches), dr4_nu_slope = 0.72524715 / 0.86197631 = 0.8413771 (matches).

Recomputed the analytic derivative of nu_from_colour(0.7) (-0.2391 um^-1/mag), identifying that c1_nu_lindegren_slope_at_0p7 = -0.1843 is a global OLS slope across all 435 candidates rather than local at 0.7.

Computed the inverse-variance stacked Mall_k of the first 15 rows of c1_pilot_fits.csv (+0.0248 +- 0.0093, 2.7 sigma) and inspected c1_pilot.png and c1_colour.png.

## What I could not check

Per-star raw epoch files (data/raw/c1_epoch_astrometry.csv, c1_epoch_photometry.csv, c1_rrl_candidates.csv, c1_rrl_pilot_sample.csv) and the full 150-row / 7500-row CSVs (only summaries and first 15 rows were bundled), so I could not re-run c1_fit.py or inspect individual outlier stars (sd_C_model = 0.690, s_extra = 0.970, rmsG >= 0.1), Mwin vs Mall per boundary star, or the exact Mall_k stack across all 150 stars.

Live Gaia DR4 TAP / DataLink / ESA error-renormalisation tables and gaiasupdate source code (only what was described in the bundle was visible).

## Strongest alternative explanation

The observed g_corr = 0.725 +- 0.019 (rather than 1.0) is most plausibly a combination of two systematic differences rather than a 28% calibration error in DR4's colour_factor_al: (1) Lindegren et al. (2021)'s DR3 nu_eff(BP-RP) formula overpredicts the effective-wavenumber variation per magnitude of BP-RP for DR4 pulsating RR Lyrae (0.86x slope already brings g to 0.84, and pulsation T_eff/Balmer-jump shifts differ from across-star reddening slopes); and (2) residual coupling in c1_fit.py between cf_ij, the 0.085e-3 prior on p[5], unmodelled window-class AL steps (Mwin), and the non-zero scan-locked k term seen in c1_pilot_fits.csv.
