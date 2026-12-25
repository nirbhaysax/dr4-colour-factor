# C1 full sample: rule details (2026-12-16, Claude)

**2026-12-17: the binding rule is QUESTION.md "Version 3, consolidated" (FROZEN 2026-12-17 13:23 IST). This file
holds the details it points to (items 1-3, 5, 7, 7a, 8); where the two differ, QUESTION.md wins.**

Status: proposal for review 003 and Nirbhay. It becomes binding only when copied, after review, into a new dated
QUESTION.md section before any full-sample epoch data are fetched. Numbers it relies on: results/c1_pilot.json,
results/c1_pilot_colour.json, results/c1_injection.json.

## What the pilot changed (numbers revised after review 003 round 1)
- The pilot's band trend of g with epoch colours (now 0.61 / 0.49 / 0.26 after dropping BP/RP cosmic-flagged colours;
  was 0.56 / 0.39 / 0.11) is mostly errors-in-variables attenuation: in a 50-draw injection in each star's own scan
  geometry, epoch colours recover 0.82 / 0.59 / 0.38 of an injected g = 1 (results/c1_injection.json).
- With a model colour (quadratic colour vs epoch G, "G2") g is 0.687 +- 0.015 (0.68 / 0.74 / 0.60); the injection
  recovers 0.94 / 0.96 / 0.86 of g with it, so corrected g = 0.733 +- 0.019 (0.73 / 0.78 / 0.69), 14 sigma below 1
  (results/c1_corrected.json). Fourier colours (order 2 or 3) give the same within 0.01.
- The scan-locked flux term k is not zero: corrected for the leakage of g into k (which the injection measures, 0.0003
  for G2), k = +0.016 +- 0.004 mas (round 1: 4.3 sigma; 3.7 sigma once k errors are inflated like g's, round 2), from the
  bright band. It is a candidate second effect, not an artefact of the colour model.
- g differs between the DR3-era transits and later ones: 0.751 +- 0.021 vs 0.631 +- 0.020 (G2, before attenuation correction; difference 0.12 +- 0.03,
  4.2 sigma). The era split becomes a primary output.
- So the primary estimator changes from epoch colour to a model colour, and the per-bin attenuation of whichever
  estimator is used is measured by injection and reported beside g.

- [r2] g and k change with mission time (results/c1_corrected.json, c1_pilot_colour.json G2tb; figure c1_time.png):
  per era (M_win, corrected) g 0.811 +- 0.027 (DR3 span) vs 0.657 +- 0.025 (after), per-star difference
  0.170 +- 0.033 (5.2 sigma); k +0.0005 +- 0.0058 vs +0.0289 +- 0.0059 mas (4.9 sigma). In five time bins the step
  lies between 2016.7-2017.9 and 2017.9-2019.0. The injection gives no era difference and no k leakage at g = 1.
  With k errors inflated like g's, the one-k M_win value is +0.017 +- 0.004 (3.9 sigma). So the era-split model
  becomes primary (item 4).

- [r3] Field of view (exploratory, results/c1_time_tests.json, figure c1_fov.png): with g and k fitted per FoV (and an
  AL offset per FoV x window class) g = 0.975 +- 0.023 in the preceding and 0.600 +- 0.021 in the following FoV, and
  k = -0.077 +- 0.006 vs +0.077 +- 0.005 mas; the same in every G band and in both eras. The one-k value is the near
  cancellation of two large, opposite FoV terms. The era step is not tied to the Sept 2017 proton storm by the pilot:
  the era difference is significant for any split epoch 2016.5-2018.6, and a step and a linear ramp fit k equally well.

## Proposed rule (revised 2026-12-16 after review 003 round 1; changes marked [r1])
1. Population: gaiadr4.vari_rrlyrae, peak_to_peak_g > 0.5 mag; same exclusions as the pilot (any NSS solution; any other
   DR4 source within 3 arcsec); no RUWE cut. The 150 pilot stars are EXCLUDED (they were used to choose the method).
   [r6, review 004 r3; corrected by QUESTION.md amendment 2026-12-17b] Only stars with finite
   nu_eff_used_in_astrometry and astrometric_params = 95 (as all 150 pilot stars; in DR4 the 31s have no nu_eff);
   c1_fit.prepare also raises FitError if nu_eff is missing (star skipped and counted).
2. Bins by int_average_g aligned with the AF window-class limits (WC0 / WC1 / WC2 near G = 13 and 16):
   [12, 13), [13, 14.5), [14.5, 16), [16, 17), [17, 18), [18, 19). 250 stars per bin in random_index order (first 250
   that pass); a bin with fewer takes all it has. [r1] Counts per bin (results/c1_counts.json, catalogue counts before
   the isolation/NSS cuts): 462 / 3,235 / 17,922 / 24,844 / 27,033 / 21,881. Only [12, 13) is tight: it needs a 54% pass
   rate, against 83% measured in the pilot's brightest band (13.5-15.5), so ~380 expected. Brighter than G 12 there are
   only 177 RR Lyrae in all, so G < 12 is reachable only with Cepheids (DCEP 276, T2CEP 126 at G 10-12).
3. [r1] Colour cleaning: drop transit colours with bit 0x80 in the BP or RP entry of phot_ccd_proc_flags
   (epoch_flags.colour_ok); model colours fitted with a robust (MAD) start (c1_colour._wls). [r2] Bit 6 is NOT cut
   (Claude found no DR4 definition; Gemini, round 3, cites DR4 software docs: 'excluded by pre-filtering'; on the pilot
   it marks mildly worse colours and dropping it moves g by -0.004); the bit-6
   cut is a reported sensitivity test. xp_ccd_info_flags is fetched and reported (all 0 on the pilot).
4. [r4: review 004 consolidated items 4-7; earlier versions in git] Models, per star, colour-vs-G transit colour,
   AL offsets per FoV x window class, all AF observations with a non-zero gate dropped for EVERY star (c1_fit.prepare(
   exclude_gated=True); counted per bin), group and window-class cuts as in c1_fit.fit_model (FitError -> star or
   group skipped and counted):
   (a) PRIMARY "FoV model": g and k fitted separately for the preceding (1) and following (2) field of view
       (src/c1_fov_tests.py "fov"), with per-star covariances.
   (b) "FoV x era model": g and k per FoV x era (DR3 span / after; "fe"), for the time tests within each FoV.
   (c) "FoV + zero-point model": (a) plus a chromatic zero-point term per FoV, (nu(C) - nu_used) x 1e-3 x [FoV = v]
       ("cz"), which on the pilot absorbs the FoV contrast in k.
5. Attenuation and leakage: src/c1_injection_fov.py on the full-sample stars with the same models (a), (b) and, [r5]
   since review 004 r2, (c) ("G2fovcz") and the same gate cut (--exclude-gated); a star whose setup or fit raises
   FitError is skipped and counted (c1_injfov_n_stars_skipped, ..._n_fail), 50 draws per star, scenarios T3_gauss_g0, T3_resamp_g1 (reference), TG_resamp_g1,
   T6_resamp_g1, T3_resamp_g1_kpm. Formulas exactly as src/c1_fov.py: per group g_corr = g / r, k_corr = k - g_corr
   k_leak, errors inflated by max(sqrt(chi2/dof), injection pull SD, 1) plus MC errors; contrasts from per-star
   de-attenuated differences g_a/r_a - g_b/r_b with var se_a^2/r_a^2 + se_b^2/r_b^2 - 2 cov/(r_a r_b), stacked by
   inverse variance, error x max(sqrt(chi2/dof), injection pull SD of the contrast, 1) plus the ratios' MC errors;
   k contrasts minus g_corr x the injection's stacked contrast at g = 1 (leakage).
6. Primary results (pre-registered from the pilot, found after the fact there; the full sample excludes the pilot):
   (i) CHROMATIC: Delta_g = g_FoV1 - g_FoV2 (model a), per G bin and overall; pilot: +0.409 +- 0.035 (de-attenuated).
       [r5] Kill: Delta_g < +3 sigma overall in the full sample (one-sided; de-attenuation already removes any FoV
       difference the injection makes at g = 1, whose raw value is reported as the method bias).
   (ii) g_FoV1 and g_FoV2 each vs 1 (with both nu(BP-RP) relations, Lindegren 2021 and DR4's local slope).
   (iii) FLUX / ZERO-POINT: Delta_k = k_FoV1 - k_FoV2 in model (a) and in model (c), both calibrated with the
       injection (src/c1_fov.py "fov" and [r5] "czfov"). [r5] Flux claim only if, in model (c), Delta_k <= -3 sigma
       and k_FoV1 < 0 and k_FoV2 > 0 (the pilot's signs in model (a)). If Delta_k vanishes in (c) but not in (a), report a FoV-dependent chromatic
       zero-point (pilot: c = +1.03 +- 0.15 and -1.30 +- 0.14 mas per um^-1), not a flux effect.
   (iv) TIME (secondary claim only if >= 3 sigma within EACH FoV [r5] with the same sign in both): era contrasts within FoV from model (b); pilot:
       Delta_g +0.128 +- 0.058 (FoV 1), +0.105 +- 0.048 (FoV 2); Delta_k -0.002 +- 0.013, -0.027 +- 0.010
       (de-attenuated, src/c1_fov.py).
7. Secondary (all from src/c1_fov_tests.py on the full sample): matched FoV-1 -> FoV-2 transit pairs; pseudo-colour
   column split per FoV; AL offsets per FoV x 0.25-mag G bin; Fourier-2 and epoch colours; transit G instead of 1/F;
   five time bins and the t0 scan within each FoV (step vs line; Sept 2017 proton storm at 2017.69); gate
   sensitivity; correlations of k and Delta_g with amplitude, colour, nu and flux spread; per-window-class g and k;
   the one-g-one-k M_win model and the round-2 era model (comparison with earlier results only); [r1] the DR4 local
   nu_eff slope. [r5, review 004 r2 finding 4] colour_factor_al per FoV and FoV x window class (mean, SD, within-
   transit SD, fraction > 0, correlation with nu - nu_used); g and k per FoV x AF CCD ("fcc"); model (c) with nu
   centred per star and FoV plus a common AL offset ("czc"); Spearman correlations of g_FoV1, g_FoV2 with SD(cf) and
   |mean cf| per FoV. (In model (c) the per-FoV g is the coefficient of the within-star deviation of cf from its
   per-FoV mean, since the zero-point term absorbs the mean part: (c) is the mean / deviation split of cf.)
7a. [r5] Driver: src/c1_fov_tests.py, src/c1_injection_fov.py and src/c1_fov.py take --sample, --exclude-gated and
   --suffix, count skipped fits per model and bin (c1_ft_nskip_<model>_<bin>) and gated observations per bin;
   smoke-tested on thinned pilot stars (tests/test_thin_stars.py). The full-sample loader (fetch script) is still to
   be written.
8. Stop/partial rule: run bins in random order of their stars; if the archive is unavailable for > 48 h, analyse what is
   complete per bin and say so.

## Not decided (for Nirbhay)
- [r1] A second population to separate RR Lyrae physics from a DR4 calibration error (finding 4): classical Cepheids
  (vari_cepheid, DCEP): 276 at G 10-12, 237 at G 12-13 (results/c1_counts.json). [r2] Gemini: hold until the synthetic
  nu_eff test is done.
- [r3] Whether the FoV result changes the question (a FoV-dependent chromaticity / flux calibration error in DR4 is
  a cleaner claim than an overall g); novelty check (G1) needed before more compute.
- Whether a theoretical d(nu_eff)/d(BP-RP) along an RR Lyrae cycle (passbands x model atmospheres, or DR4 XP spectra)
  is in scope before publication (finding 3(ii)); without it, g's absolute scale stays a caveat.
