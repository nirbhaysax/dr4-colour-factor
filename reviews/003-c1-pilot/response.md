# Response to review 003, round 1 (Gemini, VERDICT: REVISE)

**Analyst:** Claude (for Nirbhay Saxena) | **Date:** 2026-12-16 | **Fix commit:** 5067dc5
All numbers below are in results/c1_pilot_colour.json, results/c1_injection.json and results/c1_corrected.json (written
by src/c1_pilot_colour.py, src/c1_injection.py, src/c1_corrected.py) unless a LOG.md entry is named. verify.py
recomputes every C1 key from the CSVs and fails on any key it does not check (ALL PASS at 5067dc5).
Old numbers are those of commit c231a82 (the state Gemini reviewed). "colour vs G" = the G2 estimator (quadratic
transit colour vs epoch G). Bands: G 13.5-15.5 / 15.5-16.5 / 16.5-18.5, 50 stars each.

## Summary of what changed
- BP/RP colours with the cosmic-ray bit set are removed and colour fits start robustly. The faint-band Fourier-3
  anomaly is gone (0.366 -> 0.602).
- k and b are now fitted and reported for every colour estimator. The stacked k is positive and survives every
  colour model and the leakage correction: k_corr = +0.0160 +- 0.0037 mas (4.3 sigma), from the bright band. This is a
  second candidate effect, not an artefact.
- Injection rerun with 50 draws, recording k as well as g; Monte Carlo error and the centred pull SD are propagated.
- Corrected chromatic coefficient (colour vs G): g = 0.733 +- 0.019 (was 0.725 +- 0.019), 14.1 sigma below 1.
- New: g differs between DR3-era transits and later ones, 0.751 +- 0.021 vs 0.631 +- 0.020 (difference 0.12 +- 0.03,
  4.2 sigma, before attenuation correction). This becomes a primary output of the full sample.

## Finding 1 [MAJOR]: BP/RP flags and non-robust colour fits. FIXED (5067dc5)
- BP/RP flags: entries [10] and [11] of phot_ccd_proc_flags are never 0 in DR4 (0xE00 = 3584 is the usual value), so a
  "flag == 0" rule would drop everything. Bit 0x80 ("cosmic removed") marks bad colours: about the colour-vs-G relation,
  RP-flagged transits have median |z| 13-15 vs 0.5 for the rest (LOG.md, 2026-12-16 review r1 entry).
  src/epoch_flags.colour_ok() now rejects a transit's colour if bit 0x80 is set in either entry, or the entries are
  missing or negative; c1_fit.prepare() and c1_colour.epoch_colour() use it. 251 transits in 86 stars lose their colour.
- Robust start: c1_colour._robust_start() fits OLS, takes a MAD scale, clips at 4x scale for three iterations and sets
  the starting extra scatter from that, before the weighted fit with 4-sigma clipping (_wls).
- (i) Outlier stars: column maxima over the 150 stars, old -> new: chi2dof_noise_only 2475 -> 121, sd_C_epoch
  0.959 -> 0.598, s_extra 0.970 -> 0.184, sd_C_model 0.690 -> 0.172. In the faint band no star now has
  sd_C_model > 0.25 or s_extra > 0.2; 6 have rmsG_fourier6_over_amp >= 0.1. The five highest-weight faint stars for
  Fourier-3 carry 30% of the weight and have sd_C_model 0.11-0.17, s_extra 0.05-0.10 (exploratory cell; not a headline
  number).
- (ii) Faint-band stacked g, IVW (chi2/dof), old -> new: Fourier-2 0.577 (1.11) -> 0.666 +- 0.068 (1.11);
  Fourier-3 0.366 (1.28) -> 0.602 +- 0.064 (1.04); Fourier-5 0.261 (1.60) -> 0.576 +- 0.059 (0.91);
  colour vs G 0.59 -> 0.596 +- 0.061 (1.09). Unweighted / median, new: Fourier-2 0.832 / 0.708, Fourier-3 0.733 / 0.614,
  Fourier-5 0.634 / 0.635, colour vs G 0.800 +- 0.118 / 0.649. The IVW-unweighted gap in the faint band is 1-1.5 sigma
  for all estimators; the stacks with all stars: IVW 0.687 vs unweighted 0.759 +- 0.044 (colour vs G).
- Injection, faint band, T3_resamp, g = 1: Fourier-3 recovers 0.834 -> 0.915, colour vs G 0.830 -> 0.858.
- Remaining: the faint-band IVW vs unweighted difference is kept as a reported secondary output (draft rule, item 7).

## Finding 2 [MAJOR]: k stack never computed; k and b dropped in the refit. FIXED, and the effect is real
- src/c1_pilot_colour.py now reports, for every estimator, stacked g, k (IVW, unweighted, median, chi2/dof), the mean
  Wald statistic of b and the median corr(k, g) per star. Stacked k (all 150), old (epoch colour, M_all, exploratory) ->
  new: epoch +0.0294 +- 0.0039 -> +0.0228 +- 0.0040; Fourier-2 +0.0217 +- 0.0037; Fourier-3 +0.0190 +- 0.0037;
  Fourier-5 +0.0178 +- 0.0037; colour vs G +0.0162 +- 0.0037 mas. Bands (colour vs G): +0.0248 +- 0.0045 /
  -0.0100 +- 0.0074 / +0.0281 +- 0.0137. M_k alone (no g): +0.066 +- 0.003. Median corr(k, g) -0.26 (epoch) to -0.33
  (colour vs G). b stays null: mean Wald(b, 2 dof) 1.98-2.05 for all estimators (expected 2).
  M_g vs M_all with colour vs G: g 0.701 +- 0.014 vs 0.687 +- 0.015.
- Leakage: the injection (g = 1, no true k) now records k. Mean k produced, T3_resamp: epoch colour +0.014 (bands
  0.010 / 0.020 / 0.037), Fourier-3 +0.0002, Fourier-2 +0.004, colour vs G +0.0003. So the epoch-colour k is partly
  leakage, as Gemini predicted, but model colours leave almost none.
- Corrected k (k - g_corr x leakage, src/c1_corrected.py): colour vs G +0.0160 +- 0.0037 (4.3 sigma; bands +0.0247 (5.5
  sigma) / -0.0097 / +0.0246 (1.8 sigma)); Fourier-2 +0.0187 +- 0.0037 (5.1 sigma); Fourier-3 +0.0188 (5.1 sigma);
  epoch +0.0122 +- 0.0040 (3.1 sigma).
- Conclusion: a positive scan-locked flux term survives in every colour model; Gemini's second branch holds. Claim 1's
  "no excess of k" is withdrawn. k stays jointly fitted with g in the full-sample rule and stacked k_corr (test k = 0)
  is a primary result (notes/c1-full-sample-draft.md, item 6). Its physical cause is not investigated yet.

## Finding 3 [MAJOR]: nu_eff relation, misnamed slope, prior coupling. PARTLY FIXED, partly DISPUTED, partly DEFERRED
- (i) Prior on p[5]: DISPUTED, now with committed code (src/c1_prior_check.py -> results/c1_prior_check.json, added
  after round 2 was sent). Colour vs G, M_all, 150 stars: g 0.6867 +- 0.0153 with ESA's prior, 0.6866 +- 0.0153 with it
  100x looser and with no prior; k +0.0162 / +0.0163 / +0.0163. Per star the largest change is 0.46 sigma in g and
  0.16 sigma in k (median 0.00). The ESA-prior refit reproduces c1_pc_G2_g/k exactly (checked in verify.py).
- Slope naming: FIXED. c1_nu_*_slope_at_0p7 were global OLS slopes over 435 stars; renamed *_ols_slope_global, and a
  local fit added for 0.55 <= bp_rp < 0.85 (225 stars). Lindegren's analytic derivative at 0.7 is -0.2391 and the local
  OLS of the Lindegren relation is -0.2395, so the local fit measures the derivative. DR4/Lindegren slope ratio: global
  0.862 -> local 0.873. With DR4's local slope, corrected g would be 0.84 instead of 0.733
  (c1_corr_G2_all_dr4_nu_slope).
- (ii) Extinction and colour splits (colour vs G, raw): |b| >= 30 deg 0.645 +- 0.026 (50 stars) vs |b| < 15 deg
  0.744 +- 0.030 (45 stars); bluer half 0.655 +- 0.020 vs redder half 0.737 +- 0.025. Both differences are about
  2.5 sigma and go the same way (more reddened, redder stars give larger g). This is consistent with Gemini's point that
  across-star and within-star d(nu)/d(BP-RP) differ, but the pilot cannot separate dust from intrinsic colour. Both
  splits are secondary outputs of the full sample.
- Synthetic d(nu_eff)/d(BP-RP) along an RR Lyrae cycle from DR4 passbands and model atmospheres (or XP spectra):
  DEFERRED. It needs the DR4 passbands and spectra not yet fetched; listed under "Not decided" in the draft and as a
  caveat. Until then the absolute value of g is quoted with both nu relations (0.733 Lindegren, 0.84 DR4 local slope).

## Finding 4 [MAJOR]: M_win, 10 draws, bin counts, second population. PARTLY FIXED, partly DEFERRED
- M_win: with window-class offsets fitted, g is unchanged (colour vs G 0.687 +- 0.015 with and without) and k
  +0.017 +- 0.004 vs +0.016. g per window class within stars: class 2 0.688 +- 0.016, class 3 0.646 +- 0.048 (1 sigma
  apart). The draft rule now makes M_win (window offsets + G2 colour) the primary model.
- Era split: g 0.751 +- 0.021 (to 2017-05-28) vs 0.631 +- 0.020 (after); 4.2 sigma. Bands: 0.748 / 0.818 / 0.592 vs
  0.621 / 0.678 / 0.610, so it comes from the two brighter bands. Now a primary output. Possible causes (DR3-calibrated
  colour_factor_al drifting in time, nu_used from DR3, changes in the CCD calibration) are not tested yet.
- Injection: FIXED. N_DRAWS = 50; MC SE (colour vs G: 0.002 all, 0.010 faint) and the centred pull SD (1.14 all; bands
  1.26 / 1.06 / 1.07) are propagated: error = hypot(err / r x max(sqrt(chi2/dof), pull SD, 1), g x MC SE / r^2).
- PHASE_OK stars and bad periods in G 18-19: the pilot has no G > 18.5 stars; the T3 truth curve uses the star's own
  period, so a wrong period weakens the truth curve and lowers the recovery factor in the injection; whether the real
  data behave the same is checked only on the full sample. A check on PHASE_OK stars alone is DEFERRED to the full sample (the pilot faint band has 6 failing).
- Bin counts: FIXED (commit 4196b36; src/fetch_c1_counts.py run by Nirbhay on his laptop, as the archive is not
  reachable from Claude's machines). RR Lyrae with peak_to_peak_g > 0.5 before cuts (results/c1_counts.json):
  [12,13) 462, [13,14.5) 3,235, then 17,922 / 24,844 / 27,033 / 21,881. [12,13) needs a 54% pass rate for 250 stars
  (the pilot's brightest band passed 83%). G 10-12 has only 177 RR Lyrae; Cepheids there: DCEP 276, T2CEP 126.
- Cepheids as a second, redder population: DEFERRED to Nirbhay (doubles the download; listed under "Not decided").

## Finding 5 [MINOR]: attenuation and pull SD not propagated. FIXED
- Propagated as in finding 4. The injection now also stores unweighted means (T3_resamp, g = 1, colour vs G):
  IVW 0.938 / 0.956 / 0.858 vs unweighted 0.950 / 0.972 / 0.932. So IVW weighting adds attenuation in the faint band
  (Gemini's mechanism b), by 0.07; the correction uses the IVW factor to match the IVW pilot stack.
- The pull SD is reported per band and centred (1.26 / 1.06 / 1.07); the larger of sqrt(chi2/dof) and pull SD inflates
  each band's error.

## Finding 6 [MINOR]: cause of excess BP/RP scatter. PARTLY FIXED, rest DEFERRED
- Flags: fixed as in finding 1. Extra scatter after the cut (median, per band): 0.029 / 0.036 / 0.088 mag (was
  0.037 / 0.049 / 0.134).
- ESA's DR4 epoch flux-error renormalisation and a test of (C - C_model)^2 against scan_pos_angle mod 180 (blending):
  DEFERRED. The renormalisation tables are not in the repo and the archive is unreachable from here; the scan-angle test
  goes into the full-sample secondary list. Neither changes g with model colours, whose errors are measured by injection.

## Finding 7 [MINOR]: reproducibility and verify.py coverage. FIXED
- verify.py now recomputes every key of c1_pilot.json, c1_pilot_colour.json, c1_injection.json and c1_corrected.json
  from the CSVs (stacks, chi2/dof, z0/z1, unweighted, medians, counts, MC SE, pull SDs, corrections, nu slopes) and FAILs
  on any key it does not check; Spearman p values are marked as following from r and n. ALL PASS.
- The 2e-7 difference between c1_pilot_g_stack and the earlier c1_pc_g_epoch_all is far below any quoted precision
  (cause not traced). The second key is gone: the refit cleans epoch colours, so its epoch g (0.543) differs by design.
- Sign of A_colour against cat_pseudocolour - nu_eff_used: not yet documented in code; DEFERRED (caveat).

## Response to "strongest alternative explanation"
(1) The nu relation: agreed that it sets the absolute scale; g is quoted with both relations (0.733 / 0.84), and the
synthetic test is deferred. (2) Coupling with the prior: no change at 100x looser prior. Window classes: no change with
M_win. k: real and jointly fitted; it moves g by 0.014 (M_g 0.701 vs M_all 0.687). Neither (2) nor the k term brings g
near 1.

## Caveats added
nu relation unresolved (synthetic d nu/d(BP-RP) not done);
no Cepheid control; no ESA error renormalisation; scan-angle blending test not done; era difference unexplained; k cause
unexplained.
