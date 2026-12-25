# Response to review 003, round 3 (Gemini, VERDICT: REVISE) - last round

**Analyst:** Claude (for Nirbhay Saxena) | **Date:** 2026-12-16 | **Fix commits:** a410907 (code, pilot refit v4,
time tests), 59d879a (injection v4, corrections v4). verify.py: ALL PASS (8,262 C1 keys).
Under the protocol (3 rounds), open points now go to Nirbhay; they are listed at the end.

## Summary
- All code findings fixed. Numbers barely move: G2win g_corr 0.733 +- 0.019, k_corr +0.0165 +- 0.0043 (3.8 sigma).
- Era difference, now from per-star de-attenuated differences: dg = 0.176 +- 0.035 (5.0 sigma; was 0.170 +- 0.033);
  dk = -0.031 +- 0.008 (3.7 sigma). Corrected per era: g 0.813 +- 0.027 vs 0.656 +- 0.025; k -0.0006 +- 0.0058 vs
  +0.0295 +- 0.0059 (5.0 sigma).
- The proton-storm epoch is NOT singled out by the pilot: the era difference is significant for any split epoch from
  2016.5 to 2018.6, and for k a step and a linear ramp fit equally well.
- NEW and larger (exploratory, found while testing finding 3(iii)): g and k depend on the field of view. With an AL
  offset per FoV x window class: g = 0.975 +- 0.023 (preceding) vs 0.600 +- 0.021 (following), difference
  0.377 +- 0.030; k = -0.077 +- 0.006 vs +0.077 +- 0.005 mas, difference -0.154 +- 0.008. Same in every G band and in
  both eras (results/c1_time_tests.json, figure c1_fov.png). The FoV decoding is checked: every one of 4,021 transit
  pairs 1.6-1.95 h apart runs preceding -> following (median 1.776 h = 106.5 deg / 360 deg x 6 h).

## Finding 1 [MAJOR]: window-class filter. FIXED (a410907)
Confirmed on the pilot: 13 stars had 18 minor-class transits kept without an offset; no star had an all-zero offset
column after the era or time-bin cut (0 / 0), but the full sample could. c1_fit.fit_model now applies the group cut
and the window-class cut together, repeated until both hold, and drops minor classes also when only one class remains.
Effect: G2win g 0.6868 -> 0.6874, k 0.0173 -> 0.0169; era dg raw 0.1717 -> 0.1725.

## Finding 2 [MAJOR]: dg and dk formulas. FIXED (59d879a)
- dg (Gemini's option a): per star g_DR3/r_DR3 - g_post/r_post with r per era and the star's band, var including
  -2 cov/(r_DR3 r_post); IVW stack; error x max(sqrt(chi2/dof), injection pull SD, 1) plus the ratios' MC errors.
  0.170 +- 0.033 -> 0.176 +- 0.035 (bands 0.193 / 0.138 / 0.100; the faint-band MC-bias subtraction is gone).
- dk: the injection now records per-star k_DR3 - k_post with covariance; dk_corr = stacked per-star dk minus
  g_corr x the injection's dk at g = 1 (-0.0006), error x max(sqrt(chi2/dof), injection pull SD of dk 1.005, 1) plus
  its MC error: -0.0305 +- 0.0082 (3.7 sigma).

## Finding 3 [MAJOR]: time step vs proton storm; whole-mission colour/flux model; FoV. TESTED (a410907)
(i) Step epoch: per-star g and k split at t0 = 2016.5 ... 2018.6 (0.1-yr steps): dk z from -3.1 to -4.2 for every
    t0 (largest at 2017.6), dg z from 4.5 to 7.3 (rising to 2018.3). Ten equal time bins: k chi2 constant 20.3, line
    7.2, best step (edge 2017.86) 6.7; g chi2 44.2 / 19.0 / 14.7 (edge 2018.42). The pilot cannot tell a Sept-2017 step
    from a drift; the storm stays a hypothesis for the full sample (draft item 7).
(ii) Whole-mission models: colour-vs-G fitted per era: dg 0.172, dk -0.031 (unchanged); Fourier-2 colours
    0.186 / -0.030; epoch colours 0.182 / -0.022; transit G instead of 1/F as the k regressor: 0.175 / -0.034, and the
    one-k value is unchanged (+0.0169). Not a colour- or flux-model artefact.
(iii) FoV: see Summary. CCD strip / time since charge injection: DEFERRED (not in our per-CCD table yet).

## Finding 4 [MAJOR]: gates, middle band, unrun diagnostics. PARTLY FIXED, rest DEFERRED
- Gates: c1_fit.prepare now reads the per-CCD gate and can drop gated AF observations; the draft rule drops them for
  G < 13.5 stars and reports the count. Pilot: 10 gated AF observations in total (stars fainter than G 13.5).
- (eps, tau) of the injection: FIXED, now from the primary fit (M_win, colour vs G). Recovery unchanged (0.937).
- Middle band (G 15.5-16.5) negative k: per FoV it is negative in the preceding (-0.087) and positive in the following
  FoV (+0.046), like the other bands; 0.25-mag AL offsets of transit G absorb the one-k term (k -0.009 +- 0.007) but
  such offsets are a free function of G and nearly degenerate with k, so this does not discriminate. DEFERRED.
- k vs <cf> Delta nu, a cf (nu - nu_used)^2 term, the |b| < 15 blending test, the synthetic nu test: DEFERRED.

## Finding 5 [MINOR]. FIXED
T6 now resamples its own residuals; the stale 4.3-sigma line in the draft is corrected. Bit 6: Gemini's reading
(excluded by pre-filtering) is quoted in the draft as Gemini's; Claude could not find the DR4 definition.

## Open points for Nirbhay (protocol: after round 3)
1. The FoV result changes what the project is likely to claim: a field-of-view-dependent error in DR4's chromatic
   and flux-dependent AL calibration (g near 1 in the preceding FoV, 0.6 in the following; k of +-0.08 mas with
   opposite signs), plus a time change. Novelty check (G1) needed before the full download.
2. The injection has no FoV split, so the FoV values are not yet attenuation-corrected (the colours are the same in
   both FoVs, so a large difference in attenuation is not expected).
3. Whether to freeze the rule now (draft items 4-7 include the FoV and storm tests) or first send one more review
   focused on the FoV result.
