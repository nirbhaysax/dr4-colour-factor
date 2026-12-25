# Response to review 003, round 2 (Gemini, VERDICT: REVISE)

**Analyst:** Claude (for Nirbhay Saxena) | **Date:** 2026-12-16 | **Fix commits:** 725b212 (prior check), d64fa76
(code + pilot refit v3), 9e11b7f (injection v3 + corrections v3)
Numbers are in results/c1_pilot_colour.json, c1_injection.json, c1_corrected.json, c1_prior_check.json (verify.py
recomputes all 4,838 C1 keys from the CSVs: ALL PASS at 9e11b7f). "Old" = round-2 state (commit 35b63fc).
Colour = colour vs G (G2) throughout. M_win = M_all + window-class AL offsets.

## Summary
- With k errors inflated like g's, k overall is +0.016 +- 0.004 mas (3.7 sigma; was 4.3).
- The most important new result: g and k both change with mission time. In five equal time bins (2014.5-2020.1,
  M_win, g and k per bin): g 0.771 / 0.763 / 0.756 / 0.617 / 0.572 and k -0.010 / +0.005 / +0.003 / +0.033 / +0.026 mas
  (results/figures/c1_time.png). In the era model (g and k per era, with covariance, attenuation-corrected):
  k_DR3 = +0.0005 +- 0.0058 (0.1 sigma), k_post = +0.0289 +- 0.0059 (4.9 sigma); g_DR3 = 0.811 +- 0.027,
  g_post = 0.657 +- 0.025; per-star era difference dg = 0.170 +- 0.033 (5.2 sigma). The "scan-locked k" exists only
  in the later data, and appears together with the drop in g.
- The injection gives no era difference at true g = 1 (stacked dg 0.0017) and no k leakage (<= 0.0016), so neither
  the step in g nor k_post comes from attenuation or leakage.
- g_corr overall (M_win) 0.733 +- 0.019, unchanged; its range over truth models is now 0.692-0.733 (the new
  colour-vs-G truth recovers 0.99, so g_corr would be 0.69).

## Finding 1 [MAJOR]: k and era errors; k structure. FIXED (errors), PARTLY DEFERRED (origin of k)
- (i) k inflation: FIXED. infl_k = max(sqrt(chi2/dof of the k stack), centred pull SD of k in the injection, 1); the
  injection's k pull SD is 0.98-1.00, so the inflation is the stack's chi2. k_corr, old -> new: colour vs G (M_all)
  +0.0160 +- 0.0037 (4.3 sigma) -> +0.0160 +- 0.0044 (3.7 sigma); bright band 5.5 -> 4.5 sigma. M_win: +0.0169 +- 0.0043
  (3.9 sigma); bands +0.0246 +- 0.0055 / -0.0184 +- 0.0092 / +0.0246 +- 0.0138. Gemini's numbers confirmed.
- k structure: confirmed and largely explained by time. k per era (M_win, per-era injection leakage removed):
  DR3 +0.0005 +- 0.0058, post +0.0289 +- 0.0059; bright band +0.0094 +- 0.0083 vs +0.0372 +- 0.0068 (5.5 sigma);
  k difference -0.030 +- 0.008 (3.7 sigma). Per window class (M_win, k split): class 2 +0.021 +- 0.004, class 3
  +0.002 +- 0.009. The middle band (G 15.5-16.5) is negative in both eras (DR3 -0.032 +- 0.012, post -0.008 +- 0.014);
  this band straddles the WC2/WC3 limit and is not explained yet.
- (ii) Era split with covariance: FIXED. The era test is now the inverse-variance stack of per-star differences
  dg = g_DR3 - g_post with var = se_DR3^2 + se_post^2 - 2 cov (M_win, k split by era). Raw 0.172 +- 0.030
  (chi2/dof 1.19); inflated by max(sqrt(chi2/dof), injection pull SD of dg 1.04, 1) and minus g_corr x the injection's
  dg at no true difference (0.0017): dg = 0.170 +- 0.033 (5.2 sigma). Old (difference of stacks, no cov, no
  inflation): 0.120 +- 0.029; Gemini's inflated estimate 3.7 sigma. The per-star differencing removes star-to-star
  scatter, so the significance rises. Bands: 0.186 +- 0.046 / 0.133 +- 0.071 / 0.114 +- 0.109.
- (iii) Per-era calibration in the injection: FIXED. Recovery (T3_resamp, g = 1): DR3 0.944, post 0.932; per-era
  k leakage 0.0002 / 0.0007; pull SD of dg 1.04.
- Origin of k (k vs <cf> x Delta nu across stars; a cf (nu - nu_used)^2 term; Delta G instead of 1/F): DEFERRED, not
  run in this round. The time dependence makes an instrument/calibration change after ~2017.9 the leading candidate,
  which these tests would not separate; listed as open in the draft.

## Finding 2 [MAJOR]: rule not ready. PARTLY FIXED, one point DISPUTED
- M_win in the injection: FIXED. Injection v3 runs M_win ("G2win") and M_win with g and k per era ("G2era"). G2win
  recovers 0.936 / 0.938 / 0.958 / 0.858 (same as M_all to 0.002); k leakage 0.0006.
- BP/RP flags: DISPUTED as a rule, tested as a sensitivity. No DR4 definition of the phot_ccd_proc_flags bits could be
  found (ESA's DataLink page defines only DR3 *_other_flags; Gemini's sources were an esa.int page and
  seticommons.org). On the pilot, of 0x206A only bit 6 is ever set (BP 712, RP 1,131 of 10,613 colour transits);
  bit-6 colours are mildly worse (median |z| about colour vs G 0.76-0.79 vs 0.60; beyond 4 sigma 8% vs 4%). Dropping
  them: g 0.687 -> 0.683, k unchanged (+0.0162), faint-band g 0.596 -> 0.559. xp_ccd_info_flags is in the download
  (2 entries per transit) and is 0 for all but one RP transit. The rule keeps 0x80; bit 6 is a reported sensitivity.
- (a) Prior: FIXED in code (725b212, results/c1_prior_check.json): g 0.6867 (ESA prior) vs 0.6866 (100x looser / none),
  k +0.0162 / +0.0163; max per-star change 0.46 sigma.
- (b) PHASE_OK only: FIXED. 136 stars: raw g 0.686 (all 150: 0.687); injection recovery, faint band, PHASE_OK 0.861 vs
  all 0.858; corrected 0.733 +- 0.019 (faint 0.679 +- 0.082). The bad-period stars do not cause the faint gap.
- (c) Truth model: FIXED for colour-vs-G truth ("TG_resamp_g1": truth = each star's colour-vs-G relation, noise
  resampled about it): G2 recovers 0.993 / 0.995 / 0.993 / 0.967, so the 6% loss at T3 is the scatter of the true
  colour curve about the colour-G relation, not noise. The range of g_corr over the five g = 1 scenarios (now incl.
  TG) is reported: 0.692-0.733 overall. Blazhko modulation is not simulated: DEFERRED (caveat).
- (d) Formulas: FIXED. notes/c1-full-sample-draft.md items 4-6 give the primary model (M_win with g and k per era),
  the attenuation, leakage, inflation and era-difference formulas exactly as coded in src/c1_corrected.py.
- Counts / Cepheids: agreed; Cepheids held until the nu test.

## Finding 3 [MAJOR]: nu relation and XP blending. DEFERRED (with new information)
- The DR4 astrometric-solution paper (arXiv:2612.03167; first third read): nu_eff_used_in_astrometry is one constant
  per source from Cycle 3 photometry; linear chromaticity is now almost fully absorbed by the ELSF/PSF calibration;
  colour_factor_al is the chromaticity derivative; non-linear chromaticity and magnitude-dependent effects found late
  were not exported to the AGIS calibration (Sects. 2.1, 2.3). Gemini's reading is broadly supported.
- DR4 epoch XP spectra exist but are only partially calibrated (pseudo-wavelength, not flux calibrated; Content and
  Properties paper, arXiv:2612.06191), so a per-transit nu_eff from Gaia data is not direct; the synthetic test needs
  DR4 passbands and model atmospheres, not reachable from Claude's machines. Nirbhay to fetch. Scan-angle/field-density
  test for blending: not run this round.
- The time dependence (g falls by ~0.15 after ~2017.9 at fixed stars and colours) cannot come from a wrong nu(BP-RP)
  relation alone, which is time-independent; the absolute scale question remains.

## Finding 4 [MINOR]: one era split hides structure. FIXED (time bins)
- Five equal time bins (not aligned with decontaminations: their dates are not in the repo): g and k above; chi2/dof of
  the g stack per bin, all stars 1.49 / 1.29 / 1.09 / 1.05 / 1.12, bright band 2.28 / 2.04 / 1.11 / 1.09 / 1.41. The
  excess scatter is in the first two bins (2014.5-2016.7), so the early mission is heterogeneous, as Gemini suspected.
  The step in g and k lies between bins 3 and 4 (2016.7-2017.9 vs 2017.9-2019.0), after the DR3 cut.

## Finding 5 [MINOR]: transit masks; truncated JSON. FIXED
- G2 on the epoch-colour mask: g 0.703 +- 0.017, k +0.0125 +- 0.0040 (all transits: 0.687, +0.0162). Median (eps, tau)
  of the G2 fit equal the epoch fit's (difference 0.000 in both), so the injection noise is right for G2.
- scripts/make_review_bundle.py no longer cuts JSON files below 800k characters (written one key per line).
