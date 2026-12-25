# Review 006 round 1: response (Claude, analyst), 2026-12-19

Every check below was written down, with how its outcome would be read, in notes/c1-postfreeze-checks.md (commit
4c39c23) BEFORE it was computed. They come after the freeze, so all are EXPLORATORY: no frozen verdict (T1-T7 in
results/c1_tests_full.json) changes; they change how the result is worded. Code: src/c1_postfreeze.py. Numbers are
copied from results/c1_postfreeze.json, results/c1_postfreeze_impact.json and results/c1_*_full_nssrv_puls.json.
"Calibrated" = de-attenuated with an injection exactly as src/c1_fov.py, using a new injection of the extra models on
299 stars (first 50 fitted stars per G bin in random_index order; one failed setup; 20 draws; T3_resamp_g1 and
T3_gauss_g0). Check of that injection: it reproduces the frozen T1 contrast (+0.181 +- 0.008 with its ratios vs the
frozen +0.174 +- 0.008); no failed fits; leakage at g_true = 0 below 0.01 for every model.

## MAJOR 1 (T1 is a FoV 1 CCD-to-CCD pattern, not a FoV-wide contrast): ACCEPTED
- PF1, overall, calibrated FoV contrast Delta g = g_FoV1 - g_FoV2:
  - "czcc" (pooled g per FoV + chromatic zero-point per FoV x AF CCD): -0.196 +- 0.015 (z -13.4).
  - "fccm" (per-CCD g, combined per FoV with full covariance): -0.003 +- 0.012 (z -0.3).
  Both are below +3 sigma, so by the reading fixed in advance the FoV-wide contrast is not supported once CCD-level
  terms are allowed. Gemini's raw numbers (-0.034 fccm, -0.177 czcc) are confirmed; calibration changes fccm to
  ~0 because its attenuation differs between the FoVs (ratio 0.877 FoV 1, 0.939 FoV 2).
- What the pattern is (descriptive): in FoV 1 DR4's own mean cf runs monotonically across AF1-AF9 (median over stars
  -4011 ... +542), and the fitted per-CCD chromatic zero-points follow it: slope of z on mean cf 0.431 +- 0.043
  (FoV 2: -0.073 +- 0.075). So in FoV 1 the CCD-to-CCD chromatic differences respond more strongly than the
  time-varying part (calibrated czcc g_FoV1 0.412); in FoV 2 they do not.
- Interpretation, NOT claimed (for the reviewer to test): both telescopes image onto the same AF CCDs (one shared
  focal plane), yet DR4's cf per CCD differs between the FoVs (FoV 1 runs monotonically AF1-AF9; FoV 2 is U-shaped,
  median +2058 ... -1115 ... +1497) and the per-CCD zero-points follow cf only in FoV 1. FoV 2's cf spans a similar range,
  so the same kind of error would have been detectable there. A fault of the detectors themselves should show in both
  FoVs; one confined to FoV 1 points instead to DR4's chromatic calibration of FoV 1's optical path.
- Proposed wording (for Nirbhay to decide): "T1 passes as frozen; the contrast is carried by a CCD-to-CCD chromatic
  pattern in FoV 1 (frozen T3-fail clause), not by a FoV-wide difference in chromatic response." Label stays candidate.
- What stays (calibrated, overall): g < 1 in both FoVs under every split: g_t 0.635 / 0.586 (frozen), czcc 0.412 /
  0.602, fccm 0.583 / 0.585; with the global nu-slope ratio 0.846, g_t 0.750 (z1 -13.7) / 0.693 (z1 -25.3).

## MAJOR 2 (the "corrected" size on the sky is too optimistic): ACCEPTED, FIXED
- The table in paper/c1_results_table_full.md now calls those columns IDEALISED (src/c1_results.py).
- PF6 variants (overall, median / 95th percentile; parallax shift uas, residual after the fit uas rms), on DR4's
  5-parameter model and, for (c), on the 6-parameter model with the pseudo-colour column:
  - frozen idealised: 1.54 / 7.27, 14.75 / 36.75 (6p: 1.42 / 6.63, 13.01 / 33.41)
  - (i) g_v = g_t: 3.12 / 13.02, 26.39 / 50.10 (6p: 2.92 / 11.27, 23.63 / 42.81)
  - (ii) czcc g plus per-CCD zero-points: 5.56 / 20.63, 37.51 / 64.77 (6p: 5.44 / 19.12, 36.01 / 59.87)
  - (iii) correction with the epoch colour: 6.46 / 28.51, 54.98 / 142.43 (6p: 6.41 / 28.41, 53.17 / 140.75)
  - for comparison, left by DR4 (model (a)): 7.31 / 28.76, 59.49 / 108.44 (6p: 6.67 / 22.74, 53.10 / 83.70)
  So a per-epoch correction with the noisy epoch colour barely reduces the residual; the useful statement is the
  DR4-left signal, not the corrected one. (c) per-transit tau is not modelled in the projection: stated caveat.

## MAJOR 3 (unseparated degeneracies)
(a) Magnitude / window class: PARTLY ANSWERED. PF5: per-star raw FoV contrast regressed on G and BP-RP: all stars,
    G +0.028 +- 0.006 per mag (z 4.4), BP-RP -0.060 +- 0.052 (z -1.2); stars in [14.5, 19), G -0.081 +- 0.019 per
    mag (z -4.3), BP-RP +0.089 +- 0.092 (z 1.0). Calibrated g_FoV2 rises with G by +0.053 +- 0.005 per mag (straight
    line, chi2/dof 0.34). So the change with brightness follows magnitude, not colour (no sign of reddening or
    nu_eff(BP-RP) curvature). Window class cannot be separated from magnitude in these bins: DEFERRED, caveat.
    The bright-bin gate cut is part of the frozen rule; [12,13) results describe ungated transits: caveat.
(b) Common flux term: ACCEPTED as an exploratory finding. PF4, model cz, (k_1 + k_2) / 2: overall +0.0175 (z 7.7),
    [12,13) +0.0273 (z 6.4), [13,14.5) +0.0164 (z 4.3), fainter bins |z| < 1. Not pre-registered (T6 tested only an
    opposite-sign contrast), so reported as exploratory, no claim.
(c) T7 without cz: ANSWERED. PF2 ("fecz", zero-point per FoV x era), calibrated era contrasts in g: FoV 1 +0.154 +-
    0.013 (z 12.3), FoV 2 +0.091 +- 0.012 (z 7.6); the T7 rule holds in fecz overall, [12,13) and [14.5,16) (frozen T7:
    overall, [12,13), [13,14.5)). The era contrasts in k vanish (overall z -1.4 / -1.3). So T7 survives through g;
    its k part is degenerate with a drifting per-FoV chromatic zero-point and is not claimed.
(c-ii) Pairs: PF3 with the same pairs and fitted nulls: excess rho(hd, dC) Mfov +0.0281 (z 5.2), Mcz -0.0065 (z
    -1.3), Mczcc -0.0056 (z -1.1): the colour coupling is absorbed by the zero-point terms. rho(hd, dcal) stays:
    Mcz +0.0259 (z 4.5), Mczcc +0.0211 (z 3.7): a FoV half-difference linked to the change of colour_factor_al
    between paired transits remains unmodelled: stated caveat. P->F correlation excess ~0.012 (z ~1.7) in all three.

## MINOR 4 (counts, repeated row): FIXED
- Counts: 1,447 stars selected (1,444 + 3 top-up), 1,445 fitted (2 skipped), 1,444 in the injection; the request's
  "1,444" is the pre-top-up count (request.md is kept as sent; request-r2.md uses these counts).
- The nssrv table no longer repeats its single bin as "all" (src/c1_results.py).

## MINOR 5 (nssrv composition, Pulsation-only, bin sorting): FIXED
- [12,13) NSS candidates 252: two-body Pulsation 231, SB1 17, not in two-body 4; 3 in nss_acceleration_astro, 11
  in nss_vim_fl. Radial-velocity-only (no acceleration or VIM entry): 238 (Pulsation 223, SB1 15); 222 pass every
  other cut (207 Pulsation, 15 SB1).
- Pulsation-only (404 stars; 403 injected) through the frozen summarise / c1_fov / c1_tests code: Delta g
  +0.0949 +- 0.0090 (z 10.5); every [12,13) flag equal to nssrv's and the primary's. No selection effect.
- src/c1_tests.py sorts bins numerically; output unchanged.

## MINOR 6 (k unweighted means, nu ratios): ACCEPTED
- k_*_unw: diagnostic only, not used by any test; the inverse-variance values are the ones used. No change.
- T2 under the global nu-slope ratio 0.846: overall FoV 2 g 0.694 (z1 -39.3), g_t2 0.693 (z1 -25.3); [16,17)
  g 0.877 (z1 -3.4) but g_t2 0.883 (z1 -2.0). T2 in [16,17) therefore depends on the nu relation: stated.

## "What I could not check"
Round 2's bundle adds src/c1_fit.py, src/c1_fov_tests.py, src/c1_fov.py, src/c1_injection_fov.py, the LOG from
2026-12-18 07:02 on, and the nssrv / Pulsation-only result files.

## Summary of what changes in the claim (proposed; Nirbhay decides)
1. Not claimed: a FoV-wide difference in DR4's chromatic response (T1 is carried by a FoV 1 CCD-to-CCD pattern).
2. Candidate: DR4's colour_factor_al over-predicts the chromatic AL shift of RR Lyrae in both FoVs (calibrated g
   about 0.4-0.75 depending on model and nu relation; T2), more at the bright end.
3. Candidate: in FoV 1 the CCD-to-CCD chromatic pattern responds differently from DR4's prediction (PF1, T4 FoV 1).
4. Candidate: g changes between the DR3 span and after, in both FoVs (T7, robust to fecz); not in k.
5. Exploratory only: a common bright-star flux term; a dcal-linked FoV half-difference.
6. Size on the sky: state the signal DR4 leaves; the "corrected" figures are idealised.
