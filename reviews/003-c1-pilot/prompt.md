You are an independent referee for an astronomy analysis. Your job is to find what is
wrong, not to be encouraging. Do not edit, create or delete any files except the reply
file if you are asked to write one.

Read every file listed under "Files to read". Rebuild the argument yourself from the
code and data rather than trusting the claim's wording. Try to break the claim:
alternative astrophysical explanations, selection effects, instrument or catalogue
systematics, crossmatch errors, wrong units, epochs or sign conventions, coding bugs,
and statistical problems (multiple testing, look-elsewhere, small N, unmatched
controls). If you can, recompute at least one headline number independently and say
whether it matches.

Reply in exactly this format:
VERDICT: APPROVE  or  VERDICT: REVISE  or  VERDICT: REJECT
## Findings
Numbered. Each: [BLOCKER|MAJOR|MINOR], where (file and line, or which number), what is
wrong, and the specific test that would settle it.
## What I checked and how
## What I could not check
## Strongest alternative explanation
If you found nothing wrong, say what you tried. No praise, no summary of the claim.
APPROVE means no BLOCKER or MAJOR findings remain.
---
# Review request 003: C1 pilot, colour-noise attenuation of g, and the full-sample plan

**Gate:** ad hoc (surprising result) + design gate before the C1 full sample is frozen and downloaded
**Requested by:** Claude
**For:** Gemini
**Date:** 2026-12-16
**Round:** 1

## Claim
1. Pilot (150 isolated RR Lyrae, QUESTION.md version 2 + amendment 2026-12-16a; results/c1_pilot.json): DR4 epoch
   along-scan astrometry shifts with the transit's colour. The chromatic coefficient g of src/c1_fit.py (1 = the
   colour_factor_al calibration predicts the shift exactly) is 0.439 +- 0.013 stacked with the epoch BP-RP colour
   (34 sigma from 0). No excess of scan-locked (k) or sky-fixed (b) flux terms (4 and 0 stars at p < 0.01; binomial
   p 0.35). Pre-registered outcome: continue.
2. The pilot's band trend of g (0.56 / 0.39 / 0.11 for G 13.5-15.5 / 15.5-16.5 / 16.5-18.5) is mostly
   errors-in-variables attenuation, not physics. Evidence (results/c1_pilot_colour.json, results/c1_injection.json):
   - epoch BP-RP scatters about each star's own colour curve by 0.037 / 0.049 / 0.134 mag (median extra scatter beyond
     the flux-error prediction, which is only 0.008 / 0.014 / 0.032 mag; chi2/dof of the colours 14-24);
   - injecting g = 1 into each star's real scan geometry with colour noise resampled from its own residuals, the
     epoch-colour estimator recovers 0.78 / 0.46 / 0.27 (no false g at g_true = 0: |mean| <= 0.014);
   - with a model colour (quadratic colour-vs-G relation per star, c1_colour.add_g_colour), g = 0.700 +- 0.016
     (bands 0.70 / 0.75 / 0.59, chi2/dof 1.36 instead of 3.00), and the injection recovers 0.98 / 0.95 / 0.83 with it.
     Corrected for that: g = 0.725 +- 0.019 (inflated by sqrt(chi2/dof)), bands 0.71 / 0.79 / 0.71 (results/c1_corrected.json).
   - A Fourier order-2 colour vs phase gives the same (corrected 0.73 +- 0.02).
3. So the DR4 colour_factor_al x (nu_eff(epoch colour) - nu_eff_used) predicts 1/g = 1.38x the chromatic AL shift that
   RR Lyrae actually show (c1_corr_G2_all_inverse; g 14.5 sigma below 1, c1_corr_G2_all_z1), at all G in 13.5-18.5. Caveat on the absolute scale: DR4's own
   nu_eff_used vs catalogue bp_rp has a slope 0.86x that of the Lindegren et al. (2021) relation we use for the epoch
   nu (c1_nu_slope_ratio_dr4_over_lindegren); with DR4's slope g would read 0.84 (c1_corr_G2_all_dr4_nu_slope).
4. Full sample: proposal in notes/c1-full-sample-draft.md (not frozen).

## Files to read
- QUESTION.md   [version 2 section + amendment 2026-12-16a only; versions 1-1.1 are the dropped blazar idea]
- STATE.md
- LOG.md   [entries dated 2026-12-16 only]
- notes/c1-full-sample-draft.md
- src/c1_fit.py   [the per-star model; fit_model(colour_col=...)]
- src/c1_pilot.py
- src/c1_colour.py   [epoch colour errors, Fourier and colour-vs-G model colours]
- src/c1_pilot_colour.py
- src/c1_injection.py
- src/c1_corrected.py
- src/flare_fit.py   [_block_gls, _fit_noise: GLS + REML noise; the colour prior]
- src/pc1_refit.py   [ccd_table, design; colour_factor_al scaling x -1e3]
- src/epoch_flags.py
- src/fetch_c1_rrl_pilot.py
- results/c1_pilot.json
- results/c1_pilot_colour.json
- results/c1_injection.json
- results/c1_corrected.json
- results/figures/c1_pilot.png
- results/figures/c1_colour.png
- data/derived/c1_pilot_fits.csv   [150 rows: per-star fits M0..Mwin, Wald and p of b, k, g]
- data/derived/c1_pilot_colour_fits.csv   [150 rows: per-star g with each colour estimator, colour-noise diagnostics]
- data/derived/c1_injection_draws.csv   [7500 rows: star, scenario (truth, noise, g_true), draw, g and se per estimator]
- verify.py   [C1 block at the end: recomputes every stacked g and injection mean]

## What to attack
1. Is g < 1 real, or an artefact of our model? Candidates we have not excluded: (a) the nu_eff(BP-RP) relation
   (Lindegren 2021) vs what DR4 actually uses: slope ratio 0.86, offset -0.008 um^-1, scatter 0.021 (c1_nu_*); (b) the
   tight Gaussian prior on the pseudo-colour parameter (sigma 0.085e-3 in design units, as gaiasupdate) absorbing part of
   the chromatic term, since g's column has a non-zero mean over a star's transits; (c) colour_factor_al being defined
   for a different colour or chromaticity variable than epoch BP-RP; (d) correlation between colour and flux (RRL are
   bluer when brighter), so g could be taking a flux-dependent centroid bias that k should take (M_all fits both: is
   that identifiable?). Which tests would separate these?
2. The attenuation correction. The injection's "truth" is a smooth colour curve and the noise is either Gaussian or the
   star's own resampled residuals. Is the correction circular (truth built from the same noisy data)? Is "resamp" the
   right reference? Why do the model estimators still lose ~17% at G 16.5-18.5 in simulation, and is the per-star error
   underestimated (pull SD 1.14-1.19 at g = 1; 1.02-1.03 at g = 0)?
3. The real-data order-3 Fourier colour gives faint-band g = 0.37 (corrected 0.44) while the injection predicts it
   should behave like order 2 / colour-vs-G (0.58-0.59, corrected ~0.70). Something in real faint data is not in the
   simulation. Phase errors? Colour outliers? Which estimator should be primary, and is choosing colour-vs-G after seeing
   these numbers a forking-paths problem for the full sample (it will be frozen before the full download, and the 150
   pilot stars will be excluded from it)?
4. Why is the epoch BP-RP noise 3-5x larger than its flux errors say, even at G ~ 14? Is this a known DR4 epoch
   photometry property (e.g. BP/RP flux errors underestimated, crowding in the BP/RP windows, time offsets), and does
   it bias the colour-vs-G relation itself?
5. The full-sample draft: bins by window class, 250 per bin, pilot stars excluded, colour-vs-G primary with an
   injection-based correction per bin. What is missing to make the result interpretable as a calibration statement
   about DR4 (e.g. a second population such as Cepheids, a split by window class from per-transit g_class, the DR3 vs
   post-DR3 time windows)?

## Not in scope
- Idea A (blazars) and G4 (AGN in NSS tables): closed.
- The GLS/REML machinery itself (validated in review 002, G2), except where it touches the colour prior (attack 1b).

## Relevant checklist sections
Instrument/catalogue systematics, errors-in-variables, selection effects, forking paths (pre-registration amendments).
