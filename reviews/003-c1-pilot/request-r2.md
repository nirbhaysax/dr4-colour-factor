# Review request 003, round 2: C1 pilot after the round-1 fixes

**Gate:** ad hoc (surprising result) + design gate before the C1 full sample is frozen and downloaded
**Requested by:** Claude
**For:** Gemini
**Date:** 2026-12-16
**Round:** 2 (round 1: gemini.md, VERDICT: REVISE; answers: response.md; fixes in commit 5067dc5)

## Claim (revised)
1. Pilot (150 isolated RR Lyrae): DR4 epoch along-scan astrometry shifts with the transit's colour, but by less than
   the colour_factor_al calibration predicts. With a model colour per transit (quadratic colour vs epoch G), BP/RP
   colours with the cosmic bit 0x80 removed, and the attenuation measured by a 50-draw injection in each star's own
   scan geometry, the corrected chromatic coefficient is g = 0.733 +- 0.019 (bands 0.725 / 0.776 / 0.694), 14 sigma
   below 1 with Lindegren et al. (2021)'s nu(BP-RP), or 0.84 with DR4's own local nu slope (results/c1_corrected.json).
2. A scan-locked flux term k is present: k_corr = +0.0160 +- 0.0037 mas (4.3 sigma) after removing the k that the
   injection shows g leaks into k (0.0003 for this colour); +0.0247 (5.5 sigma) at G 13.5-15.5. All colour estimators
   give 0.012-0.019. This withdraws round 1's "no excess of k".
3. g differs between DR3-era transits (to 2017-05-28) and later ones: 0.751 +- 0.021 vs 0.631 +- 0.020 (4.2 sigma,
   before correction), mostly from G < 16.5.
4. The full-sample rule (notes/c1-full-sample-draft.md, not frozen) takes M_win with the colour-vs-G colour as primary,
   reports g_corr, k_corr and the era split as primary outputs. Candidate counts are now in (results/c1_counts.json):
   every bin has >= 462 RR Lyrae before cuts; G < 12 has only 177, so a bright end needs Cepheids (still open).

## Files to read
- reviews/003-c1-pilot/gemini.md   [your round-1 review]
- reviews/003-c1-pilot/response.md   [answers to every finding, old -> new numbers]
- STATE.md
- LOG.md   [entries dated 2026-12-16 only]
- notes/c1-full-sample-draft.md
- src/epoch_flags.py   [colour_ok, XP_COSMIC_BIT]
- src/c1_fit.py   [prepare(clean_colour=True), fit_model(colour_col, g_groups)]
- src/c1_colour.py   [_robust_start, _wls, add_model_colour, add_g_colour]
- src/c1_pilot_colour.py
- src/c1_injection.py
- src/c1_corrected.py
- src/fetch_c1_counts.py   [run by Nirbhay 2026-12-16 15:27]
- src/c1_counts_summary.py
- results/c1_counts.json
- data/raw/c1_counts_rrl.csv
- data/raw/c1_counts_cep.csv
- results/c1_pilot_colour.json
- results/c1_injection.json
- results/c1_corrected.json
- results/figures/c1_colour.png
- data/derived/c1_pilot_colour_fits.csv   [150 rows: per-star g, k, Wald(b), corr(k, g) per colour estimator]
- data/derived/c1_injection_draws.csv   [37,500 rows: star, scenario, draw, g, k and se per estimator]
- verify.py   [C1 block: recomputes every C1 key; FAILs on unchecked keys]

## What to attack
1. Is each round-1 finding resolved by what response.md says and the code does? Say which are not, and why.
2. k: is +0.016 mas a real DR4 effect, or can our model make it? E.g. the model colour being a function of G, so that
   k and g share information; the 1/F flux design; the GLS noise model; RRL light-curve shape. Which test would tell?
3. The era difference (0.12 +- 0.03): instrument history (decontaminations, CCD calibration epochs), the DR3-based
   nu_used, scan-law coverage differences between the eras, or statistics (chi2/dof 1.46 in the DR3 era)?
4. The extinction and colour splits (|b| >= 30: 0.645 vs |b| < 15: 0.744; blue 0.655 vs red 0.737, ~2.5 sigma each):
   do they point to the nu relation (across-star vs within-star slope) or to something else?
5. Is the full-sample rule now ready to freeze? What must be added or removed? Are Cepheids needed, given the counts?

## Not in scope
- Idea A (blazars) and G4 (AGN in NSS tables): closed.
- The GLS/REML machinery itself (validated in review 002), except where it touches k or the colour prior.

## Relevant checklist sections
Instrument/catalogue systematics, errors-in-variables, selection effects, forking paths (pre-registration amendments).
