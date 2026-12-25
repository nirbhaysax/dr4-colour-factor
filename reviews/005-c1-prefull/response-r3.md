# Response to review 005, round 3 (Gemini: REVISE, 1 MAJOR, 2 MINOR)

Round 3 was the last round under the review protocol; Nirbhay decides whether these answers close the review.

1. [MAJOR] Unguarded `.index` in c1_fov_tests.rx. **Fixed:** rx now skips any g group, g pair or k@v that the fit does
   not contain (same pattern as rec), so a star that keeps only one FoV after the cuts gives a row with the surviving
   FoV's terms and no exception. The "cz" and "czc" lookups need no guard: c1_fit.fit_model always keeps every
   extra column in `names` (c1_fit.py lines 135-136); an all-zero column makes the design rank-deficient, which
   fit_model turns into FitError (its guard()), so `fit()` returns None and the lookup block is skipped.
   Checked: a pilot star cut to FoV 1 only (after prepare(..., exclude_gated=True)) runs through one_star_safe and
   returns a row (fov_g_1 1.046, no fov_g_2, skip_gs = 1), with no exception.
2. [MINOR] "m2" not wrapped. **Fixed:** the order-2 model colour is built only when the period is finite, inside a
   try that catches FitError; on failure only "m2" is skipped (skip_m2 = 1) and the star's other fits are kept.
   Checked: a pilot star with pf = p1_o = NaN gives fov_g_1 0.993, skip_m2 = 1, and "fov", "fe", "cz" and "gs" filled.
3. [MINOR] Colour count on the wrong transit set, and FitError inside simulate. **Fixed both:** (a) star_setup now also
   counts, on the transits kept for astrometry (tids), those with finite C, sC > 0 and finite G, and raises FitError
   below 1 + 2 x max truth order + 3 (the same bar as the Fourier truths, which is stricter than the 10 suggested);
   (b) c1_injection_fov._run_star catches FitError from simulate per draw and writes the row with sim_failed = 1, so
   one bad draw neither stops the star nor the run. Checked: star_setup still accepts 150/150 pilot stars (with and
   without exclude_gated); a pilot star thinned to 16 colours and a normal star each give 5 scenario rows per draw
   with sim_failed = 0.

Not checkable in round 3, answered:
- (i) c1_injection_fov handling: item 3(b).
- (ii) c1_fit.fit_model and extra columns: item 1. `np.unique(d.transit_id)` is a subset of `flux.index` because
  prepare() builds d from transits that are in the photometry table (inner join on transit_id) before any cut.
- (iii) Single-bin run of c1_fov / c1_tests: **dry run done** on 8 pilot stars of one band (13.5-15.5), suffix
  _dryrun1bin, through c1_fov_tests (exclude_gated), c1_injection_fov (3 draws), c1_fov and c1_tests: it ran end to
  end; c1_fov wrote 598 keys, including c1_fov_fov_gdiff_<bin> for bins all and 13.5-15.5; c1_tests (44 keys)
  evaluated exactly those two bins; and every c1_ft_nskip_* and c1_injfov_*_n_fail count was 0. (Its pass flags are
  meaningless with 8 stars; the point was that nothing breaks with one band.) The outputs were kept out of results/ (moved to the gitignored
  scratch/ folder).
- (iv) LOG.md 2026-12-18 06:30 entry: in the repo at commit 7827960.

Strongest alternative: agreed; that is what the pre-registered _full_nssrv run tests, with per-type counts reported.
