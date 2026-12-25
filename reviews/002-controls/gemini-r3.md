VERDICT: REVISE

<!-- Gemini (Google AI Studio), review 002 round 3 (last round), 2026-12-15 19:35-19:38 IST, in a NEW AI Studio
     chat. Input: reviews/002-controls/bundle_for_ai_studio.md (built from commit fbd9b77 by
     scripts/make_review_bundle.py --round 3) plus pc2_controls.png and pc3_plavin_blazars.png. Copied from the
     AI Studio page text by Claude; the page rendered the maths as broken MathML, restored here as plain text
     (X_true b_true, rho, etc.) without changing any number or claim. -->

## Findings

1. [MAJOR] Item 3 (and root cause of Item 1): shift and drw red-noise nulls in src/flare_fit.py reuse raw y
   containing X_true b_true, leaking signal into the axial null statistics.

   Where: src/flare_fit.py:124-127 (_null stores raw y) and 167-189 (null_draws calls _gls_b with y for
   "shift" and "drw").

   What is wrong: When a real signal X_true b_true is present in y, regressing y on an independent or shifted
   red-noise light curve X_null yields b_null = rho b_true + e_null, where rho is the scalar regression
   coefficient of X_true onto X_null orthogonal to A0 (for ~70 transits and tau_DRW ~ 100-200 d,
   RMS(rho) ~ 0.2-0.3). Although E[b_null] = 0 as a vector, rho b_true lies along the same axis +-b_true.
   Because both Z_V and A are axial (invariant under b -> -b) and Z_V is self-normalised by
   sqrt(0.5 sum w_k^2), any jet-aligned signal leaks positively into Z_V(null) and A(null). Across the 32,000
   rows of pc2_kill_samples.csv, the median p_ZV_shift (0.0300) and p_ZV_drw (0.0370) are ~2x larger than
   p_ZV_sim (0.0165), directly causing shift and drw to fail Z_V in 10.8% of faint aligned_mixed_mis20
   samples (89.2% vs 95.2% for perm and 95.4% for sim). Worse, for high-SNR blazars (like PC3's J1058+0133 at
   wald = 7.24 and J1824+5651 at wald = 18.20), |rho| SNR ~ 2-5 will align almost every drw/shift draw with
   the jet and push Z_V(null) toward the ceiling sqrt(2N), artificially killing true high-SNR signals on Z_V.

   What the null residuals should be: Subtracting X_true b_hat alone (y - X_true b_hat) removes the signal
   leakage, but removes 2 degrees of freedom from y, shrinking Cov(b_null) by (1 - R^2) (~5-10%) and making A
   slightly anti-conservative. The exact null residual is

       y_null = y - X_true (b_hat - b*),   b* ~ N(0, C_b_hat),

   drawn per null draw (or per source), which cancels b_true identically under H1 while preserving any
   unmodelled astrometric red noise in the N - 8 orthogonal degrees of freedom and restoring null-hypothesis
   variance along X_true under H0.

   Test that settles it: Replace y in shift/drw with y_null above, recompute null_draws and pc2_kill_samples
   on pc2_pool and pc2b_pool, and verify that at nosignal p_ZV_drw < 0.04 remains ~0.04 while
   aligned_mixed_mis20 power matches perm/sim (~0.95).

2. [MAJOR] Item 1 (Ruling on faint-pool power 0.8565 < 0.90 and anti-conservative shift):

   Where: results/results.json (pc2_kill_avoided_aligned_mixed_mis20 = 0.8565);
   reviews/002-controls/response-r2.md item 1/1b; verify.py:114-116 (FAIL, exit 1).

   What is wrong: Faint-pool power in aligned_mixed_mis20 fails the committed >= 0.90 G2 gate (0.8565). In
   addition, shift is anti-conservative even at nosignal (6.2% pass rate at alpha_ZV = 0.04, +5 sigma above
   0.040, vs 3.8% perm, 4.2% drw, 4.5% sim) because np.roll(flux[order], k) creates an unphysical step
   discontinuity at the wrap-around index and draws correlated shifts from a single finite realization of
   ~70 transits.

   Explicit Ruling: Do not waive 0.8565 < 0.90, and do not drop red-noise protection simply to boost power.

   Primary path (bug fix, not goalpost-moving): Fix the H1 signal leakage in drw via
   y_null = y - X_true (b_hat - b*) (Finding 1), and drop shift (which is already demonstrably invalid at
   nosignal, 6.2% vs 4.0%, leaving p = max(perm, drw, sim)). Re-run pc2 / pc2b null_draws and
   sample_kill_tests and require python -I verify.py to exit 0 (power >= 0.90, all false-pass rates <= 0.06).

   Fallback path (Option a), if you freeze null_draws as-is or if power still fails < 0.90 after fixing
   y_null (and without enlarging N > 30 as in Option b): Accept G2 as failed for G > 17 and amend QUESTION.md
   before fetching any kill-test sample to either (i) restrict the primary kill-test sample to
   13.5 <= G <= 17 (where pc2b passes with 0.996 power), or (ii) declare in advance that a kill driven by
   G > 17 sources is inconclusive (power < 0.90 for mixed signals).

3. [MINOR] Item 2: Bright-pool errors are under-dispersed by 11.8-16.9% in realistic scan-aligned and
   bursty/non-stationary scenarios.

   Where: results/results.json (pc2b_std_z_scan = 1.1183, pc2b_std_z_bursty = 1.1688,
   pc2b_null_frac_wald_p05 = 0.0783); data/derived/pc2_calibration.csv (pc2b bursty_1.0 68% CI
   [1.136, 1.199]); QUESTION.md Amendment 2026-12-15b point 5(ii).

   What is wrong / Ruling: In pc2b (G in [14, 17]), stationary std_z is 1.081-1.090 (inside [0.9, 1.1],
   though CIs reach 1.121), whereas realistic bursty (non-stationary b + flares, matching J1824+5651) reaches
   1.169 (outside [0.9, 1.1]). Meanwhile pc2 (G 17-19) stays at 1.053 even in bursty. Per Amendment b,
   inflate cov_b for bright sources (G < 17) by 1.169^2 (errors by 1.17x; keep 1.0x for G >= 17). Critical
   implementation constraint: if you inflate cov_b on the observed fit, you must apply the same 1.17^2
   inflation to cov_b inside null_draws (drw/shift) and scale sim's simulated noise (ysim) by at least the
   bright-pool null factor 1.081 (conservatively 1.17); inflating observed cov_b without scaling sim noise
   would shrink A_obs relative to A_sim and make p_sim anti-conservative. With consistent scaling, Z_V and
   p_A_perm are invariant for all-bright samples (only down-weighting bright relative to faint sources in
   mixed samples), and bright-end power remains ~1.00.

   Test that settles it: Re-run pc2b kill-test sampling with cov_b inflated by 1.169^2 and sim noise scaled
   by 1.169 (or 1.081), confirming false-pass <= 0.06 and power >= 0.99.

4. [MINOR] Item 4: Plavin jet PAs are strongly sky-coupled (jetpa_rayleigh_p = 5.45e-16), and PC2 still
   lacks a sky-coupled real-PA test and high-RUWE coverage.

   Where: results/results.json (jetpa_axial_R = 0.0622, jetpa_dec_bins_max_R_sqrtn = 5.94,
   jetpa_ecl_bins_max_R_sqrtn = 4.86); src/pc2_injection.py:124-137.

   What is wrong / Ruling: The red-noise nulls (drw, sim) keep each jet PA on its true sky position, and
   scanaxis_1mas passes (0.013 / 0.007), protecting against noise coupled to the scan law. However,
   scanaxis_1mas used random jet PAs, so a sky-varying systematic b_sys(alpha, delta) that correlates with
   1/F (e.g. magnitude/PSF/window-class shift along the scan axis or ecliptic north) coupled with Plavin's
   Dec-dependent PA anisotropy has not been injected directly against real sky-matched Plavin PAs. In
   addition, the control pools require ruwe < 1.4 while the kill-test sample omits the RUWE cut.

   Test that settles it: Without redoing astrometric fits, run two extra pc2/pc2b sample scenarios pairing
   each control quasar with the nearest Plavin source's jet_pa (b along scan-axis and b along ecliptic
   north, 1 mas) to confirm false-pass <= 0.06; keep Amendment c point 5's Dec-band permutation check in the
   kill test, and report ruwe and rchi2 per source in the kill test.

5. [MINOR] Item 5: Sample Cut 4 gap in src/epoch_flags.py:clean_flux and downward tau_DRW bias in
   src/flare_fit.py:fit_drw.

   Where: src/epoch_flags.py:53-59 (clean_flux), 40-41 (transit_ok); src/flare_fit.py:136-153 (fit_drw);
   data/derived/pc2_pool.csv (drw_tau_d median 85.9 d vs injected 200.0 d).

   What is wrong: ccd_ok, transit_ok, x re-normalisation after clipping, REML boundaries (eps = 0, tau = 0),
   and verify.py independence fixes match the cited sources and amendments. However,
   epoch_flags.clean_flux(ph) checks transit_proc_flags only "if 'transit_proc_flags' in ph" and never checks
   multipeak, blended, or obs_time_bary_corr. If EPOCH_PHOTOMETRY lacks those astrometric columns, calling
   clean_flux(ph) alone during Sample Cut 4 (Q95/Q5 >= 2) will not enforce the transit-level clean-epoch
   rules of Amendment c point 3 (even though flare_fit.fit later intersects with d["transit_ok"]). Also,
   transit_ok checks .str.lower().eq("true"), which would miss integer/short boolean encodings ("1"/"t").
   fit_drw subtracts m.mean() before ML optimization rather than profiling/marginalising the unknown mean,
   producing the classic ~2x downward bias in tau_DRW (pc2_pool.csv median 85.9 d vs injected 200.0 d),
   making drw light curves slightly less red than the underlying DRW.

   Test that settles it: Ensure Sample Cut 4 joins/intersects clean_flux(ph) with EPOCH_ASTROMETRY transit_ok
   before computing Q95/Q5, verify raw CSV boolean encoding of multipeak/blended, and optionally profile the
   mean out of fit_drw's OU likelihood (or verify on pc2_pool that drw calibration holds for tau ~ 200-500 d).

## What I checked and how

Code audit: Read reviews/002-controls/gemini-r2.md, reviews/002-controls/response-r2.md, QUESTION.md (v1,
v1.1, Amendments b and c), src/flare_fit.py, src/epoch_flags.py, src/pc2_injection.py, src/pc3_plavin.py,
src/run_controls.py, and verify.py line by line. Verified round-2 fixes: alpha_ZV = 0.04, distinct scenario
seeds, n_samples = 2000, n_perm_loo = 2000, exact REML (eps=0, tau=0) boundary candidates, x
re-normalisation over surviving unclipped transits, scan_1.0 eigenvector orientation (evecs[:, 1]),
bursty_flux 1.7x ramp (0.74 + 0.52 * frac), and removal of verify.py self-comparisons on PC3.

Independent recomputations from derived CSVs and results/results.json:
- Recomputed PC3 J1824+5651 DR4 from data/derived/pc3_summary.csv (bE = -1.68808223, bN = -4.07221558,
  jet_pa = -159.0 deg): b_par = 4.40669533 mas, b_par_err = 0.24213199 mas, dpa = +1.515794 deg,
  rchi2 = 722.93504169 / (665 - 8) = 1.10035775, and J1058+0133 DR4 rchi2 = 427.20742245 / (442 - 8) =
  0.98434890; all match results.json to 7 digits.
- Recomputed jetpa_rayleigh_p = exp(-9086 * 0.0621938^2) = 5.4525e-16 from jetpa_n and jetpa_axial_R;
  matches results.json (5.452301e-16).
- Checked pc2_kill_samples.csv column medians across all 32,000 rows, pc2_calibration.csv against
  results.json, and pc2_pool.csv / pc2b_pool.csv summaries (n_clipped max = 0, drw_tau_d median 85.9 d).

Figures: Checked pc2_controls.png and pc3_plavin_blazars.png against pc2_calibration.csv, pc3_summary.csv,
and results.json; all plotted points, CIs, threshold lines (0.06, 0.90, [0.9, 1.1]), slopes, and titles
match the derived tables.

## What I could not check

Could not execute run_controls.py or verify.py or inspect data/raw/* (pc1_*, pc1b_*, pc3_*,
jetdir_plavin2022_table2.tsv, rfc_2026d_cat.txt), src/pc1_refit.py, src/rfc.py, or pc2_null_draws.npz (not
included in the bundle).

Could not inspect per-scenario rows of pc2_kill_samples.csv beyond the first 15 rows (nosignal) and global
column summaries, nor verify the raw column list of DR4 EPOCH_PHOTOMETRY (whether transit_proc_flags is
present or whether phot_ccd_proc_flags always has 12 entries).

## Strongest alternative explanation

The 0.8565 power failure in faint aligned_mixed_mis20 (and the elevation of p_ZV_shift and p_ZV_drw across
signal scenarios) is not caused by an inability of the estimator or sample size (N = 30) to detect mixed
signals - perm (95.2%) and sim (95.4%) both clear 0.90 cleanly - but by null_draws fitting shift and drw to
raw y while X_true b_true is still in y, leaking axial signal along the jet into Z_V(null). Meanwhile,
shift's 6.2% rate at nosignal arises from finite-sample correlation and wrap-around discontinuities in
np.roll. Both are artefacts of the null implementation rather than of the data or sample size.
