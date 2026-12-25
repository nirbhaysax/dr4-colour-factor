VERDICT: REVISE

<!-- Gemini (Google AI Studio), review 002 round 2, 2026-12-15 18:08-18:11 IST. Input: reviews/002-controls/
     bundle_for_ai_studio.md (built from commit b4213ac by scripts/make_review_bundle.py --round 2) plus the
     three figures. Copied from the AI Studio page text by Claude; formatting lightly restored. -->

## Findings

1. [MAJOR] Item 14: The PC2 false-pass criterion (<= 0.06) fails as committed (verify.py exits 1 with 2 failures) and is statistically ill-posed for the OR-rule at n_samples = 500.

   Where: QUESTION.md Amendment 2026-12-15b point 5(iii); verify.py:107-110; src/pc2_injection.py:127; results/results.json (pc2_kill_avoided_nosignal = 0.066, pc2b_kill_avoided_random_1mas = 0.080).

   What is wrong: Because kill_avoided triggers if p_ZV < 0.05 OR (p_A < 0.01 AND p_A_loo_max < 0.01), and Z_V and A are positively correlated while LOO suppresses A's rate below 0.01, the nominal false-pass rate of the OR-rule is ~0.053-0.056 (mean across the six null/random scenarios is 0.0553). At n_samples = 500, binomial sigma ~ 0.010 (further inflated by overlapping 30-of-50 / 30-of-60 draws), so testing six scenarios against a hard <= 0.06 cutoff fails frequently by chance. In addition, pc2b_kill_avoided_random_1mas = 0.080 (40/500) is +2.45 sigma above 0.055, and sample_kill_tests reuses the identical seed = SEED + 1 across all scenarios, correlating Monte Carlo fluctuations across scenarios.

   Ruling & test that settles it: Do not waive 0.080 at n_samples = 500, and do not relax 0.06 in your favour. Implement one of:
   (a) Recommended: lower alpha_zv in flare_fit.kill_avoided and QUESTION.md from 0.05 to 0.04 (making the kill rule stricter so the nominal OR-rule rate is ~0.045 <= 0.05), keep <= 0.06 as the PC2 gate, pass distinct seeds per scenario in sample_kill_tests, and increase n_samples to >= 2000 (with n_perm_loo = 2000); OR
   (b) Keep alpha_zv = 0.05, pass distinct seeds and increase n_samples to >= 2000, and judge each null/random scenario against <= 0.06 + 2 * sqrt(0.06 * 0.94 / n_samples) with the pooled null/random rate <= 0.06.
   Re-run src/run_controls.py and require python -I verify.py to exit 0.

2. [MAJOR] The frozen red-noise nulls (a)-(c) are absent from src/flare_fit.py, and DR4 epoch photometric/CCD flags remain undecoded.

   Where: QUESTION.md v1.1 (Nulls (a)-(c), Step 0, Sample cuts) and Amendment 2026-12-15b point 1; src/flare_fit.py:135-166 (kill_test, kill_avoided); src/pc3_plavin.py:15; reviews/002-controls/response.md item 13.

   What is wrong: Amendment point 1 states that nulls (a)-(c) stay and "for each statistic the reported p-value is the larger of its permutation p and its red-noise-null p". However, flare_fit.kill_test and kill_avoided implement only the jet-PA permutation null; none of nulls (a)-(c) exist in src/. As a result, PC2 has not verified that max(p_perm, p_red_noise) preserves power >= 0.90 at 0.5 mas with noise="free". Separately, transit_proc_flags (and ccd_proc_flags / gates) are still undecoded; because sample cut 4 (Q95/Q5 >= 2 "after rejecting flagged epochs") gates which blazars enter the kill-test sample, flag decoding cannot be deferred past sample construction.

   Test that settles it: Decode the DR4 photometric and astrometric flag bits in LOG.md and implement the clean-epoch filter before building the kill-test sample; implement nulls (a)-(c) in src/flare_fit.py and verify on pc2_pool that max(p_perm, p_red_noise) still gives power >= 0.90 at 0.5 mas.

3. [MINOR] The jet-PA permutation null closes the round-1 random-orientation blocker under exchangeability, but sky-position coupling between VLBI jet PAs and Gaia covariances/systematics is untested.

   Where: src/flare_fit.py:135-160 (kill_test); src/pc2_injection.py:127-146.

   What is wrong: Shuffling jet_pa across sources keeps the false-pass rate at nominal even if b aligns with scan direction, ecliptic coordinates, or proper motion - provided (jet_1, ..., jet_n) is independent of sky position and (b_k, C_k). If VLBI jet PAs in Plavin et al. (2022) have any sky-position dependence (e.g., synthesized-beam elongation in Declination) and Gaia's C_k or systematic b_k also varies with sky position (scan law / ecliptic latitude), global permutation breaks that joint spatial dependence. PC2 only tested pa_true and jet drawn i.i.d. from Uniform(0, 360).

   Test that settles it: Check in data/raw/jetdir_plavin2022_table2.tsv whether pa_deg mod 180 is uniform and uncorrelated with Declination, ecliptic latitude, and Gaia scan angle; add a PC2 scenario where b is aligned with each source's local scan/covariance principal axis or ecliptic north and confirm nominal false-pass rate.

4. [MINOR] REML noise="free" does not absorb a linear flare signal, but PC2 omits non-stationary b, realistic bursty light curves, and high-RUWE sources, while F_eps absorbs small faint-end noise.

   Where: src/flare_fit.py:47-63 (_fit_noise), 68-95 (fit); data/derived/pc1_refit.csv; data/derived/pc2_calibration.csv; data/derived/pc3_summary.csv.

   What is wrong: Because the flare columns enter A, REML fits (eps, tau) orthogonal to linear b, yielding along_ratio in 0.996-1.024. However:
   (i) On pc1 (G 17-19), noise="free" puts variance into eps (pc1_F_median_eps_mas = 0.272 vs eps_agis = 0 for most sources), increasing position offset from DR4 (0.00178 vs 0.00030 mas), and pc2b still under-disperses errors by 5-9% (std_z = 1.054-1.092, 68% CIs up to 1.120, pc2b_null_frac_wald_p05 = 0.0767).
   (ii) PC2 injects strictly stationary linear b with tau_DRW = 200 d into ruwe < 1.4 sources, whereas J1824+5651 itself shows 3.1 sigma non-stationarity (2.60 +- 0.26 DR3 vs 4.53 +- 0.57 mas post-DR3) and the kill test omits the RUWE cut. Non-linear residuals will inflate tau and sigma_b.
   (iii) Minor code edges in flare_fit.py: _fit_noise caps eps, tau <= 5.0 mas (LOGV_MAX = log(25.0)) and thresholds > 1e-7 instead of comparing against exact 0.0 (leaving ~0.0004 mas values at the zero boundary); x_by_transit is normalised before CCD clipping rather than after.

   Test that settles it: Run a PC2 check injecting bursty blazar light curves and a factor ~1.7 non-stationary b (matching J1824+5651), and re-normalise x_by_transit over unclipped transits inside fit() if any transit is fully clipped.

5. [MINOR] Remaining deferred items (response items 4, 12, 13) and verify.py self-comparisons.

   Where: reviews/002-controls/response.md items 4, 12, 13; src/pc2_injection.py:127; src/flare_fit.py:135; verify.py:112.

   What is wrong: sample_kill_tests uses n_perm_loo = 1000 (giving 0.001 MC grid steps right at alpha_a = 0.01); pc1b's ~8% error excess may include real radio-loud centroid wobble; 14-20 transits per PC3 source lack epoch BP/RP for the chromatic check without a pre-stated handling rule; and verify.py still checks pc3_*_b_par_err_mas and rchi2 against the same column in pc3_summary.csv.

   Test that settles it: Increase n_perm_loo to 2000; specify in QUESTION.md / kill-test notes how missing epoch BP/RP transits are handled in the chromatic robustness refit (drop vs impute) before running the kill test; optionally fetch EPOCH_PHOTOMETRY for pc1b to separate attitude noise from real wobble.

## What I checked and how

Code audit: Read QUESTION.md (v1, v1.1, and both amendments), src/flare_fit.py, src/pc1_refit.py, src/pc2_injection.py, src/pc3_plavin.py, src/run_controls.py, src/fetch_pc1b_bright.py, and verify.py line by line. Checked covariance algebra in _block_gls, projection/angle formulas in project and _stats_vectorised, REML noise bounds/starts in _fit_noise, truth/fit isolation in pc2_injection.run_pool (no leakage found), and verify.py assertions against results/results.json.

Independent recomputations from derived tables:
- Recomputed pc1_F_median_eps_mas from the 50 rows of data/derived/pc1_refit.csv ((0.2718007827151712 + 0.27279862194558435) / 2 = 0.2722997023 mas; matches results.json 0.2722997).
- Recomputed PC3 b_par, b_perp, b_amp, b_pa, and dpa_to_downstream from bE, bN, and jet_pa in data/derived/pc3_summary.csv for DR4 J1058+0133 (1.227972185924 mas, -3.402340 deg) and J1824+5651 (4.443954597288 mas, +1.549929 deg); exact match to pc3_summary.csv and results.json.
- Checked pc1_refit.csv rows with B_tau == 0.0 (e.g. 314478055170415360) and confirmed B now reproduces ESA's A to ~1e-16 after the -1e3 colour-factor fix.
- Evaluated the mean false-pass rate across the 6 null/random scenarios in results.json (0.05533) and binomial/LOO behaviour of kill_avoided.

Figures: Inspected pc1_refit_vs_catalogue.png, pc2_controls.png, and pc3_plavin_blazars.png visually against results.json and pc2_calibration.csv / pc3_summary.csv; all plotted points, bands, error bars, and titles match the derived tables.

## What I could not check

Raw data and code execution: Could not execute run_controls.py or verify.py or inspect data/raw/* (pc1_*, pc1b_*, pc3_*, jetdir_plavin2022_table2.tsv), src/rfc.py, src/fetch_pc1_quasars.py, src/fetch_tap_schema.py, src/fetch_step0_sample.py, LOG.md, or manifests/* because they were not in the self-contained bundle.

Per-scenario breakdown of pc2_kill_samples.csv and full pc2_pool.csv / pc2b_pool.csv: Only summaries and the first 15 rows were bundled, so I could not separately measure P(p_ZV < 0.05) vs P(p_A < 0.01 and p_A_loo_max < 0.01) in random_1mas or verify source-clustered CIs from individual trials.

ESA gaiasupdate source and DR4 flag bitmasks: Not bundled; colour convention is inferred from the A-vs-B match in pc1_refit.csv.

## Strongest alternative explanation

For the remaining gate failures (0.066 and 0.080 in pc2_kill_samples.csv), the most likely cause is finite Monte Carlo variance at n_samples = 500 (amplified by overlapping 30-of-50 / 30-of-60 subsets and reused RNG seeds) against a cutoff (0.06) sitting within 0.5 sigma of the OR-rule's true nominal rate (~0.055). For the upcoming kill test itself, the main unmitigated risk is building the sample before decoding DR4's EPOCH_PHOTOMETRY flag bits and without implementing the frozen red-noise nulls (a)-(c) in flare_fit.py, or an untested Declination/scan-law correlation between jet_pa and systematic b.
