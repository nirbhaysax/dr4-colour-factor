VERDICT: REVISE

## Findings

1. [BLOCKER] Kill statistic A has no null for the stated null hypothesis. Where: src/flare_fit.py:97-109 (kill_statistics); QUESTION.md v1.1 nulls (a)-(c); src/pc2_injection.py SCENARIOS (lines 112-118); pc2_null_a_p99 = 27.07.
   All three nulls (circular shift, DRW replacement, simulated noise) and the PC2 "null" scenario use b = 0. The null hypothesis in QUESTION.md also covers "b is non-zero but its direction is unrelated to the jet axis". A = sum[(b_par/s_par)^2 - (b_perp/s_perp)^2] is symmetric about 0 in that case, but its spread grows like the sum of SNR^4. So any real flux-correlated shift that is not along the jet lands in the upper tail of a b = 0 null about half the time. Such shifts include a constant component offset from the nucleus (asymmetric host, a neighbour inside the window), a chromatic shift, or a window-class offset.
   I measured this with my own Z_V/A code (not the analyst's) on rows of data/derived/pc2_pool.csv: 30 distinct sources, b injected at its pool PA, jet PA drawn uniformly at random (no alignment). The thresholds come from the pool's b = 0 samples (my own: Z_V95 1.645, A99 27.30; analyst's: 1.623, 27.07).
   - |b| = 0.5 mas: P(A > thr) = 0.19.
   - |b| = 1 mas: P(A > thr) = 0.37, and P(kill avoided) = 0.37 at nominal alpha 0.01/0.05.
   Z_V is not affected (0.055 and 0.046), because its normalisation is conditional on the weights. With bright blazars (sigma_b about 0.1 mas) the A false-pass rate will be close to 0.5.
   Test that settles it: add a jet-PA scramble null to the kill test. Permute jet PAs among sources, or rotate each b by a uniform random angle, keeping |b| and C. Make it a required null for A, alongside (a)-(c), under the existing "most conservative null" rule. Add an "isotropic signal" scenario to PC2 and require P(kill avoided) <= 0.05 in it.

2. [MAJOR] The colour term in "our estimator" is effectively switched off: it is 1000x too weak and has the opposite sign to ESA's parameter. Where: src/pc1_refit.py:79-82 (design, column d["cf"]) and :30 (COLOUR_PRIOR_SIGMA = 0.085e-3). Inherited by src/flare_fit.py:16,39.
   I rewrote the GLS myself and fitted the 28 PC1 sources with tau = 0.
   - With the colour column = colour_factor_al: I reproduce B to 1e-16 (B_colour about 1e-7).
   - With the column = 1000 x colour_factor_al: I reproduce ESA's A exactly (median |d ra*| 0.0000, |d pmra| 0.0000 mas/yr). My colour parameter then equals -A_colour (correlation -1.000, ratio -1.000).
   So colour_factor_al is in mas per um^-1 while the prior/parameter is in nm^-1. B is in practice a 5-parameter fit. The whole of the 0.0086 mas PC1 position residual, and the proper-motion outliers up to 0.027 mas/yr in pc1_refit_vs_catalogue.png, come from this.
   PC1 still passes, but design point 4(i) ("PC1 used DR4's own 6-parameter model") is false as implemented. For 4(ii), the chromatic regressor colour_factor_al x (nu_eff,i - nu_eff_used) is in mas only if nu_eff is in um^-1, and its sign relative to ESA's pseudocolour must be fixed. Otherwise a fixed-coefficient chromatic check is wrong by x1000 or by sign. If the coefficient is free, the scale does not matter, but the expected value (+-1) must be stated.
   Test: refit PC1 with column = +-1000*cf. Require agreement with A at the 1e-4 mas level, then state the sign convention for 4(ii) in QUESTION.md.

3. [MAJOR] AGIS excess noise is held fixed and absorbs the very signal being sought. Where: src/flare_fit.py:62 (var = sigma^2 + eps^2 with eps = agis_source_excess_noise); PC3 J1824+5651 rchi2 0.71.
   AGIS fitted the source without a flux term, so a real flux-driven wobble inflates eps. I refitted J1824 (DR4) myself:
   - eps = AGIS (0.688 mas): b_par 4.486 +- 0.278, rchi2 0.713.
   - eps = 0: b_par 4.420 +- 0.199, rchi2 1.125.
   This explains attack 5's "errors overestimated?": the fitted signal removed the variance that eps was standing in for. In the kill test this down-weights exactly the sources with real signal, makes Wald weights and A terms inconsistent across sources, and would compound with any per-bin error inflation. PC2 cannot see the effect, because it re-uses the eps of the un-injected quasar.
   Test: estimate the extra noise jointly with b by ML (refit eps, or keep eps = 0 and let tau plus an eps-like term float). Re-run PC3 and a PC2 subset where eps is re-estimated after injection. Report rchi2 per source.

4. [MAJOR] PC2 trials are not independent, so the calibration numbers are much less precise than they look. Where: src/pc2_injection.py:76-78 (the same real residual d0["w"] for all 30 trials and all amplitudes of a source); sample_statistics :128-139 (30 of 50 sources per sample).
   Only the light curve is redrawn, so each source contributes about one noise realisation, not 30. The per-source mean of the 2D Wald statistic /2 under b = 0 has sd 0.45 (faint) and 0.51 (bright). Independent trials would give 0.18, and the range is 0.37-3.51.
   Source-clustered bootstrap (2000 resamples of sources):
   - pc2_null_std_z 1.044: 95% CI [0.99, 1.10]. Pc2_null_frac_wald_p05 0.069: CI [0.048, 0.095].
   - pc2b_null_std_z 1.117: CI [1.04, 1.20]. FPR 0.087: CI [0.055, 0.125].
   So "~4% too small" is not established, while "~12% too small" is established but could be 4-20%. Any two 30-of-50 samples share about 18 sources, so the 2000 samples are strongly correlated. No sample-level power was computed at bright noise.
   Test: quote source-clustered CIs for every PC2 number. Repeat PC2 with noise drawn independently per trial (for example, residuals reassigned by circular shift in transit order, or more sources). Run a sample-level power and null at bright noise.

5. [MAJOR] The PC2 single-source repair is partly goalpost-moving. Where: request attack 1; pc2_frac_* numbers; src/pc2_injection.py:91-101.
   - Proposal (b) "PA within 20 deg in >= 68% at SNR >= 5" is nearly automatic. By true SNR (|b|/sigma_b) the fraction is 0.946 (5-8) and 1.000 (>8) faint, and 0.936 and 1.000 bright. Only 116 of 3000 faint injection trials reach true SNR 5. If "SNR" means recovered Wald SNR, it conditions on the outcome (1.5% of faint 0.5 mas trials qualify).
   - The repair drops the only part of the frozen criterion that tested error calibration at single-source level, and (c) has no numeric threshold.
   - The claim "unattainable at any SNR" is overstated. With correct errors the joint rate tends to 0.683 at high SNR, which is a coin flip against 0.68 and not impossible. The real defect is that the criterion rewards overestimated errors.
   A fair repair:
   - (a) bias |mean along/injected - 1| < 0.05 with a source-clustered CI.
   - (b) 2D coverage: the fraction of trials with (b_hat - b)^T C^-1 (b_hat - b) < 2.30 must be 0.68 +- a stated tolerance (and < 5.99 must be 0.95). This is currently 0.63-0.64 faint and 0.56-0.62 bright, so it fails until errors are inflated.
   - (c) the PA-within-20 deg fraction versus true SNR compared with the Gaussian expectation curve.
   The sample-level kill test does still pass PC2 as computed. I reproduce power at 0.5 mas: Z_V 0.987, A 0.996, either 0.996, against analyst 0.979, 0.995, 0.997. Finding 1 changes what that pass is worth.

6. [MAJOR] Plavin's showcase sources would decide kill criterion 2 by themselves. Where: pc3_summary.csv; kill_statistics.
   J1824+5651 contributes (4.47/0.277)^2 = 260 to A, and J1058+0133 contributes (1.356/0.182)^2 = 55. Either alone exceeds the A threshold of 27. In Z_V with Wald weights, J1824 (w = 16) adds about +1.3 against 29 null sources.
   Both were selected on DR3 data that overlap DR4. They must be excluded from the primary kill-test sample and reported in a secondary run, decided now in the amendment. A needs a pre-stated leave-one-source-out (or trimmed) rule, because a sum of squares is dominated by one high-SNR source.
   Test: compute Z_V and A with and without each source, and with the largest single contribution removed.

7. [MAJOR] Reproducibility (AGENTS.md rules 1-3) is not met in this copy, and verify.py is weaker than the request claims.
   - No committed code writes results/results.json, pc2_pool.csv, pc2b_pool.csv, pc2_sample_stats.csv, pc3_summary.csv, pc3_per_transit.csv or the figures. pc1_refit.py, pc2_injection.py and pc3_plavin.py have no driver.
   - No code selects the jet PAs (-55, -159) from the Plavin 2022 table: rfc.read_jetdir has no caller. I confirmed the values in data/raw/jetdir_plavin2022_table2.tsv by hand.
   - src/fetch_tap_schema.py and src/fetch_step0_sample.py, cited in LOG.md, are absent. manifests/ holds only the two PC1 manifests (none for pc1b, pc3 or the VLBI catalogues).
   - verify.py recomputes medians and fractions from the derived tables only and never re-checks a fit. The PC3 b_par and b_par_err checks read a column and compare it with itself.
   Test: commit the drivers and manifests, and add to verify.py at least one fit-level check from raw data. A closed-form WLS for a PC3 source is enough: mine reproduces 1.3560 +- 0.1820 with numpy alone. If this review copy is just incomplete, say so and give the commit.

8. [MINOR] Attack 2's reasoning is wrong about Z_V. Z_V = sum w c / sqrt(0.5 sum w^2) does not change when every sigma_b is scaled by a common factor. A changes only relative to an analytic threshold, and empirical nulls built from the same errors cancel a common factor. What matters is how much the factor varies between sources (see 4). A global or per-magnitude-bin inflation is therefore of little use. Standardise each source's (z_par^2, z_perp^2) by its own null (a) distribution instead.

9. [MINOR] The 1/F normalisation uses transits that are not fitted. Where: src/flare_fit.py:22-25 as called in pc3_plavin.py:40-41; pc2_injection.py:72-73.
   Mean and Q95-Q5 of 1/F are taken over all photometric transits, including those with no used AF CCD. For J1058 (DR4), normalising over the 51 fitted transits gives 1.287 +- 0.173 instead of 1.356 +- 0.182, a 5% scale change from 2 transits. The "mas over the flux range" amplitude therefore depends on the transit set and the window. That is harmless for Z_V and A, which are scale-invariant, but misleading in DR3-vs-DR4 comparisons. Test: normalise over the fitted transits only.

10. [MINOR] PC3 overstates and understates at once.
   - It checks direction only. The amplitude was not compared with Plavin's "~1 mas" per-epoch excursions, and the 4.47 mas result for J1824 implies a component separation of at least about 5.5 mas (|b| <= d(1 - F_q5/F_q95)).
   - b is not stationary for J1824: my DR3-only fit gives 2.62 +- 0.33 and post-DR3-only 4.72 +- 0.66, a 2.8 sigma difference at similar flux ranges (Q95/Q5 4.9 vs 5.1). So the single-b linear model is approximate.
   - The strongest evidence was not reported. On post-2017.4 transits only (out of sample relative to Plavin's DR3 selection), my fits give b_par +1.39 +- 0.21 (J1058, dPA -1.9 deg) and +4.72 +- 0.66 (J1824, dPA -0.2 deg), with across-jet components consistent with 0. Report this.
   - The v1 PC3 wording ("compare per-epoch along-jet offsets with his predicted excursions") was not done quantitatively.

11. [MINOR] The clipping is untested and has a latent bookkeeping bug. n_clipped = 0 in all 6300 PC2 fits and in PC1/PC3. In flare_fit.fit (lines 65-79), if the loop exhausts 5 iterations without converging, keep has already been replaced by new_keep. The returned n_obs, rchi2 and n_clipped then describe a different set from the one p, cov and starts came from. tau is ML, not REML, and is set to 0 at the boundary in 39-54% of fits, which slightly under-states errors (a possible part of the calibration excess).
   Test: inject 10-sigma outliers into a PC1 source and check rejection and bookkeeping. Compare ML and REML tau.

12. [MINOR] PC2 realism (attack 3).
   - The noise sources were cut at RUWE < 1.4, but the kill test does not cut on RUWE, so excess-noise sources are under-represented.
   - The DRW has a single timescale and amplitude. Use the real epoch G light curves of candidate blazars (shuffled between sources) rather than a DRW.
   - Chromatic shift is not simulated. Window-class switching is also not simulated. I checked it: in the 8 bright PC1b sources with both g_class 2 and 3 transits, the AL offset g_class 2 - 3 is 0.006 +- 0.006 mas (chi2/dof 2.24), which is small next to sigma_b. It still belongs in the robustness list, because flares move transits across the class boundary near G ~ 16.
   - Gating matters only for flares brighter than G ~ 13. Flag gated CCDs and window-class changes as a regressor or as a drop-test before the kill test.

13. [MINOR] Bright supplement and flags (attacks 5 and 6).
   - ICRF3 is acceptable for PC1. For PC2, the 1.117 excess could be partly real flux-driven wobble in these radio-loud sources (red noise that a random smooth light curve picks up), rather than attitude noise. Test: fetch EPOCH_PHOTOMETRY for the 20 and fit a real b.
   - The photometric flags in both PC3 sources are constant (transit_proc_flags = 564 on every transit), so the missing flag cut probably did not matter for PC3. The bits must still be decoded before the kill-test sample is built.
   - Epoch BP/RP is missing on 14-20 of 53-83 transits in the PC3 sources, which limits the chromatic check of 4(ii). State in advance how those transits are handled.

## What I checked and how
- Read every listed file and the figures. Checked AGENTS.md rules against the repo contents.
- Recomputed independently from the raw DataLink CSVs with my own parser and WLS (no analyst modules):
  - PC3 J1058+0133 DR4 b_par: 1.3560 +- 0.1820 mas and dPA -2.34 deg. Matches the analyst exactly once the same normalisation set is used (1.287 +- 0.173 with fitted transits only).
  - J1824 DR4: 4.486 +- 0.278 (analyst 4.471 +- 0.277).
- PC1: pc1_B_median_dpos_mas 0.0086218 from pc1_refit.csv matches. My refit of 28 raw PC1 sources reproduces B exactly with cf x1, and ESA's A exactly with cf x1000 and the opposite sign (finding 2).
- PC2: recomputed thresholds and power from pc2_sample_stats.csv (matches: 0.979 / 0.995 / 0.997). Wrote my own Z_V/A, resampled 30-source samples from pc2_pool.csv, and obtained similar null thresholds and power. Added the isotropic-signal scenario (finding 1), a source-clustered bootstrap of the calibration numbers, coverage and SNR-binned rates.
- Covariance algebra: compared flare_fit._block_gls with a dense GLS on random blocks: parameters agree to 2e-16, chi^2 and log-determinant exactly. The Woodbury/block-GLS code is correct. This was a behaviour test that imported flare_fit; it left a src/__pycache__ directory, which I deleted.
- Sign and angle conventions: project() uses u_par = (sin PA, cos PA) in (E, N) with PA east of north, consistent with b_pa = atan2(bE, bN) and with the Plavin 2022 PA definition. u_perp is orthogonal. cos(2 dPA) is axial. The PC3 per-transit s_i = AL/cos(theta - PA) is correct. The PC1 test does constrain the theta convention: a flipped or swapped axis would give median |d pm| of about 0.04-0.08 mas/yr against a 0.01 tolerance. It is weak because quasar proper motions are near zero; one high-proper-motion star would make it decisive.
- Jet PAs and RFC names checked against the bundled Plavin 2022 table. Out-of-sample PC3 fit on post-DR3 transits. Window-class AL offsets in PC1b.

## What I could not check
- ESA's gaiasupdate code itself (not bundled), so its exact colour convention is inferred from the numerical match in finding 2.
- Plavin 2026's text (Eq. 3 sign and the amplitude prediction); no network.
- The bit meanings of the photometric and astrometric flags.
- Whether the missing drivers and manifests exist in the real repository (this copy may be partial).
- Real-light-curve or chromatic injections, and whether the bright-pool excess is attitude noise or real wobble (needs epoch photometry for PC1b).

## Strongest alternative explanation
The most likely way the kill test gives a wrong "keep" is a real but not jet-aligned flux-correlated centroid shift: a constant offset component (asymmetric host, blended neighbour), or a chromatic shift through colour_factor_al when blazars change colour with flux. Each gives a non-zero b of random orientation. Against the b = 0 nulls (a)-(c), A then counts as significant in 19-37% (and toward 50% for bright sources) of samples with no jet alignment at all. One showcase source alone also exceeds the A threshold. For the error budget, the fixed AGIS excess noise and red noise in the residuals, rather than white per-CCD errors, are the most likely causes of the 4-12% under-dispersion.
