VERDICT: APPROVE

<!-- Gemini (Google AI Studio), review 002 round 4 (confirmation, amendment d point 8), 2026-12-15
     21:32-21:34 IST, new AI Studio chat. Input: reviews/002-controls/bundle_for_ai_studio.md (built from
     commit d92bffa by scripts/make_review_bundle.py --round 4) plus pc2_controls.png. Copied from the AI
     Studio page text by Claude; maths written as plain text, no number or claim changed. -->

## Findings

1. [MINOR] Response item 6b: fit_drw in src/flare_fit.py:165-193 has no photometric measurement-noise
   term, pulling fitted tau_DRW down from injected 200 d to median 93.9 d (pc2_pool.csv) and 94.2 d
   (pc2b_pool.csv) in the presence of 1% flux noise.

   Ruling: Acceptable for closing G2 without a fix or PC2 rerun. First, across the 40,000 rows of
   data/derived/pc2_kill_samples.csv, p_ZV_drw (mean 0.2873, median 0.1409) and p_A_drw (mean 0.2740)
   closely track p_ZV_sim (mean 0.2876, median 0.1489) and p_A_sim (mean 0.2750), and all six false-pass
   scenarios pass at 0.001-0.0325 (well below the 0.06 gate). Second, under per-transit astrometric noise
   (where y_null is uncorrelated across transits), b_drw has covariance (X_null^T Sigma^-1 X_null)^-1
   regardless of tau_DRW, while any inter-transit astrometric red noise unrelated to the jet PA is already
   caught by the permutation null (and its Dec-band variant). Third, 94 d remains longer than the ~25-30 d
   median transit spacing, and bright Gaia blazars (G < 17) typically have smaller per-transit
   g_flux_error / g_flux than PC2's 1% noise.

   Technical note on the proposed fix (if implemented in a future version): you cannot simply add
   sigma_meas^2 to the OU Markov innovation variance var in fit_drw, because additive measurement error
   breaks the 1-step Markov property (Cov(u_k, u_{k-1}) = -a_k sigma_meas_{k-1}^2 != 0). A proper fix
   requires a Kalman filter or dense N x N REML (K_ij = sigma^2 exp(-|t_i - t_j|/tau) + sigma_meas_i^2
   delta_ij, trivial at N ~ 70-170); simulating null light curves without measurement noise is slightly
   conservative (purely red), while adding g_flux_error matches the power spectrum of x_obs.

   Test that would settle residual concern: Inspect (g_flux_error / g_flux) and drw_tau_d per source in the
   kill-test sample; if any surviving source has drw_tau_d < 30 d alongside g_flux_error / g_flux > 0.02,
   recompute drw with the exact N x N noisy-OU REML as a robustness check.

2. [MINOR] flare_fit.err_scale / apply_err_scale (src/flare_fit.py:40-50) and
   epoch_flags.clean_flux(..., ok_transits=...) (src/epoch_flags.py:57-68) are fixed in the library and
   used in src/pc2_injection.py:182-183, but are not automatically enforced inside flare_fit.fit or
   flare_fit.kill_test. In addition, src/flare_fit.py:37 uses ERR_SCALE_BRIGHT = 1.169 from round 3 while
   the clean round-4 rerun gives pc2b_std_z_bursty = 1.1727 (68% CI [1.1407, 1.2024]).

   What is wrong: Nothing in the current G2 controls (the 0.3% difference between 1.169 and 1.1727 is
   negligible relative to the +/-0.031 bootstrap uncertainty), but the upcoming kill-test script (not yet
   written) must explicitly pass ok_transits to clean_flux for Sample Cut 4 and call err_scale(G) /
   apply_err_scale(..., f, k) identically to pc2_injection._one_sample.

   Test that would settle it: Assert in the kill-test driver / verify.py that clean_flux receives
   ok_transits and G < 17 sources have observed C, drw C, and sim (b, C) scaled by 1.169 / 1.169^2.

3. [MINOR] Stale docstring and plot legend label.

   Where: src/pc2_injection.py:86 (draws an array (n_rows, 3, n_draws, 5) should be 2 now that shift was
   removed from NULL_KINDS), and src/run_controls.py:143 / results/figures/pc2_controls.png (bright
   (G 14-17) should be G 13.5-17, as pc2b_pool.csv reaches G = 13.5174).

   Test that would settle it: Update comment/label strings (no numerical impact).

## What I checked and how

Round-3 Finding 1 (y_null): Audited src/flare_fit.py:217-243. Verified that tids = nd["flux"].index
matches the sorted unclipped transit set x.index from fit(), xv_true = normalised_inverse_flux(flux)[pos]
matches the final fit's xv, and y_null() subtracts xv_true * (s * db[0] + c * db[1]) with db = b_hat - bs,
bs ~ N(0, C_hat) drawn freshly per drw draw, cancelling b_true identically while preserving orthogonal
astrometric residuals and restoring null variance along X_true.

Round-3 Finding 2 (shift dropped, p = max(perm, drw, sim), faint power): Audited src/flare_fit.py:36,
288-303 and verify.py:90-98. Confirmed NULL_KINDS = ("drw", "sim"), conservative handling of non-finite
nulls in _pvals (src/flare_fit.py:270), and 0 mismatches across all 40,000 rows of
data/derived/pc2_kill_samples.csv (verified spot-check row 14: p_ZV_perm = 0.0224888, p_ZV_drw =
0.0049950, p_ZV_sim = 0.0139860, p_ZV = 0.0224888 < 0.04 -> kill_avoided = True). Faint power gates pass
(aligned_0.5mas = 0.948, aligned_mixed_mis20 = 0.9285, both >= 0.90).

Round-3 Finding 3 (error inflation): Audited src/flare_fit.py:37-50 and src/pc2_injection.py:181-183.
Confirmed f = 1.169 for G < 17 scales observed C by f^2, drw C by f^2 (keeping b unscaled since y_null
uses real data), and sim (b, C) by (f, f^2) (equivalent to scaling ysim by f due to linearity of _gls_b).
Confirmed pc2_pool.csv has G in [17.1534, 18.9980] (f = 1.0) and pc2b_pool.csv has G in
[13.5174, 16.9985] (f = 1.169).

Round-3 Finding 4 (sky-coupled PAs): Audited src/pc2_injection.py:37-49,95-103,167-180 and
src/run_controls.py:106-114. Independently checked pa_towards(0, 0, 270, 66.560708889) = 336.5607 deg and
pa_towards(90/270, 0, ...) = 0 deg; confirmed nearest_jet_pa uses 3D unit-vector dot product (no RA wrap
bug); confirmed all four skyjet_* false-pass rates in results/results.json are 0.001-0.008 <= 0.06.

Round-3 Finding 5 (clean_flux, transit_ok, fit_drw): Audited src/epoch_flags.py:39-68 and
src/flare_fit.py:165-193. Confirmed transit_ok accepts ("true", "t", "1", "1.0", "yes"), clean_flux accepts
ok_transits, and fit_drw's REML likelihood (0.5 * (sum log(2 pi var) + sum w e^2 + log Hw) with
mu = sum(w h u)/Hw) is algebraically exact for a noiseless OU process with uniform prior on the mean,
bounded cleanly to sigma in [1e-3, 5] mag and tau in [1, 10*span] d (zero non-finite draws across 19,800
fits; drw_sig <= 4.88 mag, drw_tau_d <= 18916 d).

Numerical and figure cross-checks: Checked data/derived/pc2_calibration.csv against results/results.json
(pc2_null_std_z = 1.0498765, pc2b_null_std_z = 1.0810275, pc2b_std_z_bursty = 1.1727281); recomputed
jetpa_rayleigh_p = exp(-9086 * 0.0621938^2) = 5.4525e-16 vs 5.452301e-16; verified all plotted points,
CIs, and threshold lines in results/figures/pc2_controls.png against pc2_calibration.csv and
results/results.json.

## What I could not check

Could not execute python -I verify.py or src/run_controls.py directly in this sandbox, nor inspect
data/raw/*, src/pc1_refit.py, src/pc3_plavin.py, src/rfc.py, or data/derived/pc2_null_draws.npz (not
included in the round-4 bundle).

Could not inspect individual scenario rows of data/derived/pc2_kill_samples.csv beyond the first 15 rows
(nosignal) and global column summaries.

## Strongest alternative explanation

Tested whether the passing false-pass rates (0.001-0.0325) or faint power (0.9285) could be artefacts of
the ~2x downward bias in drw_tau_d (~94 d vs 200 d injected) or of y_null leakage. In
pc2_kill_samples.csv, p_ZV_drw and p_A_drw match p_ZV_sim and p_A_sim closely (and null_draws check in
response-r3.md shows median null Wald SNR dropped from 6.56 to 1.13, matching chi^2_2 median 1.18),
confirming that both the signal leakage is eliminated and the remaining tau_DRW underestimation has
negligible impact on the calibrated G2 control gates.

G2: CLOSE
