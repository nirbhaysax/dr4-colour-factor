<!-- Gemini (Google AI Studio), review 007 round 3 (last), 2026-12-19 13:04-13:07 IST; bundle ~79k tokens (AI Studio: 46,228). Copied from the page text by Claude. -->

VERDICT: REVISE


## Findings

[BLOCKER] src/c1_v4_spec.py (lines 585–593) and QUESTION.md (V4-1 Phase-censoring check) — The hot-coverage check calibrates both hot_covered and hot_uncovered subsets with the pooled "cens" ratio and ignores G-band composition.
In step_summary, calib(hc, v, rc, rcm) and calib(hu, v, rc, rcm) (lines 587–588) divide both subgroups by the same pooled rc = ratio("cens", 1.0, v, x0.source_id) (line 569) instead of each subgroup's own "cens" ratio (hc.source_id and hu.source_id). If hu suffers upward censoring bias (say r_hu = 1.20 vs r_hc = 0.96) and the "cens" injection captures it accurately, dividing both subsets by the pooled rc (~1.05) leaves mu biased high and mh biased low, triggering |mh - mu| / hypot(eh, eu) >= 3 and forcing INCONCLUSIVE (phase censoring) precisely when "cens" succeeds. In addition, fainter stars have larger single-transit sigma_T and lose more peak-light RVS epochs, so hc and hu will differ in G-band mix; because g_colour itself varies strongly with G (~0.62 at 12-13 to ~0.90 at 16-17.65), an unstratified mh - mu test conflates phase censoring with G-dependence (and np.hypot(eh, eu) double-counts the shared MC error rcm).
Specific test to settle it: Calibrate hc and hu separately using ratio("cens", 1.0, v, hc.source_id) and ratio("cens", 1.0, v, hu.source_id) (with independent rcm or omitting shared rcm from the difference SE), and test the difference in (g_cens_cal - g_colour) (or G-band-matched g_cens_cal) between hc and hu.

[BLOCKER] QUESTION.md (V4-3 Readings, rules 3–4) and src/c1_v4_spec.py (lines 472–493) — DUST EXPLAINS and NOT DUST remain vulnerable to boundary flips and <= 1.5x uncertainty inflation with zero slope reduction.
Rule 4 (DUST EXPLAINS) requires |z(map)| < 3 in both FoVs, |z(A0)| >= 3 in at least one FoV, and se(map) <= 1.5 se(L) in both FoVs (lines 477, 491–492). It does not require |beta_{BP-RP}(map)| to be smaller than |beta_{BP-RP}(A0)|. Because higher A_V flattens |d nu / dC| and increases g_t_se on reddened stars, se(map) can exceed se(A0) by 15–40% while still satisfying se(map) <= 1.5 se(L). If z(A0) = -3.2 and beta_{BP-RP}(map) == beta_{BP-RP}(A0) (dust moves the slope by zero), a mere 15% larger se(map) yields z(map) = -2.78, triggering DUST EXPLAINS. Symmetrically, rule 3 (NOT DUST, line 489) can trigger if z(L) = -3.2 drops to z(A0) = -2.8 solely from se(A0) > se(L) without |beta_{BP-RP}(A0)| decreasing relative to |beta_{BP-RP}(L)|.
Specific test to settle it: Require DUST EXPLAINS to additionally pass a significant reduction from A0 to map (|beta_{BP-RP}(map)| < 0.5 |beta_{BP-RP}(A0)| or (beta(A0) - beta(map)) / se_diff >= 3 in the FoV(s) where |z(A0)| >= 3, plus se(map) <= 1.5 se(A0)), and require NOT DUST to pass the analogous slope-reduction condition from L to A0.

[MAJOR] QUESTION.md (V4-4) and src/c1_v4_readout.py (lines 52, 67–78, 92–115, 291–293) — The -0.25 per-split power bound is larger than single-boundary readout steps, and gate discards 80–90% of AF observations.
(a) C2's bright-end shortfall (~ -0.28 across G ~ 12 to G > 16) spans two window-class transitions (wc13 and wc16) plus gating (gate). If an instrumental step splits across wc13 and wc16 (e.g. -0.10 at each boundary, totaling -0.20), with err_v = 0.045 each split gives z_v = -2.22 > -3, z_c = -3.14 > -3.35, and (D_v + 0.25) / err_v = +3.33 >= 3 in both FoVs, falsely declaring NO READOUT EFFECT on both splits. Conversely, requiring (D_v + 0.25) / err_v >= 3 in each FoV forces err_v <= 0.0833 at D_v = 0 (tighter than V4-1/V4-3's 0.10), pushing low-count splits like gate into INCONCLUSIVE even when D_v = 0. (Note also that combining Z_EITHER = -3.0 and Z_COMB = -3.35 across 3 splits yields a single-split FPR of 0.0029 and a 3-split FPR of ~0.0087, equivalent to z = -2.38, though conservative as a veto.)
(b) In groups() (lines 67–78) and split_fit() (line 92), gate drops every AF CCD that does not individually have >= 6 gated and >= 6 ungated transits. Since AF1 is often the primary gated CCD while AF2–AF9 have fewer gated transits (and lines 94–96 further split gated observations by gate ID 4..12 and drop any gate ID with < 6 transits), a star can be left with only 1 CCD per transit across ~14–25 transits (~16–17 parameters, zero within-transit degrees of freedom to separate REML tau from eps, triggering FitError in c1_fit.py guard or err_v > 0.083).
Specific test to settle it: Tighten the per-split power bound (e.g., excluding -0.12 per boundary on D_c, or requiring D_wc13 + D_wc16 to exclude -0.25 by >= 3 sigma alongside err_v <= 0.10); in gate, retain ungated observations on AF2–AF9 in a third group "c" (sharing 5+1 astrometry, b, k, and tau) instead of dropping 80–90% of the star's AF data.

[MAJOR] src/c1_v4_spec.py (lines 385–389, 553–558) and QUESTION.md (V4-1 "cens" injection) — Stars with 12–21 astrometric transits are silently omitted from "cens", and "cens" relies on unverified C_G/map A_V shapes without an astrometric phase-gap check.
In rvs_inj_star (line 387), "cens" fits orders=(4, 5, 6, 7, 8) with PER_PAR = 2.4, requiring >= 22 finite-C_G astrometric transits (2.4 * 9 = 21.6). However, rvs_star and frozen_mask admit stars with >= 12 RVS epochs and >= 6 astrometric transits (2 * MIN_WIN_TRANSITS), so any star in ok with 12–21 astrometric transits enters the real V4-1 stack while having no "cens" injection rows. Furthermore, "cens" reads Tc from C_G using map A_V without checking max_phase_gap on trc: if C_G has a compressed amplitude (one hypothesis for C2) or map A_V overestimates low-|b| extinction (pushing Tc toward the 9000 K clamp), "cens" injects an inaccurate peak sharpness and high-order (4–8) OLS fits can ring inside astrometric phase gaps.
Specific test to settle it: Check in step_summary that every star in ok has "cens" rows (or allow order 2–3 in bc when 12 <= len(trc) < 22), enforce max_phase_gap < 0.25 on trc for order 4–8 fits, and cross-check the "cens" ratio against a synthetic sawtooth RRab template matched to spectroscopic Teff amplitudes.

[MAJOR] src/c1_v4_spec.py (lines 500–608) and src/c1_v4_readout.py (lines 81–83, 198–208) vs QUESTION.md — czcc is omitted from step_summary(), V4-1 hilat lacks a >= 50 feasibility gate and uses a mismatched o2_12-13 ratio, and ctrl_<split> lacks a fallback for extreme split fractions.
(a) QUESTION.md designates czcc g as the second C2 statistic, and dust_star/rvs_star/rvs_inj_star compute it, yet c1_v4_spec.py step_summary() (lines 516–534, 560–608) never stacks, calibrates, or writes czcc to results/c1_v4_dust.json or results/c1_v4_rvs.json.
(b) c1_v4_spec.py line 551 checks len(ok) >= 50 only for all, not for hilat (|b| >= 20 deg), and lines 601–606 calibrate the [12, 13) order-2 sensitivity (o2_gs_g_t1/t2) with rc from all stars (ok.source_id, orders 2–4) instead of [12, 13) order-2 injections.
(c) In c1_v4_readout.py lines 81–83, if the median a-fraction f of wc13, wc16, or gate is < 0.25 or > 0.75, a typical control star (~20–25 transits per FoV) will have < 6 transits in the smaller group (MIN_CELL = 6), risking < 5 surviving control stars and making the split INFEASIBLE.
Specific test to settle it: Add czcc calibration and reporting to step_summary(), apply the >= 50 feasibility check separately to hilat, calibrate o2_12-13 with [12, 13)'s own ratio, and verify surviving star counts in ctrl_<split> when f is printed by step_ctrl.

[MINOR] src/c1_v4_spec.py (lines 88–104, 202–212, 384, 466–469, 512) and src/c1_v4_readout.py (line 265) — Boundary indexing, accounting, and error-formula edge cases.
(a) ebv_map (lines 100–103) does not clip (x0, x0+1, y0, y0+1) to [0, n1-1]/[0, n2-1] (unlike kbarbary/sfdmap / desiutil.dust[1]); at b = 0, l = 0, x = 4095.5 gives x0 + 1 = 4096 (IndexError).
(b) rvs_epochs (lines 202–212) does not record the count of dropped unmatched/non-finite g_obs_time epochs requested by QUESTION.md.
(c) residual_fraction (line 469) returns nan for the error if g == 1.0; rewriting as np.hypot(e, abs(f) * ec) / abs(1 - gc) removes the 0/0 discontinuity.
(d) rvs_inj_star line 384 leaves "fit" T_rvs unclamped (eval_fourier), whereas "cens" clamps T_rvs via teff_at.
(e) step_summary line 512 divides (x0[f"{case}_frac_out"] * wn).sum() by wn.sum() over all rows even if any row had NaN in frac_out (e.g., missing IRSA fallback).
(f) c1_v4_readout.py line 265 passes np.nan for cov(ratio_a, ratio_b) in pf.deatt_contrast even though ratio_a and ratio_b come from the same 20 injection draws.
Specific test to settle it: Clip indices in ebv_map, log dropped RVS epoch counts, fix residual_fraction at g == 1, clamp "fit" T_rvs, mask frac_out.notna() in wn.sum(), and pass the empirical draw covariance of (r_a, r_b) to pf.deatt_contrast.


## What I checked and how

Audited reviews/007-c1-v4/gemini-r2.md, reviews/007-c1-v4/response-r2.md, QUESTION.md (Version 4, revised after review 007 round 2), src/c1_v4_spec.py (625 lines), src/c1_v4_readout.py (335 lines), src/c1_synth_star.py (260 lines), and src/c1_fit.py (228 lines), verifying exact line numbers via Python on input_file_0.md.

Verified galactic(ra, dec) rotation matrix R against the J2000 NGP and Galactic Centre (max |R R^T - I| = 2.2e-16), and checked the SFD98 polar ZEA formula against desiutil.dust[1] (x0 + 1 = 4096 at l = 0, b = 0).

Simulated an asymmetric RRab Teff(phase) curve (6000–7350 K) censored over [0.90, 0.08] in Python: confirmed "cens" captures censoring bias when the true peak shape matches Teff(C_G), whereas using a pooled rc on hc vs hu fails to remove subgroup differences.

Computed V4-4's false-positive rate via 2,000,000 Monte Carlo draws for (Z_1 <= -3 or Z_2 <= -3 or Z_c <= -3.35): single-split FPR 0.00292 (z_eq = -2.756), 3-split independent FPR 0.00874 (z_eq = -2.376).

Computed Lindegren's |d nu_L / dC| at C = 0.5..2.0 (0.2542 to 0.1279 um^-1/mag) to verify error-inflation margins in V4-3.


## What I could not check

src/c1_postfreeze.py (pf.prep, pf.deatt_contrast, pf._ivs, pf.czcc_frame), src/c1_fov_tests.py (ft.gsplit_fit, ft.gsplit_columns), src/c1_injection.py (inj.star_setup, inj.simulate), src/c1_colour.py, src/c1_pilot.py, src/c1_synth_nu.py, src/pc1_refit.py, and src/epoch_flags.py are not in the bundle.

No DR4 data or SFD98 maps for V4-1, V4-3, or V4-4 have been fetched or processed, so surviving star/cell counts in gate, wc13, wc16, and ctrl_*, the fraction of stars with 12–21 astrometric transits, and empirical hc/hu G-band mixes could not be measured.


## Strongest alternative explanation

With the current code, V4-1 can falsely lock into INCONCLUSIVE (phase censoring) even when "cens" removes censoring bias (because hc and hu are both divided by the pooled rc and differ in G-band mix), V4-3 can declare DUST EXPLAINS from <= 1.5x error inflation or a sub-1-sigma boundary crossing without reducing |beta_{BP-RP}| relative to A0, and V4-4 can either miss a -0.20 readout step split evenly across wc13 and wc16 (each < 0.25) or fail NO READOUT EFFECT solely because gate discards 80–90% of AF observations.
