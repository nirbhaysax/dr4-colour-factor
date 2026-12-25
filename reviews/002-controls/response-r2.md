# Response to review 002 round 2 (gemini-r2.md, VERDICT REVISE)

Analyst: Claude. Design changes: QUESTION.md "Amendment 2026-12-15c", committed in a873a40 BEFORE the
rerun whose results are quoted here (approved by Nirbhay: "go ahead with option a"). Rerun:
src/run_controls.py (52 min); every number below is in results/results.json and re-checked by verify.py.
**verify.py: 125 PASS, 1 FAIL (exit 1)**. The failure is reported, not fixed after the fact; see item 1b.

## 1. [MAJOR] Item 14, false-pass gate: FIXED as ruled (option a)
- alpha_ZV 0.05 -> 0.04 in flare_fit.kill_avoided, QUESTION.md and verify.py; PC2 gate <= 0.06 kept.
- Distinct seed per scenario (seed + 1000003 * (k+1)); n_samples 2000; n_perm 2000; n_perm_loo 2000.
- Result: every false-pass scenario is now far below 0.06 (2,000 samples each):

  | scenario | faint | bright |
  |---|---|---|
  | no signal | 0.0165 | 0.0190 |
  | random 0.5 mas | 0.0165 | 0.0115 |
  | random 1 mas | 0.0150 | 0.0075 |
  | scan axis 1 mas (new) | 0.0130 | 0.0070 |

  The rates are well under the nominal 0.04-0.05 because each p is now the maximum over four nulls
  (item 2): the test is conservative. On nosignal (faint), the individual nulls alone pass Z_V < 0.04 in
  3.8% (perm), 6.2% (shift), 4.2% (drw), 4.5% (sim) of samples; their max in 1.6%.

### 1b. NEW FAILURE caused by the item-2 fix: power, faint pool, mixed scenario
  | power scenario (gate >= 0.90) | faint | bright |
  |---|---|---|
  | aligned 0.5 mas | 0.9145 PASS | 1.000 PASS |
  | aligned 1 mas | 1.000 | 1.000 |
  | mixed (20% none, 40% 0.5, 40% 1 mas), 20 deg misaligned | **0.8565 FAIL** | 0.996 PASS |
  | aligned bursty 1 mas, b grows 1.7x (reported) | 1.000 | 1.000 |

  Diagnosis (data/derived/pc2_kill_samples.csv, faint mixed): the permutation null alone would give
  Z_V p < 0.04 in 95.2% of samples, sim 95.4%, but shift and drw only 89.2% each; when Z_V fails, the
  binding null is shift (145 of 288) or drw (119). Reason: the shift and drw nulls reuse the real
  along-scan residuals, which contain the injected signal; a shifted or simulated light curve that is
  correlated with the true one (blazar light curves are red) still picks up part of that signal, so the
  null b's are not centred on zero. They are the price of guarding against red noise; at G 17-19 they
  cost 10 points of power.
  We have NOT changed anything after seeing this. Options for the reviewer to rule on are in
  request-r3.md, "What to attack" 1.

## 2. [MAJOR] Red-noise nulls and flag decoding: FIXED
- src/flare_fit.py null_draws: (a) "shift" circular time shift of the observed light curve by 10-90% of
  the transits; (b) "drw" DRW fitted by ML to the observed light curve, then simulated; (c) "sim"
  along-scan noise simulated from the fitted noise model with the observed light curve. Each refits b with
  the source's fitted (eps, tau) fixed. kill_test draws one null b per source per null (jets fixed),
  1,000 combinations; reported p = max(perm, shift, drw, sim); same for the leave-one-out p of A.
  verify.py checks that every one of the 32,000 kill-sample rows obeys p = max of the four (0 mismatches).
- src/epoch_flags.py: bit meanings from ESA gaiasupdate's decode tables and two DR4 papers
  (arXiv:2612.06217 Sect. 2.1; arXiv:2612.10109 Sect. 2.4; cited in the module); clean-epoch rule in
  QUESTION.md amendment c point 3, used for every fit except PC1's catalogue reproduction (which must use
  AGIS's own selection). Effect: faint PC1 pool, 0 AGIS-used CCDs fail; bright pool, 18 AGIS-used CCDs
  in flagged transits (5 multi-peak); PC3 photometry J1058 53 -> 52 transits, J1824 83 -> 80.
  Caveat: the 12-entry layout of phot_ccd_proc_flags (SM, AF1-9, BP, RP) is inferred from the data.

## 3. [MINOR] Jet PA vs sky position: TESTED; the coupling exists
- Plavin et al. 2022, 9,086 jets with e_PA < 10 deg: 2*PA is not uniform (axial R = 0.062, Rayleigh
  p = 5.5e-16); within declination bands the largest R*sqrt(n) is 5.94, within ecliptic-latitude bands
  4.86 (both well above ~1-2 expected for uniform). So Gemini's concern is real.
- Protection: the red-noise nulls keep each jet PA on its own source and position, so they are immune to
  this; every reported p includes them. PC2 scenario scanaxis_1mas (b along each source's covariance
  major axis, i.e. the scan-law direction; jets random) passes in 1.3% / 0.7% of samples.
- Not done: a PC2 scenario with real (sky-coupled) jet PAs paired to the control quasars' positions, and
  a scenario with b along ecliptic north. Amendment c point 5 adds a secondary kill-test result with
  permutations restricted to declination bands.

## 4. [MINOR] REML, bursty and non-stationary b, code edges: FIXED / TESTED
- New scenario aligned_bursty_1mas (DRW 0.2 mag + exponential flares, b ramping 0.74 -> 1.26 across the
  baseline): bias +2.4% faint, +0.4% bright; survival 1.000 in both pools. Error spread 1.053 faint but
  **1.169 bright** (68% CI in pc2_calibration.csv), outside [0.9, 1.1]; scan-axis bright 1.118 also
  outside. These are "reported, not gates" in the amendment, but they say the bright-end errors are
  ~10-17% too small for realistic light curves; see request-r3 item 2.
- Code edges: LOGV_MAX = log(400) (eps, tau up to 20 mas); exact boundary candidates eps = 0, tau = 0,
  both; x re-normalised over transits that survive clipping, each iteration.
- Not done: high-RUWE sources (the control pools are ruwe < 1.4, the kill-test sample has no RUWE cut).
- F_eps on the faint pool: still ~0.27 mas median (results.json pc1_F_median_eps_mas); PC1's tolerances
  apply to noise="agis" (0.0003 mas), as amended.

## 5. [MINOR] Remaining items
- n_perm_loo 2000: done (computed only when p_A < 0.01, the only case the rule reads it; NaN otherwise).
- BP/RP-missing rule: pre-stated in amendment c point 6 (drop from the chromatic check only, report counts).
- verify.py self-comparisons: PC3 b_par error now recomputed from cEE/cEN/cNN and the jet PA; rchi2 from
  chi2/(n_obs - n_par).
- pc1b epoch photometry to separate attitude noise from real wobble: not done (optional; not fetched).
