# Response to review 002 round 3 (gemini-r3.md, VERDICT REVISE)

Analyst: Claude. Design changes: QUESTION.md "Amendment 2026-12-15d" (commit 774fc66, written before
the rerun; approved by Nirbhay). Rerun: src/run_controls.py, 48.5 min, after one superseded run (below).
**verify.py: 140 PASS, 0 FAIL, exit 0** (laptop and cloud). All numbers are in results/results.json.

## 1. [MAJOR] Signal leakage into the shift/drw nulls: FIXED as proposed
- flare_fit.null_draws: drw refits on y_null = y - X_true (b_hat - b*), b* ~ N(0, C_b), drawn per null
  draw. Check on J1824+5651 (64 draws each): median Wald SNR of the null b's shift 1.19, drw 1.13, sim
  1.20 (chi^2_2 median 1.18); before the fix shift 5.80, drw 6.56. The leak is gone.

## 2. [MAJOR] Ruling on the faint power: primary path taken; G2 gates now all pass
- shift dropped; p = max(perm, drw, sim) for Z_V, A and A's leave-one-out (verify: 0 mismatches over
  40,000 kill-sample rows).
- The G <= 17 fallback was written into amendment d point 7 before the rerun; it is not needed.

  | gate | faint (G 17-19) | bright (G 13.5-17) | criterion |
  |---|---|---|---|
  | power aligned 0.5 mas | 0.948 | 1.000 | >= 0.90 |
  | power mixed, 20 deg off | 0.928 (was 0.857) | 1.000 | >= 0.90 |
  | false pass no signal | 0.026 | 0.022 | <= 0.06 |
  | false pass random 0.5 / 1 mas | 0.028 / 0.027 | 0.025 / 0.032 | <= 0.06 |
  | false pass scan axis 1 mas | 0.029 | 0.033 | <= 0.06 |
  | false pass sky jets, b along scan axis | 0.007 | 0.007 | <= 0.06 (new) |
  | false pass sky jets, b to ecliptic north | 0.001 | 0.008 | <= 0.06 (new) |
  | bias at 0.5 / 1 mas | +1.2% / +0.5% | +0.1% / -0.3% | < 5% |
  | survival, bursty + 1.7x ramp (reported) | 1.000 | 1.000 | - |

## 3. [MINOR] Bright error inflation: DONE as ruled
- flare_fit.err_scale: x1.169 for G < 17; apply_err_scale multiplies the observed covariance and every
  null draw's covariance by 1.169^2 and the "sim" draws' b by 1.169 (equivalent to scaling the simulated
  noise, since b is linear in it). Applied at the sample level in pc2_injection._one_sample; the
  single-source calibration (pc2_calibration.csv, left panel of pc2_controls.png) is shown uninflated.

## 4. [MINOR] Sky-coupled jet PAs: TESTED
- Each control quasar is paired with the jet PA of its nearest Plavin et al. 2022 source; b = 1 mas
  along its scan-law axis, or towards ecliptic north (formula checked: 336.56 deg at RA 0, Dec 0; 0 deg
  at RA 90 and 270 on the equator). False pass 0.001-0.008 (table above).
- Kill test: Dec-band permutation stays as a secondary result; RUWE and reduced chi^2 per source will be
  reported (amendment d point 5).

## 5. [MINOR] clean_flux and fit_drw: FIXED
- epoch_flags.clean_flux(ph, ok_transits=...) restricts the flux to astrometrically clean transits (used
  in PC3 now, and to be used for sample cut 4). transit_ok accepts "true"/"t"/"1"/"yes". Raw DR4 files
  encode multipeak/blended as "False"/"True", and EPOCH_PHOTOMETRY does carry transit_proc_flags.
- fit_drw: mean marginalised (REML), and bounded (see 6).

## 6. Found by the analyst during this round (two, both reported)
a) **Runaway DRW fits -> NaN null draws (fixed; run superseded).** The first amendment-d rerun had 5 of
   19,800 PC2 fits whose unbounded DRW fit ran to tau = 1e5 d with sigma up to 1e6 mag; the simulated flux
   overflowed and 74 drw null draws were NaN, and _pvals counted a NaN null value as "not exceeding"
   (slightly anti-conservative). That run (whose gates also all passed) was discarded. Fix: bounded
   L-BFGS-B fit (tau in [1 d, 10 x baseline], sigma in [1e-3, 5] mag); a non-finite null value now counts
   as exceeding. The clean rerun has 0 non-finite draws.
b) **DRW fit has no photometric-noise term (NOT fixed; for your ruling).** In the PC2 pool the fitted
   tau_DRW has median ~88 d for light curves injected with tau = 200 d. Tests (120 light curves at real
   transit times): pure DRW -> median 186 d; after the variability cut -> 223 d; with the 1% flux noise
   that PC2 adds -> 80 d. So the white measurement noise, which the OU likelihood has no term for, is read
   as fast variability. Consequence: the drw null's simulated light curves are less red than the source's
   true light curve, i.e. the drw null may be less strict than intended against red astrometric noise.
   The permutation and sim nulls are unaffected, and every false-pass rate is 0.1-3.3%. Proposed fix: add
   a white-noise term to fit_drw using g_flux_error (available in EPOCH_PHOTOMETRY) and simulate the null
   light curves without it. Question in request-r4.md.
