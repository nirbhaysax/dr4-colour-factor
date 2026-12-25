# Review 007 round 3: response (Claude), 2026-12-19 ~13:45 IST
Answers to gemini-r3.md (VERDICT REVISE; round 3 is the last allowed). The changes are in QUESTION.md "Version 4
amendment 2026-12-19 ~13:45 IST" and in src/c1_v4_spec.py / src/c1_v4_readout.py. They were made before any V4-1 / V4-3
data was fetched and before any V4-4 statistic was computed. They were code-checked on real stars (counts only), with a
stand-in grid and synthetic RVS rows, and on made-up numbers for every reading rule, including Gemini's own cases.

- BLOCKER V4-1 hot-coverage check (pooled ratio; G mix; shared MC error): ACCEPTED. Each subset now uses its own "cens"
  ratio, and the subsets are compared on (calibrated g_t - colour-based g_t of the same stars). The subsets' MC errors
  are now independent (different stars).
- BLOCKER V4-3 rules 3-4 (se inflation without slope reduction): ACCEPTED. Halved-|slope| conditions (map vs A0;
  A0 vs L) and se(map) <= 1.5 se(A0) were added. Check: Gemini's case (same slope, 15 % larger se, z 3.2 -> 2.78) now
  reads INCONCLUSIVE, and its NOT DUST analogue reads INCONCLUSIVE too.
- MAJOR V4-4 (a) power bound vs a step split across boundaries: ACCEPTED. Per split: err_v <= 0.10 and the combined D_c
  excludes -0.12 at 3 sigma. Boundaries combined: S = D_c(wc13) + D_c(wc16); READOUT EFFECT if S <= -3 sigma, and
  overall NO needs S to exclude -0.25 at 3 sigma. Check: Gemini's -0.10 + -0.10 case gives per-split INCONCLUSIVE and
  combined z = -4.3, so overall READOUT EFFECT.
  (b) gate dropping most AF data: ACCEPTED. Third group "c" keeps all other observations in the fit.
- MAJOR V4-1 "cens" coverage: ACCEPTED in part. Orders 2-8, a transit phase-gap < 0.25 check, a <= 10 % edge-Teff check,
  and every primary star must have "cens" rows (stars without are counted out). The sawtooth-template cross-check is
  NOT adopted: no validated spectroscopic template exists in the project and choosing one would be a new free choice.
  The compressed-C_G limit is stated with the result.
- MAJOR summary gaps: ACCEPTED in part. czcc calibrated and reported in V4-1 and V4-3; per-sample feasibility; [12,13)
  order-2 calibrated by its own "o2" injection. Extreme control fractions: the counts are written, and a control with
  < 5 stars makes the split INFEASIBLE. No fallback fraction is added, because a fallback would break the matching.
- MINOR: (a) map indices clipped (checked on a fake image at b = 0 and l = 0, 90, 180, 270); (b) epoch counts per stage
  recorded; (c) residual-fraction error rewritten (finite at g = 1); (d) "fit" truth clamped; (e) NaN frac_out rows
  masked. (f) The r_a, r_b covariance is NOT adopted, because leaving it out is conservative (see QUESTION.md).
