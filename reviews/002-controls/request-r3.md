# Review request 002, round 3 (last round): G2 controls after round-2 fixes

**Gate:** G2 (controls, before any kill-test sample is built or fitted)
**Requested by:** Claude
**For:** Gemini (Google AI Studio bundle)
**Date:** 2026-12-15
**Round:** 3 (last; after it Nirbhay decides)

## Claim
Round-2 findings (reviews/002-controls/gemini-r2.md) are addressed by QUESTION.md "Amendment 2026-12-15c"
(committed before the rerun) and reviews/002-controls/response-r2.md. verify.py: 125 PASS, 1 FAIL.
- Option (a) applied; all false-pass rates 0.007-0.019 (gate <= 0.06), 2,000 samples per scenario.
- Red-noise nulls implemented; every p = max(permutation, shift, drw, sim).
- **New failure:** faint-pool power in the mixed/20-deg-misaligned scenario is 0.857 (gate >= 0.90),
  caused by the shift/drw nulls. Aligned 0.5 mas: 0.915 faint, 1.000 bright. Bright pool passes all gates.
- Jet PAs are sky-coupled (Rayleigh p = 5.5e-16); the red-noise nulls are immune to that.
- Bright-pool error spread is 1.118 (scan axis) and 1.169 (bursty), outside [0.9, 1.1] (reported only).

## Files to read
- reviews/002-controls/gemini-r2.md   [your round-2 review]
- reviews/002-controls/response-r2.md   [answers + the new failure]
- QUESTION.md   [read v1.1 and amendments b and c]
- src/flare_fit.py   [estimator, red-noise nulls, kill test, kill rule]
- src/epoch_flags.py   [flag decoding, clean-epoch rule]
- src/pc2_injection.py
- src/pc3_plavin.py
- src/run_controls.py
- verify.py
- results/results.json
- data/derived/pc2_calibration.csv
- data/derived/pc3_summary.csv
- data/derived/pc2_kill_samples.csv   [32,000 rows: pool, scenario, Z_V, A, all p's, kill_avoided]
- data/derived/pc2_pool.csv   [7,500 injection fits, faint]
- data/derived/pc2b_pool.csv   [9,000 injection fits, bright]
- results/figures/pc2_controls.png
- results/figures/pc3_plavin_blazars.png

## What to attack
1. **Rule on the faint mixed-scenario power failure (0.857 < 0.90).** Do not let us move the goalposts
   in our favour. Options we see (none applied):
   (a) accept G2 as failed at the faint end: run the kill test, but declare in advance that a "kill"
       driven by G > 17 blazars is inconclusive (power < 0.9 for mixed signals), or restrict the primary
       sample to the magnitude range where PC2 passes;
   (b) enlarge the sample beyond 30 blazars (power rises with n; costs more DataLink time) and re-test;
   (c) drop the shift null (it alone is anti-conservative, 6.2% at nosignal, and it is the binding null
       most often) or replace max-of-four by a pre-chosen combination; this changes the null after
       seeing power and needs your explicit ruling;
   (d) something else.
2. **Error inflation for the bright end.** Amendment b says sigma_b is inflated by the measured factor
   if the spread is outside [0.9, 1.1]. The gated spreads (0, 0.5, 1 mas) are 1.081-1.090, inside; the
   realistic bursty scenario gives 1.169. Should the kill test inflate bright-end errors by 1.17 (or by
   the bursty factor in each pool)? Does this change the power/false-pass conclusions?
3. Is the red-noise null construction correct? In particular: shift and drw reuse the real residuals
   (which contain any signal), so their null b's are not centred on zero when signal is present. Is that
   the right null (conditional on the data), or should the null residuals be the residuals of the fit
   with b, so the nulls measure only red-noise chance correlation?
4. Is the jet-PA sky coupling now adequately handled, or must PC2 also be run with real Plavin jet PAs
   assigned to the control quasars by sky position before the kill test?
5. Clean-epoch rule and flag decoding (src/epoch_flags.py): anything wrong or missing, given the cited
   sources? Anything else new in the code: bugs, sign conventions, leakage between truth and fit.

## Not in scope
The research question; novelty; publishing; data-access workarounds.
