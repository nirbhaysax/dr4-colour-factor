# Response to review 002 (G2 controls), round 1

Reviewer: claude-fresh.md (interim fresh-Claude review; VERDICT: REVISE). Gemini was out of Antigravity
quota and reviews round 2 (bundle for Google AI Studio). Design changes approved by Nirbhay on
2026-12-15 are in QUESTION.md "Amendment 2026-12-15b" (commit c3b12cb). All numbers below are written
by `src/run_controls.py` into results/results.json and re-checked by verify.py.

### 1. [BLOCKER] A passes for b of random orientation (b = 0 null only)
**Status:** Fixed (design amendment, points 1-2). Sample-level null is now the jet-PA permutation
(src/flare_fit.py `kill_test`), and A must also survive leave-one-source-out. New PC2 scenarios with b at
random angles to the jet: the idea survives in 0.048 (faint, 0.5 and 1 mas) and 0.036 / 0.080 (bright,
0.5 / 1 mas) of 500 samples, versus 0.19-0.37 before. See item 14 for the threshold problem this exposed.

### 2. [MAJOR] Colour column 1000x too small and sign-flipped
**Status:** Fixed. Confirmed independently (gaiasupdate 1.1.2 multiplies colourFactorAl by -1e3);
`pc1_refit.COLOUR_FACTOR_SCALE = -1e3`. PC1 with DR4's own noise model now matches the catalogue to
median 0.0003 mas (faint) / 0.0007 mas (bright) in position, was 0.0086 / 0.0041.
`pc1_*_B_median_dpos_mas`.

### 3. [MAJOR] Fixed AGIS excess noise absorbs the signal
**Status:** Fixed (amendment point 4a). `flare_fit.fit(noise="free")` fits eps and tau per source by REML.
J1824+5651: reduced chi^2 1.09 (was 0.70), sigma(b along jet) 0.21 mas (was 0.28). PC2 uses the same
estimator, so the injections now include this effect.

### 4. [MAJOR] PC2 trials not independent; overlapping samples; no bright sample-level power
**Status:** Fixed / partly deferred. Error calibration now quoted with 68% intervals from resampling
SOURCES (data/derived/pc2_calibration.csv). The bright pool was extended to 60 ICRF3 quasars (same rule,
first 60 by random_index; first 20 unchanged) and has its own sample-level tests. Deferred: 30-source
samples drawn from 50 or 60 sources still overlap, so the power figures are not independent estimates;
stated as a caveat.

### 5. [MAJOR] Proposed PC2 repair too lenient; drops calibration
**Status:** Fixed (amendment point 5). Criteria now: bias |ratio - 1| < 0.05; std of normalised
errors in [0.9, 1.1]; sample-level power >= 0.9 and false pass <= 0.06. Results: bias 1.001 / 1.024
(faint), 0.999 / 0.996 (bright); error spread 1.037-1.048 (faint), 1.054-1.092 (bright), all inside
[0.9, 1.1]; power 0.976 / 0.972 (faint), 1.000 / 1.000 (bright). "PA within 20 deg at SNR >= 5" is
reported for information only.

### 6. [MAJOR] Plavin's two sources would decide A
**Status:** Fixed (amendment point 3): excluded from the primary kill-test sample; A must survive
leave-one-source-out.

### 7. [MAJOR] Not reproducible from the repo
**Status:** Fixed. `src/run_controls.py` regenerates every derived table, results.json and the three
figures from data/raw (one command). Notebook-cell writes are gone. verify.py rewritten: every number is
recomputed from the derived tables with the standard library, including the kill rule from the raw
p-values and PC3's b along the jet from b_E, b_N and the jet PA (not from the b_par column). The fetch
scripts LOG.md names (fetch_tap_schema.py, fetch_step0_sample.py) and all manifests are in the repo;
they were simply not in the reviewer's copy.

### 8. [MINOR] Z_V invariant to a common error scale
**Status:** Accepted. The amendment's inflation rule is per magnitude range, which is what matters.

### 9. [MINOR] 1/F scaled including unfitted transits
**Status:** Fixed (amendment point 4b). J1058+0133 b along jet now 1.23 +- 0.17 mas (was 1.36 +- 0.18).

### 10. [MINOR] PC3 direction-only; J1824 amplitude; out-of-sample test not reported
**Status:** Fixed. Post-DR3 window added (out of sample w.r.t. Plavin's DR3 data): J1058+0133
+1.23 +- 0.22 mas, J1824+5651 +4.53 +- 0.57 mas, both within 4 deg of downstream. Plavin's "~1 mas" is a
general statement, not a per-source prediction; J1824's ~4.4 mas over a 6.6x flux range is noted, not
claimed as agreement in amplitude.

### 11. [MINOR] Clipping never ran; latent bookkeeping bug; ML not REML
**Status:** Fixed. Final fit always belongs to the returned clip set; variance parameters by REML.

### 12. [MINOR] PC2 realism (RUWE cut, single DRW timescale, no chromatic term)
**Status:** Deferred to the kill-test design notes (caveats). Window-class shift measured by the reviewer
(0.006 +- 0.006 mas) noted.

### 13. [MINOR] Bright excess may be real wobble; photometric flags; missing BP/RP
**Status:** Deferred. Flag bits to be decoded before the kill test; missing epoch BP/RP (14-20 transits
per PC3 source) affects only the chromatic check.

### 14. NEW (found by the analyst in the rerun): the false-pass threshold 0.06 is at the expected rate
The kill rule passes if Z_V (alpha 0.05) OR A (alpha 0.01, robust) is significant, so the expected
false-pass rate is about 0.06 by construction; a 0.06 threshold then fails about half the time by chance
(the same kind of flaw as the old PC2 criterion). Results against the threshold as written: no signal
0.066 (faint) FAIL, 0.054 (bright) pass; random orientation 0.048 / 0.048 (faint) pass, 0.036 pass /
0.080 FAIL (bright 1 mas). Binomial 1-sigma for 500 samples is ~0.011, and samples overlap.
**Not changed after seeing the data.** Proposal for round 2 (Gemini, then Nirbhay): judge the false-pass
rate against its nominal value with uncertainty (e.g. <= 0.06 + 2 x binomial sigma with >= 2000 samples),
or lower alpha_ZV so the nominal OR-rate is 0.05.

## Next
Round 2: Gemini (Google AI Studio bundle) checks that the amendment and rerun resolve findings 1-13 and
rules on item 14.
