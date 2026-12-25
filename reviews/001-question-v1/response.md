# Response to review 001: QUESTION.md v1, round 1

Reviewer: gemini.md (VERDICT: REVISE). All changes are in QUESTION.md "Version 1.1",
written before any data was fetched (version 1 kept for the record).

### G1. [BLOCKER] Signed along-jet stack can cancel
**Status:** Fixed. Kill criterion 2 is now the sign-agnostic, variance-normalised
anisotropy A = sum[(b_par/s_par)^2 - (b_perp/s_perp)^2]; power checked on 50/50 sign injections.

### G2. [BLOCKER] White-noise shuffle null is anti-conservative for red-noise light curves
**Status:** Fixed. Nulls are now circular time shifts, DRW-simulated light curves, and
astrometric noise simulations with per-transit correlated noise; the most conservative is used.

### G3. [MAJOR] Raw max/min cut and 1/F leverage
**Status:** Fixed. Robust 95th/5th percentile ratio with quartile occupancy; WLS; leave-one-
transit-out and drop-faintest-10% checks.

### G4. [MAJOR] CCD vs transit data model
**Status:** Fixed. Step 0 reads the live schema first; transit-level primary estimator with
CCD flag cuts; reduced chi^2 ~ 1 required in Positive Control 1.

### G5. [MAJOR] Host, G=13 window switch, chromaticity, blends deferred
**Status:** Fixed, with one change: neighbour, multi-peak and G<13.5 cuts added; chromatic
refit and host flag moved inside the kill test. Disputed in part: no RUWE cut, because the
flux-driven shift itself can inflate RUWE and the cut would remove the signal.

### G6. [MINOR] Binomial test dilution
**Status:** Fixed. SNR-weighted Rayleigh test on 2*dPA.

### G7. [MINOR] Coordinate convention; PC3 window
**Status:** Fixed. Convention defined, parallax factor explicit, PC3 on both baselines.

## Next
Round 2: ask Gemini to check only that version 1.1 resolves these findings.
