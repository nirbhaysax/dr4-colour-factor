You are an independent referee for an astronomy analysis. Your job is to find what is
wrong, not to be encouraging. Do not edit, create or delete any files except the reply
file if you are asked to write one.

Read every file listed under "Files to read". Rebuild the argument yourself from the
code and data rather than trusting the claim's wording. Try to break the claim:
alternative astrophysical explanations, selection effects, instrument or catalogue
systematics, crossmatch errors, wrong units, epochs or sign conventions, coding bugs,
and statistical problems (multiple testing, look-elsewhere, small N, unmatched
controls). If you can, recompute at least one headline number independently and say
whether it matches.

Reply in exactly this format:
VERDICT: APPROVE  or  VERDICT: REVISE  or  VERDICT: REJECT
## Findings
Numbered. Each: [BLOCKER|MAJOR|MINOR], where (file and line, or which number), what is
wrong, and the specific test that would settle it.
## What I checked and how
## What I could not check
## Strongest alternative explanation
If you found nothing wrong, say what you tried. No praise, no summary of the claim.
APPROVE means no BLOCKER or MAJOR findings remain.
---
# Review request 002: G2 controls (Step 0, PC1, PC2, PC3, bright supplement)

**Gate:** G2 (controls, before any kill-test sample is built or fitted)
**Requested by:** Claude
**For:** Gemini
**Date:** 2026-12-15
**Round:** 1

## Claim
The kill-test estimator in src/flare_fit.py is correct and calibrated well enough to run the kill test
frozen in QUESTION.md v1.1 + amendment, given these control results (all in results/results.json, each
re-checked by verify.py):
- PC1: refits of DR4 astrometry from epoch astrometry match the catalogue. ESA's gaiasupdate: exact
  (~5e-6 mas). Ours: median |d position| 0.0086 mas (50 faint CRF4 quasars, G 17.2-19.0) and 0.0041 mas
  (20 bright ICRF3, G 14.0-17.0); median |d pm| <= 0.0023 mas/yr; median reduced chi^2 1.04.
  Tolerances 0.05 mas / 0.01 mas/yr. Scan-angle sign convention confirmed numerically.
- PC2: injected b is recovered without bias (mean along/injected 0.99-1.02); 30-source power at
  0.5 mas with faint-quasar noise: Z_V 0.979, A 0.995; with 20% no-signal sources and 20 deg
  misalignment, P(kill avoided) 0.997. The frozen single-source criterion is NOT met (see attack 1).
- PC3: Plavin 2026's two example blazars show b pointing downstream along the VLBI jet within 2 deg:
  J1058+0133 +1.36 +- 0.18 mas, J1824+5651 +4.47 +- 0.28 mas (full DR4); same sign in the DR3 window.

## Files to read
- QUESTION.md   [v1.1 + amendment = the frozen design]
- STATE.md
- LOG.md   [entries from "Step 0" onwards]
- notes/step0-datamodel.md
- src/pc1_refit.py
- src/flare_fit.py   [the kill-test estimator]
- src/pc2_injection.py
- src/pc3_plavin.py
- src/fetch_pc1_quasars.py
- src/fetch_pc1b_bright.py
- src/fetch_pc3_plavin.py
- src/fetch_vlbi_catalogues.py
- src/rfc.py
- verify.py
- results/results.json
- results/figures/pc1_refit_vs_catalogue.png
- results/figures/pc2_injection_recovery.png
- results/figures/pc3_plavin_blazars.png
- data/derived/pc1_refit.csv   [50 rows: catalogue vs ESA (A_*) vs our (B_*) fits]
- data/derived/pc1b_refit.csv   [20 rows, same, bright ICRF3]
- data/derived/pc2_pool.csv   [4500 rows: one injection fit each; amp_true, pa_true, bE, bN, cEE, cEN, cNN, b_wald]
- data/derived/pc2b_pool.csv   [1800 rows, same, bright]
- data/derived/pc2_sample_stats.csv   [10000 rows: scenario, Z_V, A of simulated 30-source samples]
- data/derived/pc3_summary.csv   [4 rows: b along/across jet per source and window]
- data/raw/pc3_J1058p0133_epoch_astrometry.csv   [one DR4 DataLink file, for checking the data model]

## What to attack
1. PC2 single-source criterion. QUESTION.md v1.1 asks for "|b| within 1 sigma AND PA within 20 deg in
   >= 68% of trials". With correct Gaussian errors "|b| within 1 sigma" alone happens ~68% of the time
   (measured 0.52-0.69 in every SNR bin, pc2_frac_amp_1sigma_*), so the joint >= 68% is unattainable at
   any SNR. Measured joint rates: 0.254 / 0.426 (faint), 0.527 / 0.623 (bright). PROPOSAL (to be added as
   a dated amendment only if you approve): replace it with (a) |mean along/injected - 1| < 0.05,
   (b) PA within 20 deg in >= 68% of trials with SNR >= 5, (c) error calibration as in attack 2.
   Is this a fair repair or moving the goalposts? Does the kill test (sample-level) still pass anyway?
2. Error calibration. Under b = 0 the normalised b components have std 1.044 (faint) and 1.117 (bright);
   2D Wald false-positive rate 6.9% / 8.7% at nominal 5%. Z_V uses w = Wald SNR as weights and A uses
   (b/sigma)^2, so too-small errors inflate both. The kill test's nulls are empirical (QUESTION.md v1.1
   nulls a-c, calibrated on radio-quiet controls). Is that enough, or should we also inflate sigma_b per
   source (e.g. by the null std of its magnitude bin) before computing Z_V and A? Note the PC2 null uses
   the same real noise per source across 30 light curves, so it is closer to a flux-shuffle null than to
   null (c).
3. PC2 realism. Light curves are simulated (DRW, 200 d, 0.3 mag, 1% flux noise) and independent of the
   astrometric noise, so no flux-correlated systematic is in the null. Is the DRW/flux-noise choice
   reasonable for blazars at G 13.5-17? What is missing (e.g. colour change with flux -> chromatic AL
   shift through colour_factor_al, see notes/step0-datamodel.md point 2)?
4. Design specifications from Step 0, for your approval: (i) PC1 used DR4's own 6-parameter model
   (5 + pseudocolour with ESA's prior) instead of "the standard 5-parameter solution"; (ii) the chromatic
   check should use colour_factor_al_i * (nu_eff,i - nu_eff_used) with nu_eff,i from epoch BP/RP,
   reported jointly with b and with its correlation to 1/F.
5. PC3 and sample hygiene. J1058+0133 and J1824+5651 are Plavin's showcase sources. If they pass the
   kill-test cuts, should they be excluded, or kept with a result also reported without them? Also:
   J1824+5651 has reduced chi^2 0.71 (errors overestimated?); no photometric flag cut was applied
   (bit meanings of transit_proc_flags / phot_ccd_proc_flags not yet looked up); gating is barely tested
   (8 of 1743 bright transits). Which of these must be fixed before the kill test?
6. Bright supplement source: ICRF3 (radio-loud, many blazars) instead of radio-quiet quasars, because
   the random_index scan timed out. Acceptable for PC1/PC2? (It cannot serve as the radio-quiet control.)

## Not in scope
The research question and kill criteria themselves (frozen in review 001); novelty; publishing.
Data-access workarounds (60 s anonymous TAP limit, slow DataLink, CDS outage) except where they change
which sources were selected.

## Relevant checklist sections
Reviewer brief: alternative explanations, selection effects, instrument/catalogue systematics, sign
conventions, coding bugs, statistics. Please recompute at least one number from the data/derived files
(e.g. pc1_B_median_dpos_mas or pc2_power_zv_0p5) independently.

---
All paths above are relative to the repository root, which is your current working folder. Open and read each one.
