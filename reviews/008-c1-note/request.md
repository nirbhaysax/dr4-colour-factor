> **REPLACED (2026-12-23) by review 010** (reviews/010-final-text/): this request describes a draft that was set aside. Do not answer it.

> **ON HOLD (2026-12-22 15:35 IST): do not review yet.** This request describes a draft that is set aside; it will be rewritten for
> Nirbhay's own text (paper/writing-plan.md).

# Review request 008: the C1 note, before anything leaves the repo

**Gate:** G4 (last review before publication: Zenodo preprint + Skydex entry, later RNAAS)
**Requested by:** Claude | **For:** Gemini | **Date:** 2026-12-22 | **Round:** 1
**Reviewer model:** Gemini Helium (new for this review; reviews 001-007 used an earlier Gemini). Please write your model
name on the line under VERDICT.

## Claim
CANDIDATE. In 1,445 RR Lyrae stars the transit-to-transit part of the chromatic along-scan shift is 0.702 +- 0.017
(FoV 1) and 0.653 +- 0.011 (FoV 2) of what DR4's colour_factor_al predicts (calibrated g_t, dust-map reddening), and it was
higher in the DR3 data span than after it. Not claimed: an error in DR4 positions, or a difference between the fields.
Every number in the note is written by code (src/note_numbers.py); the values above are copied from results/c1_v4_dust.json.

## Files to read
- paper/note.tex   [the text to be published]
- paper/numbers.tex   [macros used in it]
- results/note_numbers.json   [each number with its source key]
- results/figures/note_fig.png
- results/note_fig.json
- src/note_numbers.py
- src/note_figure.py
- reviews/006-c1-full/decision.md   [agreed wording]
- reviews/007-c1-v4/decision.md
- QUESTION.md   [from: ## Version 3, consolidated]
- notes/c1-postfreeze-checks.md   [PF1-PF14 plans]
- LOG.md   [from: ## 2026-12-19 05:30 IST: C1 full run finished]
- src/c1_pf14.py   [new, not reviewed before]
- results/c1_pf14.json   [new]
- results/c1_v4_dust.json
- results/c1_t7ccd.json
- results/c1_v4_readout.json
- results/c1_impact_full.json
- src/c1_fit.py
- src/c1_fov_tests.py
- src/c1_injection.py
- src/c1_v4_spec.py

## What to attack
1. Wording: does any sentence say more than the evidence, or hide something a reader needs? Check the title, the abstract
   and "What it means for users" first. Is the primary test (T1), which passed but is not claimed, reported fairly?
2. "What the factor contains": Hernandez et al. 2026 (arXiv:2612.03167) Sect. 2.3 says C_w comes from the ELSF / PSF calibration
   and that AGIS takes care of some of the remaining linear chromaticity (Sect. 3.4). Is it right that colour_factor_al may
   therefore leave out AGIS's own colour term? If you know the paper or the DR4 data model, say what it states. How large would
   that term have to be, and with what sign and time behaviour, to give g_t ~ 0.65-0.70?
3. PF14 (new): is the noise bound (A) a true upper bound on errors in variables from noise in colour_factor_al? Are the
   20-40 d lag, the same-row pairs and the use of 9-CCD transits sound? Is split (B) coded as its plan says, and is its reading right?
4. The calibration: g_t is divided by injection ratios of about 0.93-0.95 that take colour_factor_al as exact. Is any other
   attenuation left out (e.g. colour amplitude compressed by the colour-magnitude relation, light-travel or phase lag between
   G and BP-RP, hysteresis of colour against G around the cycle)?
5. Could AGIS itself lower g_t, by absorbing part of the colour signal in attitude, calibration or the source solution?
6. Is the length within RNAAS limits (1,500 words in all, one figure), and is anything needed for reproduction missing?
Please mark as BLOCKER only what must be fixed before publication; the rest MAJOR / MINOR.

## Not in scope
The frozen verdicts of Versions 3 and 4 (reviews 006 and 007, closed) and the Version 5 design.
