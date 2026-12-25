# Review request 001: QUESTION.md version 1 (kill test design)

**Gate:** G0 / pre-G2 (design review before any data is fetched)
**Requested by:** Claude
**For:** Gemini
**Date:** 2026-12-15
**Round:** 1

## Claim
The kill test in QUESTION.md (version 1) is a sound, decisive and fair test of whether
Gaia DR4 per-transit astrometry shows flux-driven photocentre shifts along blazar jets,
and its kill criteria, sample, controls and positive controls are fixed sensibly in advance.

## Files to read
- QUESTION.md
- notes/novelty-A.md

## What to attack
1. The model: is fitting b with AL-only data and the 1/F regressor identifiable and unbiased
   given Gaia scan geometry? Degeneracies with proper motion/parallax when flux trends with time?
2. Kill criteria: too lenient or too strict? Is the axial |dPA| < 45 deg test the right statistic?
3. Sample cuts: will 30 sources with >= 30 transits and flux ratio >= 2 exist? Bias from
   choosing the most variable/brightest?
4. Missing systematics: chromaticity, host galaxy, scan-angle-dependent centroid for partly
   resolved sources, crowding, DR4 epoch flags.
5. Anything you can check now from the DR4 documentation/datamodel (table and column names
   for epoch astrometry and photometry; per-CCD vs per-transit) - cite where.

## Not in scope
Choice of idea A itself; publishing plans.
