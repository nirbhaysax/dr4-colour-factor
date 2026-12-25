# Response to review 009, round 2 (Gemini Helium: REVISE), 2026-12-22

Plan: "Version 5, third design" in QUESTION.md. Code: src/c1_v5c.py (summary), src/c1_pf17b.py (joint(), slope_xy()). The test on RR Lyrae and the power are in results/c1_v5c_standin.json and c1_v5c_power.json.

1. BLOCKER, shared scans. **Accepted.** Error of s = max(least squares, jackknife over 20 time blocks, jackknife over 20 sky patches). On the RR Lyrae stand-in: 0.126 / 0.121 / 0.165 (FoV 1), 0.084 / 0.083 / 0.106 (FoV 2).
   A jackknife of s was chosen over a clustered covariance because 20 clusters cannot fill a 40-column matrix.
2. BLOCKER, no shape test. **Accepted.** SAME MISMATCH needs p > 0.001 for the shape; new readings RELATED MISMATCH and OTHER MISMATCH.
3. MAJOR, slope. **Accepted.** slope_xy minimises chi2(s) directly, error from delta chi2 = 1, no bias factor. Simulated mean for true 0 / 0.5 / 1 / 1.5: -0.003 / 0.499 / 1.001 / 1.497 (FoV 1), -0.005 / 0.502 / 0.996 / 1.511
   (FoV 2).
4. MAJOR, CCD rows. **Accepted and tested on the RR Lyrae (PF17b, planned and committed before the run).** All 54 columns together: readings unchanged (SHAPE), chi2 of the scaled column 456 / 477 for 18 (time only: 435 / 417).
   The joint fit is now the measurement.
5. MAJOR, injection control. **Accepted.** rms <= 0.75 and no block above 1.75 (stand-in 0.48 / 0.43, largest 1.12). On the full RR Lyrae sample: rms 0.57 / 0.56, p 0.003 / 0.015, so a small real bias exists; it is
   stated in the log and is small against chi2 of 456.
6. MAJOR, controls (iii), (iv). **Accepted.** Matched in G, own attenuation, shared reference cancelled by regressing the difference of the two curves.
7. MAJOR, readings and the colour scale. **Accepted:** size window 0.7 - 1.3 with 2 sigma; outcome rates for s = 0, 0.3, 0.5, 0.7, 1 and another pattern in results/c1_v5c_power.json. **Colour scale alpha(t), disputed with a test:**
   the fits do not use the epoch BP - RP of a transit but C_G, one quadratic colour-G relation per star evaluated at that transit's G, so a scale drift in BP - RP does not enter transit by transit. Measured anyway from 1,445
   stars, epoch colour against C_G per block: within 1.4 % of 1 in 19 of 20 blocks (first, short block 0.914 +- 0.033). The mismatch is of order 30 - 50 % of the changes of the column.
8. MINOR. Rows are 1 - 7 in all data (checked); 18 degrees of freedom used; d is sorted by transit in c1_fit.prepare. The error of the attenuation is ~1 % and common to all blocks; not added.

# Round 3 (APPROVE, six MINOR), 2026-12-22: changes made before any Cepheid epoch data
sigma <= 0.25 added to SAME and RELATED MISMATCH; largest single block in the injection control 1.75 -> 2.0 (the full RR Lyrae sample reached 1.17 in the time-only fit); "measured = column" is now inflated by
the patch jackknife of the column's own scale, not of s; controls (iii) and (iv) use the patch jackknife too; s without the first short block is reported. Stand-in and outcome rates repeated: all controls pass,
SAME MISMATCH; rates unchanged. The common error in time shared by all stars of both Clouds stays a stated limit: it is part of what is being measured.
