REFEREE REPORT on saxena-2026-gaia-dr4-colour-factor.pdf

File names are relative to the unpacked package, dr4-colour-factor-v1.zip. "Earlier review" means reviews/, opened only after my list was fixed. One slip: a text search showed me two lines of old wording from reviews/010-final-text/before-and-after.md before that. They held no review comments.

No finding is a BLOCKER, but 1 to 11 should be fixed before posting.

## FINDINGS

**1. [MAJOR]** Table 1, row 1: "Single scale factor for the column (RR Lyrae) | data download | Below 1 in both fields, depends on the time span used". Sect. 3.4: "This factor is below 1 in both fields (0.69 ± 0.10 and 0.64 ± 0.10 …)".
- Wrong: the plan written before the download tests "below 1" for the following field only.
- Evidence:
  - QUESTION.md, "Version 3, consolidated", test 2, and T2 in src/c1_tests.py use only the following field.
  - QUESTION.md, "Version 4", "Why", says the result in both fields was found after the fact.
  - 0.69 and 0.64 come from the later check PF16 (results/c1_pf16.json, 22 Dec), not from the planned test.
- Should state: planned were the following field and the change with time (T7). Below 1 in the preceding field was found afterwards. The quoted numbers are from PF16.

**2. [MAJOR]** "The complete list is in HISTORY.md of the data record."
- Wrong: the PDF names no data record. It has no DOI, link or data statement, and its only Zenodo DOIs are Ghavami and Kadlec.
- Should state: the DOI or address of the package. The earlier review lists this as still to come.

**3. [MAJOR]** "A separately written, simpler code gives the same curves (correlation 0.99)" and Table 1 "Same curves (correlation 0.99)".
- Wrong: a correlation ignores size, and size is what the paper is about.
- Evidence (results/audit_fresh.json against c1_pf17b.json):
  - The amplitude is only 0.85 (preceding) and 0.80 (following) of the main fit (my regression).
  - Early 2015 gives 1.02 against 1.39, and −2.23 against −2.68 mas µm.
  - The mismatch itself correlates at 0.97.
  - The code uses Lindegren's formula and does not divide by the recovered fraction.
- Should state: same pattern, 15 to 20% smaller amplitude and why, mismatch correlation 0.97.
- Related: the colour conversion alone moves the scale factor from 0.70/0.65 to 0.63/0.59 (c1_v4_dust.json, map against L). Sect. 5.2 says the conversion "can change the size" but gives no number.

**4. [MAJOR]** "The mismatch follows colour rather than brightness." (Abstract and Summary)
- Wrong: stronger than Sect. 5.1. There, brightness terms still lower χ² by 430 and enlarge the mismatch 1.7 and 1.4 times, for an unknown reason. With the same formal errors (p of order 10⁻⁶¹), colour alone is also rejected.
- Evidence: c1_pf18.json, t1_both_all_gain_joint 3499.9, gain_colour 3070.4.
- Should state: colour describes the mismatch better than brightness, but colour alone is not enough.

**5. [MAJOR]** "Both show that the column is right in outline but not in size." The Summary extends this to CCD rows.
- Wrong for the CCD rows in the preceding field. Sect. 4 itself says a constant fits better there (121 against 228).
- Evidence: correlation 0.30, best scale 0.23 ± 0.07 (c1_pf17b_row1_g). The row part of the column has scale 0.16 ± 0.05 (c1_pf14_row1_all_g).
- Should state: right in outline for the changes with time and for the rows of the following field only. The time correlations, which the paper never gives, are 0.86/0.84 (RR Lyrae) and 0.90/0.93 (Cepheids).

**6. [MAJOR]** "…would occur with a probability of only 0.006 and 0.009 … These values pass the limit of 0.001".
- Misleading: they pass only after χ² is divided, which one Appendix sentence mentions.
- Evidence: undivided, χ² = 37.6 and 45.6 for 17 degrees of freedom, so p = 0.0028 and 0.0002. In the following field the undivided p is below 0.001 for all four conversions (0.0001 to 0.0005; c1_v5c.json, chi2_*2).
- Should state: the division by 1.35 was fixed in advance, and without it the following field fails the limit.

**7. [MAJOR]** Sect. 5.2: "1.28 ± 0.12 … 0.85 ± 0.08 … 0.92 ± 0.17 and 0.53 ± 0.15", and "The four relative sizes come from a fit of the time blocks alone, so their errors may be too small."
- Wrong values: they use slope() in src/c1_v5_power.py. An earlier review rejected this method for the Cepheid test, and slope_xy() replaced it there but not here. It is biased low: random halves of the same stars give 0.925 and 0.937 instead of 1 (c1_v5_power.json, splits*_s_mean).
- Wrong reason: the errors are small because they are fit errors only.

| Relative size | Paper | Exact method, same fit | Exact, rows fitted too ± leaving out time blocks |
|---|---|---|---|
| preceding, 14.5–17 | 1.28 ± 0.12 | 1.32 | 1.32 ± 0.11 |
| following, 14.5–17 | 0.85 ± 0.08 | 0.90 | 0.92 ± 0.09 |
| preceding, ≥ 17 | 0.92 ± 0.17 | 1.00 | 1.00 ± 0.32 |
| following, ≥ 17 | 0.53 ± 0.15 | 0.57 | 0.63 ± 0.17 |

- Same paragraph: 0.61 ± 0.02, 1.07 ± 0.10 and 0.90 ± 0.06 carry star-scatter errors, while 0.69 ± 0.10 carries a time-block error (star scatter alone 0.018).
- Should state: the exact values, with errors of the Cepheid kind.

**8. [MAJOR]** "If it were the only cause, the scale factor of the column would be 0.98 and 0.96 for the whole sample" and Table 1 "Linear part too small".
- Misleading: bright stars set the whole-sample value. For G ≥ 14.5 in the preceding field the term alone predicts what is measured.

| G (preceding) | Expected | Measured |
|---|---|---|
| 14.5–16 | 0.91 | 0.90 ± 0.06 |
| 16–17 | 0.79 | 0.78 ± 0.09 |
| 17–18 | 0.76 | 0.56 ± 0.14 |
| 18–19 | 0.72 | 0.49 ± 0.27 |

- Evidence: c1_pf15_prediction.json (pred1_*), c1_pf15.json (map_old1_*).
- Should state: what excludes the term is the refit with it added, which gives 0.63 ± 0.02 and 0.65 ± 0.01 instead of moving towards 1 (map_new1_all, map_new2_all). The earlier review raised this and it was left out on purpose. I disagree, because the printed argument fails for the fainter stars.

**9. [MAJOR]** "a correction with a smooth colour leaves a residual position error of about 15 µas at all magnitudes (Figure 4)".
- Misleading: in src/c1_impact_pf17b.py (lines 64–75) the smooth colour is also the assumed true colour, so its own error is zero by construction. That is why the result is flat in magnitude. The single-visit case counts every departure from the smooth colour as error, and leaves visits without a usable colour uncorrected.
- Evidence that it matters: the simulations recover only 0.87/0.88 of the signal at G 18–19 (c1_pf15.json, *_18-19_ratio). My rough estimate is about 30 µas there instead of 15.
- Should state: the smooth colour is taken as exact, so the faint values are lower limits (text and caption).

**10. [MAJOR]** "The column explains 46% to 74% of the variance of the changes with time" (Abstract, Sect. 7.2).
- Wrong name, never defined: it is 1 − χ²(column)/χ²(constant) with the full covariance (src/paper_numbers.py, share*).
- Evidence: the variance explained in the Figure 1 curves is about 70% and 62% (RR Lyrae), 78% and 85% (Cepheids).
- Should state: the definition, or the actual variance.

**11. [MAJOR]** "All eight control checks passed".
- Missing: what they are. QUESTION.md (Version 5, third design) has four per field: shuffled colours, simulations, LMC against SMC, and more against less extra BP+RP light.
- Also unsaid: the simulation check differs from the one that failed for RR Lyrae (p > 0.01). For Cepheids the limit was rms ≤ 0.75 and no block above 2 error bars. The RR Lyrae rms (0.57, 0.56) would meet that rms limit.
- Should state: the checks and the different limit, set before the data.

**12. [MAJOR, package only]** README, "Rebuild everything".
- Three of the four download scripts cannot start. src/killtest_sample.py and src/fetch_killtest_sample.py are missing, and fetch_c1_rrl_full.py, fetch_v5_cepheid_meta.py and fetch_v5_epochs.py need them.
- pymupdf is missing from requirements.txt.
- data/derived/c1_impact_pf17b.csv stores source_id as rounded floats, so only 318 of 1447 match the sample.
- QUESTION.md takes its sample rule from notes/c1-full-sample-draft.md, which is not included.

**13. [MINOR]** Summary: "…in different CCD rows. Cepheids show a similar mismatch in a planned test".
- The planned test covered time blocks only.
- The frozen plan also promised Cepheid row curves, a comparison with RR Lyrae of the same magnitude, and the 62 bright Cepheids. I found none in the paper, HISTORY.md or c1_v5c.json.
- My values, relative to RR Lyrae: rows 0.51 ± 0.11 and 0.79 ± 0.06 (fit errors). Same magnitude 0.72 ± 0.11 and 0.79 ± 0.17.

**14. [MINOR]** "The fit recovers 0.96 … and 0.95 … and I divided the measured curves by these values."
- True only for the RR Lyrae time blocks. The rows used 0.99/0.92 (c1_pf17b_row*_ratio) and the Cepheids 1.00/0.97 (c1_v5c_ratio*).

**15. [MINOR]** "all time blocks except the short first one" contradicts "20 equal time blocks".
- The block is not short. It holds data only from about 2014.79 (QUESTION.md, Version 5, deviation 1).

**16. [MINOR]** Table 1: "Tests in chronological order" and "The complete list is in HISTORY.md".
- HISTORY.md omits the second PF14 result, "LOCALISED IN THE ROW PATTERN" (c1_pf14_reading_split, 8.4σ and 4.2σ).
- It lists the separate code before the Cepheids, while Table 1 puts it last.

**17. [MINOR]** Introduction: the column "gives the change in along-scan position per unit change of the effective wavenumber".
- A star's own colour change moves the position by minus that amount (Appendix A; Eq. D.5 of [Hernández et al.](https://arxiv.org/pdf/2612.03167)).
- Sect. 7.2 gives users no formula. Needed: centroid_pos_al + colour_factor_al × (ν_visit − nu_eff_used_in_astrometry).

**18. [MINOR]** "This leaves 1445 stars."
- The selection leaves 1447 (c1_full_analysis_sample.csv). Two were then dropped for having 1 and 5 usable colours.

**19. [MINOR]** Fabricius et al. "used epoch colours for 312 Cepheids and obtained smaller parallax errors for most of them".
- [Sect. 4.5](https://arxiv.org/pdf/2612.02792) takes each colour from a phase–colour model, so it is a smooth colour.
- It reports a general improvement with exceptions, and no count.

**20. [MINOR]** Iorio et al. "found that it affects the search for companions".
- That holds for their simulated DR3. For DR4 [they expect a weaker effect (Sect. 5.3)](https://arxiv.org/pdf/2603.20429).

**21. [MINOR]** Kadlec "found none above 3σ".
- This reports only one null. The title announces a visit-varying difference between the fields.
- notes/novelty-check-2026-12-17.md describes anticorrelated residuals linked to the colour factor. This is second-hand, as I could not open the record.

**22. [MINOR]** "for 50 additional parameters" and "With the same number of free parameters".
- I count 52 for brightness and 50 for colour. The star's own brightness term is linear in 1/flux (c1_fit.py), while the shared columns use G (c1_pf18.py), so only one redundancy per field is exact.
- A synthetic sample with the script's cut gives 50, 52 and 102 (joint). The earlier review settled on 50, which I think is wrong. No conclusion changes.

**23. [MINOR]** Method details that are missing:
- The noise terms and the 5σ clipping come from an earlier single-star fit with the DR4 column scaled freely (gsplit_fit), not from Eq. A1.
- The parallax "error" is the formal error of a five-parameter fit to ungated CCDs, not the catalogue value.
- "behaves like the shift alone" is the author's own result (audit_cf_colour.json) and is not shown.
- Colour is assumed single-valued in G, so loops are ignored.

**24. [MINOR]** Sources: the factor 0.86 is from Schlafly & Finkbeiner (2011, named in QUESTION.md) and is not cited. "one typical metallicity and reddening per Cloud (Skowron…)": the same metallicity, −0.5, is used for both Clouds, and the plan takes only the reddening from Skowron.

**25. [MINOR]** Language:
- Undefined: PSF, LSF, RVS, BP−RP, window class, ungated, and "visit" (Gaia's transit).
- "Shift" means both a displacement and a change of the colour factor (Sect. 4, in mas µm). "Factor" has three meanings.
- Abstract: "one fixed value" should be one per star. It does not say the RR Lyrae result is exploratory.
- "in a spreadsheet by Claude" is unclear. "( Gaia Collaboration" has a stray space (known).
- The PDF title and author fields are empty, and the header says "Draft version".

## CHECKED AND FOUND RIGHT (own code; mine / paper; preceding, following)

| Quantity | Mine | Paper |
|---|---|---|
| Time, measured = column | 579.0, 711.3 | 579, 711 |
| Time, one scale factor | 455.7, 476.8 | 456, 477 |
| Time, constant | 1536.9, 1324.0 | 1537, 1324 |
| Rows, measured = column | 228.5, 769.6 | 228, 770 |
| Rows, constant | 120.8, 1231.3 | 121, 1231 |
| Rows, one scale factor | 110.5, 180.7 | not given |
| Cepheids, measured = column | 217.3, 248.7 | 217, 249 |
| Cepheid / RR Lyrae mismatch | 0.795 ± 0.118, 0.745 ± 0.132 | 0.79 ± 0.12, 0.75 ± 0.13 |
| Pattern p (divided χ²) | 0.0061, 0.0090 | 0.006, 0.009 |

- Also right: the early-2015 and 2019 values, 11 and 16 µas, all user-impact numbers (from the per-star table), the sample counts, and the figure files against results/.
- Appendix A matches the code on equation, signs, prior, block edges, flag cuts and sky circles, except as listed above.
- Robustness: dropping 7 RR Lyrae and 6 Cepheids with a clearly wrong assumed colour changes little. Without the early-2015 block, the one-scale χ² falls to 342 and 184 (17 degrees of freedom), still excluded.
- Citations supported: Hernández et al. Sect. 2.3, Table 3 (effects 5–8) and Fig. B.3; [Rowell et al.](https://arxiv.org/pdf/2602.20906) Sects. 5.1.3 and 5.3.

## COULD NOT CHECK (all 12 web calls used)

- Ghavami and Kadlec: the Zenodo pages failed twice each (rate limit).
- DR4 documentation, Sect. 25.3.1: I reached only contents pages. So "which the column does not include" (Sect. 5.2) and "of this model only" (Sect. 7.1) are unverified. The parts of Hernández et al. I read do not settle it, and the project's own test PF21 reads "CANNOT TELL". Please confirm this at the source.
- "larger than in any of 40 simulated data sets": the maxima (77, 68) are only in QUESTION.md, not in a results file.
- The star with the 2.4″ neighbour: its id and the test without it are not in the package. No single star moves any time block by more than 0.46 error bars.
- Δχ² = 892, 245 and 430, the per-star scale factors and the simulations: compared with the results files only, as their inputs are not in the package.

Would I let it be posted after the fixes: yes, once findings 1 to 11 are corrected and the data link is in the paper.
