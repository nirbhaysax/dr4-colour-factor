SECOND REFEREE REPORT on paper.pdf (version of 24 December 2026)

Reviewer: Claude Opus 5.6, in a separate session that did not know the project before the first round. File names are relative to the unpacked data package.

In short: one sentence must be corrected before posting (finding A). Nothing else stands in the way once the link to the data is in.

## 1. FINDINGS 1 TO 25

| No. | Status | Evidence |
|---|---|---|
| 1 | PARTLY | Sect. 3.4 is right: "It does lie below 1 in the following field and, as I found afterwards, also in the preceding field." Table 1, row 1 still names no field (finding E). |
| 2 | NOT FIXED | The data record has no DOI or address yet (known, finding B). |
| 3 | FIXED | "curves of the same shape (correlation 0.99) but with amplitudes smaller by 15% and 18%" |
| 4 | FIXED | "Colour alone is therefore not a complete description." |
| 5 | FIXED | "it follows the changes with time in outline but not in size"; the Summary treats the CCD rows separately. |
| 6 | FIXED | "in the following field only because the plan allows for the scatter between sky regions"; the values without this allowance are given. |
| 7 | FIXED | New values from src/c1_pf22.py; the error rule is in Appendix A. |
| 8 | FIXED | "Adding it to the column does not repair the mismatch, as the average scale factor becomes 0.63 and 0.65 instead of 0.69 and 0.64." |
| 9 | FIXED | "27 µas for 18 ≤ G < 19 (Figure 4), including the error of the smooth colour itself" |
| 10 | FIXED | "The column explains 71% (preceding) and 62% (following) of the variance", which is now the actual variance. |
| 11 | FIXED | All four checks are named, with "judged here by an rms deviation below 0.75 error bars". |
| 12 | FIXED | Both killtest scripts, the sample note and pymupdf are in. All imports resolve, and 1447 of 1447 star numbers match. I did not run the downloads. |
| 13 | FIXED | Rows and same-magnitude values are in Sect. 6, the 62 bright Cepheids in HISTORY.md. Summary: "a similar mismatch with time in a planned test". |
| 14 | FIXED | "I divided the measured curves by these values, and those of the Cepheids by their own." |
| 15 | FIXED | "except the first, which holds little data" |
| 16 | FIXED | HISTORY.md now has "LOCALISED IN THE ROW PATTERN" and the same order as Table 1. |
| 17 | FIXED | Sect. 7.2 gives the formula, and its sign agrees with Appendix A. |
| 18 | FIXED | "This leaves 1447 stars, of which 1445 have enough usable colours" |
| 19 | FIXED | "obtained generally smaller parallax errors" |
| 20 | FIXED | "harder to detect in DR3, and less so in DR4" |
| 21 | FIXED | "differences between the fields that change from visit to visit in very red stars" |
| 22 | FIXED | "for 52 additional parameters" |
| 23 | FIXED | Appendix A: "The excess errors come from a first fit of each star alone"; caption: "formal parallax error of the same fit". |
| 24 | FIXED | Schlafly & Finkbeiner (2011) is cited; "one metallicity and the typical reddening of each Cloud". |
| 25 | FIXED | Terms explained or removed, title and author now in the PDF properties. The header still says "Draft version" (finding O). |

## 2. NEW AND REMAINING FINDINGS

### MUST

**A. Introduction, on Jiménez Alba (2026):** "Between the CCDs of one visit (a passage of the star across the focal plane) their positions follow the column".
- This holds only for the average of the two fields. [The abstract of the record](https://openalex.org/W7252846490) lists 1.19 for field 1 (preceding) and 0.73 for field 2 (following), without errors, against 0.94 ± 0.04 overall.
- This project's own RR Lyrae stars do not follow the column there either: 0.87 (preceding) and 0.66 (following), both ± 0.01, with model spectra (results/c1_synth_star.json, c1_ss_A0.3al_gs_w1_all_g and c1_ss_A0.3al_gs_w2_all_g). The paper does not report this.
- Suggested: "Between the CCDs of one visit (a passage of the star across the focal plane) the shifts are 0.94 ± 0.04 times the predicted ones on average, but 1.19 and 0.73 times in the two fields. Between visits the factor is 0.67 ± 0.03."
- Also useful, but only a SHOULD: the project's own two values in Appendix A, where g_v is defined.

**B. Data record (known).** The DOI is missing, and the note of Table 1 points to "HISTORY.md of the data record", which a reader cannot find yet.

### SHOULD

**C. Sect. 6:** "its best single scale factors are 0.77 ± 0.08 and 0.79 ± 0.14".
- A reader will compare these with 0.69 and 0.64 in Sect. 3.4, but those come from another method (one factor per star, then averaged).
- By the method used for the Cepheids, the RR Lyrae stars give 0.75 ± 0.11 and 0.66 ± 0.22. The values are in results/c1_pf17b.json (c1_pf17b_time1_g, c1_pf17b_time2_g). The errors are mine, from leaving out one time block at a time.
- Suggested addition: "(0.75 ± 0.11 and 0.66 ± 0.22 for the RR Lyrae stars by the same method)".

**D. Sect. 6, CCD rows:** "the mismatch of the Cepheids is 0.51 ± 0.11 and 0.80 ± 0.07 times that of the RR Lyrae stars".
- The first error is too small. Leaving out one row at a time gives ± 0.18, because the result hangs on row 7 (0.67 without it, 0.44 to 0.55 without any other row). The second error stands (I get ± 0.05).
- Appendix A explains errors from time blocks and sky regions, but not how the row errors were made.
- Both values are clearly below 1, by 2.8σ (with ± 0.18) and 3.0σ, and the paper does not comment on it. The values in time point the same way: 0.79 and 0.75 combine to 0.77 ± 0.09 if the fields are independent.
- Suggested: "0.51 ± 0.18 and 0.80 ± 0.07", and one sentence: "The mismatch tends to be smaller in the Cepheids."

**E. Table 1, row 1:** "Below 1, changes with time". Suggested: "Below 1 in the following field, changes with time". That is what was planned.

**F. Package:** HISTORY.md and notes/c1-postfreeze-checks.md refer to reviews/011-audit, but reviews/ ends at 010. Add the folder with both reports and the answers before the upload.

**G. AI disclosure:** it names only Gemini as reviewer. README.md mentions a further AI reviewer of the finished paper. Readers should know that this was also Claude, the model that did most of the analysis. Suggested: "A separate Claude session that did not know the project reviewed the finished paper."

### OPTIONAL

- **H. Appendix A, last sentence:** "divided by the square of the ratio of the third estimate to the first (1.07 and 1.35)". The two numbers are already the squares (the ratios are 1.04 and 1.16), so a reader may square them again. Suggested: "χ² was divided by 1.07 and 1.35, the square of the ratio of the third estimate to the first."
- **I. Sect. 3.1:** "small differences in colour between rising and falling light" has no number. The project has one: colours taken from the pulsation phase change the average scale factor by +0.01 and +0.05 (results/c1_fov_tests_full.json, c1_ft_m2_g_1_all and _2_all against c1_ft_fov_g_1_all and _2_all, not corrected for noise).
- **J. Sect. 4:** "both show a high peak in the preceding field". The column reaches only 0.56 there, below its own level of about 0.95 in 2019. "A peak" is enough.
- **K. Figure 4, caption:** say that the smooth colour includes its own error, and that visits without a usable colour stay uncorrected in the single-visit case.
- **L. Sect. 6:** the plan had a second limit for the simulated data, no block above 2 error bars. Only the first is given.
- **M. Sect. 3.4:** "Every limit used to judge a test in this paper was set before its result was calculated." I found nothing against this in QUESTION.md or the notes. An outside reader cannot check it, because the package has no list of commits with dates.
- **N. HISTORY.md:** the row on the separate code for the Cepheids still says "same curves". "Same shape" is meant.
- **O. Leftovers:** the header "Draft version December 24, 2026", and paper/overleaf/refs.bib in the package, which holds only 9 of the 25 references.

## 3. NEW NUMBERS, RECALCULATED

All agree with the paper after rounding:
- **Sects. 3.3 and 4:** 15% and 18%; correlations 0.86 and 0.84. "One check did not pass" is right, as the shuffled colours of the RR Lyrae stars pass (p = 0.46 and 0.19, from the results file).
- **Sect. 5.2:** all six relative sizes with their errors.
- **Sect. 6:** 0.71 ± 0.11 and 0.79 ± 0.17, both best scale factors, both row values, and the probabilities 0.003 and 0.0002.
- **Sect. 7.2:** 71, 62, 78 and 85%; from the per-star table 16, 27, 105 and 67 µas, 84% and 60%, 35%, and all parallax shifts, including 0.7 and 0.4 for a level 30% lower.
- **Sect. 2:** without the star that has the 2.4″ neighbour, no time block moves by more than 0.17 error bars.

Compared with the results files only, not recalculated: Δχ² = 892, 245 and 430, the 40 simulated data sets, the recovered fractions, the scale factors by magnitude (0.61, 1.07, 0.45 ± 0.11), the 10% of the colour conversion, and the difference between the Clouds (2.8σ). I also did not repeat the calculation behind the per-star table.

## 4. STATEMENTS ABOUT OTHER PEOPLE'S WORK

| Statement in the paper | Read at the source | Result |
|---|---|---|
| The column leaves out the second colour term because its influence was insignificant, and contains the image model only (Sects. 5.2 and 7.1) | [DR4 documentation, Sect. 25.3.1](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html) | Supported. This closes an open point of my first report. |
| Jiménez Alba: 52 Cepheids, within a visit | [Abstract](https://openalex.org/W7252846490) | Wrong as written (finding A). |
| Jiménez Alba: 0.67 ± 0.03 between visits | Not in the abstract | NOT CHECKED. The package does not say where in the record it stands. |
| Ghavami: coefficient for three time spans | [Abstract](https://openalex.org/W7251332539) | Supported. NOT CHECKED: "zero for stars as blue as RR Lyrae stars". The abstract only reports no effect on Sun-like stars. |
| El-Badry et al.: offsets that depend on colour and time | [Abstract](https://openalex.org/W7253880544) | Supported. NOT CHECKED: Appendix C, "largest in red dwarfs", and the suspected line spread function (Sect. 7.1). |
| Knigge et al.: drift between the fields in T CrB | [Abstract](https://openalex.org/W7254016152) | Supported. NOT CHECKED: that they suspect the second colour term (Sect. 5.2). |
| Kadlec: differences that change from visit to visit | [Abstract](https://openalex.org/W7249380470) | Supported. NOT CHECKED: "no dependence on the colour changes of individual stars above 3σ". |
| DOIs in the reference list | OpenAlex and the A&A pages | All found and matching. For Jiménez Alba, OpenAlex lists the same record as 10.5281/zenodo.25386614 (cited: 25386615). I could not open either page, so click the cited link once. |

My web tool refused the full texts of El-Badry et al. and Knigge et al. and the Zenodo pages (a limit of the tool, not of the sites). If the wordings marked NOT CHECKED were not taken from the full texts, compare them once more before posting.

## 5. VERDICT

Can it be posted as a preprint once the DOI of the data record is in the acknowledgments: **NO, until finding A is corrected.** That is one sentence in the Introduction. With A corrected and the DOI in place: **YES.**

Findings C to G are worth doing in the same pass. None of them changes a result.
