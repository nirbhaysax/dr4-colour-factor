# Response to review 011 (24 December 2026)
Changes written by Claude Opus 5.6. Nirbhay Saxena read them on 24 December 2026 (every sentence before and after). Each finding was first checked in the results files or the code. All were right in substance.

## Fresh reviewer, round 1
| No. | Answer |
|---|---|
| 1 | Accepted. Sect. 3.4 now says what the plan asked (difference between the fields, below 1 in the following field, change with time) and that the preceding field was found afterwards. Table 1: "Below 1, changes with time" |
| 2 | Known. The DOI of the data record goes into the acknowledgments as soon as it is reserved |
| 3 | Accepted. Same shape (0.99), amplitudes smaller by 15 % and 18 %, with the reason. Sect. 5.2 gives the effect of the colour conversion (10 %) |
| 4 | Accepted. "Colour explains the mismatch better than brightness does", and in Sect. 5.1 "Colour alone is therefore not a complete description" |
| 5 | Accepted. "in outline" is now said of the changes with time only; correlations 0.86 / 0.84 given; the Summary treats the CCD rows separately |
| 6 | Accepted. Sect. 6 says that the following field passes only because of the allowance in the plan, with the values without it (0.003 / 0.0002); the two divisors are in Appendix A |
| 7 | Accepted. New script src/c1_pf22.py: exact method, time blocks and CCD rows fitted together, own attenuation of each group, error = larger of the fit's and the one from leaving out time blocks. 1.34 +- 0.13 / 0.92 +- 0.09 and 1.03 +- 0.31 / 0.62 +- 0.15. Close to the reviewer's table (the attenuation of each group was not divided out there). Scale factors by magnitude: only the difference carries an error now (0.45 +- 0.11). The reddest third was recalculated in the same way |
| 8 | Accepted. The argument is now the refit with the term added: 0.63 / 0.65 instead of 0.69 / 0.64 |
| 9 | Accepted. src/c1_impact_pf17b.py now also simulates the error of the smooth colour (12 made-up colour sets per star): 16 micro-arcsec for G < 17, 27 for 18 <= G < 19 (the reviewer's estimate: about 30). Text and Figure 4 |
| 10 | Accepted. Now the variance of the curves: 71 / 62 % (RR Lyrae), 78 / 85 % (Cepheids) |
| 11 | Accepted. The checks are named, and the limit for the simulated data is given |
| 12 | Accepted, all four points repaired. Tested by unpacking the package in an empty folder |
| 13 | Accepted. src/c1_v5_reported.py; same magnitudes, scale factors and CCD rows in Sect. 6, the 62 bright Cepheids in HISTORY.md |
| 14, 15, 17, 18 | Accepted, corrected as proposed. The formula for users is in Sect. 7.2 |
| 16 | Accepted. HISTORY.md has the second reading of PF14; Table 1 has the separate code before the Cepheids |
| 19, 20, 21 | Accepted, checked at the sources again |
| 22 | Accepted: 52. Counted in src/c1_pf22.py (50 colour, 52 brightness, 102 together) |
| 23 | Accepted, all four points are in the text or Appendix A |
| 24 | Accepted. Schlafly & Finkbeiner (2011) cited; Skowron et al. for the reddening only |
| 25 | Accepted, except: "factor" keeps its everyday meaning in "by a factor of about 1.7", and the header "Draft version" stays, as usual for preprints |

Points the reviewer could not check: DR4 documentation, Sect. 25.3.1, read again at the source on 24 December: the column "includes the colour dependence of the PSF/LSF model only"; the colour terms of the astrometric calibration are ignored, tested, and called insignificant compared to the former.
The 40 made-up sets: results/c1_static_null.json. The star with the neighbour: Gaia DR4 6724789797578306176; without it no value changes by more than 0.17 / 0.09 of its error (results/c1_pf22.json).

## Fresh reviewer, round 2 (corrected version)
Verdict: NO until finding A is corrected, then YES once the DOI of the data record is in the paper.
| Finding | Answer |
|---|---|
| A (MUST), Jimenez Alba within a visit | Accepted, my sentence was wrong. Now: 0.67 +- 0.03 between visits; between the CCDs of one visit 0.94 +- 0.04 on average, but 1.19 and 0.73 in the two fields. Read at the source: README of release v1.0.0 (0.945 +- 0.035, 0.666 +- 0.030) and the Zenodo description (fields). Our own values within a visit, with the paper's colour conversion: 0.87 +- 0.01 / 0.66 +- 0.01 (src/c1_within_visit.py), now in Appendix A |
| B, DOI | Waiting for the reserved DOI |
| C, scale factors of the Cepheids | Taken out of the paper: they come from another method than 0.69 / 0.64 and would confuse. They stay in HISTORY.md |
| D, error of the CCD rows | Accepted: one row left out at a time is now part of the error, 0.51 +- 0.18 / 0.80 +- 0.07; the rule is in Appendix A; "Overall, it tends to be smaller in the Cepheids" |
| E, Table 1 | Accepted, wording as proposed |
| F, this folder | It was still being written; it is in the package now |
| G, AI disclosure | Accepted, confirmed by Nirbhay: "and a separate Claude session reviewed the finished paper" |
| H, I, J, K, L, N | Accepted (I: the change is 0.01 / 0.05) |
| M, dates of commits | Not done. The repository is private, so a list of commits could not be checked by a reader either. The plans in QUESTION.md and the notes carry their dates |
| O | Header "Draft version" stays; refs_extra.bib added to the package |
| Statements marked NOT CHECKED | Compared with the full texts on 24 December. Jimenez Alba: README of the release. El-Badry et al., Appendix C: offsets up to 0.3 mas for M dwarfs, near zero at intermediate colours, "We suspect that the color-dependence of the line spread function ..."; the offsets vary with time and field similarly to colour_factor_al. Knigge et al., Sect. 4.2: "A more likely origin is the colour calibration of the DR4 astrometric solution", not confirmed by them. Ghavami (zero for nu_eff >= 1.45) and Kadlec (0 of 45 Miras and 0 of 36 other stars above 3 sigma): from their PDFs |
