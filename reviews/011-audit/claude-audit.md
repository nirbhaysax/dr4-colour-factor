# Audit by Claude Opus 5.6, 24 December 2026
Written by the session that also wrote most of the paper, so this is a check of its own work. All recalculations used new code that imports nothing from the scripts behind the paper (except where stated).

## What was recalculated
| Part of the paper | Result |
|---|---|
| Curves in time and by CCD row, all chi-square values, early 2015 and 2019 values, shares recovered in the simulations, rms and p of the simulation check | same as in the paper |
| Cepheids: sizes, errors, chi-square, p of the pattern in time, lowest of the four colour conversions, difference between the Clouds | same |
| Colour against brightness: 892, 245, 430; chi-square with a free brightness term; growth of the mismatch | same, but the brightness terms add 52 free values, not 50 |
| Recommendations for users, from the raw visits of all 1,445 stars | same within a few per cent; the error of the smooth colour itself had been left out |
| Share of variance explained by the column | WRONG WORD: the paper gave shares of chi-square (46 to 74 %) and called them variance. Variance: 62 to 85 % |
| Factor within a visit | not in the paper before: 0.87 +- 0.01 / 0.66 +- 0.01 (src/c1_within_visit.py) |
| Sizes of the mismatch by brightness and mean colour | the script behind them (made to plan the Cepheid test) left out part of the errors: replaced by src/c1_pf22.py |

## References
All 21 references of the frozen version exist, are the works named, and none is retracted. Four had meanwhile appeared or been accepted in Astronomy & Astrophysics: Hernandez et al., the Gaia Collaboration summary paper, Ripepi et al., Iorio et al. The entries now give the journal and its DOI.

## Search for earlier work, repeated
Places: arXiv, ADS, OpenAlex, Zenodo, Skydex, web, up to 24 December 2026. The frozen paper said "I found no earlier test of the column itself with stars that change colour". That was no longer true.
- D. Jimenez Alba, Zenodo 10.5281/zenodo.25386615 (18 December 2026): 52 Galactic Cepheids. Slope of the positions against column x colour change: -0.945 +- 0.035 between the CCDs of one visit (1.19 and 0.73 in the two fields), -0.666 +- 0.030 between visits (-1 if the column is right). Not resolved in time. Agrees with the averages of this work (0.69 / 0.64).
- K. El-Badry et al., arXiv:2612.30798, Appendix C (18 December 2026): offsets between the two fields of view that depend on colour and time, largest in red dwarfs. They suspect the colour dependence of the line spread function.
- C. Knigge et al., arXiv:2612.35597, Sect. 4.2 (21 December 2026): drift between the fields in T CrB. They suspect the colour terms of the astrometric solution.
All three are now cited. No time-resolved test with stars that change colour was found.
The public pages of these works were read in a browser. The repository of D. Jimenez Alba was not downloaded and his calculation was not repeated.

## Statements about other papers
Checked at the source and corrected where they said too much: Fabricius et al. (parallax errors "generally smaller", not "for most of them"), Iorio et al. (companions harder to detect in DR3, less so in DR4), Kadlec (differences between the fields that change from visit to visit; no dependence on colour changes of individual stars above 3 sigma), DR4 documentation Sect. 25.3.1 (second colour term left out, "insignificant" by comparison).

## Data package
- data/derived/c1_impact_pf17b.csv: star numbers had been rounded (stored as decimal numbers for a moment). 318 of 1,447 were right. Rebuilt, all right now.
- src/killtest_sample.py and src/fetch_killtest_sample.py were left out although the download scripts import them; pymupdf was missing in requirements.txt. Added.
- Numbers that the Cepheid plan promised to report without a claim had never been reported: src/c1_v5_reported.py, HISTORY.md, partly in the paper.
