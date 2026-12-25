# Review request 010: the full version of the paper, before it is posted

**Gate:** G4 (last review before anything leaves the repo: Zenodo preprint + Skydex entry, RNAAS in January 2027)
**Requested by:** Claude (first written 23 Dec 2026; brought up to date 24 Dec, after the text was finished) | **For:** Gemini | **Round:** 1 | **Where:** Google AI Studio (no access to the project folder; everything is in the bundle and the attached PDF)
**The text:** paper/full/main.tex; compiled: paper.pdf, attached (8 pages, 4 figures, 1 table). Lines that start with % are notes to the author and not part of the paper.
**Who wrote it:** Claude drafted it from Nirbhay's answers to eight questions (notes/paper-answers.md); he edited it and has read all of it. Claude also made the figures and Table 1. So nobody but Nirbhay has checked them yet: please be strict.
Own limits: 3,500 words, abstract 250, 4 figures, 1 table. The RNAAS note comes later (January 2027) and is not under review. Review 008 described an older draft and is replaced by this one.

## Claim
CANDIDATE. DR4's colour_factor_al follows the true colour factor of 1,445 RR Lyrae stars in outline but differs from it by different amounts at different times; no single number repairs it. The same mismatch appears in 1,214 Magellanic Cepheids in a test fixed beforehand (0.79 +- 0.12 / 0.75 +- 0.13 of it; 1 = the same, 0 = none).
Question to you: may the word "candidate" be dropped from title and abstract now that this planned test has passed? Say yes or no and why.
Not claimed: an error in DR4's positions; which step of Gaia's processing causes the mismatch; that the column is "30 per cent too large".

## Files to read
- paper/full/main.tex   [the text]
- reviews/010-final-text/paper.pdf   [the compiled paper with all figures]
- reviews/010-final-text/before-and-after.md   [every paragraph before and after the style pass of 24 Dec]
- notes/paper-answers.md   [Nirbhay's own answers, from which the text was drafted]
- paper/full/refs_extra.bib
- paper/full/figure2_data.csv
- paper/full/figure3ab_data.csv
- paper/full/figure3c_data.csv
- paper/full/figure4_data.csv
- src/paper_figures_full.py
- paper/overleaf/numbers.tex   [every number the text may use, each with its results file]
- paper/overleaf/refs.bib
- paper/overleaf/figure1_data.csv   [the data behind the figure]
- LOG.md   [from: ## 2026-12-23 13:19 - 13:30 IST]
- HISTORY.md   [every test, in order, with what failed]
- notes/audit-2026-12-23.md   [what the last audit tried and found]
- QUESTION.md   [from: ## Version 5, third design]
- results/c1_pf17b.json
- results/c1_pf17.json
- results/c1_pf16.json   [errors of the mean scale, one time block left out at a time]
- results/c1_pf15.json   [refit with the second colour term added]
- results/c1_pf15_prediction.json   [what that term alone would give]
- results/c1_v5c_standin.json   [bright against faint RR Lyrae]
- results/c1_static.json   [44 constant blue stars]
- results/c1_v5c.json
- results/c1_pf18.json
- results/c1_pf19.json
- results/audit_fresh.json
- src/c1_pf17b.py
- src/c1_v5c.py
- src/c1_v5c_19.py   [the run: one deviation, committed before the result was seen]
- results/c1_pf20.json
- results/audit_fresh_cepheids.json
- src/c1_pf18.py
- src/audit_fresh.py
- results/colour_flags.json   [one colour per star on every visit? processing flags of all visits; src/check_colour_flags.py]
- results/c1_impact_pf17b.json   [what the uncorrected signal does to parallaxes and positions, per magnitude bin; L1 = mean level of the column taken as right, L07 = 0.7 of it; none / smooth / single = the correction]
- src/c1_impact_pf17b.py

## What to attack
1. Every sentence of the text: is it supported by the file behind it? Quote the sentence, name the file. Title and abstract first.
2. Does the text hide something a reader needs? Test it against HISTORY.md: planned and unplanned tests, the unclear one (PF19), the simulation limit that was narrowly missed in the preceding field (p = 0.003).
3. The likely cause (template shape against template shift, Rowell et al. 2026) must read as a possibility, not as a finding, and must not be put in the mouths of the Gaia authors.
4. Is the advice to users safe: could somebody who follows it make their data worse?
5. The Cepheid paragraph must use the wording of the reading that was fixed beforehand, nothing stronger, and must name the deviation (first time block left out). Is the deviation sound? Its commit (27ddd06) is older than the result (042285f).
6. Recompute at least three numbers of the text from the arrays in the results files (for example chi2 of "measured = column" and of the scaled column from results/c1_pf17b.json) and say whether they match. You cannot run the project's own code.
7. Table 1 row by row against HISTORY.md (test, planned before what, result). Figures 1 - 4 and their captions against the data files. Is the method section complete enough for a reader to repeat the measurement?
8. References: does each one say what the text says it says? You may open the papers.
9. Introduction, Sect. 5.2 (second colour term) and Sect. 7.2: Claude had parts of these wrong before and corrected them itself (LOG.md, 23 and 24 Dec); no other model has checked them. Please check: Ghavami 2026 (Zenodo
   10.5281/zenodo.25138178) uses this same column with a coefficient that changes with time; does the text say so fairly, and is "I found no test of the column with stars that change colour" still right? Does the DR4 documentation (Sect. 25.3.1,
   table epoch_astrometry, column colour_factor_al) say what the text says? Is the advice right: a smooth colour, the error left in one visit, the shift of bright parallaxes?

10. AI-sounding language (asked for by Nirbhay, 24 Dec). List every heading, caption, table entry, figure label and sentence that reads as written by an AI or as a cliche: headings phrased as questions or as "What ..." clauses, slogans, story-telling ("That led me to ..."), pairs built for effect ("X, not Y"),
    explanations that a reader of Gaia papers does not need, filler, and the same sentence pattern used again and again. Quote each one and say in a few words why. Do not write replacements. The style to compare with is his last preprint, https://doi.org/10.5281/zenodo.25122725. Mark this list MINOR: it does not decide the verdict.

11. The style pass of 24 Dec shortened the text by about 600 words. Did any sentence change its meaning, become stronger than the evidence, or lose a caution that a reader needs? Use reviews/010-final-text/before-and-after.md. Important if so.
12. The AI disclosure: is it true and complete, measured against notes/paper-answers.md, HISTORY.md and the part of LOG.md given here? It says that Gemini reviewed the plans and the analysis; after this review it will also say "and text".

## Not in scope
Other matters of style, unless a sentence can be misunderstood. New analyses, unless a claim falls without them.

## If a round 2 is needed
Nirbhay decides on every finding. Claude writes the changes into paper/full/main.tex and one line per finding into reviews/010-final-text/response.md (changed / not changed, and why). Then round 2 (gemini-r2.md). Two rounds, then he decides.
