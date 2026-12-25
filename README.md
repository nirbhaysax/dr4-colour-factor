# Gaia DR4's colour factor tested with RR Lyrae stars and Cepheids

Nirbhay Saxena, independent researcher, India. ORCID [0009-0004-6469-9217](https://orcid.org/0009-0004-6469-9217)

Data and code of the preprint "A Time-dependent Mismatch with the Gaia DR4 Colour Factor in RR Lyrae Stars and Cepheids".

- **Paper:** [10.5281/zenodo.25604704](https://doi.org/10.5281/zenodo.25604704)
- **Archived copy of version 1.0.0 of this repository, to cite:** [10.5281/zenodo.25604043](https://doi.org/10.5281/zenodo.25604043)

**Status:** not peer reviewed and not yet checked by anyone outside this project. The result was found in one sample of stars and then seen in a second one, in a test planned beforehand.

Where Gaia sees a star along its scan depends slightly on the star's colour. DR4 publishes a column for this, `colour_factor_al`, so that users can correct single observations of a star whose colour is not the one Gaia assumed.
Stars that change colour can test it. In 1,445 RR Lyrae stars the column follows the measured changes with time in outline, but its size is off by different amounts at different times. A test planned beforehand, with 1,214 Cepheids in the Magellanic Clouds, found a similar mismatch.
The test cannot show whether the mean level of the column is right, and it does not cover red stars.
Which step of Gaia's processing causes this is not known.

## Check the headline numbers (1 second)
```
python verify_paper.py
```
Needs Python 3 with numpy. It recomputes the numbers of the paper from two small files (`data/derived/reduced_*.npz`: per star, the reduced least-squares matrices) and prints PASS or FAIL.

## What is where
- `HISTORY.md`: every test in order, with what failed. `QUESTION.md` and `notes/c1-postfreeze-checks.md`: the plans, written before each test.
- `src/c1_pf17b.py`: main measurement. `src/audit_fresh.py`: the same measurement in one short, separate script. `src/c1_v5c.py` (as frozen) and `src/c1_v5c_19.py` (what was run; the first time block has no Cepheid data): the Cepheids. `src/c1_pf18.py`: colour or brightness?
- `src/c1_pf22.py`: the mismatch in bright and faint, blue and red RR Lyrae stars. `src/c1_v5_reported.py`: further numbers for the Cepheids that the plan had promised. `src/c1_impact_pf17b.py`: what it means for positions and parallaxes.
- `src/check_colour_flags.py`: DR4 used one colour per star on every visit of these stars (processing flags).
- `results/`: all numbers, written by the scripts. `src/paper_numbers.py` copies the ones used in the paper.
- `paper/overleaf/figure1_data.csv`, `paper/full/figure2_data.csv` ... `figure4_data.csv`: the data behind the figures (`src/paper_figure.py`, `src/paper_figures_full.py`).
- `reviews/`: reviews of plans and results by a second AI model, and of the finished paper by a separate Claude session that did not know the project, with the answers.
- `manifests/`: what was downloaded from the Gaia archive, when, and checksums.

## Rebuild everything
1. `pip install -r requirements.txt` (Python 3.10 or newer).
2. Epoch data from the Gaia archive (about 600 MB, about a day per sample at one request at a time): `src/fetch_c1_rrl_full.py`, `src/fetch_v4_inputs.py` (model spectra and dust map), `src/fetch_v5_cepheid_meta.py`, `src/fetch_v5_epochs.py`; for the constant stars `src/fetch_static_meta.py`, `src/fetch_static_epochs.py`.
3. RR Lyrae: `src/c1_pf17.py reduce`, `src/c1_pf17.py summary`, `src/c1_pf17b.py` (about 10 minutes). Cepheids: `src/c1_v5c.py reduce`, `src/c1_v5c_19.py summary` (about 15 minutes), `src/c1_v5_reported.py`. Colour or brightness: `src/c1_pf18.py reduce`, `src/c1_pf18.py summary`, `src/c1_pf20.py`, `src/c1_pf22.py`.
   For users: `src/c1_impact_pf17b.py run`, `src/c1_impact_pf17b.py summary`. Smaller tests: `src/c1_pf15.py`, `src/c1_pf16.py`, `src/c1_static.py`, `src/explore_static_null.py`, `src/check_colour_flags.py`, `src/audit_fresh.py` (each script says at its top how it is run).
4. `src/export_reduced.py rrl`, `src/export_reduced.py cepheids`, `src/paper_numbers.py`, `src/paper_figure.py --cepheids`, `src/paper_figures_full.py`.

## How this was made
Claude Opus 5.5 and 5.6 (Anthropic) did most of the analysis and coding, made the figures, Table 1 and Appendix A, and outlined the paper. For each section, Nirbhay Saxena explained the reasoning, results and conclusions in his own words. Claude developed these answers into the full manuscript, with corrections, technical details and references, and he edited it and decided on all changes.
Gemini 4 Hydrogen and Gemini Helium (Google) reviewed the plans, analysis and text, and a separate Claude session reviewed the finished paper. Claude and Gemini designed most of the tests, which he approved. He repeated the measurement for one star in a spreadsheet prepared by Claude, and takes full responsibility for the content. The reviews and the answers to them are in `reviews/`.

## Credit and licence
This work uses data from the European Space Agency (ESA) mission Gaia (https://www.cosmos.esa.int/gaia), processed by the Gaia Data Processing and Analysis Consortium (DPAC,
https://www.cosmos.esa.int/web/gaia/dpac/consortium). Funding for the DPAC has been provided by national institutions, in particular the institutions participating in the Gaia Multilateral Agreement.
The model spectra come from the Theoretical Spectra service of the Spanish Virtual Observatory. Code: MIT. Data tables, results and text: CC BY 4.0. See LICENSE and CITATION.cff.
