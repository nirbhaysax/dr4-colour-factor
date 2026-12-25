# Novelty check (G1 repeat), 2026-12-17: DR4 chromaticity calibration tested with colour-variable stars

Revised 2026-12-17 evening: OpenAlex (title/abstract and full-text index), ADS/SciX full text, Consensus, SciSpace,
a newest-first arXiv search and a one-step citation walk from the DR4 astrometry and validation papers were added,
and the DR4 papers were re-read in full. Two new preprints and two corrections are folded in below. The two
preprints were then read in full from PDFs that Nirbhay saved to notes/refs/.

## Bottom line
No work found measures, across a sample, whether DR4's along-scan chromaticity factors (colour_factor_al times a
change in nu_eff) predict the shifts of a star whose colour changes from epoch to epoch, or how that scale differs
between the preceding and following field of view. The closest test is a per-star one in very red long-period
variables, which found no FoV-antisymmetric colour-change term in any single star (Kadlec 2026, below). C1's pooled
measurement in RR Lyrae is therefore still new, but the write-up must cite that test and two related December 2026
Zenodo preprints, neither peer reviewed, and explain how C1 differs.

## Colour-dependent errors already claimed in DR4
For red stars, DR4 along-scan residuals exceed the stated uncertainties, mostly after mid-2018: in 5,861 red dwarfs at
G = 11-13 without a detected orbit the scatter after 2018.5 is 2.7 times the stated centroid error
([Ghavami 2026](https://doi.org/10.5281/zenodo.25138178), Sect. 3). The excess lines up with the transit-mean
colour factor, and a correction w - beta_k(nu_eff) x colour_factor_al, with beta_k = c_k max(0, 1.425 - nu_eff) and
separate coefficients before 2016.0, in 2016.0-2018.5 and after 2018.5 (the last about four times the others), works
like an offset of the star's colour of up to about 0.03 um^-1 (Eqs. 1-2, Table 2). The stars have constant colour, the
correction is zero for nu_eff >= 1.45 um^-1, and the paper does not separate the fields of view, so it concerns the
colour assigned to red stars, not the chromatic scale for colour changes; RR Lyrae (nu_eff about 1.5-1.65) lie
outside its range. Its time dependence is a reason to keep C1's era test (T7).

The FoV-split test closest to C1 uses 161 stars in four colour groups, among them 36 low-amplitude long-period
variables and 45 Miras with BP-RP of about 5-6 ([Kadlec 2026](https://doi.org/10.5281/zenodo.25021502)). In both
very red groups, residuals in the preceding and following fields 106 minutes apart are anticorrelated (per-star
mean r = -0.52 and -0.50), the anticorrelation mostly changes from visit to visit, and it is absent in the solar-colour
control group. A deterministic term delta_FOV + beta Delta C x FOV, with Delta C the epoch BP-RP change, is significant
above 3 sigma in none of the 45 Miras or 36 other red variables and does not improve cross-validated predictions,
whereas a two-parameter noise model with opposite signs in the two fields does (Sects. 3-4, Table 2). The paper also
finds that colour_factor_al has opposite mean signs in the two fields (about +2.6 and -0.8 mas um in the
solar-colour group) and that within each very red star the field-to-field jump correlates with the change in
colour factor (median rho about -0.4 to -0.5). C1 differs in three ways: it fits the chromatic scale g per field,
pooled over hundreds of stars, instead of testing a term star by star; its stars are RR Lyrae inside the main
calibration colour range, not stars beyond it; and it calibrates the estimator with injections. Kadlec's
non-detections are per star and in a different colour range, so they do not contradict C1, but his visit-varying,
FoV-antisymmetric noise is an alternative that C1 must rule out for RR Lyrae.

## How DR4 treats chromaticity
DR4 absorbs the main linear chromaticity in the ELSF/PSF calibration and fits the rest in the AGIS calibration model,
whose "large-scale colour" terms are set up per field of view, per CCD, per gate/window-class partition and per time
granule ([Hernández et al. 2026](https://doi.org/10.48550/arXiv.2612.03167), Sects. 2.3 and 3.4, Table 3). Each source
is given one colour for all its observations (nu_eff_used_in_astrometry: a weighted mean of the cycle-3 PhotPipe
value and a default of 1.43 um^-1, the default for about 36 % of sources), although the paper notes that many stars
vary significantly in colour (Sect. 2.3). colour_factor_al is C_w = dw/dnu_eff (Sect. 2.3, App. D.1), published so
that users can re-fit the colour (Sect. 5.1.1, footnote 17); DR4 always estimates a pseudocolour with a prior
Delta nu_eff = 0 +- 0.085 um^-1 (Sect. 4.3). Non-linear chromatic and magnitude terms were tried in AGIS 4.6 and left
out of the final calibration because they gave no significant improvement (Sect. 2.1; the earlier version of this note
gave Sect. 2.3). The fitted linear colour coefficients are broadly similar across CCDs and partitions, which the paper
attributes largely to residual optical chromaticity (App. B.2); no per-FoV comparison is given. That chromaticity
differs between the two fields was expected from the start and is calibrated per FoV since DR1
([Lindegren et al. 2016](https://doi.org/10.1051/0004-6361/201628714), App. D.2;
[Lindegren et al. 2021](https://doi.org/10.1051/0004-6361/202039709)).

## Work on colour-variable stars
The DR4 validation's Cepheid test is the nearest use of the calibration on colour-variable stars. For 312 Cepheid
calibrators it builds a per-epoch nu_eff from a phase-colour model and a colour-to-nu_eff relation, uses it as a prior
whose width is the colour model's residual scatter, marginalises over it in a re-fit of the used along-scan
observations, and finds generally smaller parallax uncertainties, most for stars with large colour variation, with
very red stars and one differently gated bright star as exceptions; no numerical gains are quoted, and the text says
nothing about the DR4 coefficient's scale or about fields of view or CCDs
([Fabricius et al. 2026](https://doi.org/10.48550/arXiv.2612.02792), Sect. 4.5). The test therefore takes the DR4
chromatic model as correct, which is what C1 measures. For red giants with long secondary periods, the same
colour-factor column multiplied by cosine and sine terms at the star's period is added as a nuisance, so that periodic
colour shifts are absorbed rather than measured; no coefficient is reported and fields are not compared
([Li & Wang 2026](https://doi.org/10.48550/arXiv.2612.07955)). For AGB stars, one constant Delta nu_eff per star
times the colour factor differs from zero by more than 3 sigma for 348 of 635 stars, without a phase-dependent colour
([Decin et al. 2026](https://doi.org/10.48550/arXiv.2612.08306), Sect. 3.2).

The simulations point the same way. RR Lyrae mocks with an along-scan shift f_chrom times the colour's deviation from
its mean (one coefficient for all CCDs and both fields) match the DR3 RUWE of single RR Lyrae best at f_chrom =
0.65 mas mag^-1, against 0.30 also tried ([Iorio et al. 2026](https://doi.org/10.1051/0004-6361/202659978), Sects.
3.3.3 and 4.1). Earlier, RUWE was found to rise with amplitude for bright RR Lyrae and bright Cepheids, but not for
long-period variables, which the authors trace mainly to RUWE normalisation and the PSF
([Belokurov et al. 2020](https://doi.org/10.1093/mnras/staa1522), Sect. 2.4.2; the earlier version wrongly included
Miras). In DR3, R CrB stars reddening by up to about 1.5 mag in BP-RP during declines have inflated RUWE and wrong
pseudocolours, attributed to DR3's assumption of one colour for all transits, and are suggested as test objects for
future chromaticity corrections ([Tisserand et al. 2024](https://doi.org/10.1051/0004-6361/202348005)).

## What this means for the project
The pooled FoV-split measurement of the chromatic scale from within-star colour changes remains new. For the
write-up and the next review: (1) the validation's Cepheid correction, and any user re-fit with per-epoch colours,
inherits a FoV-dependent scale error, so C1 bears directly on it; (2) cite Kadlec 2026 as the nearest prior test,
state that its per-star null for an FoV-antisymmetric colour term in red variables differs from C1's pooled fit,
and test C1's RR Lyrae residuals for his 106-minute preceding-to-following anticorrelation, which would show whether
visit-varying FoV noise is present at these colours and whether it correlates with colour change enough to bias g;
(3) cite Ghavami 2026 for the time-dependent colour error in red stars, which does not reach RR Lyrae colours but
supports keeping the era split; (4) Iorio et al.'s f_chrom gives an independent size check in mas per mag of BP-RP.

Coverage: ADS (via SciX) was searched with three full-text queries, and OpenAlex's full-text index lags new
preprints, so items from the last few days may be missing. The DR4 papers and the other arXiv papers were read
through an automatic account of their full text, so exact numbers should be checked against the papers before
reuse; the two Zenodo preprints were read from their PDFs (notes/refs/, not committed).
