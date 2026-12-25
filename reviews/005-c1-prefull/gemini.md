<!-- Gemini (Google AI Studio), review 005 round 1, 2026-12-17 20:14 IST. Transcribed by Claude from the AI Studio
page text; inline maths that the page rendered as broken text is written out plainly (e.g. "1 + 2 x 6 = 13", "10 <= n <= 13").
Gemini also ran code in AI Studio: it recomputed the 28 c1_t* pass flags ("All pass flags in c1_tests.json match
c1_tests.py logic!") and the synthetic ratios (Def A 0.9024, range 0.8639-0.9577, median 0.9056; Def B 0.8274,
0.7960-0.9171, 0.8380; Def C 1.1972, 1.0733-1.2724, 1.1710). Its numbered web references [1]-[10] were links in
the page (nih.gov, arxiv.org, researchgate.net) whose addresses the page text did not include. -->

VERDICT: REVISE

## Findings

1. [MAJOR] src/c1_injection.py, star_setup (lines 68, 76-80; TRUTH_ORDER, line 53): star_setup lowers the colour-count
guard to fitg["n"] < 10, matching c1_fov_tests.MIN_COLOURS = 10 (3-parameter quadratic C_G model), and then
immediately fits TRUTH_ORDER["T6"] = 6 (c1_colour.fit_curve(..., order=6)), which has 1 + 2 x 6 = 13 Fourier
parameters. Any full-sample star with 10 <= n <= 13 usable epoch colours (or n = 14 with 1 degree of freedom, or where
both pf and p1_o are non-finite at line 66) passes the guard into an underdetermined or singular 13-parameter Fourier
fit, risking an unhandled LinAlgError mid-run (or corrupt s = 0 / wild ringing in T6_resamp_g1) during the ~11 h
c1_injection_fov.py run. Because src/c1_injection_fov.py and src/c1_colour.py are not in the bundle, it is also
unverified whether fit_curve enforces n > 2*order + 1 via FitError and whether c1_injection_fov.py passes
exclude_gated=True into star_setup and catches FitError.
Test: Inspect src/c1_colour.py (fit_curve) and src/c1_injection_fov.py; run star_setup(..., exclude_gated=True) on
synthetic/thinned stars with 10 <= n <= 15 usable colours and verify whether T6 raises FitError cleanly or raises
LinAlgError / produces pathological C_true excursions, and enforce fitg["n"] >= 15 (or skip T6 / guard fit_curve with
FitError) before running src/run_c1_full.py.

2. [MAJOR] results/c1_full_candidates.json (c1_full_n_in_nss_12-13 = 252 of 462) and src/fetch_c1_rrl_full.py (lines
58, 99-104, 122): Excluding all entries in nss_two_body_orbit, nss_acceleration_astro, and nss_vim_fl removes 54.5%
(252/462) of the brightest bin [12, 13), versus 1.8% (9/500) in [13, 14.5) and 0-0.2% (0, 1, 0, 0 of 500) in
[14.5, 19). In Gaia DR4, nss_two_body_orbit contains RVS spectroscopic Pulsation solutions (and leaked SB1 pulsation
fits) induced by single-star radial-velocity pulsation above the RVS epoch-RV brightness threshold near G ~ 13
[1][2][3], alongside astrometric NSS solutions (nss_acceleration_astro, nss_vim_fl, Orbital) that trigger
preferentially at G < 13 where formal AL errors are smallest. Either mechanism severely and differentially biases
[12, 13) relative to [13, 19): spectroscopic Pulsation exclusion selectively removes brighter, redder (G_RVS-bright),
higher-amplitude (RRab), and higher-metallicity single stars; astrometric/VIM NSS exclusion selectively censors the
stars with the largest astrometric residuals (including the chromaticity signal itself).
Test: Before unblinding any epoch fits, query the three NSS tables (and solution_type) for the 252 excluded [12, 13)
candidates in data/raw/c1_rrl_full_candidates.csv, report the split between spectroscopic Pulsation/SB1 and
astrometric/VIM solutions, and compare int_average_g, peak_to_peak_g, bp_rp, metallicity, ruwe, and pf/p1_o
distributions between the 252 excluded and 197 kept stars (KS/Mann-Whitney tests). Pre-register a secondary
sensitivity analysis on [12, 13) retaining Pulsation-only nss_two_body_orbit stars if they dominate the 252
exclusions.

3. [MINOR] src/fetch_c1_rrl_full.py (CANDIDATES_DEFAULT = 500, line 56) and results/c1_full_candidates.json
(c1_full_n_sample_16-17 = 247): QUESTION.md ("Version 3, consolidated") and notes/c1-full-sample-draft.md item 2
prescribe taking the first 250 passing stars per bin (taking all only when a bin has fewer). Bin [16, 17) contains
24,844 RR Lyrae in DR4 (notes/c1-full-sample-draft.md item 2), so it does not lack passing stars; it stops at 247 only
because CANDIDATES_DEFAULT = 500 yielded a 49.4% pass rate (208/500 rejected for neighbours within 3"). While ORDER BY
g.random_index keeps the 247 stars unbiased, the script does not meet the frozen 250-star target in [16, 17) (making
total N = 1444 instead of 1447, with [18, 19) also having zero margin at 252/500).
Test: Query candidates 501-550 by random_index in [16, 17) to reach 250 passing stars, or document the 500-candidate
cap as the reason [16, 17) has N = 247.

4. [MINOR] QUESTION.md vs src/c1_fov_tests.py (lines 158, 186) and src/c1_injection.py (line 68): MIN_COLOURS = 10 is
an acceptable post-freeze numerical-stability guard (skipping stars via FitError where the 3-parameter quadratic C_G
fit would be degenerate, leaving all 150 pilot stars whose minimum is 22 unchanged, provided
c1_ft_n_stars_skipped_<bin> and c1_injfov_n_stars_skipped are reported), but it currently appears only as a code
comment (# 2026-12-17:) and is not recorded as a dated amendment in QUESTION.md alongside Amendment 2026-12-17b.
Test: Add a brief dated note in QUESTION.md recording MIN_COLOURS = 10 before running src/run_c1_full.py and verify
c1_ft_n_stars_skipped_<bin> and c1_injfov_n_stars_skipped report all skipped stars.

5. [MINOR] src/c1_fov_pairs.py (lines 88, 108-120, 147-151) and results/c1_fov_pairs.json:
(a) The FoV-pair test has been run only on the 150 pilot stars (G = 13.5-18.5) with exclude_gated=False
(c1_fit.prepare(tr, ph)), and is not wired into src/run_c1_full.py (no --sample, --exclude-gated, or --suffix flags),
leaving the brightest [12, 13) full-sample bin untested for 106-min visit-varying FoV noise.
(b) rho_hd_dC and rho_hd_dcal have no fitted-null subtraction (unlike r_PF, r_FP, r_same). In Mfov, cf * dnu is part
of the GLS design matrix, so residuals are mechanically projected orthogonal to the fitted chromatic model; in M0,
(eps, tau) are inflated by the unmodelled chromatic signal in the fitted null simulation.
(c) Pooling per-star Spearman rho via unweighted mean +- SD/sqrt(N) is valid under the null (E[rho_s] = 0 for
independent stars, with empirical SD/sqrt(N) correctly tracking variance), but gives equal weight to stars with
MIN_PAIRS = 5 (Var(rho) = 0.25) and stars with > 40 pairs (Var(rho) < 0.025).
Test: Add --sample, --exclude-gated, and --suffix to src/c1_fov_pairs.py and run it on the full sample (especially
[12, 13)), compute fitted-null values for rho_hd_dC / rho_hd_dcal in the existing N_SIM = 100 loop, and cross-check
unweighted mean against (n_pairs - 1)-weighted mean or pooled within-star demeaned Spearman.

6. [MINOR] src/c1_synth_nu.py (lines 72-80, 121) and results/c1_synth_nu.json: The primary definition "A"
(photon-weighted <1/lambda> over S_BP + S_RP) matches Gaia DR4's definition of nu_eff [4], and the primary slope ratio
s = 0.9024 (range 0.8639-0.9577 over 96 variants) falls between the two catalogue ratios (0.873 pilot, 0.937 full).
Reading s as a common multiplicative factor on g in both FoVs (leaving Delta_g's sign and z-score unchanged) and
keeping it as interpretation rather than a new test is sound, given T2 already tests both Lindegren (2021) and the
stricter DR4 local slope (0.937). Two minor caveats: (i) definition "B" (S_G, the AF G-band passband in which
astrometric centroids are measured) yields a systematically smaller ratio s = 0.8274 (range 0.7960-0.9171) and larger
offset +0.0775 vs +0.0319 um^-1, though AGIS calibrates colour_factor_al against BP+RP nu_eff [4]; (ii) the grid uses
static Castelli & Kurucz (2003) models equally spaced in Teff = 6000-7500 K rather than phase-weighted RR Lyrae
light-curve sampling or dynamic shock/emission phases on the rising branch.
Test: Check whether phase-weighting ols(C, nu) along a template RRab colour curve and using S_G vs S_BP + S_RP changes
s beyond the already covered 0.80-0.96 range.

## What I checked and how
Amendment 2026-12-17b against Gaia DR4 documentation: Verified via arXiv:2612.03167 (Hernandez et al. 2026) that in
Gaia DR4 the column is astrometric_params and all full AGIS solutions are 6-parameter pseudocolour solutions flagged
astrometric_params = 95 (1011111_2) paired with nu_eff_used_in_astrometry [5][6], unlike DR3's
astrometric_params_solved = 31. Replacing the frozen DR3-style wording before fetching full-sample epoch data corrects
a schema error so the selection reproduces the pilot (150/150 with 95) and c1_fit.prepare's finite-nu_eff requirement.

src/c1_tests.py and results/c1_tests.json: Checked every key, sign, threshold (Z = 3.0), and one-sided inequality in
evaluate() against QUESTION.md "Version 3, consolidated" Tests 1-7, and verified programmatically in Python that all
28 c1_t*_*_pass flags in results/c1_tests.json match evaluate() when applied to the stored statistics. Checked
src/run_c1_full.py pipeline order and flags against the frozen Run command.

src/c1_full_candidates.py and results/c1_full_candidates.json: Audited candidate counts, cut counts, and
c1_nu_slope_ratio_local = 0.9366 (N = 1500). Identified the [12, 13) in_nss drop (252/462) and verified Gaia DR4
nss_two_body_orbit Pulsation behaviour from Damerdji et al. (2026) / DR4 NSS documentation [1][2][3]; identified the
[16, 17) 247 vs 250 truncation.

src/c1_synth_nu.py and results/c1_synth_nu.json: Audited passbands(), ccm89() (covers 320-1100 nm,
x = 0.91-3.13 um^-1), synth(), and ols(). Independently verified c1_synth_zp_bp_minus_rp = 0.5906467 against Riello et
al. (2021) EDR3 VEGAMAG zero points and checked the analytic Lindegren (2021) derivative at midpoint C = 0.60
(-0.2470 vs reported OLS -0.2467).

src/c1_fov_pairs.py and results/c1_fov_pairs.json: Audited lag windows (90-125, 235-275, 340-380 min), transit-mean
weighting (1 / (sig2 + eps^2)), GLS residual simulation, and Spearman calculations; independently verified every
excess_mean = r_mean - rnull_mean and excess_z = excess_mean / excess_se identity across all models and lags in
results/c1_fov_pairs.json.

notes/novelty-check-2026-12-17.md: Cross-checked the arXiv DR4 summaries (arXiv:2612.03167, 2612.02792, 2612.07955,
2612.08306, and Iorio et al. 2026) against published abstracts/text [6][7][8][9][10] and compared the stated
distinction from Kadlec (2026) with src/c1_fov_pairs.py and results/c1_fov_pairs.json.

## What I could not check
Omitted source files referenced by the pipeline: src/c1_fov.py, src/c1_injection_fov.py, src/c1_colour.py,
src/c1_pilot.py, src/c1_pilot_colour.py, src/flare_fit.py, src/pc1_refit.py, src/epoch_flags.py,
src/killtest_sample.py, src/fetch_killtest_sample.py, src/healpix_nested.py, src/gaia_tap.py, src/manifest.py, and
verify.py are not in the bundle. Consequently, I could not check: (i) whether c1_fov.py computes
c1_fov_*_g_dr4nu_z1 cleanly or propagates c1_nu_slope_ratio_local uncertainty; (ii) whether c1_injection_fov.py passes
exclude_gated=True to c1_injection.star_setup and catches FitError; (iii) whether c1_colour.fit_curve guards
underdetermined Fourier orders; (iv) whether pc1_refit.ccd_table and tr["gates"] indexing align on d["ccd"] = 1..9
without dropping AF9 gates; or (v) the HEALPix 3" neighbour query implementation.

Data tables and Zenodo preprints: The raw/derived CSVs (c1_rrl_full_candidates.csv, c1_rrl_full_sample.csv,
c1_rrl_pilot_sample.csv, c1_fov_pairs_stars.csv, c1_fov_pairs_pairs.csv, c1_synth_nu_grid.csv), results/c1_fov.json,
and the two December 2026 Zenodo preprints (Kadlec 2026, Ghavami 2026, saved locally in notes/refs/) are not included
in the bundle, so their exact numbers could not be independently recomputed or verified.

## Strongest alternative explanation
The strongest remaining astrophysical/selection concern among the changes reviewed here is differential selection in
the brightest bin [12, 13), where excluding 252/462 (54.5%) candidates in the NSS tables - dominated in DR4 bright
pulsators by RVS Pulsation/SB1 solutions and high-SNR astrometric/VIM solutions - selects a non-representative subset
(lower pulsation/RV amplitude, bluer/fainter G_RVS, lower metallicity, and/or smaller unmodelled astrometric
residuals) compared to [13, 19). For the main FoV chromaticity signal itself, src/c1_fov_pairs.py rules out
Kadlec-style (r106 ~ -0.5) visit-varying FoV-antisymmetric noise in the pilot stars, leaving a genuine deterministic
FoV-dependent chromaticity calibration error in DR4 (whether across AF CCDs or transit-to-transit, to be settled by
the unblinded full-sample Tests 1-4) as the leading explanation.
