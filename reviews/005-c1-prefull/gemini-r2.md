<!-- Gemini (Google AI Studio), review 005 round 2, 2026-12-18 06:31 IST. Transcribed by Claude from the AI Studio
page text. Gemini also ran code: it reproduced a ValueError in c1_colour.fit_vs_g for n = 0 usable colours (n = 1, 2,
3 ran), verified every identity in results/c1_fov_pairs.json ("All c1_fov_pairs.json identities verified!"), the
c1_synth_nu_weighted ratios (A 0.92911, B 0.857908, C 1.22064) and the c1_nss_bright fractions. Its web references
[1]-[4] (arxiv.org, nih.gov, researchgate.net, aip.de) were links whose addresses the page text did not include.
This round reviewed the bundle built at commit 197690f; the radial-velocity-only type list was logged later
(commit 7827960, 2026-12-18 06:30 IST). -->

VERDICT: REVISE

## Findings

1. [MAJOR] src/c1_colour.py (fit_vs_g, lines 125-131; _wls, lines 105-118; _extra_scatter, lines 50-59),
src/c1_injection.py (star_setup, lines 77-79), and src/c1_fov_pairs.py (one, lines 92-94): Round-1 finding 1 is
resolved for 1 <= n <= 15 usable colours and missing periods (MIN_FOURIER_DOF = 3, ok.sum() < 16, post-clipping _curve
check raising FitError, and exclude_gated / FitError handling in src/c1_injection_fov.py lines 79-107 and 136-138).
However, both star_setup (line 77) and c1_fov_pairs.one (line 92) call c1_colour.add_g_colour(d, ph,
transits=flux.index) before checking fitg["n"] < 10 (ft.MIN_COLOURS). If any full-sample star has 0 usable epoch
colours after epoch_flags.colour_ok and sC > 0 filtering (Amendment 2026-12-17c notes 1 of the first 65 dry-run stars
already had only 1 usable colour out of 43 transits), fit_vs_g passes an empty keep mask to _wls -> _extra_scatter,
raising an unhandled ValueError: zero-size array to reduction operation maximum which has no identity (line 55, and
again at G[keep].min() on line 131). Because c1_injection_fov.py (line 137) and c1_fov_pairs.py (line 153) only catch
c1_fit.FitError, an n = 0 star will abort the ~11 h full-sample run. Likewise, c1_colour.fit_curve (lines 62-73) does
not guard keep.sum() <= 1 + 2 * order inside _wls (only _curve catches n < 16 afterwards; if clipping ever emptied
keep, _extra_scatter would raise ValueError).
Test: Before calling c1_colour.add_g_colour in star_setup and c1_fov_pairs.one (and in src/c1_fov_tests.py if it uses
the same order), check epoch_colour finite count < 10 and raise c1_fit.FitError (and raise ValueError / guard empty
keep and keep.sum() <= A.shape[1] inside c1_colour._wls); run star_setup(..., exclude_gated=True) and c1_fov_pairs.one
on a synthetic star with 0 usable epoch colours to verify FitError is raised cleanly instead of ValueError.

2. [MINOR] QUESTION.md (Amendment 2026-12-17d, item 2) and src/fetch_c1_followup.py (nss_detail, nssrv, lines
46-80): In Gaia DR4 nss_two_body_orbit, solution types with no astrometric component include both single-star
Pulsation models and spectroscopic binary orbits (SB1, SB2, SB1C, SB2C), where SB1 in DR4 RR Lyrae mixes leaked
pulsations with genuine binary companions [1][2][3]. Amendment 2026-12-17d defers choosing the exact --spectro-types
list until after --nss-detail prints per-type counts ("decided from the type names alone (counts per type, no epoch
data)"), rather than fixing in advance from the DR4 schema whether nssrv means Pulsation-only or Pulsation + SB*.
Separately, fetch_c1_followup.py uses .astype(bool) on CSV columns (in_nss, in_pilot, nu_ok, params_ok, lines 43, 48)
rather than checking boolean dtype or .astype(str) == "True" (as src/c1_nss_bright.py line 21 does); any NaN in a CSV
column forces string storage where "False" casts to True.
Test: Fix the nss_solution_type inclusion rule in QUESTION.md / LOG.md from the DR4 schema definitions before running
--nss-detail (or explicitly separate Pulsation-only if SB1 is non-negligible), and assert boolean dtype (or use
.astype(str) == "True") in fetch_c1_followup.py.

3. [MINOR] src/c1_fov_pairs.py (one, lines 134-141) and src/c1_synth_nu_weighted.py (nu_syn, lines 31-38):
(a) In c1_fov_pairs.one (lines 140-141), f["names"].index("g@1") and f["names"].index("g@2") raise an unhandled
ValueError (not FitError) if a full-sample star loses all CCDs in one FoV after exclude_gated=True and C_G filtering.
(b) In results/c1_synth_nu_weighted.json, c1_synw_frac_outside_grid = 0.4236 (42.4% of the 11,110 pilot transits lie
outside C = 0.411-0.789, mostly redder than 6000 K at A_V = 0.3), where nu_syn extrapolates the 6000-6250 K linear
slope while Lindegren's atan(0.531 C) flattens, slightly inflating s_w = 0.929 relative to 0.902 in c1_synth_nu.py.
Because s_w is interpretive and remains inside the 0.864-0.958 grid range, no code change is needed provided this
extrapolation caveat accompanies 0.929.
Test: In c1_fov_pairs.one, raise c1_fit.FitError (or record np.nan) if "g@1" or "g@2" is absent from f["names"].

## What I checked and how
Round-1 fixes & colour/injection edge cases (src/c1_injection.py, src/c1_injection_fov.py, src/c1_colour.py): Audited
star_setup, _curve, simulate, fits, _record, summarise, fit_curve, fit_vs_g, _wls, _robust_start, and _extra_scatter,
and ran Python tests on fit_vs_g and _wls for n = 0, 1, 2, 3 and outlier-split cases, reproducing the n = 0 ValueError
crash before the n < 10 check.

Bright-bin NSS & follow-up/driver pipeline (src/c1_nss_bright.py, results/c1_nss_bright.json,
src/fetch_c1_followup.py, src/run_c1_full.py, QUESTION.md Amendment 2026-12-17d): Verified all fractions and sample
counts in results/c1_nss_bright.json (252 + 197 = 449 of 462; 251/252 = 0.9960, 183/197 = 0.9289, 26/252 = 0.1032,
11/197 = 0.0558). Audited nss_detail(), nssrv(), topup(), epoch(), and run_c1_full.main(): confirmed multi-row
nss_two_body_orbit entries are rejected if any row is outside types or if the star is in nss_acceleration_astro /
nss_vim_fl, confirmed topup() reproduces the random_index ordering and cuts for [16, 17), and confirmed nssrv
(in_nss=True) cannot mix into the primary sample (in_nss=False). Checked Gaia DR4 nss_two_body_orbit solution types via
web search [1][3][4].

FoV pairs (src/c1_fov_pairs.py, results/c1_fov_pairs.json): Audited --sample / --exclude-gated / --suffix wiring,
N_SIM = 100 fitted nulls for rho_hd_dC / rho_hd_dcal, and (n_pairs - 1)-weighted means; verified programmatically in
Python that excess_mean = r_mean - rnull_mean (and mean - null_mean for rho_hd_*) and excess_z = excess_mean /
excess_se hold to < 1e-12 for every model, lag, and colour coupling in results/c1_fov_pairs.json.

Weighted synthetic s (src/c1_synth_nu_weighted.py, results/c1_synth_nu_weighted.json): Audited within-star covariance
pooling and piecewise-linear extrapolation; verified programmatically that c1_synw_<d>_ratio = c1_synw_cov_<d> /
c1_synw_cov_lindegren matches to < 1e-12 for A (0.929110), B (0.857908), and C (1.220640).

## What I could not check
Files not included in this round-2 bundle: src/c1_fov_tests.py, src/c1_fov.py, src/c1_tests.py, src/c1_fit.py,
src/c1_pilot.py, src/c1_pilot_colour.py, src/fetch_c1_rrl_full.py, src/epoch_flags.py, verify.py, and the CSV tables
(c1_rrl_full_candidates.csv, c1_rrl_full_sample.csv, c1_rrl_pilot_sample.csv, c1_synth_nu_grid.csv,
c1_fov_pairs_stars.csv). In particular, I could not re-verify directly from code: (i) whether src/c1_fov_tests.py also
calls c1_colour.add_g_colour before checking MIN_COLOURS = 10 (which would share the Finding 1 n = 0 ValueError crash);
(ii) whether src/c1_fov.py and src/c1_tests.py handle the single-bin _full_nssrv run (12-13 only, no 13-19 bins)
without KeyError; (iii) whether verify.py checks c1_ft_n_stars_16-17 (250 after top-up) against
c1_full_candidates.json (247 pre-top-up); and (iv) whether fetch_c1_rrl_full.ADQL_BIN has ORDER BY g.random_index
(verified in round 1, absent from this bundle).

## Strongest alternative explanation
No full-sample results exist yet. For the [12, 13) bright bin specifically, excluding 252/462 NSS-flagged candidates
(99.6% RRab, brighter median G, redder BP-RP, more matched transits, unchanged RUWE) remains a severe differential
selection relative to [13, 19) if Pulsation / SB1 solutions correlate with pulsation properties or colour-swing
amplitude; Amendment 2026-12-17d's nssrv sensitivity run addresses this provided the nss_solution_type selection rule
is locked cleanly before inspecting counts and c1_tests.py runs cleanly on the single-bin [12, 13) output.
