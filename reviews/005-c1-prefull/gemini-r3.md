<!-- Gemini (Google AI Studio), review 005 round 3 (last), 2026-12-18 06:49 IST. Transcribed by Claude from the
AI Studio page text. Gemini also ran code: c1_colour fit_vs_g / fit_curve on 1,000+ adversarial inputs (0-4 usable
colours, collinear G, zero/negative/infinite sC, NaN/0/inf periods, outlier splits) - all FitError, no other
exception ("Crashes: 0 []"); c1_tests.evaluate bin discovery on all + 12-13 keys gives ['all', '12-13']. Its web
references [1]-[10] (esa.int, arxiv.org, nih.gov, oup.com) were links whose addresses the page text did not include. -->

VERDICT: REVISE

## Findings

1. [MAJOR] src/c1_fov_tests.py (rx, lines 117-133; one_star, lines 245-248 and 258-261): Round-2 findings 1, 2, and
3(a) are resolved in src/c1_colour.py (_wls), src/fetch_c1_followup.py (_flag, RV_ONLY_TYPES), and src/c1_fov_pairs.py
(one), but src/c1_fov_tests.py (which was absent from the round-2 bundle) has the same unguarded .index(...) bug
flagged in round-2 finding 3(a). In rx (called for the frozen primary "gs" model on line 281), nm.index(n) (line 124),
nm.index(names[a]) / nm.index(names[b]) (line 127), and nm.index(f"k@{v}") for v in (1, 2) (line 132) are called
without checking in nm, unlike rec (lines 70, 75) which guards every lookup. If any full-sample star loses one FoV (or
drops below c1_fit's group minimum in one FoV) after --exclude-gated and C_G filtering - the exact failure mode
guarded in c1_fov_pairs.one line 140 - gsplit_fit returns a fit for the surviving FoV with "k@2" (or "k@1") omitted
from f["names"], so rx raises an unhandled ValueError. Because one_star_safe (lines 300-306) only catches
c1_fit.FitError, a single one-FoV star will abort the full-sample run. Likewise, if c1_fit.fit_model drops all-zero
extra_cols, fz["names"].index(f"x:{c}") (line 247, "cz") and fc["names"].index(f"x:{c}") (line 260, "czc") will also
raise ValueError.
Test: Guard all parameter lookups in rx (if n in nm:, if names[a] in nm and names[b] in nm:, if f"k@{v}" in nm:) and
in "cz" / "czc" (if f"x:{c}" in ...["names"]:); test one_star_safe on a synthetic or pilot star thinned to FoV 1 only
(e.g., dropping all FoV-2 rows in tr after prepare(..., exclude_gated=True)) and verify it returns a dict cleanly
rather than raising ValueError.

2. [MINOR] src/c1_fov_tests.py (one_star, line 233): c1_colour.add_model_colour(dfo, ph, period, order=2,
transits=flux.index) for the exploratory "m2" (Fourier order-2) model is not wrapped in safe(...). If any full-sample
star has no period (meta.pf and meta.p1_o both non-finite, as already encountered in Amendment 2026-12-17c) or has
10-15 usable colours and 4-sigma clipping leaves fewer than 6 colours (1 + 2*2 + 1), add_model_colour raises
c1_fit.FitError out of one_star into one_star_safe, marking the entire star as star_skipped = 1 and discarding its
valid primary "fov", "fe", "cz", and "gs" fits (all of which use C_G and require no period).
Test: Wrap the "m2" colour construction and fit together in safe(...) (setting skip_m2 = 1 if either raises FitError),
and run one_star_safe on a pilot star with pf = np.nan, p1_o = np.nan to verify "fov", "fe", "cz", and "gs" remain
populated.

3. [MINOR] src/c1_injection.py (star_setup, lines 82-89 and 104-108; simulate, lines 116-140): star_setup checks
ok.sum() >= 16 on ec (all flux.index transits) and fits fgt on ec (line 100), whereas simulate fits fg =
c1_colour.fit_vs_g(st["G_tr"][has], C_obs[has], sC[has]) on st["ec"] = ec.reindex(tids) where tids =
np.unique(d.transit_id) (transits with surviving astrometric CCDs after exclude_gated=True, without checking finite
st["G_tr"]). If exclude_gated=True drops astrometric transits so has.sum() is smaller than ok.sum(), or if 4-sigma
clipping on a simulated C_obs[has] draw drops below 4 colours, simulate raises c1_fit.FitError mid-simulation after
star_setup passed. (Because src/c1_injection_fov.py is absent from this bundle, whether FitError during simulate /
one_draw is caught per-draw, per-star, or unhandled could not be checked.)
Test: In star_setup, require (np.isfinite(st_ec.C) & np.isfinite(st_ec.sC) & (st_ec.sC > 0) &
np.isfinite(G_tr)).sum() >= 10 on tids, and verify in c1_injection_fov.py how a FitError inside simulate during one
draw is handled.

## What I checked and how
src/c1_colour.py: Audited _extra_scatter, fit_curve, _robust_start, _wls, fit_vs_g, and add_g_colour. Tested fit_vs_g
and fit_curve in Python across 1,000+ adversarial/random inputs (0, 1, 2, 3, 4 usable colours, collinear G,
zero/negative/infinite sC, NaN/0/inf periods, and extreme outlier splits such as [-1, -1, -1, +3] that empty keep
inside _robust_start): all raise c1_fit.FitError cleanly without ValueError or LinAlgError.

src/c1_fov_tests.py and src/c1_fov_pairs.py: Audited one_star, one_star_safe, rx, rec, fcc_means, gsplit_columns,
gsplit_fit, summarise, and c1_fov_pairs.one. Verified in Python that empty cal[m].mean() and cal[m].std() in
c1_fov_pairs.one (lines 138-139) evaluate to nan before line 140 raises FitError for a missing "g@1"/"g@2".

src/fetch_c1_followup.py and src/c1_tests.py: Audited _flag, candidates, other_cuts, nss_detail, nssrv, topup, epoch,
and c1_tests.evaluate. Tested c1_tests.evaluate's bin discovery (k.split("_")[4], k.count("_") == 4) in Python on
all + 12-13 keys: cleanly returns ['all', '12-13'].

Radial-velocity-only type list (fetch_c1_followup.RV_ONLY_TYPES): Cross-checked Gaia DR4 nss_two_body_orbit
solution_type definitions in Damerdji et al. (2026, arXiv:2612.07386) and Gaia DR4 documentation via web search
[1][2][3][4][5]. All 11 types in RV_ONLY_TYPES (SB1, SB1C, SB1ScanAngleK1, SB1ScanAngleK12, SB2, SB2C, SB2ScanAngleK1,
SB2ScanAngleK12, Pulsation, PulsationScanAngleK1, PulsationScanAngleK12) model RVS radial velocities (plus
slitless-RVS scan-angle modulation for *ScanAngle*) without astrometric or eclipsing orbital terms [2][3][5][6][7].
Including SB1* in the [12, 13) secondary sensitivity run (nssrv) is scientifically defensible given known leakage of
RR Lyrae pulsation RVs into SB1 [8][9], the exclusion of nss_acceleration_astro and nss_vim_fl plus the
astrometric_params = 95 and 3" neighbour cuts, the fail-safe unknown check halting on any unlisted
non-Orbital*/AstroSpectro*/Eclipsing* type (such as PulsationSB1 [4][10]), and the commitment (response-r2.md item 2)
to report per-type counts (needed in particular if any SB2* systems enter, whose companion continuum could dilute
colour/flux amplitudes).

## What I could not check
Files referenced by the request or code that are not in this review bundle: src/c1_injection_fov.py, src/c1_fit.py,
src/c1_fov.py, src/c1_pilot.py, src/c1_pilot_colour.py, src/epoch_flags.py, src/fetch_c1_rrl_full.py,
src/run_c1_full.py, LOG.md, verify.py, and the CSV/JSON data and result files. Specifically, I could not verify from
code: whether src/c1_injection_fov.py catches FitError per-star or per-draw when simulate raises FitError (or handles
g@1/g@2 absence in c1_injection_fov outputs); whether src/c1_fit.fit_model drops all-zero extra_cols (which governs
whether cz and czc lines 247/260 in c1_fov_tests.py also raise ValueError for single-FoV stars) and guarantees
np.unique(d.transit_id) is always a subset of flux.index (flux.loc[tids] on c1_fov_tests.py line 201 and
c1_injection.py line 129); whether src/c1_fov.py handles the single-bin _full_nssrv run (12-13 only) without error;
the LOG.md 2026-12-18 06:30 entry directly (its timestamp and content are inferred from response-r2.md and the comment
on RV_ONLY_TYPES).

## Strongest alternative explanation
Because no full-sample results exist yet, the main pre-run threat to interpreting the [12, 13) bright bin remains
differential selection by the primary NSS cut (removing 54.5% of [12, 13) candidates, preferentially brighter RRab
stars, vs < 2% at G >= 13) if pulsation amplitude or RVS SNR correlates with the chromatic FoV difference, which the
secondary _full_nssrv run is designed to test once c1_fov_tests.py is safe against single-FoV stars and c1_fov.py is
verified on a single bin.
