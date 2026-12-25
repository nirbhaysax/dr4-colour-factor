<!-- Gemini (Google AI Studio) reply to reviews/003-c1-pilot/bundle_for_ai_studio.md, round 3, 2026-12-16 18:37 IST
     (sent 18:34). Copied by Claude from the AI Studio page text (built-in browser). Formatting (headings, list markers)
     restored; inline maths, which the page text duplicated (rendered + source), written once in plain text; wording
     otherwise unchanged. Gemini's footnote sources as shown: [1] esa.int, [2] spiedigitallibrary.org, [3]
     researcher.life, [4]-[8] arxiv.org, [9] readthedocs.io. Search queries shown: "phot_ccd_proc_flags" "gaiadr4" OR
     "DR4"; "2612.03167" "DS4" OR "DS5" OR "DS6" OR "2017" OR "2018" "ELSF" OR "PSF"; "Gaia" "September 2017" OR "2017"
     "proton" OR "radiation" OR "CTI" OR "traps"; "Gaia" "charge injection" OR "CTI" "2017" OR "2018" "step" OR "jump";
     "2612.03167" "window class" OR "WC" OR "gating" OR "magnitude"; "2612.03167" "Table 6" OR "3.5.4" OR "AC scan rate"
     OR "G>16"; "2612.03167" "CTI" OR "charge injection" OR "radiation" OR "time-dependent". -->
VERDICT: REVISE

## Findings

1. [MAJOR] src/c1_fit.py window-class filtering has a singular-matrix bug under g_groups and fails to drop minor classes when len(ok) == 1 (src/c1_fit.py:59-70, notes/c1-full-sample-draft.md:30-31)

   In c1_fit.fit_model, if window: runs before if g_groups is not None:. If a star has >= 3 transits in a minor g_class globally (putting win{wc} into win_cols), and g_groups subsequently drops a sparse group (e.g. a mission time bin in G2tb or an era in G2eraW) that held all transits of that g_class, the win{wc} column in _extras becomes identically zero and np.linalg.inv(N) in _block_gls crashes with LinAlgError (or becomes ill-conditioned if only 1–2 transits remain). On 1,500 full-sample stars—especially in [12, 13) crossing the WC0/WC1 boundary at G = 13—this will occur in G2tb or G2eraW.

   Furthermore, d = d[d["g_class"].isin(ok.index)] is indented inside if len(ok) > 1:. When len(ok) == 1 (e.g., 50 transits in g_class=2 and 1–2 transits in g_class=3, which occurs for 8 of 50 pilot stars in 15.5-16.5, since G2wc_g_2 has n = 43 and G2wc_g_3 has n = 49), the 1–2 minor-class transits are not dropped and receive no offset.

   Test to settle: Filter g_groups before window, compute ok after g_groups filtering, and filter d[d["g_class"].isin(ok.index)] whenever len(ok) >= 1; verify on the pilot CSVs and on synthetic stars with 3 minor-class transits concentrated in one time bin.

2. [MAJOR] Error and bias formulas for gdiff and kdiff in src/c1_corrected.py (and frozen in notes/c1-full-sample-draft.md:36-39) are inconsistent with per-era attenuation and omit kdiff injection calibration (src/c1_corrected.py:54-69, src/c1_injection.py:131-147)

   gdiff (c1_corrected.py:60) computes raw - g_ref * inj_bias, without dividing by the attenuation ratio r (≈ 0.938 overall, 0.86 in 16.5-18.5). Under g_DR3 ≠ g_post with attenuation r, E[g_DR3,raw − g_post,raw] ≈ r (g_DR3 − g_post), so c1_corr_G2era_gdiff_all = 0.170 remains attenuated by ~6% (and in 16.5-18.5, subtracting 0.694 * (-0.0347) adds +0.024 from a 2.1 sigma 50-draw MC fluctuation in inj_bias = -0.0347 +- 0.0165, whereas r_DR3 - r_post is +0.0054).

   kdiff (c1_corrected.py:64-69) uses infl = max(sqrt(kc2), 1.0) with no kdiff_pull_sd_centred computed in c1_injection.py, omits the MC SE of the leakage subtraction, and computes leak_d from the separate era-stack leakages (DR3 and post) instead of the IVW-stacked per-star k_DR3 - k_post with covariance as done for gdiff.

   Test to settle: In c1_injection.py, add per-star k_G2era_DR3 - k_G2era_post with covariance (recording kdiff_mean, kdiff_mc_se, kdiff_pull_sd_centred), and either (a) form per-star de-attenuated differences g_DR3,i / r_DR3 − g_post,i / r_post (propagating r_DR3, r_post in the covariance and MC SE) or (b) divide gdiff and its raw SE by the mean era attenuation r̄ (or propagate g_DR3,true − g_post,true consistently) and update draft item 5 before freezing.

3. [MAJOR] Time-step interpretation vs. solar-proton CTI jump, whole-mission C_G / 1/F coupling, and FoV/CCD tests are unresolved (src/c1_pilot_colour.py:25-28,113-116, results/c1_pilot_colour.json, results/figures/c1_time.png)

   In G2tb (c1_time.png), the step in both g (0.771 / 0.763 / 0.756 → 0.617 / 0.572) and k (-0.010 / +0.005 / +0.003 → +0.033 / +0.026 mas) occurs between bin 3 (2016.74-2017.86) and bin 4 (2017.86-2018.98)—after ERA_SPLIT_DAY = 2017.4041 (May 2017), and right after the September 10–11, 2017 solar proton storm (2017.69) which caused a documented step increase in Gaia CCD CTI across all instruments[1][2][3]. Meanwhile, the early-mission bins 1–2 (2014.5-2016.74) have chi2/dof = 2.28 and 2.04 in 13.5-15.5 (before mirror contamination stabilised after decontamination), vs. 1.09–1.11 in bins 3–4.

   dk = k_DR3 - k_post is uniform across all three magnitude bands (-0.029 / -0.032 / -0.032 mas), whereas C_G and 1/F are both fitted once over the whole mission (c1_pilot_colour.py:98, c1_fit.py:74). A real CTI jump in Sept 2017 (whose centroid shift scales nonlinearly with flux F^-beta and PSF width) or a PhotPipe colour/flux drift between eras could produce both k_post > 0 and (via nonlinear projection onto C_G) an apparent drop in g_post. Note that reversed precession (extended mission DS6–DS7, mid-2019 onward) only affects bin 5[4], so it cannot explain the bin 3 → 4 jump.

   Test to settle (on pilot data before freezing, and pre-registered as secondary tests in item 7):
   (i) Test step epoch (2017.4041 vs 2017.69 vs a linear time ramp in t_obs) and finer ~0.3-yr time bins across 2016.5-2018.5 to distinguish the Sept 2017 proton-storm CTI step from an arbitrary calibration break;
   (ii) Refit C_G and 1/F normalisation separately per era (and check G2eraW with m2 and epoch colours) to rule out whole-mission C_G or photometric drift;
   (iii) Split transits by Preceding vs. Following FoV (different optical colour_factor_al responses, shared CCD CTI readout direction) and test Delta G / F^-beta vs 1/F and CCD strip / time-since-charge-injection dependence to separate optical chromaticity calibration from CCD CTI[5].

4. [MAJOR] Full-sample rule (notes/c1-full-sample-draft.md) adds [12, 13) without handling gates, does not settle the 15.5-16.5 negative-k anomaly, and leaves Round-1/2 nu_eff and XP-blending diagnostics unrun (src/c1_fit.py:35, src/pc1_refit.py:27,55-77, notes/c1-full-sample-draft.md:29-31)

   Gating in [12, 13): RR Lyrae with int_average_g in [12, 13) and peak_to_peak_g > 0.5 mag swing brighter than G = 12, where onboard TDI gates activate. pc1_refit.ccd_table and c1_fit.prepare neither read gates nor filter/offset gated transits (even though pc1_refit.ARRAY_COLS lists "gates"). Mixing gated and ungated transits in [12, 13) without a gate indicator or cut risks spurious k and AL offsets.

   Negative k in 15.5-16.5 (-0.0316 +- 0.0119 DR3, -0.0184 +- 0.0092 M_win): Even restricted to g_class=3 transits (G2wck_k_3), k is -0.020 +- 0.013 (unweighted -0.047 +- 0.019), and M_win drops k chi2/dof from 1.36 to 0.97. In arXiv:2612.03167 Sect. 3.5.4 / Fig. 22, DR4's AC-rate calibration is partitioned by WC and 0.25-mag steps, leaving a sawtooth AL residual vs. G across the G = 16 WC2/WC3 boundary[6][7]. None of the Round-2 k-origin tests (k vs <cf> * Delta_nu, cf * (nu - nu_used)^2, Delta G vs 1/F, or checking residuals vs G_obs in 0.25-mag bins) were run on the pilot.

   Absolute scale & blending: The synthetic d(nu_eff)/d(BP-RP) test (deferred to Nirbhay) and the |b| < 15 scan-angle / neighbour-density test for XP blending remain unrun, and c1_injection.py:62 still takes (eps, tau) from the epoch fit rather than G2win.

   Test to settle: Before freezing: (i) inspect gates in the [12, 13) bright pilot/archive sample or add per-gate AL offsets / un-gated cut (gates == 0) to c1_fit.py and draft item 4; (ii) test k against G_obs sawtooth residuals, Delta G, and cf * (nu - nu_used)^2 on the pilot 15.5-16.5 band; (iii) switch c1_injection.py:62 to G2win's (eps, tau); (iv) run the |b| < 15 XP-blending check (residuals vs scan_pos_angle mod 180 and 3"–5" neighbour count) on the pilot.

5. [MINOR] phot_ccd_proc_flags bit-6 meaning and minor inconsistencies in c1_injection.py and notes/c1-full-sample-draft.md (src/epoch_flags.py:65, src/c1_injection.py:64-72, notes/c1-full-sample-draft.md:15,24)

   response-r2.md states no DR4 definition of phot_ccd_proc_flags could be found; external DR4 documentation/software (cuperiod.iter_gaia_epoch_photometry and recent DR4 epoch-photometry papers) identifies bit 6 (0x40) as excluded by pre-filtering on flags and bit 7 (0x80) as rejected in source accumulation[8][9]. This matches the pilot empirical check (bit 6 is mildly degraded and increases with G: 0.08 / 0.13 / 0.15; cutting it changes overall g by -0.0033 and faint g by -0.037). Keeping 0x80 as primary with bit-6 cut as a pre-registered sensitivity is acceptable, but the draft/comments should state the DR4 bit meanings accurately rather than calling bit 6 undefined.

   In c1_injection.py:64-72, the T6 scenario reuses fit3's s and z rather than fit6's residuals, slightly over-injecting colour noise into T6.

   In notes/c1-full-sample-draft.md, line 15 still states the Round-1 uninflated k significance (4.3 sigma) while line 24 gives the Round-2 M_win value (3.9 sigma).

   Test to settle: Update comments/notes for bit 6 and line 15; use fit6 residuals for T6 if re-running c1_injection.py (optional for pilot, recommended for the full-sample run).

## What I checked and how

Round-2 resolution audit: Checked all 5 findings from reviews/003-c1-pilot/gemini-r2.md against reviews/003-c1-pilot/response-r2.md, LOG.md, notes/c1-full-sample-draft.md, and the updated source files (src/c1_fit.py, src/epoch_flags.py, src/c1_colour.py, src/c1_pilot_colour.py, src/c1_injection.py, src/c1_corrected.py, src/c1_prior_check.py, src/pc1_refit.py, src/flare_fit.py, verify.py). Verified that k error inflation, G2eraW covariance propagation, M_win + G2era injection, TG_resamp_g1, c1_prior_check.py, PHASE_OK stacks, G2tb 5-bin split, G2mask, and untruncated c1_injection.json were implemented.

Independent recomputations from bundled JSONs (results/c1_pilot_colour.json, results/c1_injection.json, results/c1_corrected.json):

Recomputed c1_corr_G2win_all = 0.68684611 / 0.93648151 = 0.7334326, infl = sqrt(1.3225067) = 1.1500029, err = hypot(0.01531829 / 0.93648151 * 1.1500029, 0.68684611 * 0.00213966 / 0.93648151^2) = 0.0188854, z1 = -14.1150, and G2win_all_min = 0.68684611 / 0.99312312 = 0.6916022 (all match results/c1_corrected.json).

Recomputed c1_corr_G2win_all_k = 0.01732984 - 0.7334326 * 0.00062507 = +0.0168714, k_infl = sqrt(1.2485505) = 1.1173856, k_err = hypot(0.00387505 * 1.1173856, 0.7334326 * 0.00052867) = 0.0043473, k_z = 3.8809 (all match).

Recomputed c1_corr_G2era_DR3_all = 0.81099 +- 0.02717, c1_corr_G2era_post_all = 0.65720 +- 0.02473, c1_corr_G2era_gdiff_all = 0.1717088 - 0.7334326 * 0.0017400 = 0.17043 +- 0.03294 (z = 5.174), c1_corr_G2era_k_DR3_all = 0.00055 +- 0.00584, c1_corr_G2era_k_post_all = 0.02891 +- 0.00591 (4.89 sigma) (all match).

Visual and external checks: Inspected results/figures/c1_colour.png and results/figures/c1_time.png, confirming the sharp change between bin 3 (2016.74-2017.86) and bin 4 (2017.86-2018.98). Verified Gaia DR4 astrometric solution details (arXiv:2612.03167: 0.25-mag WC/gate AC-rate partitioning, charge-injection CTI calibration, DS6–DS7 reversed precession), the Sept 10–11, 2017 solar proton storm CTI step[1][2][3], and DR4 phot_ccd_proc_flags bit 6/7 meanings[8][9].

## What I could not check

Individual star rows beyond the first 15 of data/derived/c1_pilot_colour_fits.csv and data/derived/c1_injection_draws.csv, and the raw epoch files (c1_epoch_astrometry.csv, c1_epoch_photometry.csv), so I could not test finer time bins around 2017.69, per-era C_G fits, PFoV vs. FFoV splits, gates frequencies, 0.25-mag residuals around G = 16, or |b| < 15 scan-angle/density correlations directly.

src/c1_pilot.py and src/plot_c1_*.py (not included in the bundle).

## Strongest alternative explanation

Rather than an arbitrary post-DR3 calibration failure at 2017-05-28, the time step in both k (+0.001 -> +0.029 mas) and g (0.81 -> 0.66) between 2016.74-2017.86 and 2017.86-2018.98 is physically aligned with the September 10–11, 2017 solar proton storm (2017.69), which caused a sharp step increase in Gaia CCD CTI. If the post-storm CTI centroid shift scales nonlinearly with flux (F^-beta) and/or optical PSF width and was only partially absorbed by DR4's Cycle 4 calibration, it would inject both a positive flux-coupled AL term k_post across all magnitude bands and a projection onto the monotonically correlated C_G regressor that lowers g_post—superimposed on an overall g < 1 from the RR Lyrae d nu_eff/d(BP−RP) relation and a 15.5-16.5 k deficit driven by DR4's 0.25-mag / WC calibration structure at G = 16.
