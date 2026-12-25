# Response to review 005, round 1 (Gemini: REVISE, 2 MAJOR, 4 MINOR)

All numbers below are written by code (files named); verify.py ALL PASS after these changes.

1. [MAJOR] Fourier truth fits on stars with 10-15 colours. **Fixed.** c1_colour.fit_curve uses np.linalg.lstsq, so an
   underdetermined fit would not raise but return a minimum-norm curve (the silent-garbage case). src/c1_injection.py
   star_setup now raises FitError (star skipped and counted) if there is no period, fewer than 16 usable colours, or,
   after clipping, fewer than 1 + 2 x order + 3 colours for either truth curve (_curve, MIN_FOURIER_DOF = 3). Checked:
   0 of 150 pilot stars affected (minimum 22 usable colours, also after clipping for orders 3 and 6; all have a
   period); a pilot star thinned to 9/14/15 colours raises FitError, 16/20 pass. c1_injection_fov.py passes
   exclude_gated to star_setup and catches FitError (lines 137-138; it was not in the bundle). Recorded as QUESTION.md
   Amendment 2026-12-17c.
2. [MAJOR] NSS cut in [12, 13). **Partly done; the rest needs the archive and a decision by Nirbhay.**
   results/c1_nss_bright.json (src/c1_nss_bright.py, candidate table only): the 252 NSS-flagged candidates are brighter
   (median G 12.54 vs 12.74), almost all RRab (99.6 % vs 92.9 %), slightly redder (BP-RP 0.641 vs 0.598) and longer
   period (0.564 vs 0.543 d), with more matched transits (82 vs 71), but have the same RUWE (median 1.24 vs 1.23,
   Mann-Whitney p = 0.55; RUWE > 1.4 in 10 % vs 6 %) and amplitude (p = 0.43). Brightness- and RRab-driven with no
   RUWE excess fits radial-velocity (RVS) solutions better than astrometric ones, as you suggest. The table split
   (nss_two_body_orbit solution types vs acceleration / VIM) needs an archive query, which waits until the epoch
   download ends (one request stream per host, AGENTS.md). Proposed (for Nirbhay): before any full-sample fit,
   pre-register a secondary [12, 13) analysis that adds the stars whose only NSS entry is spectroscopic, with their
   epoch data fetched after the main download; the frozen primary stays as is.
3. [MINOR] [16, 17) has 247, not 250. **Agreed, decision pending (Nirbhay):** top up with the next candidates by
   random_index after the download (3 stars), or record the 500-candidate cap as the reason.
4. [MINOR] MIN_COLOURS not in QUESTION.md. **Fixed:** Amendment 2026-12-17c records it with the new Fourier guard; skip
   counts are reported (c1_ft_n_stars_skipped_<bin>, c1_injfov_n_stars_skipped).
5. [MINOR] FoV-pair test. **Fixed.** (a) src/c1_fov_pairs.py takes --sample, --exclude-gated, --suffix and runs as a
   diagnostic step of src/run_c1_full.py (results/c1_fov_pairs_full.json; verify.py checks it), so [12, 13) gets
   tested. (b) The rho's now have a fitted null from the same 100 draws per star (simulated residuals paired with the
   real dC / dCAL): null means -0.0002 (M0, dC), 0.002 (Mfov, dC), so the excesses equal the raw means:
   M0 rho(hd, dC) excess +0.095 +- 0.018 (z 5.2), Mfov +0.009 +- 0.018 (z 0.5); rho(hd, dCAL) M0 +0.045 +- 0.017,
   Mfov +0.023 +- 0.018. (c) (n_pairs - 1)-weighted means agree: M0 +0.096, Mfov +0.011 (dC). The 106-min r excess
   is unchanged (M0 +0.014 +- 0.020). results/c1_fov_pairs.json.
6. [MINOR] Synthetic s: phase weighting and S_G. **Done for weighting.** src/c1_synth_nu_weighted.py samples the
   primary synthetic track at the pilot stars' own transit colours (C_G of 11,110 transits of 150 stars) and pools
   within-star covariances: s_w = 0.929 for definition A (B 0.858, C 1.221), against 0.902 for the equal-Teff grid.
   Caveat: 42 % of transit colours lie outside the grid's 0.41-0.79 (redder phases and reddening beyond A_V 0.3) and
   use the end segments extended linearly. s_w stays inside 0.864-0.958 and between the catalogue ratios 0.873/0.937,
   so the reading is unchanged. Definition B (S_G weighting) is kept as a variant only: the astrometric colour is
   the BP+RP-based nu_eff, so colour_factor_al is a derivative with respect to that.
