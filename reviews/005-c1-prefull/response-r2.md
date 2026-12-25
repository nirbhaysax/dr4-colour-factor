# Response to review 005, round 2 (Gemini: REVISE, 1 MAJOR, 2 MINOR)

1. [MAJOR] Colour fits with 0 or too few colours crash with ValueError. **Fixed at the root:** src/c1_colour._wls now
   raises c1_fit.FitError when fewer usable colours than coefficients + 1 remain, before the robust start, after it,
   or after any clipping step; fit_vs_g (3 coefficients) and fit_curve (1 + 2 x order) both go through _wls, so every
   caller (c1_fov_tests, c1_injection star_setup and simulate, c1_fov_pairs, c1_pilot_colour, c1_time_tests)
   gets a FitError that it already catches. Checked: 0 of 150 pilot stars affected (colour vs G and Fourier orders 2,
   3, 6); a pilot star thinned to 0, 1, 3 or 9 usable colours gives FitError in star_setup and c1_fov_pairs.one and a
   skipped row in c1_fov_tests.one_star_safe, with no other exception. (c1_fov_tests calls add_g_colour before its
   MIN_COLOURS check too: same fix applies.)
2. [MINOR] Type rule and CSV flags. **Done.** The radial-velocity-only list was fixed from the DR4 documentation at
   2026-12-18 06:30 IST, before step 1 is run (LOG.md; commit 7827960, after the round-2 bundle was built): SB1, SB1C,
   SB1ScanAngleK1/K12, SB2, SB2C, SB2ScanAngleK1/K12, Pulsation, PulsationScanAngleK1/K12; Orbital*, AstroSpectro*
   and Eclipsing* are not; any other name stops the script. It includes SB1 deliberately: DR4's SB1 paper reports
   RR Lyrae fitted with SB1 orbits at their pulsation period (Sect. 6.3.1), and the secondary analysis asks whether the
   NSS cut biases [12,13), so stars excluded only because their RV curve was fitted are the ones to put back. The
   number of added stars per solution type (printed by step 1) is reported with the secondary result; no further
   split by type is pre-registered. Flags: fetch_c1_followup
   now parses CSV flags as text == "True" (_flag), never astype(bool).
3. [MINOR] (a) **Fixed:** c1_fov_pairs.one raises FitError if g is not fitted in both FoVs. (b) **Agreed:** s_w = 0.929
   is always quoted with the caveat that 42 % of the transit colours lie outside the grid and use the linear
   extension (response.md item 6, paper/methods-draft.md Sect. 9 to be updated with the caveat).

Not checkable in round 2, answered from the code: (i) yes, as in item 1 (fixed); (ii) c1_fov.py takes its bands from the
fits table and c1_tests.py from the keys of c1_fov<S>.json, so a single-bin run has bins {all, 12-13}; (iii) verify.py
counts c1_ft_n_stars_<bin> from the fits table, not against the candidate file, so the top-up does not break it;
(iv) ADQL_BIN still ends with ORDER BY g.random_index (also used by the top-up).
