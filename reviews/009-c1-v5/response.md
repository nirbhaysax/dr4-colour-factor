# Response to review 009, round 1 (Gemini Helium: REVISE), 2026-12-22

The plan is replaced by "Version 5, revised after review 009 round 1" in QUESTION.md; the code is revised (src/c1_v5.py, src/v5_common.py).

1. BLOCKER, blends. **Accepted:** the one-sided claim was wrong and is removed; the plan now says blends can lower or raise g_t. **Added:** catalogue check
   (results/c1_v5_blend.json): 33 of 1,214 primary stars have BP + RP flux > 5 % above the colour trend (6 stars > 10 %), 27 have ipd_frac_multi_peak > 5 %. BP/RP-only blends of
   20 - 50 % are therefore excluded for nearly all stars. Control (v) now splits by this excess, matched in G. **Disputed:** scan-angle dependent image blends: gsplit_fit passes
   terms ("b", "k"), and c1_fit._extras gives "b" the columns x(1/F) sin(theta) and x(1/F) cos(theta), i.e. a free VIM-like vector per star. **Disputed (reverse risk):** the
   residuals injected are taken about the star's Fourier phase curve (c1_injection.star_setup, z), not about colour vs G, so real loops are in the truth, not in the noise.
   **Left as a caveat:** constant light under the star that Gaia cannot resolve (your toy numbers: a few per cent for red light).
2. BLOCKER, hold-out. **Accepted:** both truths now use the same random numbers, the error is that of the paired difference, 100 draws, and the rule allows for the error.
3. BLOCKER, shared scans. **Accepted:** delete-one-time-block jackknife (10 equal blocks) of the whole stack; the larger of it and the statistical error is used, also in (iv), (v).
4. BLOCKER, reading rules. **Accepted:** four conversions needed on both sides; error of the RR Lyrae value included; FoV 2 only is split in two; size stated per field.
5. BLOCKER, clouds. **Accepted:** matched in G bin, own calibration errors.
6. MAJOR, Fourier control. **Accepted:** same stars, paired error, both fields, threshold 0.07; the 8 multi-mode stars leave the sample.
7. MAJOR, crowding proxy. **Accepted:** replaced by the flux excess (see 1); shared calibration error cancels in the difference.
8. MAJOR, early stop. **Accepted:** cause, minimum per cell and minimum share are fixed.
9. MAJOR, dust and atmospheres. **Accepted:** av0 and av2 are part of the reading. av2 (A_V 0.48 LMC, 0.23 SMC) covers the mean Cepheid reddening you quote. **Deferred:** per-star
   reddening and log g < 1.5 (not in the grid): over log g 1.5 - 2.5, [M/H] -0.5 / -1.0 and A_V 0 - 0.6 the slope moves between 0.957 and 0.992 of Lindegren's
   (results/c1_v5_sizing.json), small against a 0.15 - 0.29 shortfall. Stated as a caveat.
10. MINOR, calibration weights. **Accepted:** per-cell errors with the subset's own weights, at g = 1.
11. MINOR, others. dg is made from d after the gate cut (c1_postfreeze.prep), so dg and dfo hold the same transits. The pool uses processes (fork / spawn), not threads. Key prefixes were
    trimmed in the packet only. Injection stars that cannot be set up are counted, not replaced; the reading needs >= 50 fitted stars per cell. Rest: no effect on the reading.
