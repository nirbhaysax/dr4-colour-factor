# C1 post-freeze checks for review 006 (written 2026-12-19 ~06:10 IST, BEFORE any of them was computed)

Nirbhay (05:44 IST): "however much is needed to solidify our results". These checks answer Gemini's review 006 round 1
(reviews/006-c1-full/gemini.md). They come AFTER the freeze (QUESTION.md "Version 3, consolidated"): every one is
EXPLORATORY. None changes a frozen verdict (T1-T7 stand as in results/c1_tests_full.json); they can only narrow or
qualify the wording of a claim. How each outcome will be read is fixed here, before it is seen.
Code: src/c1_postfreeze.py (one script; outputs results/c1_postfreeze*.json, data/derived/c1_postfreeze_*.csv).

## PF1 (MAJOR 1) Does the FoV contrast survive CCD-level chromatic terms?
- Per star, already fitted in the full run: "czcc" (pooled g per FoV + chromatic zero-point per FoV x AF CCD) and
  "fccm" (per-CCD g in each FoV, combined per FoV with full covariance). New: an injection on a random subset (the first
  50 fitted stars per G bin in random_index order, 300 stars; 20 draws; scenarios T3_resamp_g1 and T3_gauss_g0, as
  src/c1_injection_fov.py) with models fov (check against the full injection), czcc, fcc -> fccm and fecz (PF2), to
  give their attenuation. De-attenuated per-star contrasts Delta g as src/c1_fov.py (overall ratio per FoV if a bin's
  MC error is large; both reported).
- Reading: if the de-attenuated overall Delta g is < +3 sigma in BOTH czcc and fccm, the FoV-wide contrast is not
  supported once CCD-level terms are allowed, and T1 is described as carried by a FoV 1 CCD-to-CCD pattern (as the
  frozen T3-fail clause already says). If >= +3 sigma in both, the FoV-wide contrast survives them. Mixed: model-dependent.
- Descriptive: per FoV x CCD, the stacked chromatic zero-points z_vc (czcc) and the mean cf; the slope of z_vc on mean
  cf within each FoV (a "between-CCD g").

## PF2 (MAJOR 3c) T7 with a chromatic zero-point per FoV x era ("fecz")
- Per star: g and k per FoV x era (as "fe") plus (nu(C_G) - nu_used) x [FoV x era] columns. Era contrasts (DR3 span
  minus after) per FoV for g and k, stacked as c1_fov_tests (raw) and de-attenuated with the subset injection.
- Reading: if T7's rule (both FoVs >= 3 sigma with the same sign, for g or for k) holds in fecz, T7 is robust to a
  drifting per-FoV chromatic zero-point; otherwise T7 is described as degenerate with such a drift.

## PF3 (MAJOR 3c-ii) Kadlec pair test on cz and czcc residuals
- src/c1_fov_pairs.py's procedure (same pairs, N_SIM fitted nulls) with models Mcz and Mczcc added.
- Reading: if the excess rho(hd, dC) is < 3 sigma under both, the colour coupling left by Mfov is absorbed by the
  zero-point terms; otherwise unmodelled colour-coupled FoV noise is a stated caveat.

## PF4 (MAJOR 3b) Common flux term
- k_common = (k_1 + k_2) / 2 in model "cz" (de-attenuated as in results/c1_fov_full.json), per bin, with its error
  from the per-FoV errors (covariance neglected; stated). Exploratory only: T6 tested only an opposite-sign FoV contrast.

## PF5 (MAJOR 3a) Magnitude and colour dependence
- Per star (fits table), raw FoV contrast of model "fov" regressed (weighted LS, weights 1 / se^2) on phot_g_mean_mag
  and bp_rp together, for stars in [14.5, 19) and for all stars; coefficients with z. Also weighted line of the
  de-attenuated g_FoV2 against bin centre.
- Reading: a bp_rp coefficient >= 3 sigma points to colour (reddening / nu_eff(BP-RP)) effects; a G coefficient
  without it to magnitude / window-class effects. Descriptive.

## PF6 (MAJOR 2) Size on the sky, sensitivity
- Variants of the "corrected" signal in src/c1_impact.py: (i) g_v from the transit-to-transit part g_t (model gs,
  de-attenuated); (ii) g_v from czcc (de-attenuated, PF1) plus the stacked per-CCD zero-points z_vc; (iii) the user's
  correction made with the epoch colour C instead of C_G. The existing table is relabelled "idealised".

## PF7 (MINOR) nssrv Pulsation-only and T2 with the global nu ratio
- The nssrv analysis repeated without the 15 SB1 stars (404 stars) from the saved per-star fits and injection draws
  (same summarise / c1_fov / c1_tests code). Reading as amendment 2026-12-17d: flags equal -> no selection effect.
- T2's statistics recomputed with c1_nu_slope_ratio_global (0.846) beside the local ratio.

## PF8 (review 006 r2 minor 3 follow-up) Does the colour -> nu_eff conversion explain g < 1 and g's colour dependence?
Written 2026-12-19 ~11:30 IST, BEFORE computing; Nirbhay approved the plan ("make the choices that give the clearest
answer"). Code: src/c1_synth_star.py; outputs results/c1_synth_star.json, data/derived/c1_synth_star*.csv.
- Per star, a synthetic nu_eff(C) relation from the Castelli & Kurucz grid already on disk (Teff 5750-8000 K, "cycle"
  log g track, alpha +0.4, the star's metallicity to the nearest grid value, -1.5 if missing; Gaia EDR3 passbands;
  weight A of src/c1_synth_nu.py), nu interpolated along Teff as a function of C (linear beyond the ends).
- Reddening bracketed, every star in every case: A_V = 0, 0.3, 1.0, 2.0; plus "Acol": A_V solved so that the model
  colour at Teff 6500 K equals the star's mean BP-RP (clipped to 0-4).
- Refit with the frozen code (c1_fit.nu_from_colour replaced by the star's relation for that star's fits only; nothing
  in src/ changed): models fov, gs and czcc. A case "L" with Lindegren's formula must reproduce the frozen per-star g.
  Calibration: the frozen injection ratios (G2fov, G2gsplit) and the PF1 subset ratios (czcc): they describe colour
  noise, not the conversion (stated assumption). Cross-check: frozen g divided by each star's covariance ratio s_i.
- Reading, per case and over all cases:
  - row 3 MET if calibrated overall g_t (gs t1, t2) is <= 1 - 3 sigma in BOTH FoVs in EVERY reddening case AND the
    per-star BP-RP slope of g_t (regressed with G) is < 3 sigma in both FoVs;
  - CONVERSION if calibrated overall g_t is within 3 sigma of 1 in both FoVs in every case: no claim on DR4's
    calibration; "Lindegren's relation misfits RR Lyrae" is the finding;
  - otherwise UNDECIDED, naming the case(s) where it flips.
- Added 2026-12-19 ~11:45 IST after a 2-star smoke test, BEFORE the full run: the synthetic relations also differ from
  Lindegren's in mean level, and that offset (not the shape) moves the split models' g a lot (one test star's g_t2
  0.52 -> ~2). So every reddening case is also run "aligned" (relation shifted so its mean over the star's transit
  colours equals Lindegren's; only the shape differs). The reading above is applied to the raw and to the aligned set
  separately and both are reported. The smoke test also confirmed case L = frozen fits exactly and the grid's primary
  ratio 0.902388 (frozen 0.902388).

## PF9 (review 006 r3 minor 4, claim 3) T7 with per-CCD x era zero-points and per-era g split
Written 2026-12-19 ~12:25 IST, BEFORE computing. Code: src/c1_t7ccd.py; outputs results/c1_t7ccd.json,
data/derived/c1_t7ccd.csv. Per star (frozen cleaning, gate cut, colour vs G), three models:
- "feccz": g and k per FoV x era (as "fe") + a chromatic zero-point per FoV x AF CCD x era (groups with >=
  MIN_WIN_TRANSITS transits);
- "feocz": "fe" with AL offsets per FoV x era x window class ("feo") + a chromatic zero-point per FoV x era;
- "gse": g_w and g_t per FoV x era (c1_fov_tests.gsplit_columns masked by era) + cz per FoV x era; no k split change.
Era contrasts (DR3 span minus after) per FoV, stacked raw and de-attenuated with the PF1 subset ratios of "fecz"
(the nearest calibrated model; stated). Reading: if T7's rule (both FoVs >= 3 sigma, same sign, in g) holds in feccz
AND in feocz AND in the transit part g_t of gse, T7 (g) is robust to per-CCD x era zero-points, window-class offsets per
era and the CCD-to-CCD part; otherwise it is stated which model breaks it.

# Checks after Version 4 (written 2026-12-19 ~15:50 IST, BEFORE any of PF10-PF13 was computed)
Nirbhay (15:34 IST): "go on do everything". All EXPLORATORY. Version 4's frozen readings stand. These checks use the
1,447 stars that produced the brightness-split hint (LOG 13:40), so nothing here can be Version 5's confirmation; they
size and sharpen a Version 5 hypothesis. Code: src/c1_pf_v4x.py (outputs results/c1_pf_v4x.json,
data/derived/c1_pf_v4x_*.csv). Choices marked "my pick" are Claude's.

## PF10 Is FoV 1's opposite-sign g_w contrast an estimator trade-off?
- Inputs already on disk: data/derived/c1_v4_readout_ctrl.csv (per-star control contrasts) and c1_v4_readout_inj.csv
  (g_true = 1 draws). For each control split (ctrl_wc13 primary, the other two reported) and FoV: (i) the across-star
  correlation of the per-star contrasts Delta g_t and Delta g_w (real data); (ii) the estimator correlation: per-draw
  Delta g_t and Delta g_w minus each star's mean over its draws, correlated over all star-draw rows.
- Reading (my pick): TRADE-OFF if the estimator correlation in FoV 1 is <= -0.3; then the FoV 1 g_w rise is described as
  partly the fit moving signal between g_t and g_w, and FoV 2 is the case to read. Otherwise NO TRADE-OFF of this kind.

## PF11 Is the brightness-split drop the size the cross-star colour trend predicts?
- Per control star (as step "ctrl": 13.5 <= G < 16, one window class, gated removed, same frozen preparation and split
  at f_split): mean C_G over the "a" (brighter) transits minus over the "b" transits, dC (mag). Weighted mean over the
  stars that enter the control contrast, weights 1 / (Delta g_t se)^2 per FoV.
- Predicted calibrated Delta g_t (per FoV) = slope_L x mean dC, slope_L = the V4-3 case-L BP-RP coefficient of
  calibrated g_t (results/c1_v4_dust.json); error from slope_L. Observed = the calibrated control contrast
  (results/c1_v4_readout.json).
- Reading (my pick), ctrl_wc13 primary: CONSISTENT (one colour effect could explain both) if |obs - pred| < 3 x hypot
  of the errors in both FoVs; LARGER THAN THE COLOUR TREND if (obs - pred) / hypot <= -3 in either FoV; otherwise UNCLEAR.

## PF12 A within-star colour slope of g (continuous version of the split)
- Control stars as PF11. Model "gs" (frozen columns gw_v, gt_v, cz_v) plus per FoV st_v = gt_v x (C_G - Cbar_v),
  sw_v = gw_v x (C_G - Cbar_v), czs_v = cz_v x (C_G - Cbar_v), Cbar_v = the mean C_G over the star's FoV-v transits
  (czs_v gives the mean-cf part the same free treatment as cz_v; my pick). s_t,v = the coefficient of st_v (per mag).
- Injections (c1_injection.simulate, T3 resampled, 20 draws per star, seeded): (A) g_true = 1; (B)
  g_true = 1 + 0.4 x (C_true - mean C_true) per transit (0.4 per mag, near the cross-star slopes; my pick).
  Slope ratio r_s,v = (mean stack s_t (B) - mean stack s_t (A)) / 0.4; leak_v = mean stack s_t (A);
  r_t,v = mean stack g_t (A). Calibrated s_t,v = (stack s_t,real - (g_t,real / r_t,v) x leak_v) / r_s,v; MC errors
  added in quadrature.
- Reading (my pick): WITHIN-STAR SLOPE if calibrated s_t,v >= +3 sigma in either FoV (positive = g rises redward, the
  cross-star direction); MATCHES THE CROSS-STAR SLOPE if |s_t,v - slope_L,v| < 3 x hypot in both FoVs. s_w reported only.

## PF13 Could phase-stacked RVS Teff rescue V4-1? (counts only, no g computed)
- data/raw/v4_ap_rvs_epoch.csv, epochs matched to the photometry as V4-1 (finite times). No chi2 cut (none passes it);
  cut sets: (a) none, (b) sigma_logg < 0.25 only. Phases from coalesce(pf, p1_o); 10 equal phase bins (my pick); per bin
  sigma_stack = (sum 1 / sigma_T^2)^-1/2. Hot bin = the bin holding the G-light maximum (V4-1's hot_coverage fit).
- Reading (my pick): LOOKS FEASIBLE if >= 50 stars have >= 6 bins with sigma_stack < 125 K including the hot bin;
  otherwise NOT FEASIBLE THIS WAY. Caveat stated with it: stacking does not fix a biased single-epoch Teff (the chi2 flag).

# Check before the write-up (written 2026-12-22 ~15:05 IST, BEFORE any g of PF14 was computed)
EXPLORATORY; Version 4's frozen readings stand. Code: src/c1_pf14.py (outputs results/c1_pf14.json,
data/derived/c1_pf14_*.csv). All choices are Claude's picks. Seen before this was written: the colour factors alone (no
positions): per FoV x window class, same-field transit means of DIFFERENT stars < 0.5 d apart scatter by 0.07-0.16 mas um,
against a within-star SD of 0.77-1.65 mas um.

## PF14 Is g_t < 1 caused by noise in DR4's published colour factors, or by missing CCDs, and which part of cf carries it?
Why: every injection so far takes colour_factor_al as exact. If the published factor were itself noisy, the regression
would be attenuated (errors in variables in cf), most where few stars calibrate it (bright). Not tested before.
- (A) Noise bound, from colour_factor_al only. Transit-mean cf (9 ungated CCDs), per FoV x window class x CCD row (row =
  transit_id bits 12-14, checked against zeta). Half the mean squared difference between transits of different stars, in
  lag bins 0-0.5, 0.5-5, 5-20, 20-40, 40-80 d. DR4 smooths its LSF / PSF solutions with a filter of 20 / 40 revolutions
  (5 / 10 d; Rowell et al. 2026, Sect. 5.2), so calibration noise decorrelates well inside 40 d; V40 = the value at 20-40 d
  is an UPPER bound on the noise variance (it also holds real change). f = V40 / the mean within-star variance of the
  transit-mean cf. Largest possible attenuation by such noise: 1 - f.
  Reading per FoV: NOISE CANNOT EXPLAIN if 1 - f - g_t >= 3 err(g_t), g_t = V4-3 map case (0.702 +- 0.017 / 0.653 +- 0.011),
  for f pooled over window classes with the stars' weights AND for the window-class 1 (G < 13) value; else NOT EXCLUDED.
  Limit: an error constant in time (per row, CCD or FoV) is not noise in this sense and is not bounded by (A).
- (B) g_t split. The frozen "gs" column (cfbar_i - <cf>_v) dnu_i is split into four that add up to it, with a reference table of
  mean cf per FoV x window class x row x CCD (R) and the same per 30-day bin (S; cells with < 5 transits use R):
  row (mean of R over all 9 CCDs), comp (mean of R over the CCDs present, minus row: missing or gated CCDs), slow (mean of
  S - R over the CCDs present), fast (the rest). Each centred per star and FoV. comp is merged into row when its RMS in that
  star and FoV is < 0.05 mas um. Everything else as the frozen gs model. Lindegren's colour relation (as frozen).
  Calibration: injection g_true = 1 (T3, resampled), the PF1 subset (50 stars per bin), 20 draws, ratio per component and bin;
  stack as src/c1_synth_star.stack_deatt.
  Readings: MISSING CCDS if comp is <= 1 - 3 sigma while row and slow are both within 3 sigma of 1 (both FoVs); LOCALISED IN
  TIME CHANGE if slow - row <= -3 sigma in both FoVs; LOCALISED IN THE ROW PATTERN if slow - row >= +3 sigma in both FoVs;
  otherwise NOT LOCALISED. fast is reported only (it holds little variance). Per-bin values are descriptive.
- Use: (A) may enter the note as one sentence on an excluded explanation; (B) only as exploratory.

# PF15 Does DR4's second colour correction explain g_t < 1? (written 2026-12-22 15:42 IST, BEFORE anything was computed; approved by
Nirbhay before the run)
**Status:** EXPLORATORY. Same 1,447 stars, and Fig. B.3 has been looked at by eye (it goes the right way in both fields). So a yes here is
strong evidence, not the final word; the Gaia helpdesk's answer on what colour_factor_al contains decides that part. Choices are Claude's.

**Idea.** Measured shift = (C_w + A) x change in nu_eff, if colour_factor_al (C_w) leaves out AGIS's own linear colour term A (Hernandez et
al. 2026, arXiv:2612.03167, Table 3 effect 5). We have fitted g x C_w x change in nu_eff. If A runs opposite to C_w, that gives g < 1.

**Data for A.** Fig. B.3 is vector graphics: 62 AF CCDs x 31 time blocks per field and gate / window class, all present (counted). Axis scales
from the printed tick marks. Checks before use: 62 x 31 values per panel and field; ticks reproduced to < 0.01 mas um; block edges agree
with the ~62-day blocks and the data gaps in the paper. WC0 gate 0, WC1 and WC2 panels are used (our data are ungated).
Primary A = the MEDIAN over the 62 CCDs per field, window class and time block, because the figure does not say which line is which CCD.
Per CCD only if the drawing order can be shown to be the CCD order; reported, never decides.
**Sign.** Both are derivatives of the observed along-scan coordinate (Eq. 11-15; App. D.1 footnote 29), so the total is C_w + A.
**Not covered:** the quadratic colour terms (Eqs. 14-15; not plotted) and the CCD-to-CCD part of A.

**Step 1, prediction (no positions used).** Per star, the g_t the frozen fit would return if the true factor were C_w + A: fit the noiseless
signal (C_w + A) x change in nu_eff with the same model and weights. Stack per field, G bin and era. Written to file BEFORE step 2.
**Step 2, refit.** V4-3 "map" case (dust-map colour relation) with C_w replaced by C_w + A in all CCDs. Same calibration by injection
(PF1 subset, 20 draws, g_true = 1 with C_w + A). Result: g_t(new), per field; old values 0.702 +- 0.017 / 0.653 +- 0.011.
**Controls that must fail:** (i) reversed sign, C_w - A; (ii) A swapped between the two fields. If either moves g_t towards 1 as much as
the real one does, the test says nothing.

**Reading, fixed now.** R_v = the share of the shortfall removed in field v = 1 - (1 - g_t(new)) / (1 - g_t(old)).
- YES, EXPLAINED: g_t(new) within 0.10 or 3 sigma of 1 in BOTH fields, and both controls fail.
- PARTLY: R_v >= 0.5 in both fields, not YES, and both controls fail.
- NO: R_v < 0.25 in both fields.
- UNCLEAR: anything else.
**Also reported, not deciding:** step 1's prediction against the measured g_t per bin; whether the change with time (T7) shrinks; the BP-RP slope.
Weak point named in advance: A looks larger for WC2 (faint), while FoV 2 has g_t ~ 1 at G > 17. If g_t(new) goes well above 1 there, that is
evidence against the idea and will be reported as such.

**What each answer would mean.** YES: the paper becomes "colour_factor_al is not the full colour correction; what happens if you use it as
if it were", with no error in DR4 claimed. PARTLY: same message, plus an unexplained rest. NO: the note's caveat is answered by test,
and the candidate stands. UNCLEAR: only the helpdesk can settle it.
**Cost:** about 20-30 min on Nirbhay's laptop, no downloads.
**RESULT (2026-12-22): NO.** Share removed -0.19 / +0.04; g_t(new) 0.632 +- 0.018 / 0.654 +- 0.012. Details: end of LOG.md.

# PF16 How much does the RR Lyrae result depend on single stretches of time? (written 2026-12-22 17:45 IST, before the full run)
**Why.** Review 009 (Gemini Helium) asked for a delete-one-time-block jackknife in Version 5. In the code test on 240 RR Lyrae (G 14.5 - 17) it gave errors of 0.22 / 0.12,
against 0.07 / 0.04 from the scatter between stars. EXPLORATORY: this subset's result has been seen; the full sample's has not.
**What the two errors mean.** Star-to-star scatter: how well the average over DR4's actual five and a half years is measured. An error shared by all stars that has nothing to do with
colour is multiplied by each star's own colour phase, so it shows up as scatter between stars and is already in. An error of the factor itself in some period is shared by all stars
and is NOT in it; the jackknife shows how much the average hangs on such periods.
**Test.** All 1,447 stars, frozen "gs" fit, "map" conversion, PF15's calibration (variant old). g_t with each of N equal time blocks left out, N = 10 (deciding), 5 and 20 (reported).
**Reading, fixed now** (J = jackknife error, N = 10):
- STABLE: (1 - g_t) / J >= 3 in both fields, and g_t < 1 for every left-out block.
- PERIOD-DEPENDENT: (1 - g_t) / J < 3 in a field. Then the note may not give 0.702 +- 0.017 / 0.653 +- 0.011 as if one number held at all times; J is stated beside it.
- If leaving out one block brings a field's g_t to within 0.10 of 1, that block is named.
**Cost:** about 15-25 min on the laptop, no downloads.

# PF17 Our own colour factor, measured per stretch of time, against Gaia's column (written 2026-12-22 18:05 IST, before anything was computed)
**Status:** EXPLORATORY (same 1,447 stars; PF16 and the era contrast have been seen). Agreed by Nirbhay 17:56 IST.
**Idea.** g_t asks "by what single number must Gaia's factor be multiplied?". Here the factor itself is measured: in each field and each of 20 equal time blocks (2014.55 - 2020.07) one free
number c, shared by all stars: shift = c x change in nu_eff. No column is used for it. Then Gaia's column is put through exactly the same fit, which gives what c should be.
**Fit.** All stars at once. Each star keeps its own terms of the frozen "gs" model (position, parallax, motion, pseudo-colour, flux terms, window offsets, CCD-to-CCD part, constant colour
term per field) and its own noise values from that fit ("map" conversion). As in "gs", the constant colour term per field makes the LEVEL of c unknowable: only its changes count, so each curve is
shown relative to its own mean. Errors: from the scatter between stars (sandwich). Attenuation by noisy colours: 8 injections per star with the column as truth, one ratio per field.
**Checks before use:** (1) with the column's own shape as the only shared term, each star's g_t must equal the frozen "gs" value (to 1e-6); (2) injected data must return the column's
curve (p > 0.01) after the ratio; (3) colours shuffled between a star's transits must give a flat curve (p > 0.01).
**Reading per field, fixed now** (chi-square, level free, p limit 0.01):
- RIGHT: measured = column. - SCALED: not RIGHT, but measured = g x column with one g. - SHAPE: not even that; blocks more than 3 sigma off the scaled column are named.
**Also reported:** the same with 7 CCD rows in place of the time blocks; the size of the difference in micro-arcsec for a typical RR Lyrae colour change.
**What each would mean.** SCALED: one factor would repair the column. SHAPE: the column is wrong by different amounts at different times, no single number repairs it. RIGHT: g_t < 1 does not come
from the slow changes.
**Then:** the redesigned Cepheid test asks whether Cepheids follow the RR Lyrae curve or Gaia's column in the SAME blocks, so that errors tied to a period cancel. Its power is estimated from the
errors found here before the plan is written.
**Cost:** about 15 min on the laptop, no downloads.

# PF17b Time blocks and CCD rows fitted TOGETHER (written 2026-12-22 18:22 IST, before it was computed; review 009 r2, finding 4)
PF17 fitted the 20 time blocks without the 7 CCD rows. If the rows are wrong and are sampled unevenly in time, their error leaks into the time curve. Same reduced matrices, all 54 columns at once, same
readings and limits. If a field's reading changes, PF17b replaces PF17. Also: is the slope between two mismatch curves unbiased with an exact errors-in-both fit (true slopes 0, 0.5, 1, 1.5)?
And: does the BP - RP colour scale drift with time (epoch colour against each star's own colour-G relation, one scale per block, all stars)? The fits use colours predicted from G, so such a drift cannot enter
them directly; it is measured to answer Gemini's strongest alternative.

# PF18 Is the mismatch a leftover BRIGHTNESS term instead of a wrong colour factor? (written 2026-12-23 ~10:01 IST, before anything was computed; an earlier copy of this line said 10:15 by mistake)
**Status:** EXPLORATORY, found in Claude's audit before the Cepheid data were complete. No Cepheid result had been looked at. Choices are Claude's.
**The hole.** Hernandez et al. 2026, Sect. 3.4, Table 3, effects 6 - 8 and Fig. B.2: AGIS also corrects an along-scan shift that is linear (partly quadratic) in G, with coefficients M that change with time,
per field, CCD, gate / window class and ~62-day granule. Sizes read by eye: +-0.02 to 0.07 mas per mag, changing by up to ~0.05 over DR4. The colour is one constant per star (Sect. 2.3); the paper does not say
whether G is the star's mean or the transit's own value. If it is the mean, a star that varies keeps a shift M(t) x (G_i - Gbar). In RR Lyrae and in Cepheids brightness and colour change TOGETHER (brighter = bluer),
so such a term looks like an error of the colour factor that changes with time: with d nu / dG ~ -0.08 um^-1 per mag, 0.04 mas per mag is ~0.5 mas um, the size of our mismatch. PF17 / PF17b give every star one
brightness term per field that is CONSTANT in time; it cannot take up M(t). PF15 tested only AGIS's colour term A. The frozen Cepheid test cannot separate the two either.
**Seen before writing this:** Fig. B.2 and B.3 by eye. M falls smoothly in BOTH fields for window class 1, while our mismatch has opposite signs in the two fields after 2018; A has the right sign after 2018 in both
fields. So M alone should not explain everything; M and A together might explain part.

**Reduction.** As PF17 (frozen "gs" fit per star, "map" conversion, the star's own terms projected out), with more shared columns: d nu x [field, time block], d nu x [field, CCD row], dG x [field, time block],
dG x [field, CCD row] (dG = transit G minus the star's mean, mag), and the predicted leftovers P_M = M(t, field, window class) x dG and P_A = A(t, field, window class) x d nu.
M is digitised from the vector graphics of Fig. B.2 exactly as A from Fig. B.3 (median over the 62 CCDs). Sign: both are derivatives of the observed along-scan coordinate (Eqs. 11 - 16), as in PF15.
**Test 1, data only (no figure used).** Gaia's column held at its published value (times the attenuation ratio of PF17b). Then one free factor per time block for the rest, (C) on d nu or (B) on dG; the same number of
parameters. Delta chi2 = chi2(C) - chi2(B), both fields together and separately; with stars together, and with factors separate for G < 13, 13 - 16, >= 16.
Reading: BRIGHTNESS if Delta chi2 >= +12 together and > 0 in both fields; COLOUR if <= -12 together and < 0 in both fields; otherwise CANNOT TELL.
**Test 2, the published coefficients.** y = column + q_M P_M + q_A P_A + the star's terms, one q per field. Expected: q_M = 1 if AGIS used a constant G; q_A = 1 if the column leaves A out. And: the level-free chi2 of
measured - column (PF17b: 579 / 711 for 19) after P_M, P_A or both are taken off with q = 1.
Reading (M and A together, q = 1): EXPLAINED if p > 0.001 in both fields; PARTLY if chi2 falls by >= 50 % in both fields; NO if it falls by < 25 % in both; otherwise UNCLEAR.
**Controls that must do worse:** signs reversed; the other field's coefficients; the time order reversed.
**What each would mean.** BRIGHTNESS / EXPLAINED: the note must not say that colour_factor_al is off; it would say that varying stars keep a brightness-linked shift that no column gives. COLOUR and NO: the present
wording stands, with this alternative excluded by test. CANNOT TELL: the note must name it as an alternative that is not excluded, in the abstract.
**RESULT of PF18 (2026-12-23 10:08 IST).** Test 1: COLOUR. Delta chi2 = -892 (fields -398 / -497; G < 13 -340, 13 - 16 -527, >= 16 -86; expected -670 for a colour cause, +629 for a brightness cause). With a free brightness
factor in every block and row the colour factor still differs from the column: chi2 460 / 403 for 19. So the mismatch follows the star's COLOUR, not its brightness. Test 2: NO. Taking off M alone leaves 674 / 565 (from
582 / 781), M and A 870 / 524; fitted scales q_M -0.38 +- 0.14 / 1.29 +- 0.16, q_A -1.80 +- 0.13 / 0.43 +- 0.14 (1 expected). Numbers: results/c1_pf18.json.
Also found: the joint fit wants a LARGER colour mismatch together with a brightness term of the same shape. Within a star the two are almost the same column, so this means: the mismatch is larger for stars whose
nu_eff changes more per magnitude (bluer, less reddened stars) than one shared number allows. That is what PF19 tests.

# PF19 Is the chromatic shift CURVED in colour, while the column is one straight slope? (written 2026-12-23 10:12 IST, before any dependence of the mismatch on nu_eff was computed)
**Status:** EXPLORATORY (same 1,445 RR Lyrae). No Cepheid result had been looked at. Choices are Claude's.
**Fact found first, no positions used** (src/audit_cf_colour.py, results/audit_cf_colour.json): colour_factor_al does not depend on the star's own colour: 0.028 +- 0.024 (window class 1) and -0.010 +- 0.011 mas um^2
(window class 2) per um^-1 of nu_eff_used. DR4 publishes ONE straight slope for stars of every colour.
**Idea.** Hernandez et al. 2026, Table 3, effect 5 and Eqs. 13 - 15: on top of that, AGIS fits a linear term A1(t) and QUADRATIC terms in nu_eff, separate for nu_eff below and above 1.43 um^-1, per field, CCD, window class
and 62-day granule. Only A1 is plotted (Fig. B.3). For a star of colour nu the total local slope is C_w + A1 + 2 A3 (nu - 1.43). RR Lyrae have nu_eff ~ 1.57, far on the blue side of 1.43, so a curved chromaticity would leave
a colour-linked, time-changing mismatch in them that no published column gives. Earlier hint: g_t rises towards 1 for redder stars (PF1 / V4-3: +0.37 / +0.34 per mag of BP - RP).
**Fit.** PF18's reduced matrices; stars with nu_eff_used >= 1.43. Shared: mismatch D_i(t) = a(t) + b(t) (nu_i - 1.43), per field and time block, the same for the CCD rows; the column held at its published value (times the
attenuation ratio). a(t) is the mismatch of a star at 1.43, b(t) = 2 A3(t) if the idea is right.
**Predictions, fixed now, per field:**
- P1: b(t) changes with time: level-free p < 1e-4.
- P2: a(t) is flat (the column already holds A1) OR equals the published A1(t) (it does not): p > 0.001 for one of the two, the same one in both fields.
- P3: for the median star (nu 1.572) the b part, 0.142 b(t), carries at least half of the variance of the mismatch.
**Reading:** CURVED if P1 and P2 hold in both fields; PARTLY if P1 and P3 hold in both fields; NO if P1 fails in both; otherwise UNCLEAR.
**Look-alike to exclude:** a wrong size of the colour change that depends on nu (dust, conversion) makes b(t) follow the whole measured curve, not the mismatch. Compared: chi2 of b(t) = k x column against b(t) = k x D(t).
**Cepheids.** The frozen Version 5 test and its reading stay as they are. In addition, written down before any Cepheid result: if CURVED, each Cepheid should show a(t) + b(t) (nu_i - 1.43) with ITS OWN nu_i (scale q = 1),
and this should fit better than the RR Lyrae mismatch taken over unchanged (s = 1).
**RESULT of PF19 (2026-12-23 10:14 IST).** Reading UNCLEAR: a curved dependence on the star's mean colour does not explain the mismatch. P1 only in the preceding field (p 5e-5; following 0.09), P2 fails, P3 fails. The third of the
stars with mean nu_eff 1.481 shows 0.70 +- 0.13 / 0.78 +- 0.10 of the mismatch of the bluest third (1.600); a curve anchored at 1.43 would give 0.30. Where b(t) is seen it follows the COLUMN (-2.9 +- 0.6 x column, chi2 28 for 18),
not the mismatch: the look-alike (size of the colour change of reddened stars). results/c1_pf19.json.
**Fresh-code check (src/audit_fresh.py, nothing imported from the project; transit means, no REML, Lindegren's formula, no dust, brightness term linear in G):** measured curve correlates with PF17b's at 0.994 / 0.992, the mismatch at
0.968 / 0.970 with slope 0.91 / 0.91. chi2 measured = column 701 / 876. The result does not come from an error in the fitting code.

**A documented reason for a mismatch (Rowell et al. 2026, A&A 708, A174, arXiv:2602.20906; Sects. 5.1.3, 5.3, Tables 2 - 3; read in the paper's own text 2026-12-23).** DR4's LSF / PSF model describes colour by a SHIFT (g1, forced to be
linear in nu_eff without knots because AGIS needs that) and by the SHAPE (g2 and higher, quadratic splines in nu_eff with a knot at 1.49 um^-1). colour_factor_al behaves like the shift part: one slope for stars of every colour
(src/audit_cf_colour.py). A star that is measured with the wrong colour gets the wrong shift AND the wrong shape. The authors say that shift and shape are not fully decoupled. If the wrong shape also moves the fitted position,
the column is not the full response of a position to a colour change, for ANY star measured with a wrong colour, and the difference changes with time as the optics do. Not proven; not stated by the authors. It would explain why
stars of constant colour, measured with the right one, show nothing. Test: Version 6 (draft) in QUESTION.md.

# PF20 The brightness test of PF18 repeated with the Cepheids (written 2026-12-23 10:30 IST, before the Cepheid download was complete and before any Cepheid result was seen)
After the frozen Version 5 summary has been read. Same code as PF18 test 1 (conversion "map" of Version 5: A_V 0.24 LMC, 0.11 SMC, [M/H] -0.5), all fitted Cepheids of the primary sample. Reading as PF18: COLOUR if Delta chi2 <= -12 for both
fields together and < 0 in each; BRIGHTNESS if >= +12 and > 0 in each; otherwise CANNOT TELL. It changes nothing in the reading of Version 5; it says whether the brightness alternative is excluded for Cepheids too. Cepheids have a
different ratio of colour change to brightness change from RR Lyrae, and Cepheids and RR Lyrae together separate the two better than either: also reported.

# PF21 The constant stars against AGIS's colour term A (written 2026-12-23 11:51 IST, after the first look at the constant stars (INCONCLUSIVE) and before this was computed)
**Why.** The Version 6 plan names term A (Fig. B.3) as the control in place of D_RRLyrae; src/c1_static.py did not compute it. For a constant star measured with the default colour, positions carry -(true factor) x (nu_true - 1.43). If
colour_factor_al leaves out A, then measured - column = 1.0 x A in the time blocks. That would answer our question to the Gaia helpdesk from the data.
**Seen before:** D_static = 0.47 +- 0.10 / 0.49 +- 0.34 of D_RRLyrae plus 0.29 +- 0.05 / 0.27 +- 0.07 of the column; best multiple of the column 1.14 / 1.17. A and D_static have not been compared.
**Fit.** A(t) of the star's field and window class (c1_pf15.a_of) times (nu_true - 1.43) goes through the same per-star projection and the same joint solution as the column -> curve A_fit. Then D_static = a A_fit + level (deciding);
also reported: with u x column, with s x D_RRLyrae, and with all three. **Errors:** 44 stars are few for 54 columns, so the error of each number is the scatter over 40 made-up sets (constant stars with the column as truth, src/c1_static.py
fake, other stars and noise each time), or the jackknife over blocks if larger.
**Reading, fixed now:** COLUMN LEAVES OUT TERM A: a >= 3 sigma above 0 and a +- 2 sigma contains 1, in both fields. COLUMN CONTAINS TERM A: a + 2 sigma < 1 and |a| <= 2 sigma in both fields. Otherwise CANNOT TELL.
**Status:** EXPLORATORY, for the next project and the helpdesk question; not needed for the paper.

# PF22 Size of the mismatch by brightness and mean colour, one rule for all groups (24 December 2026, audit; NOT planned beforehand)
Why: the sizes in Sect. 5.2 came from src/c1_v5_power.py (made to design the Cepheid test) and src/c1_pf19.py. The first divided each group by the attenuation of the whole sample and gave the errors of the fit only,
the second used the errors of one group only. The reviewer of the finished paper asked for it (reviews/011-audit, finding 7).
What: src/c1_pf22.py. RR Lyrae split at G = 14.5 and 17, and into thirds by mean colour. Each group: the joint fit of PF17b (20 blocks and 7 rows), its own attenuation from the injected signals. Size of one mismatch relative to another as in
src/c1_v5c.py (errors of both curves); error = the larger of the fit's and the one from leaving out one block at a time. Also: best single scale factor per magnitude bin, with the time span cut into 10 or 20 parts; number of free values of the
colour and brightness models; the fit without the star with a neighbour.
Result: results/c1_pf22.json. In the paper, Sects. 2, 5.1 and 5.2.
