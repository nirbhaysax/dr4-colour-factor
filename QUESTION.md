# DR4 project 2: research question

<!-- Never overwrite a section. If the question changes, add a new dated section below and
     redo gates G1 (novelty) and G2 (controls). -->

## Version 1 (2026-12-15): kill test for flare-driven centroid motion in blazars

**Question:** In Gaia DR4 per-transit astrometry, does a blazar's optical photocentre shift
systematically along its parsec-scale radio jet as its optical flux changes, at a level
detectable in individual bright, strongly variable blazars?

**Why it might be new:** Plavin 2026 (ApJL) inferred this from DR3 *averaged* proper motions
plus epoch photometry and predicts ~1 mas per-epoch excursions for DR4. Liao et al. 2026
(arXiv:2612.07042) fitted DR4 epoch astrometry of 3113 ICRF3 AGN with smooth quadratic
terms only, without flux or jet terms. No per-transit flux-position test along jets found
as of 2026-12-15 (notes/novelty-A.md).

**Model:** two components, a steady one and a flaring one, unresolved. Photocentre offset
r_i = r_0 + b (1/F_i - <1/F>) on the sky, where F_i is the flux at transit i and b is a 2D
vector (direction + "flux-separation"). Gaia measures only the along-scan (AL) projection:
y_i = sin(theta_i) * r_x,i + cos(theta_i) * r_y,i + (standard astrometric terms) + noise.
Fit the 5 astrometric parameters + b (2 extra parameters) per source.

**Hypothesis:** b is significant and aligned with the VLBI jet axis (either direction along
the axis) for most sources.

**Null hypothesis:** b is consistent with zero, or its direction is unrelated to the jet
axis (axial angle differences uniform on 0-90 deg).

**Kill criteria (decided before looking):** stop idea A if BOTH
1. among the kill-test sample, the fraction with |dPA| < 45 deg (axial) is not
   significantly above 50% (one-sided binomial p > 0.05), AND
2. the stacked along-jet component of b is not significant (p > 0.01) against the
   flux-shuffle null (below), or is matched by a comparable stacked across-jet component.

**Sample definition (kill test, frozen):**
1. Blazars with VLBI jet position angles known to better than 10 deg (jet-direction
   catalogue used by Plavin 2026: Plavin et al. 2022) and VLBI positions (Astrogeo/RFC).
2. Gaia DR4 counterpart within 1 arcsec of the VLBI position, with epoch astrometry and
   epoch photometry.
3. At least 30 field-of-view transits with valid AL astrometry and G flux.
4. Strong variability: max/min G flux ratio >= 2 (from DR4 epoch photometry, after
   rejecting flagged epochs).
5. Take the 30 brightest by median G that pass 1-4. If fewer than 30 pass, relax 4 to >= 1.5
   and record it.

**Control samples:**
- Flux-shuffle null: for each source, permute 1/F across transits (keeping all geometry),
  refit b, 1000 permutations -> null distribution of |b| and of the along-jet stack.
- Across-jet component: the same fit projected perpendicular to the jet should show nothing.
- Radio-quiet control: 30 Gaia-CRF4 quasars without radio detection, matched in median G
  and number of transits, with the largest flux variability available.

**Outcome measures:** per source: b (mas per unit 1/F, plus conversion to mas over the
observed flux range), its PA, dPA relative to jet axis, significance vs shuffle null.
Stacked: mean along-jet and across-jet components.

**Planned tests:** as above, plus (labelled exploratory if added later)
- Chromatic check: refit with an extra term in epoch BP-RP colour; does b survive?
- Host-galaxy check: flag sources with extended morphology / low z; compare.
- Noise model: CCD-level errors + per-transit shared term; significance from simulations
  using each source's real scan geometry (as in Liao et al. 2026).

**Positive controls (G2):**
1. Pipeline: refit the standard 5-parameter solution from DR4 epoch data for ~50 quasars;
   median differences from the DR4 catalogue values must be < 0.05 mas (position) and
   < 0.01 mas/yr (proper motion). Tolerances set now.
2. Injection: inject a known b (0.5 and 1 mas over the flux range, along a known PA) into
   real scan geometries and noise; recover |b| within 1 sigma and PA within 20 deg in >= 68%
   of trials.
3. Plavin 2026 Appendix B example sources (J1058+0133, J1824+5651): compare our per-epoch
   along-jet offsets with his predicted excursions (qualitative).

**Data needed:** Gaia DR4 epoch astrometry and epoch photometry (exact table/column names
to be confirmed from the DR4 datamodel), Gaia-CRF4 / variable-AGN tables; VLBI jet PAs
(Plavin et al. 2022) and positions (Astrogeo RFC); optionally Fermi 4LAC for blazar class.

## Version 1.1 (2026-12-15): revised after review 001, before any data was fetched

Supersedes the statistics, cuts and controls of version 1 where they differ. Question,
model and hypothesis unchanged. Reason: reviews/001-question-v1/ (Gemini, REVISE).

**Step 0 (before any fit):** read the live DR4 TAP_SCHEMA / datamodel for the epoch
astrometry and epoch photometry tables; record exact table names, columns, CCD flags,
per-CCD vs per-transit structure and the scan-angle convention in LOG.md.

**Coordinates and model:** r_x = delta(alpha*) east, r_y = delta(delta) north, theta_i = the
DR4 scan position angle (sign/convention verified by Positive Control 1). The AL model
includes the AL parallax factor explicitly. Primary estimator at transit level: drop SM and
flagged/gated CCDs, combine AF CCDs per transit, inverse-variance weighted least squares;
or CCD-level with transit-clustered covariance. Positive Control 1 must give reduced
chi^2 ~ 1 and recover catalogue proper motions to < 0.01 mas/yr.

**Kill criteria (replace version 1):** stop idea A if BOTH
1. Axial alignment: an SNR-weighted Rayleigh test on 2*dPA (weights |b|/sigma_b) gives
   p > 0.05 for alignment with the jet axis.
2. Sign-agnostic anisotropy: A = sum_k [ (b_par,k / sigma_par,k)^2 - (b_perp,k / sigma_perp,k)^2 ]
   is not significant (p > 0.01) against the red-noise nulls below.
Both statistics' power is checked first on injections with mixed SNR and a 50/50 mix of
upstream/downstream signs (Positive Control 2).

**Nulls (replace the white-noise shuffle):** for each source, keep all real scan geometry and
(a) circularly shift the 1/F(t) series in time by random lags; (b) replace it with simulated
damped-random-walk light curves fitted to that source; (c) simulate astrometric noise with
per-CCD errors plus a per-transit shared term. Use the most conservative null of (a)-(c).
Calibrate on the 30 radio-quiet control quasars.

**Sample cuts (replace version 1 cut 4 and add exclusions):**
- Variability: 95th/5th percentile G-flux ratio >= 2, with >= 3 transits in both the
  brightest and faintest flux quartiles.
- Exclude sources with another Gaia DR4 source within 2 arcsec, or high
  ipd_frac_multi_peak (threshold recorded at Step 0). Do NOT cut on RUWE (the signal
  itself can raise it).
- Exclude median G < 13.5 (avoid the G = 13 window-class switch); flag any transit-level
  window-class changes.
- Flag extended / host-dominated sources (DR4 quasar morphology products) and report the
  result with and without them.
- Target N = 30 after cuts; minimum 20, else relax the variability cut to 1.5 and record it.

**Robustness inside the kill test (no longer deferred):**
- Chromatic term: refit with an epoch BP-RP colour term; report whether b survives.
- Leave-one-transit-out stability, and refit dropping the faintest 10% of transits.
- Positive Control 3 compared on both the DR3 window (2014-2017) and the full DR4 baseline.

**Amendment (2026-12-15, review 001 round 2, before any data):** kill criterion 1 uses the
one-sided weighted V-statistic Z_V = sum_k w_k cos(2 dPA_k) / sqrt(0.5 sum_k w_k^2), with
w_k the 2D Wald SNR of b_k, calibrated on the radio-quiet controls and Positive Control 2
injections, instead of the omnidirectional Rayleigh test.

## Amendment 2026-12-15b (after review 002, before any kill-test sample data were fetched)

Reason: reviews/002-controls/claude-fresh.md (interim fresh-Claude review, VERDICT REVISE; Gemini was
out of quota). Design changes approved by Nirbhay on 2026-12-15; Gemini re-reviews them (review 002,
round 2). Question, model and hypothesis unchanged.

1. **Sample-level null (fixes the blocker).** For Z_V and A, the null is the jet-PA permutation:
   shuffle the jet position angles among the sample's sources, keeping each source's b and its
   covariance; 10,000 permutations; one-sided p-values. Reason: A calibrated only on b = 0 nulls passed
   in 19-37% of samples whose b had random orientation to the jet. The red-noise nulls (a)-(c) of v1.1
   stay, for per-source significance of b and for calibrating errors on the radio-quiet controls; for
   each statistic the reported p-value is the larger of its permutation p and its red-noise-null p.
2. **Kill rule.** Idea A survives if p(Z_V) < 0.05, OR if p(A) < 0.01 and p(A) stays < 0.01 when any
   single source is dropped (leave-one-source-out; the largest of those p-values is used). Otherwise
   idea A is killed. (Same alpha levels as v1.1.)
3. **Sample hygiene.** J1058+0133 and J1824+5651 (Plavin 2026's showcase sources, used in Positive
   Control 3) are excluded from the primary kill-test sample; a secondary result including them is
   reported alongside.
4. **Estimator.** (a) Per-source excess noise eps and per-transit term tau fitted jointly with the
   model by REML (src/flare_fit.py, noise="free"), instead of fixing DR4's agis_source_excess_noise,
   which was estimated with any flare shift still in the residuals. (b) 1/F is scaled over the transits
   that enter the fit. (c) Bug fix: colour_factor_al is multiplied by -1000 as in ESA's gaiasupdate (the
   v1.1 runs had it raw, i.e. an effective 5-parameter fit). PC1's tolerances apply to the fit with
   DR4's own noise model (noise="agis"), which must reproduce the catalogue.
5. **Positive Control 2 criteria** (replace v1.1's "|b| within 1 sigma and PA within 20 deg in >= 68%",
   which cannot be met when errors are right). Per noise pool (faint CRF4, bright ICRF3):
   (i) bias: |mean(b along the injected direction) / |b| - 1| < 0.05 at |b| = 0.5 and 1 mas;
   (ii) error calibration: std of (b_hat - b_true)/sigma per component in [0.9, 1.1] (point estimate;
   68% interval from resampling sources reported). If outside, the kill test inflates sigma_b by the
   measured factor for that magnitude range.
   (iii) sample level (30 distinct sources, jet-PA permutation null, rule of point 2): the idea must
   survive in >= 90% of samples with |b| = 0.5 mas aligned and with the mixed/20-deg-misaligned
   scenario, and in <= 6% of samples with no signal or with b of random orientation (0.5 and 1 mas).
   Thresholds in (iii) are Claude's picks, made before the rerun, for Gemini to review.
6. **Control pools.** The bright ICRF3 supplement is extended from the first 20 to the first 60 by
   random_index (same rule; review 002 finding 4: too few bright-noise sources).

## Amendment 2026-12-15c (after review 002 round 2, before any kill-test sample data were fetched)

Reason: reviews/002-controls/gemini-r2.md (Gemini via AI Studio, VERDICT REVISE). Approved by Nirbhay
on 2026-12-15 ("go ahead with option a"). Question, model and hypothesis unchanged.

1. **Kill-rule alpha for Z_V (Gemini's option a, item 14).** Idea A survives if p(Z_V) < 0.04, OR if
   p(A) < 0.01 and p(A) stays < 0.01 when any single source is dropped. The PC2 false-pass gate stays
   at <= 6%. (With 0.05 the OR-rule's nominal false-pass rate is about 0.06, the gate itself; 0.04
   leaves room.) Every p-value is the largest of the permutation p and the three red-noise-null p's.
2. **Red-noise nulls implemented** (src/flare_fit.py, null_draws), each refitting b with the source's
   fitted noise parameters fixed: (a) "shift": the observed light curve circularly shifted in time by a
   random 10-90% of the transits; (b) "drw": a damped random walk with sigma and tau fitted to the
   observed light curve by maximum likelihood; (c) "sim": simulated along-scan noise from the fitted
   noise model with the observed light curve. For the sample statistics, each null draws one b per
   source (jet PAs fixed at their real values), 1,000 combinations per null. Draws per source: 16 per
   null in PC2 (speed), 200 per null in the kill test itself. Permutations: 2,000 in PC2 and its
   leave-one-out; 10,000 in the kill test (amendment b). PC2 computes the leave-one-out p only when
   p(A) < 0.01, the only case where the rule reads it.
3. **Clean-epoch rule** (src/epoch_flags.py; decode tables from ESA gaiasupdate, rules from
   arXiv:2612.06217 and arXiv:2612.10109). Astrometry: an AF CCD is used only if AGIS used it, the
   fit-result code in bits 0-3 of its ccd_proc_flags is 0, 4 or 9, and bits 5 and 10 are unset; a
   transit is dropped if transit_proc_flags bit 15 (attitude) is set, its bias strategy (bits 4-6) is 0,
   it has no barycentric correction, or it is flagged multi-peak or blended. Photometry (1/F): a
   transit's g_flux is used only if it is finite and > 0, at least 4 AF CCDs have phot_ccd_proc_flags
   = 0, and the same transit_proc_flags conditions hold. PC1's catalogue
   reproduction (noise="agis") keeps AGIS's own CCD selection, unchanged; everything else uses the rule.
4. **PC2 runs and scenarios.** 2,000 simulated 30-source samples per scenario, with a distinct seed per
   scenario (round 1 reused one). New scenarios (review 002 r2, minor points 3-4):
   - scanaxis_1mas: |b| = 1 mas along the major axis of each source's b covariance (the scan-law
     direction), jets at random. Counts as a false-pass scenario (<= 6%).
   - aligned_bursty_1mas: |b| = 1 mas aligned, light curve = DRW (0.2 mag, 200 d) plus exponential
     flares (4/yr, median 0.8x quiescent flux), b growing linearly by 1.7x across the baseline (like
     J1824+5651's DR3 vs DR4 difference). Reported, not a gate (Claude's pick).
   The fitted b's errors are checked on these too (std of (b - truth)/sigma).
5. **Jet PA vs sky position** (review 002 r2, minor 3). Reported for the Plavin et al. 2022 table with
   e_PA < 10 deg: Rayleigh test of 2*PA, and the same per band of declination and ecliptic latitude.
   Because the permutation null assumes jet PAs are exchangeable between sources, while the scan law
   depends on sky position, the red-noise nulls (which keep each jet PA on its own source) are always
   part of the reported p (point 1). If the PA distribution is non-uniform, the kill test also reports
   Z_V and A with PA permutations restricted to within declination bands (secondary).
6. **Missing BP/RP (chromatic check of v1.1).** Transits without BP or RP flux are dropped from the
   chromatic check only (not from the b fit); their number is reported per source.
7. **REML edges.** log-variance bounded at log(400 mas^2); eps = 0, tau = 0 and both are tried as
   exact boundary candidates; the 1/F scaling is recomputed over the transits that survive clipping.

## Amendment 2026-12-15d (after review 002 round 3, before any kill-test sample data were fetched)

Reason: reviews/002-controls/gemini-r3.md (Gemini, VERDICT REVISE; its primary path). Approved by Nirbhay
on 2026-12-15 ("yes go ahead with all of that"). Question, model, hypothesis, kill rule and alphas
unchanged. Written before the rerun that tests it.

1. **Red-noise null residuals (bug fix).** The "drw" null refits b on y_null = y - X_true (b_hat - b*),
   b* ~ N(0, C_b) drawn per null draw, not on y: the fitted flare signal is replaced by a draw from its
   own error, so a real signal no longer leaks into the null along the jet axis.
2. **Nulls used:** p = max(permutation, drw, sim), for Z_V, A and A's leave-one-out. The "shift" null
   is dropped (alone it passed 6.2% of no-signal samples at alpha 0.04; wrap-around step in the shifted
   light curve). Kept in the code for diagnostics only.
3. **DRW fit:** the light curve's mean is marginalised (REML) instead of subtracted (the old fit gave
   tau_DRW median 86 d for 200 d injected).
4. **Error inflation (amendment b point 5(ii)):** for G < 17, sigma_b is multiplied by 1.169 (the
   bright pool's bursty-scenario error spread), applied consistently: to the observed b covariance, to
   every null draw's covariance, and to the simulated noise of the "sim" null. G >= 17: 1.0.
5. **Sky-coupled scenarios (false-pass gate <= 0.06):** each control quasar is paired with the jet PA
   of its nearest Plavin et al. 2022 source; b = 1 mas (i) along the scan-law axis, (ii) towards ecliptic
   north. The kill test keeps amendment c point 5's Dec-band permutation as a secondary result and reports
   RUWE and reduced chi^2 per source.
6. **Clean epochs for sample cut 4:** the cleaned flux is restricted to transits that also pass the
   astrometric transit rule (epoch_flags.clean_flux(..., ok_transits=...)) before Q95/Q5 is computed.
7. **Pre-declared fallback (fixed now, before the rerun).** The G2 gates are unchanged (bias < 0.05;
   false pass <= 0.06 in every false-pass scenario; power >= 0.90 for aligned 0.5 mas and mixed/20 deg
   in each pool). If after this rerun any power gate fails in the faint pool (G 17-19) while the bright
   pool (G 13.5-17) passes all gates, the primary kill-test sample is restricted to 13.5 <= G <= 17; a
   result for the full magnitude range is reported as secondary, and a kill driven by G > 17 sources is
   declared inconclusive. If a false-pass gate or a bright-pool gate fails, G2 stays closed and the
   kill test is not run until Nirbhay decides.
8. **Closing G2:** verify.py must exit 0 (or the fallback of point 7 applies); Gemini then confirms the
   rerun in a short check (round 4, AI Studio) before the kill-test sample is built.

## Version 2 (2026-12-16): flux- and colour-coupled errors in Gaia DR4 epoch astrometry (C1), with a check of AGN in the non-single-star tables (G4)

Why the change: idea A has a prior claim at the bright end (Kadlec 2026; notes/novelty-A.md) and Nirbhay judged it too
crowded; ideas B and E are taken (notes/novelty-B-E.md). Chosen after brainstorm 2 and a Claude/Gemini comparison
(notes/brainstorm2-*.md, notes/compare-G4-C1-*.md). Version 1 and its amendments stay as written; their controls (G2)
validate the estimator reused here. Written before any epoch data of the new samples were fetched.
G1 (C1): no large-sample calibration found as of 2026-12-16 (notes/brainstorm2-claude.md, notes/compare-G4-C1-*.md);
repeat before any claim leaves the repo.

**Question (C1):** in isolated single RR Lyrae stars (whose true position does not move with brightness), does DR4
epoch along-scan (AL) astrometry shift with the star's flux or colour beyond what the noise model allows, and how does
that depend on G, amplitude, colour swing, window class and epoch?

**Model (per star; AF CCDs, clean-epoch rule and per-transit REML noise of src/flare_fit.py):** the 5 astrometric
parameters + ESA's pseudo-colour term, plus
1. sky-fixed flux vector b = (bE, bN): dw = x_i (sin th b_E + cos th b_N), x_i = normalised 1/F as in version 1
   (what a real companion or blend would do);
2. AL-locked flux term k: dw = k x_i (what an instrument effect tied to the scan direction would do);
3. chromatic term g: dw = g * cf_ij * (nu_i - nu_used), with cf_ij = colour_factor_al (scaled x -1000 as ESA),
   nu_used = nu_eff_used_in_astrometry and nu_i = 1.76 - (1.61/pi) atan(0.531 C_i) (Lindegren et al. 2021 relation),
   C_i = epoch BP - RP of transit i (transits without BP or RP are dropped from this model only). If the colour-factor
   calibration is right and AGIS's fixed nu_eff is the only problem, g = 1.
Secondary model: model above + one AL offset per window class (g_class with >= 3 transits).
Fits: M0 = 5p+colour; M_b = M0 + b; M_k = M0 + k; M_g = M0 + g; M_all = M0 + b + k + g; secondary = M_all + window steps.

**Nulls (per star):** (a) "perm": x_i (and C_i) permuted among the star's transits, 200 draws (RR Lyrae phases at Gaia
transits are effectively random, so a white permutation is appropriate, unlike blazars); (b) "sim": simulated AL noise
from the fitted per-CCD + per-transit model, 200 draws. p = max(p_perm, p_sim) for the Wald statistics of b (2 dof),
k (1 dof) and g (1 dof).

**Pilot sample (kill test, frozen rule):** gaiadr4.vari_rrlyrae with peak_to_peak_g > 0.5 mag; band by int_average_g:
13.5-15.5, 15.5-16.5, 16.5-18.5; exclude sources in nss_two_body_orbit, nss_acceleration_astro or nss_vim_fl, and
sources with any other DR4 gaia_source entry within 3 arcsec; order by gaia_source.random_index within each band; take
the first 50 that pass (150 total). No RUWE cut (the effect itself can raise RUWE).

**Pilot decision (C1):** continue to the full sample (~1,000-3,000 RRL over G 12-19, rule to be frozen first) if ANY of:
(i) the stacked chromatic coefficient g differs from 0 at > 3 sigma (then report whether it is consistent with 1);
(ii) the number of stars with p(k) < 0.01 or p(b) < 0.01 exceeds the binomial expectation at p < 0.01;
(iii) |k| or |b| trends with amplitude, colour swing or G band (Spearman p < 0.01).
If none holds, the result is an upper limit; Nirbhay decides whether that justifies the full run.

**G4 check (counts only, frozen rule):** AGN set = gaia_crf4 in_crf4 = true, plus the 6,604 RFC x DR4 counterparts
(data/derived/killtest_candidates.csv). Count AGN-set sources present in nss_acceleration_astro, nss_two_body_orbit and
nss_vim_fl; "clean" = |parallax / parallax_error| < 3 (NSS solution's own parallax) and no other DR4 source within
2 arcsec. If fewer than 10 clean AGN in total, G4 stops; otherwise report and Nirbhay decides.

### Amendment 2026-12-16a (C1 pilot; before the pilot fits, after a code test on one star)
Clarification of "Nulls" and "Pilot decision" above, which did not say which model the per-star Wald statistics come
from: they come from M_all (b, k and g fitted together), so that a colour-driven shift is not counted as k or b.
Reason: on the one test star (DR4 3801694189000785152) k is 6 sigma in M_k alone but 2 sigma in M_all, where g takes it
(g = 0.64 +- 0.08). The stacked g of decision (i) is the inverse-variance mean of M_all's g. Single-term models are
reported too. No threshold changed. Code: src/c1_fit.py, src/c1_pilot.py.

## Version 3 (2026-12-16, DRAFT, not frozen): field-of-view- and time-dependent errors in DR4's chromatic and flux-dependent along-scan calibration

**Status:** decided by Nirbhay on 2026-12-16 ("if the evidence points that way"), after review 003. Not frozen: it
becomes binding after review 004 and the novelty check (G1, LOG.md), when the full-sample rule
(notes/c1-full-sample-draft.md) is copied below with its date. Version 2 stays as written above.

**Why it changed (all found after the fact, on the 150-star C1 pilot; results/c1_time_tests.json, c1_fov.json,
c1_corrected.json):** with g and k fitted per field of view, g is ~1 in the preceding FoV and ~0.6 in the following
FoV, and k is about -0.08 vs +0.08 mas, in every G band and both eras; g and k also change between the DR3 data span
and later data (per-star difference in g 0.18 +- 0.04; k ~0 before, +0.03 mas after).

**Question:** do DR4's per-observation chromaticity factors (colour_factor_al with the nu_eff(BP-RP) relation)
predict the along-scan shifts of stars whose colour changes, separately for the preceding and following field of
view and over the mission; and is there a flux-coupled AL shift that differs between the FoVs?
**Hypothesis:** g_FoV1 = g_FoV2 = 1 and k_FoV1 = k_FoV2 = 0, constant in time. **Null for the pilot result:** the FoV
and era contrasts vanish in an independent sample (the full sample excludes the pilot stars).
**What would kill it:** in the full sample, |g_FoV1 - g_FoV2| < 3 sigma and |k_FoV1 - k_FoV2| < 3 sigma; or an
injection with a FoV split that reproduces the observed contrasts at g = 1, k = 0.
**Sample:** as notes/c1-full-sample-draft.md (isolated RR Lyrae, G 12-19, 250 per bin, pilot stars excluded, gated AF
observations cut for G < 13.5).

### Version 3 amendment 2026-12-16b (after review 004 round 1; still DRAFT, not frozen)
Results behind it: results/c1_fov.json, c1_fov_tests.json, c1_injection_fov.json (verify.py ALL PASS).
- The era numbers under "Why it changed" above came from fits without a FoV split; the FoV mix of the data changes
  between eras (FoV 2's weight share 0.53 -> 0.61), which made most of that "time step" (LOG 2026-12-16 21:30). Within
  each FoV the era change is Delta_g +0.13 +- 0.06 (FoV 1) and +0.11 +- 0.05 (FoV 2), Delta_k -0.002 +- 0.013 and
  -0.027 +- 0.010 (de-attenuated, per star): no time claim from the pilot.
- The FoV contrast in k is absorbed by a chromatic zero-point term per FoV (c = +1.03 +- 0.15 and -1.30 +- 0.14 mas
  per um^-1; Delta_k -0.153 -> +0.017 +- 0.020), so the pilot does not show a FLUX effect.
**Question (replaces the one above):** do DR4's per-observation chromaticity factors (colour_factor_al with the
nu_eff(BP-RP) relation) predict the along-scan shifts of stars whose colour changes, separately for the preceding and
following field of view?
**Primary test (chromatic):** Delta_g = g_FoV1 - g_FoV2 (per-star, de-attenuated; pilot +0.409 +- 0.035).
Kill: |Delta_g| < 3 sigma in the full sample, or the FoV-split injection reproduces it at g = 1.
**Secondary (each with its own kill rule, notes/c1-full-sample-draft.md item 6):** g_FoV1 and g_FoV2 vs 1; Delta_k
with and without per-FoV chromatic zero-points (flux claim only if |Delta_k| >= 3 sigma with them); era contrasts
within each FoV (a time claim only if >= 3 sigma within each FoV).

### Version 3 amendment 2026-12-17 (after review 004 round 2; still DRAFT, not frozen)
Wording only; it supersedes the lines above where they differ (review 004 r2 finding 3; reviews/004-c1-fov/response-r2.md).
- **Sample:** gated AF observations are cut for EVERY star (c1_fit.prepare(exclude_gated=True)), not only G < 13.5.
- **Primary test (chromatic), one-sided:** the claim survives only if the de-attenuated Delta_g = g_FoV1 - g_FoV2 is
  >= +3 sigma in the full sample (the pilot's sign). Kill otherwise. Because Delta_g is de-attenuated per FoV with
  the FoV-split injection, a FoV difference that the injection makes at g_true = 1 is already removed; the injection's
  raw contrast at g_true = 1 (c1_fov_<lab>_gdiff_<b>_inj_raw_at_g1) is reported beside it as the method bias.
- **Flux claim, sign-consistent:** only if, in model (c) (per-FoV chromatic zero-points, calibrated with the same
  injection as models (a) and (b): "czfov" in src/c1_fov.py), Delta_k = k_FoV1 - k_FoV2 <= -3 sigma AND k_FoV1 < 0
  AND k_FoV2 > 0 (the pilot's signs in model (a)). Otherwise no flux claim; if Delta_k vanishes in (c) but not in (a),
  report a FoV-dependent chromatic zero-point.
- **Time claim, sign-consistent:** only if the era contrast (DR3 span minus after) is >= 3 sigma in EACH FoV with the
  SAME sign, for g or for k (model (b)).
- **g vs 1:** g_FoV1 and g_FoV2 reported with both nu_eff(BP-RP) relations (Lindegren 2021; DR4 local slope, i.e.
  divided by c1_nu_slope_ratio_local); a claim that a FoV's g differs from 1 needs >= 3 sigma under both.

## Version 3, consolidated (2026-12-17, DRAFT: binding once review 004 round 4 approves and Nirbhay agrees)
This section replaces Version 3 and both of its amendments above (they stay as the record). Pilot numbers are from
results/c1_fov.json and c1_fov_tests.json (verify.py ALL PASS); the full sample excludes the 150 pilot stars.

**Question:** do DR4's per-observation chromaticity factors (colour_factor_al, with the nu_eff(BP-RP) relation)
predict the along-scan (AL) shifts of RR Lyrae, whose colour changes, in the preceding (FoV 1) and following (FoV 2)
field of view; and, separately, (i) across the AF CCDs within a transit and (ii) from transit to transit?
**Hypothesis:** every g = 1 and every contrast = 0. **What the pilot showed (found after the fact):** pooled
g = 1.049 +- 0.027 (FoV 1) vs 0.640 +- 0.025 (FoV 2). Split (review 004 r3): within-transit (CCD-to-CCD) part
g_w = 1.100 +- 0.030 vs 0.652 +- 0.029; transit-to-transit part g_t = 0.865 +- 0.073 vs 0.568 +- 0.038. So FoV 2 is
~0.6 in both parts; FoV 1's pooled g ~1 rests mostly on the CCD-to-CCD pattern.

**Sample:** notes/c1-full-sample-draft.md items 1-3 (isolated RR Lyrae, peak_to_peak_g > 0.5, 5-parameter solutions
with finite nu_eff_used_in_astrometry, bins [12,13) ... [18,19), 250 per bin, pilot excluded); gated AF observations
cut for every star; transit colour from colour vs G with the BP/RP 0x80 cut.

**Models** (per star; AL offsets per FoV x window class; FitError -> skipped and counted; src/c1_fov_tests.py):
(a) "fov": g and k per FoV. (b) "fe": g and k per FoV x era. (c) "cz": (a) + chromatic zero-point per FoV.
(d) "gs": g split per FoV into g_w on (cf_ij - cfbar_vi) dnu_i and g_t on (cfbar_vi - <cf>_v) dnu_i, with (c)'s
zero-points and k per FoV (g_w = g_t reproduces (c)).
**Calibration:** src/c1_injection_fov.py with the same models and gate cut (G2fov, G2fovera, G2fovcz, G2gsplit),
50 draws per star, scenarios as draft item 5; corrections and contrasts exactly as src/c1_fov.py (per-star
de-attenuated contrasts with covariance; errors x max(sqrt(chi2/dof), injection pull SD, 1) plus MC errors).

**Tests and kill rules** (each its own claim; all one-sided in the pilot's direction; overall, then per G bin):
1. PRIMARY, chromatic FoV contrast: Delta_g = g_FoV1 - g_FoV2 in (a). Kill: Delta_g < +3 sigma. (Pilot +0.409 +- 0.035.)
2. FoV 2 under-prediction: g_FoV2 in (a) and g_t,FoV2 in (d) each <= 1 - 3 sigma under BOTH nu relations
   (Lindegren 2021; DR4 local slope). Otherwise no claim that DR4 under-predicts FoV 2's chromatic shift.
   (Pilot g_t,2 0.568 +- 0.038 / 0.651 +- 0.043.)
3. Colour-response FoV contrast: Delta_g_t = g_t,FoV1 - g_t,FoV2 in (d) >= +3 sigma; otherwise the FoV contrast is
   reported as carried by the CCD-to-CCD pattern only. (Pilot +0.260 +- 0.087, 2.98 sigma; by band 0.34 / 0.12 / -0.06.)
4. Components disagree within a FoV: g_w - g_t >= +3 sigma in that FoV (d). (Pilot FoV 1 +0.242 +- 0.079;
   FoV 2 +0.077 +- 0.042.)
5. No claim that any FoV's g equals or exceeds 1 is made from the pooled or within-transit part alone (FoV 1's g_w
   above 1 is degenerate with CCD-dependent chromatic zero-points: model "czcc" brings pooled g_FoV1 to ~0.76 raw).
6. Flux: Delta_k <= -3 sigma in (c) AND k_FoV1 < 0 AND k_FoV2 > 0 (pilot +0.005 +- 0.021: no claim).
7. Time: era contrast >= 3 sigma in EACH FoV with the SAME sign, for g or k, in (b) (pilot: none).
**Reported, no claim:** "czcc" (per FoV x CCD zero-points), "fccm" (per-CCD g means with full covariance), "fcc",
"czc", cf diagnostics, the other tests of draft item 7; the injection's raw contrasts at g = 1 (method bias).
**Run (review 004 r4):** src/c1_fov_tests.py and src/c1_injection_fov.py with --sample <full-sample CSV>
--exclude-gated --suffix _full; src/c1_fov.py --suffix _full --nu-ratio-json <the full-sample candidates' results JSON
holding c1_nu_slope_ratio_local, computed by code on the full-sample candidate table, never the pilot's>; test 2 uses
the written keys c1_fov_<model>_<group>_<bin>_g_z1 and ..._g_dr4nu_z1 (both <= -3).
**Partial-data rule:** draft item 8.

### FROZEN 2026-12-17 13:23 IST
"Version 3, consolidated" above is now the binding rule for the C1 full sample: approved by Gemini (review 004 round 4,
reviews/004-c1-fov/gemini-r4.md, with its two minor points fixed in commit 48890b7) and agreed by Nirbhay ("yes",
2026-12-17 13:23 IST). No full-sample epoch data had been fetched. Any later change goes in a new dated section.

## Amendment 2026-12-17b (after the freeze, BEFORE any full-sample data were fetched): astrometric solution type
Error found by Claude while writing the fetch script: "Version 3, consolidated" says "5-parameter solutions with finite
nu_eff_used_in_astrometry", and notes/c1-full-sample-draft.md item 1 [r6] says astrometric_params_solved = 31. In DR4
the column is astrometric_params, and the pilot data show the opposite of what the text assumed:
data/raw/c1_rrl_candidates.csv (450 pilot candidates): astrometric_params = 95 for 436, all with finite
nu_eff_used_in_astrometry; = 31 for 13 and = 2079 for 1, none with it. All 150 pilot stars have 95. The text would
have selected exactly the stars the model cannot fit. Replaced by: **finite nu_eff_used_in_astrometry and
astrometric_params = 95, as every pilot star** (the intent of review 004 r3 finding 2(b): stars the model can fit).
Nothing else changes. To be noted for the next review.

## Amendment 2026-12-17c (after the freeze, before any full-sample fit): two robustness guards (review 005)
Recorded here at Gemini's request (review 005, findings 1 and 4). Both only skip stars whose fits would be degenerate;
every skip is counted and reported (c1_ft_n_stars_skipped_<bin>, c1_injfov_n_stars_skipped), and neither changes any
pilot number (pilot minimum: 22 usable epoch colours, before and after clipping, and every pilot star has a period).
1. src/c1_fov_tests.py and src/c1_injection.py: a star with fewer than 10 usable epoch colours (MIN_COLOURS) is
   skipped, since its colour-vs-G model (3 coefficients) is degenerate. Found when 1 of the first 65 downloaded stars
   had 1 usable colour in 43 transits (only skip counts of that dry run were looked at).
2. src/c1_injection.py star_setup: a star is skipped if it has no period, fewer than 1 + 2 x 6 + 3 = 16 usable
   colours, or, after clipping, fewer than 1 + 2 x order + 3 colours for a Fourier truth curve (10 for order 3, 16 for
   order 6; MIN_FOURIER_DOF = 3).
Nothing else changes.

## Amendment 2026-12-17d (before any full-sample fit; decided by Nirbhay after review 005): bright-bin NSS secondary analysis and [16,17) top-up
Review 005 finding 2: the NSS cut removes 252 of 462 candidates in [12, 13) (under 2 % elsewhere), and the removed
stars are brighter (median G 12.54 vs 12.74) and almost all RRab (99.6 % vs 92.9 %) with the same RUWE as those kept
(results/c1_nss_bright.json), which points to radial-velocity solutions rather than astrometric binaries.
Finding 3: [16, 17) has 247 stars, not 250, only because 500 candidates were queried.
Nirbhay (2026-12-17, ~21:10 IST) chose: a pre-registered secondary analysis, and a top-up. Both are fixed here before any
full-sample fit is run.
1. **Primary analysis: unchanged** (frozen rule, amendments b and c), except that [16, 17) is filled to 250 as the
   frozen rule says: the candidates after the first 500 in random_index order get the same cuts, and the first
   passing ones up to 250 join the sample (src/fetch_c1_followup.py --topup; data/raw/c1_rrl_full_topup.csv).
2. **Secondary analysis "nssrv" ([12, 13) only):** the primary [12, 13) stars plus every [12, 13) candidate that failed
   only the NSS cut and whose NSS entries are all radial-velocity-only solutions (in nss_two_body_orbit with a
   solution type that has no astrometric component; not in nss_acceleration_astro or nss_vim_fl), and that passes
   every other cut (no neighbour within 3", not a pilot star, finite nu_eff_used_in_astrometry, astrometric_params =
   95). Which DR4 solution types count as radial-velocity-only is decided from the type names alone (counts per type,
   no epoch data), written in LOG.md and passed to the script before any epoch data of these stars are fetched.
   Same pipeline, same models, same tests 1-7 (src/run_c1_full.py step "nssrv", suffix _full_nssrv), reported beside
   the primary [12, 13) results. It does not change the primary verdicts; if any test flag for [12, 13) differs
   between the two, both are reported and the difference is discussed as a selection effect.
3. Order: these archive queries and downloads start only after the main epoch download has finished (one request
   stream per host, AGENTS.md).

## Version 4 (2026-12-19, DRAFT: binding once review 007 approves and Nirbhay agrees; then marked FROZEN)
Written after review 006 closed (reviews/006-c1-full/decision.md) and BEFORE any data for tests V4-1, V4-2, V4-3 and
V4-5 is fetched, and before V4-4's statistic is computed. Version 3 and its verdicts stand unchanged.

**Why:** two candidate claims came out of the full sample, both found after the fact (post-freeze checks PF1-PF9):
(C2) colour_factor_al over-predicts the chromatic AL shift of RR Lyrae in both FoVs (calibrated g_t 0.59-0.80 under
every colour -> nu_eff conversion tried), carried by bright stars, with g rising with BP-RP at fixed G; (C3) g changes
between the DR3 span and after. C2 cannot yet be separated from errors in the colour -> nu_eff conversion, reddening,
or bright-star readout. Version 4 tests them with data the project has not used, by rules fixed now.

**Common to all tests:** frozen Version 3 code and cuts unless stated (src/c1_fit.py, c1_fov_tests.py "fov" and "gs",
c1_injection_fov.py, c1_fov.py; gate cut; colour vs G); calibrated = de-attenuated with an injection of the same models
on the same stars; one-sided 3 sigma; overall first, then per G bin; each test is its own statement; all results are
reported, passes and fails. Every fetch is a script with a manifest (AGENTS.md rule 2).

**V4-1 Spectroscopic nu_eff from RVS epoch Teff (tests C2 without any colour conversion).**
Data: DR4 ap_rvs_epoch (GSP-Spec epoch parameters; >8,000 Cepheids and RR Lyrae) for the 1,447 primary stars.
Per star: epochs with the quality cuts recommended by the GSP-Spec paper (dTeff < 125 K, dlog g < 0.25, log chi2 <=
-3); at least 10 such epochs, else the star is out (counted). Teff(phase) as an order-2 Fourier series in the vari_rrlyrae
period; Teff at each astrometric transit from it; nu_eff(Teff) from the Castelli & Kurucz grid on disk (weight A,
"cycle" log g track, the star's metallicity, A_V from V4-3) along the cycle; regressor cf x (nu(Teff_i) - mean_i nu),
i.e. only the variation (the mean is set by DR4's nu_used, as PF8 "aligned"). Injection: Teff-curve residuals resampled.
Feasibility: needs >= 50 stars; otherwise reported as infeasible, no statement.
Reading: calibrated g_t and fov g <= 1 - 3 sigma in BOTH FoVs -> C2 confirmed independently of the colour conversion;
within 3 sigma of 1 in both FoVs -> the shortfall is a colour-conversion effect, C2 withdrawn; otherwise undecided.

**V4-2 Internal nu_eff from epoch XP spectra (tests C2 on all stars, no colour conversion).**
Data: DR4 xp_epoch_spectrum (internally calibrated, pseudo-wavelength grid; De Angeli et al. 2026b) for the primary
stars. Per epoch: the published pseudo-wavelength alignment shifts applied; nu_int = photon-weighted mean of 1/lambda
over the BP and RP samples with GaiaXPy's nominal dispersion relations; Delta nu_int relative to the star's mean.
Calibration of Delta nu_int to Delta nu_eff with GaiaXPy's forward-model simulator on the grid's SEDs along the cycle
track (one linear factor per metallicity). Feasibility gate (fixed now): on the [12,13) stars the median per-star
Pearson correlation of Delta nu_int with Delta nu(C_G) must be >= 0.5 AND the simulator calibration must reproduce
Delta nu_eff with rms <= 10 % of its range; otherwise V4-2 stops and is reported as infeasible.
Reading: as V4-1.

**V4-3 Reddening from a dust map (tests whether C2's BP-RP dependence is dust).**
Data: SFD98 E(B-V) x 0.86 (Schlafly & Finkbeiner 2011) at each star's position (python dustmaps); A_V = 3.1 E(B-V).
Primary: stars with |b| >= 20 deg (whole dust column in front of halo RR Lyrae); all stars secondary.
Method: PF8 "aligned" refit (src/c1_synth_star.py) with each star's map A_V. Per-star raw g_t regressed on G and BP-RP.
Reading: |z| of the BP-RP coefficient < 3 in BOTH FoVs -> the colour dependence is reddening (C2's shortfall then stands
free of it if g_t <= 1 - 3 sigma); z >= 3 in a FoV -> a BP-RP-dependent error remains (conversion or colour_factor_al).

**V4-4 Bright-star readout (tests whether C2's bright-end shortfall is instrumental).** Same epoch data as the full run
(already in hand: data seen in aggregate, this split not computed), so labelled "same data".
(a) Window class within star: stars with >= MIN_WIN_TRANSITS transits in two window classes (g_class); g per FoV x
class; per-star contrast brighter-minus-fainter class with covariance, stacked; calibrated with an injection of this
model on the same stars.
(b) Gating within star ([12,13) and [13,14.5)): gated observations kept; g per FoV x (gated, ungated); per-star contrast.
Reading: |Delta g| >= 3 sigma in a FoV -> a readout-dependent chromatic response; C2's bright-end shortfall is then
stated as possibly instrumental. Otherwise no evidence of a readout effect.

**V4-5 Cepheid replication (tests whether C2 and C3 are specific to RR Lyrae).**
Sample (fixed now): DR4 vari_cepheid classical Cepheids (type DCEP), outside the LMC, SMC, M31 and M33 (boxes in the
fetch script, written before the query), peak_to_peak_g > 0.4, 8 <= G < 16, no neighbour within 3", astrometric_params
95 with finite nu_eff_used_in_astrometry, not in any NSS table; first 300 passing stars in random_index order.
Method: the frozen Version 3 pipeline unchanged (suffix _ceph; injection 50 draws).
Reading: calibrated fov g and g_t <= 1 - 3 sigma in BOTH FoVs (Lindegren and DR4 local slope) -> C2 replicated in
Cepheids; within 3 sigma of 1 in both -> C2 specific to RR Lyrae. T7 rule on Cepheids -> C3 replicated or not.
T1-T6 also reported.

**Order:** V4-4 first (no fetch); then fetch and run V4-3, V4-1, V4-5; V4-2 last (largest download, feasibility gate).
**Wording:** nothing called a discovery unless C2 passes V4-1 or V4-2 AND is replicated in V4-5; until then, candidate.
**Multiple tests:** 5 tests, 2 FoVs, several models; all reported with their z; no test is dropped after its data is seen.

## Version 4, revised after review 007 round 1 (2026-12-19 ~12:35 IST, DRAFT: binding once review 007 approves and Nirbhay agrees)
Replaces the Version 4 draft above (kept as the record). Answers in reviews/007-c1-v4/response.md. Still written BEFORE
any data for V4-1 and V4-3 is fetched and before V4-4's statistic is computed.

**Scope today:** V4-1, V4-3, V4-4. V4-2 (epoch XP spectra) and V4-5 (Cepheids) move to a later version: V4-2 needs
per-epoch forward modelling through GaiaXPy's epoch calibration (a_ij), masks and a non-variable control sample; V4-5
needs a metadata-only sizing query (allowed now: counts and distributions of G, BP-RP, period, region, NSS flags; no
epoch data) before its sample can be fixed.

**C2 statistic:** calibrated g_t (transit-to-transit part, model "gs"), per FoV; czcc g as a second statistic. Pooled
"fov" g is reported but never decides (Version 3 test 5; decision.md item 1).
**Three outcomes for every test:** CONFIRMS (calibrated g_t <= 1 - 3 sigma in BOTH FoVs); REFUTES (g_t within 3 sigma of
1 in both FoVs AND at least 3 sigma above the colour-based g_t of the same stars in both FoVs); otherwise
INCONCLUSIVE (named: underpowered if err(g_t) > 0.10 in a FoV). Per-bin results are exploratory unless the overall
result passes. A test that cannot run (feasibility, incomplete fetch by the run) is INFEASIBLE: no statement.

**Grid used by V4-1 and V4-3:** Castelli & Kurucz grid extended to Teff 4500-9000 K (step 250 K; fetched by a script with
manifest); "cycle" log g track clamped to [1.5, 3.5]; [M/H] = the star's vari_rrlyrae metallicity to the nearest of
-2.0, -1.5, -1.0, -0.5 (missing: -1.5, counted); alpha +0.4; weight A; A_V applied exactly (no rounding).
Extinction: A_V = 3.1 x 0.86 x E(B-V)_SFD (CCM89 R_V = 3.1 with the Schlafly & Finkbeiner 2011 recalibration; the
F99-based 2.742 differs by 3 %: reported as a sensitivity run x 1.03).

**V4-1 Spectroscopic nu_eff from RVS epoch Teff.**
Data: gaiadr4.ap_rvs_epoch for the 1,447 primary stars (one TAP query; columns source_id, transit_id, teff_gspspec,
teff_gspspec_lower/_upper, logg_gspspec_lower/_upper, logchisq_gspspec). Times: by joining transit_id to the epoch
photometry already on disk (TCB); the table's own time stamp is not used (DR4 known issue: OBMT in ns). Epochs whose
transit_id has no photometry match are dropped (counted).
Cuts: 0.5 (teff_upper - teff_lower) < 125 K; 0.5 (logg_upper - logg_lower) < 0.25; logchisq_gspspec <= -3. A star
needs >= 12 epochs and a largest phase gap < 0.25 (vari_rrlyrae period), else it is out (counted).
Teff(phase): Fourier series, order chosen per star by BIC among 2, 3, 4, an order allowed only with at least 2.4
epochs per parameter (order 2: 12, 3: 17, 4: 22 epochs) (primary);
order 2 reported as sensitivity on [12,13). nu(Teff) from the grid with the star's map A_V (V4-3).
Regressor: cf x (nu(Teff_i) - mean over the star's transits of nu(Teff_i)) x 1e-3, i.e. centred on the star's own mean
(the mean level stays in DR4's nu_used and the pseudo-colour column). Models "gs" and "czcc" with the frozen code.
Injection (written before the run): per star, truth = the fitted Teff curve; 30 draws; simulated Teff epochs = truth at
the real epochs + the star's residuals resampled and scaled by sqrt(n / (n - p)); the curve refitted per draw; injected
AL signal g_true x cf x (nu(Teff_true,i) - mean) x 1e-3 with c1_injection's noise model; g_true = 1 and 0.
Comparison: the colour-based calibrated g_t (frozen gs) of the same stars.
Feasibility: >= 50 stars. Primary: all passing stars; secondary: |b| >= 20 deg.
Readings: the three outcomes above.

**V4-3 Reddening from a dust map.**
Data: SFD98 E(B-V) at each primary star's position (python dustmaps, map files fetched by a script with manifest).
Method: refit "gs" and "czcc" per star with its own synthetic relation (grid above, map A_V), mean-aligned as PF8.
Per-star de-attenuated g_t (g_t / r of its band, frozen G2gsplit ratios) regressed on G and BP-RP; the same regression on
the identical stars with Lindegren's formula (L) and with A_V = 0 (A0al), as references.
Primary sample: all stars (the reddening lever arm); secondary: |b| >= 20 deg. Fraction of transit colours outside the
grid reported; must be < 5 % for the primary reading.
Readings: DUST EXPLAINS the colour dependence if the BP-RP coefficient has |z| < 3 in BOTH FoVs with map A_V AND
|z| >= 3 in at least one FoV for L on the same stars (power check); DUST DOES NOT EXPLAIN it if z >= 3 in a FoV with map
A_V; otherwise INCONCLUSIVE. Separately, C2's three outcomes for calibrated g_t with map A_V.

**V4-4 Bright-star readout (same data; this split not yet computed).**
Model "gs" with g_w and g_t per FoV x group, AL offsets per FoV x window class (frozen) and, in (b), also per FoV x gate
state; gated observations kept only in (b).
(a) Window class within star, two boundaries separately: G ~ 13 (window classes 1 vs 2 in the epoch data's g_class)
and G ~ 16 (2 vs 3); stars with >= MIN_WIN_TRANSITS transits on both sides.
(b) Gating within star ([12, 13) and [13, 14.5) stars with >= MIN_WIN_TRANSITS gated and ungated transits).
Control: stars in [14.5, 16) with a single window class: transits split at the star's median transit G, brighter minus
fainter half, same model (measures how much a split by instantaneous brightness, i.e. by pulsation phase, moves g).
Per-star contrasts Delta g_t = g_t(brighter / gated) - g_t(fainter / ungated) with covariance, stacked per FoV; minus the
control's Delta g_t; calibrated with an injection of the same split models on the same stars (20 draws).
Reading (one-sided, C2's direction): READOUT EFFECT if (Delta g_t - control) <= -3 sigma in BOTH FoVs for a boundary
or for gating; then C2's bright-end shortfall is stated as possibly instrumental. Otherwise no evidence.

**Wording:** C2 may be called confirmed without the colour conversion only if V4-1 CONFIRMS, V4-3 does not leave its
shortfall within 3 sigma of 1, and V4-4 finds no readout effect; still CANDIDATE (not discovery) until a replication in
another class of pulsator (later version). C3 (T7) is not tested here; its promotion needs new data (later version).
**Partial data:** if a fetch is incomplete at run time, the affected test is INFEASIBLE; nothing is run on a partial set.

## Version 4, revised after review 007 round 2 (2026-12-19 ~13:10 IST, DRAFT: binding once review 007 approves and Nirbhay agrees)
Replaces "Version 4, revised after review 007 round 1" above (kept as the record). Answers in
reviews/007-c1-v4/response-r2.md. Written BEFORE any data for V4-1 and V4-3 is fetched and before V4-4's statistic is
computed. Code: src/c1_v4_spec.py (V4-1, V4-3), src/c1_v4_readout.py (V4-4).

**Scope today:** V4-1, V4-3, V4-4. V4-2 (epoch XP spectra) and V4-5 (Cepheids) stay for a later version (unchanged from
round 1).

**C2 statistic:** calibrated g_t (transit-to-transit part, model "gs"), per FoV; czcc g as a second statistic. Pooled
"fov" g is reported but never decides.

**Three outcomes for V4-1 and V4-3 (C2 part).** Per FoV, g = calibrated g_t of the test, g_ref = the reference
calibrated g_t of the SAME stars (V4-1: frozen colour-based gs; V4-3: Lindegren's formula, case L), and
se_diff = sqrt(err(g)^2 + err(g_ref)^2) (conservative: the two fits share the astrometry, so the true se of the
difference is smaller).
- CONFIRMS: g <= 1 - 3 err(g) in BOTH FoVs.
- REFUTES: |g - 1| < 3 err(g) in both FoVs AND (g - g_ref) / se_diff >= 3 in both FoVs.
- otherwise INCONCLUSIVE; named "underpowered" if, in either FoV, err(g) > 0.10 OR (1 - g_ref) < 3 se_diff (REFUTES
  would then be impossible even if the true g were 1).
Always reported per FoV: the residual fraction (1 - g) / (1 - g_ref) with a delta-method error (no covariance term).
Per-bin results are exploratory unless the overall result passes. A test that cannot run (feasibility, incomplete
fetch at run time) is INFEASIBLE: no statement.

**Grid used by V4-1 and V4-3:** Castelli & Kurucz extended to Teff 4500-9000 K (step 250 K; fetched by a script with
manifest); "cycle" log g track clamped to [1.5, 3.5]; [M/H] = the star's vari_rrlyrae metallicity to the nearest of
-2.0, -1.5, -1.0, -0.5 (missing: -1.5, counted); alpha +0.4; weight A; A_V applied exactly (no rounding).
Extinction: A_V = 3.1 x 0.86 x E(B-V)_SFD (CCM89 R_V = 3.1 with the Schlafly & Finkbeiner 2011 recalibration).
Sensitivity run "map103": A_V multiplied by 1.0285 (the F99-based 2.742 / 2.666); g_t itself is never rescaled.

**V4-1 Spectroscopic nu_eff from RVS epoch Teff.**
Data: gaiadr4.ap_rvs_epoch for the 1,447 primary stars (columns source_id, transit_id, teff_gspspec,
teff_gspspec_lower/_upper, logg_gspspec_lower/_upper, logchisq_gspspec). Times: transit_id joined to the epoch
photometry on disk (g_obs_time, TCB); epochs without a match or with non-finite g_obs_time are dropped (counted). The
table's own time stamp is not used (DR4 known issue: OBMT in ns). The AF-to-RVS offset within a transit (~50 s,
~0.001 in phase) is neglected.
Cuts: sigma_T = 0.5 (teff_upper - teff_lower) < 125 K; 0.5 (logg_upper - logg_lower) < 0.25; logchisq_gspspec <= -3.
Period: coalesce(pf, p1_o) from vari_rrlyrae. A star needs >= 12 epochs and a largest phase gap < 0.25, else it is out
(counted).
Teff(phase): weighted least squares, w = 1 / sigma_T^2. Fourier order by BIC = n ln(chi2_w / n) + p ln n among 2, 3, 4,
an order allowed only with >= 2.4 epochs per parameter (order 2: 12, 3: 17, 4: 22 epochs); order 2 reported as
sensitivity on [12,13).
Transits: exactly those of the frozen gs fit of the star (pf.prep, finite C_G), so the comparison is on the same
observations. At each, Teff = the fitted curve clamped to [4500, 9000] K; the fraction of clamped transits is recorded
and a star with > 10 % clamped is out of the primary sample (counted). nu(Teff) from the grid with the star's map A_V.
Regressor: cf x (nu(Teff_i) - mean over the star's transits of nu(Teff_i)) x 1e-3 (centred on the star's own mean).
Models "gs" and "czcc" with the frozen code.
Phase-censoring check (Gemini r2): the phase of maximum light of each star from its epoch G light curve (OLS Fourier,
BIC among orders 2-8, >= 2.4 points per parameter); a star is "hot-covered" if a surviving RVS epoch lies within 0.08 in
phase of it. Calibrated g_t is reported for hot-covered and other stars separately (each needs >= 5 stars); if they differ
by >= 3 se_diff in either FoV the reading is INCONCLUSIVE (phase censoring).
Injections (written before the run; 30 draws each; per draw, simulated RVS Teff = truth at the real surviving epoch
times + the real fit's standardized residuals (residual / sigma_T) resampled, times the epoch's sigma_T, times
sqrt(n / (n - p)); the curve is refitted by the same WLS and the BIC order is RE-SELECTED per draw; injected AL signal
g_true x cf x (nu(Teff_true,i) - mean) x 1e-3 with c1_injection's noise model on the same transits):
- "cens" (PRIMARY calibration, g_true = 1 and 0): truth Teff(t) = an OLS Fourier curve (BIC among orders 4-8, >= 2.4
  points per parameter) through the Teff read from each astrometric transit's C_G on the star's own grid colour-Teff
  relation (map A_V, not mean-aligned, clamped to the grid). The dense photometric sampling keeps the sharp hot peak,
  and only the real surviving RVS epochs are "observed", so the refit sees the real censoring pattern: this measures
  censoring and harmonic-truncation bias as well as noise-refit attenuation.
- "fit" (reported only, g_true = 1): truth = the star's fitted RVS Teff curve (noise-refit attenuation only).
Ratio: r_v = mean over draws of the inverse-variance stacked g_t (FoV v) of the g_true = 1 draws, over the stars of the
sample in question; MC error = SD over draws / sqrt(30); calibrated g_t = stacked real g_t / r_v with the MC error added
as in src/c1_synth_star.stack_deatt. g_true = 0 draws: mean and MC error reported; if |mean| > 3 MC errors in a FoV the
reading is INCONCLUSIVE (null injection leaks).
Feasibility: >= 50 stars. Primary: all passing stars; secondary: |b| >= 20 deg. Readings: the three outcomes above.

**V4-3 Reddening from a dust map.**
Data: SFD98 E(B-V) at each primary star's position (map files fetched by a script with manifest; IRSA per-star values as
fallback). Method: refit "gs" and "czcc" per star with its own synthetic relation (grid above), mean-aligned as PF8,
in four cases: map A_V ("map"), map A_V x 1.0285 ("map103"), A_V = 0 ("A0", i.e. A0al), Lindegren's formula ("L").
Regression: per-star de-attenuated g_t, i.e. g_t / r and g_t_se / r (r = the frozen G2gsplit ratio of its band), regressed
by WLS (weights (r / g_t_se)^2) on G and BP-RP; chi2/dof > 1 inflates the error. Primary sample: all stars;
secondary: |b| >= 20 deg.
Grid coverage: the fraction of transit colours outside the grid must be < 5 % over the sample AND < 5 % over its
low-latitude / high-extinction stars (|b| < 20 deg or map A_V > 0.5); else INCONCLUSIVE (grid coverage).
Readings (BP-RP coefficient z per FoV, |z| >= 3 is significant), in this order:
1. DUST DOES NOT EXPLAIN the colour dependence if |z(map)| >= 3 in either FoV.
2. INCONCLUSIVE (no colour dependence under L) if |z(L)| < 3 in both FoVs (no power).
3. NOT DUST (the zero-dust curved relation already removes it) if |z(A0)| < 3 in both FoVs and se(A0) <= 1.5 se(L) in
   both FoVs.
4. DUST EXPLAINS if |z(map)| < 3 in both FoVs AND |z(A0)| >= 3 in at least one FoV AND se(map) <= 1.5 se(L) in both FoVs
   (precision bound: a smaller |z| from inflated errors alone cannot pass).
5. otherwise INCONCLUSIVE.
SFD98 gives the dust column to infinity and overestimates A_V for stars inside the dust layer. So a primary DUST
EXPLAINS is stated only if the |b| >= 20 deg sample does not read DUST DOES NOT EXPLAIN. If it does, the reading is
INCONCLUSIVE (|b| >= 20 deg sample contradicts). A 3D-map cross-check is left to a later version: it would need a new fetch.
Separately: C2's three outcomes for calibrated g_t with map A_V (reference L).

**V4-4 Bright-star readout (same data; this split not yet computed).**
Model "gs" with g_w, g_t and cz per FoV x group, k per FoV; AL offsets per FoV x window class (frozen) and, in (b), per
FoV x window class x gate ID. Splits (group a = brighter / gated, b = fainter / ungated):
(a) window class within star, two boundaries separately: wc13 (window classes 1 vs 2, G ~ 13) and wc16 (2 vs 3, G ~ 16);
gated observations removed as frozen.
(b) gate ([12, 13) and [13, 14.5) stars, gated observations kept). Gating is set per AF CCD (code check on one
[12, 13) star: AF1 gated in about 2/3 of its transits, AF2-AF9 in 6-11 transits each, so most gated transits are
"mixed"). The split is therefore made per observation on the SAME FoV x AF CCD: gated (a) vs ungated (b) observations
of each FoV x CCD that is gated in >= 6 and ungated in >= 6 of the star's transits; other CCDs are left out. Mixed
transits are kept: each observation carries the AL offset of its own gate ID.
Cells: an offset cell with < 6 transits is dropped; a FoV enters a star's split only if both its a and b cells have >= 6
transits (otherwise that FoV's observations are left out of that star's split fit).
Controls (one per split, split-fraction matched): stars with 13.5 <= G < 16 and a single window class, ungated; each
star's transits split at the f quantile of its transit G (brighter = a), where f = the median over the stars entering
the split of their fraction of a transits (from transit counts only). The control measures how much a split by
instantaneous brightness (pulsation phase) moves g_t.
Calibration: injection of the same split model (c1_injection, T3 resampled, g_true = 1, 20 draws per star and split,
controls included) gives a ratio for EACH group of EACH split. Each group's g_t is de-attenuated by its own ratio
BEFORE differencing (per-star contrast Delta g_t = g_t(a) / r_a - g_t(b) / r_b with covariance, stacked per FoV,
src/c1_postfreeze.deatt_contrast). Then D_v = calibrated Delta g_t(split) - calibrated Delta g_t(its control) per FoV,
err_v = hypot of the two errors, and D_c = the inverse-variance mean over the available FoVs.
Readings per split (one-sided, C2's direction):
- READOUT EFFECT if D_v / err_v <= -3 in EITHER FoV, or D_c / err_c <= -3.35 (combined);
- NO READOUT EFFECT if not, both FoVs are available, and (D_v + 0.25) / err_v >= 3 in both FoVs (a drop of 0.25,
  smaller than C2's bright-end shortfall, is excluded);
- otherwise INCONCLUSIVE (underpowered, or one FoV only); INFEASIBLE if no FoV has >= 5 stars.
V4-4 overall: READOUT EFFECT if any split shows it (C2's bright-end shortfall then stated as possibly instrumental);
NO READOUT EFFECT only if all three splits show it; otherwise INCONCLUSIVE.

**Wording:** C2 may be called confirmed without the colour conversion only if V4-1 CONFIRMS, V4-3 CONFIRMS (C2 part)
and V4-4 reads NO READOUT EFFECT. Even then it stays CANDIDATE, not discovery, until a replication in another class
of pulsator (later version). The V4-1 residual fraction (1 - g) / (1 - g_colour) is always stated with the reading.
C3 (T7) is not tested here; its promotion needs new data (later version).
**Partial data:** if a fetch is incomplete at run time, the affected test is INFEASIBLE; nothing is run on a partial set.

### Version 4 amendment 2026-12-19 ~13:45 IST (after review 007 round 3, the last round; decided by Nirbhay: Claude applies every fix, Nirbhay signs off, no 4th round)
Amends "Version 4, revised after review 007 round 2" above. Still written before any V4-1 / V4-3 data is fetched and
before any V4-4 statistic is computed. Answers: reviews/007-c1-v4/response-r3.md; decision: reviews/007-c1-v4/decision.md.

**V4-1.**
- Hot-coverage check: hot-covered and other stars are each calibrated with their OWN "cens" ratio (from their own
  stars' injection draws). The quantity compared is (calibrated g_t - colour-based g_t of the same stars) per subset,
  so a different G-band mix cancels. Error = hypot of the subset errors, which is conservative. INCONCLUSIVE (phase
  censoring) if |z| >= 3 in either FoV.
- "cens" truth: Fourier order by BIC among 2-8 (>= 2.4 transits per parameter). The star's own astrometric transits
  must have a largest phase gap < 0.25, and <= 10 % of the colour-derived Teff may sit at the grid edges. Otherwise the
  star has no "cens" truth and is out of the primary sample (counted). Every primary star therefore has its own "cens"
  rows.
- The "fit" truth is clamped to the grid at the RVS epochs as well.
- The order-2 sensitivity on [12, 13) is calibrated with its own injection ("o2": as "cens", order fixed at 2,
  g_true = 1, 30 draws, [12, 13) stars only).
- Feasibility (>= 50 stars) applies to each sample separately (all; |b| >= 20 deg).
- czcc g is calibrated with the same "cens" injection and reported; it never decides.
- Epoch counts at each stage (raw, cut, unmatched, non-finite, used) are recorded.
- Not adopted: a synthetic RRab sawtooth template cross-check. The project has no validated spectroscopic RRab Teff
  template, and choosing one would be a new free choice. The "cens" truth uses each star's own photometry instead.
  Limit stated with the result: if C_G's amplitude itself were compressed, the "cens" truth would understate the peak.

**V4-3.**
- DUST EXPLAINS additionally needs, in every FoV where |z(A0)| >= 3, |slope(map)| < 0.5 |slope(A0)|, and
  se(map) <= 1.5 se(A0) in both FoVs (as well as <= 1.5 se(L)).
- NOT DUST additionally needs, in every FoV where |z(L)| >= 3, |slope(A0)| < 0.5 |slope(L)|.
- The out-of-grid fractions exclude stars with no value from both numerator and denominator.
- The SFD map lookup is clipped to the image edge.
- czcc g is reported per case, calibrated with the frozen PF czcc injection ratios; it never decides.

**V4-4.**
- NO READOUT EFFECT per split now needs both FoVs, err_v <= 0.10 in both, and (D_c + 0.12) / err_c >= 3, where D_c is
  the inverse-variance combination of the two FoVs. The 0.25 per-FoV bound is withdrawn.
- The two window-class boundaries are also combined: S = D_c(wc13) + D_c(wc16), err = hypot. READOUT EFFECT if
  S / err <= -3. Overall NO READOUT EFFECT also needs (S + 0.25) / err >= 3.
- Gate: observations outside the gated/ungated FoV x CCD cells stay in the fit as a third group "c" with its own g_w,
  g_t and cz. Group "c" is not contrasted. It keeps the astrometry, b, k and tau constrained by all of the star's data.
- Control fractions and surviving control-star counts are written by step "ctrl". A control with < 5 stars makes its
  split INFEASIBLE.
- Not adopted: a covariance term between r_a and r_b in the MC error. Leaving it out overstates the MC error of the
  difference when the two ratios are positively correlated. That makes both READOUT EFFECT and NO READOUT EFFECT harder
  to reach, which is the conservative direction.

**Freeze:** binding once Nirbhay agrees to reviews/007-c1-v4/decision.md; then marked FROZEN below with the time.

### FROZEN 2026-12-19 13:28 IST (Version 4: the round-2 revision as amended after review 007 round 3)
Nirbhay agreed to reviews/007-c1-v4/decision.md in chat at 13:28 IST. Binding text: "Version 4, revised after review 007
round 2" plus "Version 4 amendment 2026-12-19 ~13:45 IST" (the amendment's ~13:45 label was a forecast; it was
written 13:10-13:25). Code at this freeze: src/c1_v4_spec.py, src/c1_v4_readout.py, src/fetch_v4_inputs.py (commit
after this line). No V4-1 / V4-3 data fetched and no V4-4 statistic computed before this point.

## Version 5 (2026-12-22, DRAFT: binding once Nirbhay agrees and review 009 is answered; then marked FROZEN)
Written before any Cepheid epoch data were fetched. Only catalogue columns have been looked at (data/raw/v5_cep_candidates.csv,
results/c1_v5_sizing.json). Replaces the V4-5 sketch; differences and reasons are listed below. **This is the last test before the note.**

**Question:** is C2 (colour_factor_al x change in nu_eff predicts larger shifts than measured, g_t < 1) special to RR Lyrae, or does it also hold
for classical Cepheids?
**Why Cepheids in the Magellanic Clouds:** (1) other stars, other periods; (2) little dust (mean E(V-I) 0.100 LMC, 0.047 SMC; Skowron et al. 2021, ApJS 252,
23), whereas the Milky Way Cepheids that pass have median BP-RP 2.1 - 3.5; (3) the BP-RP to nu_eff conversion is safer: model spectra give a
slope 0.96 - 0.99 times Lindegren's formula for Cepheids, against 0.87 - 0.91 for RR Lyrae; (4) their parallaxes are close to zero.
**Changed from V4-5:** V4-5 excluded the Clouds and took 300 Milky Way stars at 8 <= G < 16. Changed on catalogue data only.

**Sample (fixed):** gaiadr4.vari_cepheid, DCEP, peak_to_peak_g > 0.4, in the LMC or SMC circles of src/fetch_v5_cepheid_meta.py, no other DR4 source
within 3", in no NSS table, astrometric_params = 95 with finite nu_eff_used_in_astrometry. PRIMARY: all with 14.5 <= G < 17
(LMC 429 + 225, SMC 131 + 437 = 1,222). REPORTED ONLY: 12 <= G < 14.5 (41 + 21 = 62). Download order interleaves cloud and G bin by random_index; if it
has to stop early, the stars complete so far are used and the reason is logged.
**Method:** the frozen "gs" model with C_w, gated observations cut, colour vs G, injection calibration on these stars. Conversions: "map" = synthetic relation
with A_V from the mean reddening of each Cloud, [M/H] = -0.5; "L" = Lindegren's formula. Sensitivity: A_V = 0 and
twice the value.
**Code (written before the freeze):** src/v5_common.py (sample), src/fetch_v5_epochs.py, src/c1_v5.py. All refuse to run before the FROZEN VERSION 5 line. Calibration
cells = cloud x G bin, 50 stars each, 50 draws; A_V = E(V-I) / (1 - A_I / A_V) with the CCM89 curve, V 547 nm, I 805 nm; [M/H] = -0.5 for both Clouds (nearest
grid value). A star is counted out only if its fit is impossible (the guards of amendment 2026-12-17c) or it has no data; both counts are reported.
**Statistic:** calibrated g_t over the primary sample, per field of view.
**Expected:** error 0.035 (FoV 1), 0.019 (FoV 2), scaled from RR Lyrae. RR Lyrae in the same G bins, with these weights: 0.853 / 0.713. If Cepheids behave the
same, that is ~4 sigma below 1 in FoV 1 and ~15 sigma in FoV 2. FoV 2 carries the test; FoV 1 is marginal and may fail by chance.

**Reading, fixed now** ("low" = g_t <= 1 - 3 sigma with BOTH map and L):
- REPLICATED: low in both fields.
- REPLICATED IN FoV 2 ONLY: low in FoV 2, not in FoV 1.
- NOT SEEN IN CEPHEIDS: within 2 sigma of 1 in both fields, sigma <= 0.05 in both, and FoV 2 >= 3 sigma above 0.713.
- INCONCLUSIVE: anything else, or if any control below fails.
**Controls:** (i) colours shuffled between a star's transits: |g_t| < 3 sigma in both fields; (ii) hold-out: the calibration (order-3 colour curves) applied to
data simulated with sharper order-6 curves returns 1 within 0.03 in both fields;
(iii) Cepheids loop in colour against G: with a Fourier colour curve instead of colour vs G, g_t agrees within 0.10 in FoV 2; (iv) LMC and SMC agree within
3 sigma in FoV 2; (v) crowding: stars nearer and farther than the median distance from their Cloud's centre agree within 3 sigma in FoV 2.
**Reported, no claim:** g_t per G bin and Cloud, era contrast (T7 rule), BP-RP slope, per-CCD values.

**What it can and cannot show.** REPLICATED: the shortfall is not special to RR Lyrae. It would not say where in Gaia's processing it arises, because both star
types use the same DR4 colours, positions and column. NOT SEEN: the note is about RR Lyrae and their colours, and the claim about the column is dropped.
Known weak point: unseen blends in crowded fields. Constant light from a neighbour makes colour changes look too small, which pushes g UP, so it cannot fake g < 1
by that route; it could hide it.
**Afterwards:** the note is written whatever the reading. No further test decides whether to publish.

## Version 5, revised after review 009 round 1 (2026-12-22, DRAFT: binding once review 009 is closed; then marked FROZEN)
Replaces the Version 5 draft above (kept as the record). Answers: reviews/009-c1-v5/response.md. Still no Cepheid epoch data fetched. Question, reasons for the
Clouds and "Afterwards" as above. **This is the last test before the note.**

**Sample (fixed):** as above, and not multi-mode (mode_best_classification MULTI; 8 stars). PRIMARY 14.5 <= G < 17: LMC 429 + 217, SMC 131 + 437 = 1,214.
REPORTED ONLY 12 <= G < 14.5: 41 + 21. From the catalogue (results/c1_v5_blend.json): 33 primary stars have BP + RP flux more than 5 % above their colour trend and
27 have ipd_frac_multi_peak > 5 %, so blending that Gaia can see is rare after the isolation cut.
**Early stop:** only if the archive or the laptop stays unavailable for more than 48 h, logged. No reading unless every primary cell has >= 50 fitted stars and >= 60 % of
the primary sample is fitted.
**Method:** frozen "gs" model; it already has scan-angle dependent flux terms (bE, bN) besides the flux term per field. Conversions map, L, av0 (no dust), av2 (twice
the dust); A_V and [M/H] as above. Calibration: 50 stars per cell, 100 draws.
**Error of g_t:** sqrt(max(statistical, jackknife)^2 + calibration^2). Jackknife: one of 10 equal time blocks left out, because stars of a Cloud share their scans.
Calibration error: each cell's own, with its share of the weight, at g = 1.
**RR Lyrae reference:** PF15 "map" values of the same G bins, with the Cepheids' weights, and its error.

**Controls** (in each field; matched in G bin where two groups are compared):
(i) shuffled colours: |g_t| < 3 sigma. (ii) Hold-out: the order-3 calibration applied to order-6 data with the same random numbers: |h - 1| <= 0.03 + 2 err, err <= 0.01.
(iii) Fourier colour curve against colour vs G, same stars, paired: |difference| - 2 err <= 0.07 (a quarter of the shortfall RR Lyrae show in FoV 2).
(iv) LMC minus SMC < 3 sigma. (v) Stars with more minus stars with less extra BP + RP light (split at each cell's median) < 3 sigma.
**Reading, fixed now** ("low": g_t <= 1 - 3 sigma with ALL FOUR conversions; "at 1": within 2 sigma of 1 with all four and sigma <= 0.05):
- a control fails in FoV 2 -> INCONCLUSIVE. A control that fails in FoV 1 only makes FoV 1 undecided.
- REPLICATED: low in both fields.
- LOW IN FoV 2, FoV 1 UNDECIDED: low in FoV 2; FoV 1 not low but within 3 sigma of the RR Lyrae value (or its control failed).
- LOW IN FoV 2 ONLY: low in FoV 2; FoV 1 not low and >= 3 sigma above the RR Lyrae value.
- NOT SEEN IN CEPHEIDS: at 1 in both fields, and FoV 2 >= 3 sigma above the RR Lyrae value.
- INCONCLUSIVE: anything else.
**Size, always stated with the reading, per field:** same as RR Lyrae (within 3 sigma), smaller, or larger shortfall.

**What it cannot show.** Where in Gaia's processing a shortfall arises. Whether a small shortfall comes from blends that Gaia cannot see: constant red light under a Cepheid
can lower g_t by a few per cent, blue light can raise it. (The first draft said blends can only raise g_t; that was wrong.) Colour-to-nu_eff errors below log g 1.5, which the
model grid does not cover; the grid's own spread for Cepheids is 0.96 - 0.99 of Lindegren's slope.

## Version 5, second design (2026-12-22, DRAFT: binding once review 009 is closed; then marked FROZEN)
Replaces both Version 5 drafts above (kept as the record). Why: PF16 and PF17 showed that the mismatch changes with time, so one average g_t with an honest error cannot decide. No Cepheid epoch
data fetched. **This is the last test before the note.**

**Question:** do Cepheids in the LMC and SMC show the SAME mismatch with colour_factor_al, block by block in time, as RR Lyrae?
**Sample, early stop, conversions (map, L, av0, av2):** as in the revised draft (primary 1,214 stars).
**Measurement:** PF17's joint fit on the Cepheids: per field and each of 20 time blocks a measured colour factor and the column's; D = measured - column, level free. Attenuation from 8 injections per star.
**Statistic:** s per field in D_Cepheids = s x D_RRLyrae + level, D_RRLyrae from all 1,445 RR Lyrae (PF17), least squares with both covariances, divided by the small bias found in simulations (0.97).
s = 1: same mismatch as RR Lyrae. s = 0: the column is right for Cepheids. Errors that belong to a period are shared by both samples and cancel.
**Expected error of s:** 0.08 (FoV 1), 0.07 (FoV 2) (results/c1_v5_power.json), so s = 0 and s = 1 lie ~13 sigma apart. The method on RR Lyrae themselves: 1.28 +- 0.12 / 0.85 +- 0.08 (G 14.5 - 17 on
brighter ones), so differences of ~0.2 - 0.3 from 1 can come from brightness alone.

**Reading, fixed now** (needed with ALL FOUR conversions, else INCONCLUSIVE):
- SAME MISMATCH: s >= 3 sigma above 0 and 0.5 <= s <= 1.5 in both fields.
- PARTLY: s >= 3 sigma above 0 in both fields, but outside 0.5 - 1.5 in at least one.
- COLUMN RIGHT FOR CEPHEIDS: |s| <= 2 sigma and sigma <= 0.15 in both fields.
- INCONCLUSIVE: anything else, or a control fails.
**Controls, both fields:** (i) shuffled colours give a flat curve (p > 0.001); (ii) injections return the column: rms deviation <= 1 real error bar; (iii) s from the LMC and from the SMC agree within 3 sigma;
(iv) s from stars with more and with less extra BP + RP light agree within 3 sigma.
**Reported, no claim:** chi-square of D_Cepheids - s D_RRLyrae; g_t of the frozen fit with star-scatter and time-block errors; the same per CCD row; s against RR Lyrae with 14.5 <= G < 17 only.

**What it cannot show:** where in Gaia's processing the mismatch arises. A SAME MISMATCH reading rules out causes special to RR Lyrae (their atmospheres, their colour conversion, their places on the sky); it does
not rule out causes shared by all colour-changing stars, such as the DR4 epoch colours. Blends cannot copy the RR Lyrae pattern in time except by chance.

## Version 5, third design (2026-12-22, DRAFT: binding once review 009 is closed and Nirbhay agrees; then marked FROZEN)
Replaces the three Version 5 drafts above (kept as the record). Answers review 009 round 2 (reviews/009-c1-v5/response-r2.md). No Cepheid epoch data fetched. **Last test before the note.**

**Question:** do classical Cepheids in the LMC and SMC show the SAME mismatch with colour_factor_al, time block by time block, as RR Lyrae?
**Sample:** gaiadr4.vari_cepheid, DCEP, not multi-mode, peak_to_peak_g > 0.4, in the LMC / SMC circles of src/fetch_v5_cepheid_meta.py, no other DR4 source within 3", in no NSS table, astrometric_params = 95 with
finite nu_eff_used_in_astrometry. PRIMARY 14.5 <= G < 17: LMC 429 + 217, SMC 131 + 437 = 1,214. REPORTED ONLY 12 <= G < 14.5: 62.
**Early stop:** only if archive or laptop stay unavailable for more than 48 h, logged. No reading unless every primary cell (Cloud x G bin) has >= 50 fitted stars and >= 60 % of the primary sample is fitted.
**Measurement (PF17b):** all stars of a sample at once; per field one free colour factor for each of 20 equal time blocks (2014.55 - 2020.07) and each of 7 CCD rows; each star's own terms of the frozen "gs" fit projected
out; gated observations cut. Gaia's column goes through the same fit. D = measured - column in the time blocks, level free. Attenuation by noisy colours from 8 injections per star.
**Statistic:** s per field in D_Cepheids = s x D_RRLyrae + level, exact least squares with the errors of both; D_RRLyrae from all 1,445 RR Lyrae. s = 1 same mismatch, s = 0 none of it.
**Error of s:** the largest of the least-squares error, the jackknife over the 20 time blocks and the jackknife over 20 sky patches (10 per Cloud). Expected 0.07 - 0.08.
**Conversions BP-RP to nu_eff:** map (A_V 0.24 LMC, 0.11 SMC; [M/H] -0.5), L (Lindegren), av0 (no dust), av2 (twice the dust). All four must give the same reading, else INCONCLUSIVE.

**Reading, fixed now** (both fields):
- SAME MISMATCH: s >= 3 sigma above 0 with sigma <= 0.25; s +- 2 sigma reaches into 0.7 - 1.3; and the shapes agree (p > 0.001 for D_Cepheids - s D_RRLyrae, chi-square divided by the patch-jackknife inflation squared).
- RELATED MISMATCH: s >= 3 sigma above 0 with sigma <= 0.25, but size or shape differ.
- COLUMN RIGHT FOR CEPHEIDS: |s| <= 2 sigma, sigma <= 0.15, and measured = column (p > 0.001; chi-square divided by the patch-jackknife inflation of the column's own scale, squared).
- OTHER MISMATCH: none of the above, and in both fields measured differs from the column (p <= 0.001) and from the RR Lyrae shape (p <= 0.001).
- INCONCLUSIVE: anything else, or a control fails.
0.7 - 1.3 is the spread RR Lyrae show among themselves (faint on bright: 1.33 +- 0.17 / 0.92 +- 0.11).
**Controls, both fields:** (i) shuffled colours give a flat curve (p > 0.001). (ii) Injections return the column: rms <= 0.75 and no block above 2 real error bars. (iii) LMC and SMC: s_LMC - s_SMC within 3 sigma of 0,
compared within each G bin. (iv) Stars with more and with less extra BP + RP light: same. In (iii) and (iv) each group has its own attenuation, the error of the reference cancels, and the error is the largest of the three kinds
above. Limits after review 009 round 3 (APPROVE); set before any Cepheid epoch data.
**Reported, no claim:** the row curves; s without the first, short block; s against RR Lyrae of 14.5 <= G < 17 only; the 62 bright Cepheids; g_t with its time-block error.

**What it can and cannot show.** SAME MISMATCH: the mismatch is not special to RR Lyrae (atmospheres, colour conversion, places on the sky). It does not say where in Gaia's processing it arises: the column, another calibration step
or AGIS. A drift of the BP - RP scale is an unlikely cause: over RR Lyrae it is within 1.4 % in 19 of 20 blocks (PF17b), and the fits use colours predicted from G.
**Afterwards:** the note is written whatever the reading. No further test decides whether to publish.

### FROZEN VERSION 5 2026-12-22 18:46 IST (third design; review 009 round 3 APPROVE; Nirbhay agreed 18:46 IST)
No Cepheid epoch data had been fetched. Nothing above in "Version 5, third design" changes from here on; anything done differently is logged as a deviation.
SHA-256 (first 16): src/v5_common.py dea6b7b71f989b1f, src/fetch_v5_epochs.py 5fe23348e66e8fad, src/c1_v5b.py 0708eaa12b2029b9, src/c1_v5c.py 0ad187593cb21370, src/c1_pf17.py 8f9ffd696ff5cc3c, src/c1_pf17b.py 38eae9579a92f8f4, src/c1_v5.py 4f7d6b209fe8cb21, data/raw/v5_cep_candidates.csv c78f2560601bf911, data/raw/v5_blend_meta.csv afabf4b00c39cab6, results/c1_pf17b.json 484029f5d029f99f

#### Version 5, deviation 1 (2026-12-23 11:15 IST; written before any Cepheid result was seen)
All 1,276 stars down and reduced (1,276 fitted; 1,214 primary; frozen files unchanged). The frozen summary stopped with "Singular matrix" before it printed or saved a number. Cause, found from the matrices alone: **no Cepheid has a
usable observation in the first time block** (2014.55 - 2014.83; information exactly zero in both fields and both Clouds). AGIS used nothing before about 2014.79, and the Clouds were not observed in the two weeks left. The code gave
the empty block the value 0 +- 0.
1. The first block is left out in both fields, for Cepheids, RR Lyrae reference and all controls: 19 blocks, one degree of freedom less. (The frozen plan already asked for "s without the first, short block" as a reported number.)
2. Cutoff for "direction not measured" 1e-9 -> 1e-6: the Cepheid matrices are in single precision, their exact zeros appear at up to 2e-9; the smallest real direction is at 0.1.
Nothing else changes: samples, fits, errors, limits, readings. Code: src/c1_v5c_19.py (a wrapper; src/c1_v5c.py stays as frozen). First run on the RR Lyrae stand-in: repair 2 alone must give back the old stand-in numbers.

## Version 6 (2026-12-23, DRAFT, OPTIONAL; not reviewed, not frozen): constant stars that DR4 measured with a wrong colour
**Why.** Version 5 (Cepheids) cannot tell two causes apart: (a) colour_factor_al is not the full response of a position to a wrong colour, for any star; (b) something special to stars that vary (PF18 excludes a pure brightness term).
Constant stars can. DR3 had no colour for some stars; DR4 then used the default nu_eff = 1.43 um^-1 for them in all processing (Hernandez et al. 2026, Sect. 2.3). A constant blue star measured as if it were yellow keeps the shift
-(true colour factor) x (nu_true - 1.43) in every epoch: six times the rms colour change of an RR Lyrae, and always there. About 60 - 100 bright stars weigh as much as all 1,445 RR Lyrae.
**Sample.** gaiadr4.gaia_source: nu_eff_used_in_astrometry = 1.43 exactly, 13.2 <= G < 16.5, BP - RP known in DR4 with nu(BP - RP) >= 1.53 (as blue as RR Lyrae; PRIMARY) or <= 1.33 (red; reported), astrometric_params = 95, ruwe < 1.2,
ipd_frac_multi_peak <= 1, not blended, not flagged variable, in no NSS table, no other DR4 source within 3", >= 40 matched transits. By random_index; 40 blue, 20 red (made data: 40 stars give an error of 0.07 / 0.08 on s; changed from 80 / 40 before any of these data). nu_true = Lindegren's formula - 0.010 (its offset for our
RR Lyrae, G < 16), error 0.012 per star.
**Measurement.** As PF17b: 20 time blocks and 7 CCD rows per field, all stars at once; each star keeps position, parallax, motion, one offset per field and window class (so the level is free), the CCD-to-CCD part, and its nu_true
within 0.012. D_static = measured - column.
**Statistic.** D_static = s D_RRLyrae + u column + level; u takes up a wrong size of nu_true.
**Reading, both fields:** COLUMN INCOMPLETE FOR ANY WRONG COLOUR: s >= 3 sigma above 0 and s + 2 sigma >= 0.5. ONLY VARYING STARS: |s| <= 2 sigma with sigma <= 0.15. Otherwise INCONCLUSIVE. Error of s: the larger of least squares and
the jackknife over time blocks.
**Control:** the published AGIS term A (Fig. B.3) in place of D_RRLyrae; the red stars (their colour is on the other side, so the measured factor must keep its sign).
**Cost:** one metadata query and ~40 min of download. It does not hold up the note: Version 5 stays the last test that the note waits for.
**Seen before any of these data (2026-12-23 10:24 IST).** One star of the RR Lyrae sample, 6125399589255497984 (G 17.4), was measured with nu_eff 1.753 while its BP - RP says 1.542: a constant wrong colour nine times the rms change of an
RR Lyrae. Alone it gives a mismatch of 0.80 +- 0.21 (formal error) times the RR Lyrae curve, with a free scale of the column; all other RR Lyrae give 0.74 +- 0.03 in the same fit. So the answer expected is "for any wrong colour".
Also seen: Fabricius et al. 2026, Sect. 4.2, find that the pseudocolour's relation to BP - RP differs for blue and red stars between sources measured with the default colour and the others ("calibration difficulties for the extreme
colours"). Epoch astrometry only is fetched (src/fetch_static_epochs.py); analysis src/c1_static.py, tested on made data (40 stars: true s = 0 gives -0.04 +- 0.06 / 0.08 +- 0.08, s = 1 gives 0.93 +- 0.07 / 1.05 +- 0.08).

#### Version 6, first look (2026-12-23 11:26 IST; written after the metadata, before any epoch data of these stars was fetched)
Status: EXPLORATORY. The plan above is used as it stands, but it was not reviewed by Gemini and Nirbhay has not frozen it; it is a first look for the next project and does not change the paper's tests.
Sample as found (src/fetch_static_meta.py; random sky patches instead of random_index slices, which hit the archive's 60 s limit): 172 of 3,072 patches gave 350 blue and 250 red stars; 7 of 8 have a neighbour within 3" (that is why
DR3 had no colour for them). Isolated: **44 blue** (G 14.9 - 16.5, median 16.2; nu_true 1.52 - 1.61), only 4 red. All 44 blue stars are used; no red group (too few). Reading, limits and errors as above; the control with AGIS term A stays,
the red control falls away. Fetch: src/fetch_static_epochs.py --blue 44 --red 0.

**Result of the first look (2026-12-23 11:50 IST): INCONCLUSIVE by the rule.** 44 stars, all fitted. s = 0.47 +- 0.10 (preceding) / 0.49 +- 0.34 (following), with u = 0.29 +- 0.05 / 0.27 +- 0.07 of the column on top.
What is clear: the column does not fit these constant stars either. Chi2 of "measured = column" is 104 / 116, above all 40 made-up sets in which the column is right (median 30 / 35, largest 77 / 68; src/explore_static_null.py); the rms
difference is 0.32 / 0.34 mas um against 0.15 in the made-up sets. What is not clear: the pattern in time. It is not simply the RR Lyrae pattern, and the best multiple of the column is above 1 (1.14 / 1.17, scatter 0.06 / 0.07) where
RR Lyrae give 0.75 / 0.66. AGIS's colour term A does not explain it (PF21: a = -0.63 +- 0.52 / -0.14 +- 0.63, CANNOT TELL). More stars would settle it: about 1 in 8 default-colour stars is isolated, about 30 s of download each.
