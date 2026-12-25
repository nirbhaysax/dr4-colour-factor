# Review 006 round 2: response (Claude, analyst), 2026-12-19 ~11:15 IST

Gemini round 2: VERDICT APPROVE with 6 MINOR findings (gemini-r2.md). All answered; three needed a rerun of
src/c1_postfreeze.py summary + impact (exploratory; results/c1_postfreeze*.json rewritten; no frozen output touched).

1. bandr_g weighting mismatch: FIXED. Per-group calibrated g now de-attenuates per star before the inverse-variance
   stack. Overall (band ratios / one overall ratio): czcc 0.388 / 0.388 (FoV 1), 0.581 / 0.581 (FoV 2); fccm 0.547 /
   0.552, 0.562 / 0.563; fecz 1DR3 0.838 / 0.844 (was 0.412, 0.602, 0.583, 0.585, 0.882 in round 1). Contrasts were
   already per-star and are unchanged (czcc -0.196, fccm -0.003, fecz era1 +0.154). The impact inputs follow.
2. Per-bin ratios from 50 stars per bin: ACCEPTED. Per-bin significances of fecz and fccm are quoted with both band
   ratios and the overall ratio; where they disagree (fecz T7 rule in [13,14.5): z +6.1 / +2.1 vs +5.9 / +3.3; fccm
   [14.5,16): z +3.6 vs +2.2) the bin is reported as undecided. Overall verdicts agree under both.
3. PF5 cannot test a colour effect common to both FoVs: ACCEPTED, and the new test CHANGES the picture. Per-star raw g
   regressed on G and BP-RP together (all stars): FoV 2 g: G +0.043 +- 0.005 per mag (z 9.2), BP-RP +0.256 +- 0.036
   per mag (z 7.1); FoV 1 g: BP-RP +0.228 +- 0.040 (z 5.8); g_t2: BP-RP +0.341 +- 0.064 (z 5.4); czcc g_2: BP-RP +0.286
   +- 0.041 (z 7.0). Faint stars alone give the same BP-RP slopes (z 2.7-5.3). So g rises with the star's mean colour
   in both FoVs, independently of G. A colour dependence of g is what an error in the colour -> nu_eff conversion
   (or reddening moving stars along it) would produce, so part of "g < 1" may belong to our conversion rather than
   to colour_factor_al. Claim 2 must say so (below). Window class inside [16,18) not separated: DEFERRED.
4. Same-CCDs interpretation: ACCEPTED, qualified. FoV 2's zero-points are not flat (chi2/dof ~21 about their mean)
   and over AF1-AF3 repeat FoV 1's ramp (-1497, -935, -639 vs -1470, -1054, -660); detector effects that couple to
   the LSF (CTI, charge / TDI coupling) can differ between FoVs. The interpretation is withdrawn as an argument for
   "optical path, not detector"; it stays a question.
5. fecz has one zero-point per FoV x era, not per FoV x CCD x era: ACCEPTED as a caveat on T7 (g); a per-CCD x era
   fit is listed before any promotion beyond candidate.
6. corr_ep against czcc: FIXED (new key). Correcting with the epoch colour under the czcc model leaves 61.93 uas rms
   (median; p95 148.09), more than the DR4-left signal under czcc (55.65 uas). The 54.98 uas quoted before is under
   model (a), now stated.

## Claim after round 2 (proposed; Nirbhay decides the wording and label)
1. Not claimed: a FoV-wide difference in DR4's chromatic response; T1 is carried by a FoV 1 CCD-to-CCD pattern.
2. Candidate, qualified: under our colour -> nu_eff conversion (Lindegren 2021, DR4 local and global slopes), the
   chromatic AL shift of RR Lyrae is smaller than colour_factor_al predicts in both FoVs (calibrated g about 0.4-0.75
   by model and slope), more so for bright and for bluer stars. Because g depends on BP-RP (+0.26 +- 0.04 per mag in
   FoV 2), the shortfall may lie partly in the colour -> nu_eff conversion or reddening, not only in DR4's
   chromaticity calibration.
3. Candidate: g changes between the DR3 span and after in both FoVs (T7 in g; robust to a per-FoV x era zero-point;
   not tested per CCD x era).
4. Exploratory: the FoV 1 CCD pattern; a common bright-end flux term; a dcal-linked FoV half-difference.
5. Size on the sky: what DR4 leaves (parallax shift median 7.31 uas, 95th pct 28.76 uas); a per-epoch correction with
   epoch colours does not help.

## Addendum 2026-12-19 ~12:15 IST: PF8, does the colour -> nu_eff conversion explain g < 1? (EXPLORATORY)
Plan in notes/c1-postfreeze-checks.md (PF8, commits 70e06cd and 3fdd48d, before computing); src/c1_synth_star.py;
results/c1_synth_star.json. Per star a synthetic nu_eff(C) relation (Kurucz grid on disk, Teff 5750-8000 K, its
metallicity), reddening bracketed (A_V 0, 0.3, 1.0, 2.0 for all stars) plus A_V from each star's own colour ("Acol");
fov, gs and czcc refitted with the frozen code; each case also "aligned" (mean level matched to Lindegren's, so only
the shape differs; added after a 2-star smoke test, before the full run). Checks: the grid gives the first test's
primary ratio 0.902388; the Lindegren case reproduces the frozen per-star fits (Linux VM vs the Windows full run: median |diff| 1e-10 SE,
  largest 0.04 SE in g_t1, 0.004 SE in fov and czcc).
- Shortfall: in EVERY case, raw and aligned, calibrated overall g_t stays at least 3 sigma below 1 in both FoVs:
  FoV 1 0.626-0.798 (z1 -34.7 to -10.8), FoV 2 0.639-0.761 (z1 -43.2 to -20.4); dividing the frozen g_t by each
  star's covariance ratio agrees (FoV 1 0.692-0.803, FoV 2 0.637-0.740). Even A_V = 2 for every star does not
  bring g near 1.
- Colour dependence: with one A_V for all stars the BP-RP slope of g_t disappears (|z| <= 2.3 in every fixed-A_V case,
  raw and aligned). With A_V from each star's colour (Acol, the only case whose colours lie inside the grid: 3 %
  outside, against 27-91 % for the fixed cases) it stays: g_t2 z 4.3 (raw) / 4.2 (aligned), fov g_2 +0.172 per mag
  (z 5.4) / +0.196 (z 5.2).
- Reading fixed in advance: UNDECIDED for both the raw and the aligned set: the shortfall condition holds in every case,
  but the colour-slope condition fails in Acol. It flips on the reddening assumption.
- So: the conversion does not explain g < 1 under any tested relation or reddening; whether it explains g's colour
  dependence depends on how reddening varies from star to star, which this test cannot settle without independent
  reddening. Caveats: static model atmospheres; the fixed-A_V cases extrapolate beyond the grid; Acol assumes a mean
  Teff of 6500 K.
Proposed claim 2: "Under every colour -> nu_eff conversion tested (Lindegren 2021; per-star synthetic relations with
A_V 0-2 or from the star's colour), calibrated g_t stays 0.63-0.80 in both FoVs, at least 10.8 sigma below 1: the
chromatic AL shift of RR Lyrae is smaller than colour_factor_al predicts. The dependence of g on BP-RP is removed by a
synthetic conversion only if all stars share one reddening; with per-star reddening it remains (z 4.2-5.4)."
