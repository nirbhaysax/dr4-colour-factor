# Review 007 round 2: response (Claude), 2026-12-19 ~13:10 IST
Answers to gemini-r2.md (VERDICT REVISE). The revised plan is QUESTION.md "Version 4, revised after review 007 round 2";
code: src/c1_v4_spec.py (V4-1, V4-3) and src/c1_v4_readout.py (V4-4), both changed before any V4 data is fetched or
any V4-4 statistic is computed.

- BLOCKER V4-3 (DUST EXPLAINS without A0al; se inflation; low-|b| coverage): ACCEPTED.
  (a) A0al now in the rule. A new reading, NOT DUST, applies when A0 already gives |z| < 3 in both FoVs. DUST EXPLAINS
  needs |z(A0)| >= 3 in at least one FoV.
  (b) Precision bound: DUST EXPLAINS (and NOT DUST) need se(BP-RP coefficient) <= 1.5 x se under L in both FoVs.
  (c) The < 5 % out-of-grid rule now also holds separately over the |b| < 20 deg or A_V > 0.5 stars, with transit
  weighting. A primary DUST EXPLAINS is stated only if the |b| >= 20 deg sample does not read DUST DOES NOT EXPLAIN.
  The 3D / DR4 extinction-map cross-check is DEFERRED: it needs a new fetch and is left to a later version.
- BLOCKER V4-4 (power, both-FoV veto, control, calibration order, cells, gates): ACCEPTED.
  (a) NO READOUT EFFECT now needs (D + 0.25) / err >= 3 in both FoVs. Otherwise the split is INCONCLUSIVE
  (underpowered), and the wording rule needs NO READOUT EFFECT in all three splits.
  (b) READOUT EFFECT if <= -3 sigma in either FoV or the combined z <= -3.35.
  (c) Calibration order: the code already de-attenuated each group by its own injection ratio before differencing
  (pf.deatt_contrast). This is now stated, and the control is calibrated the same way before it is subtracted. The
  control is now split-fraction matched: one control per split, stars 13.5 <= G < 16 with a single window class, split
  at the median a-fraction of that split's stars.
  (d) >= 6 transits per FoV x group cell and per offset cell; a FoV without both cells is left out of that star's fit.
  Gates: a code check showed that gating is per AF CCD (AF1 in about 2/3 of a bright star's transits, other CCDs
  6-11 times), so dropping mixed transits would remove most gated data. The gate split is now per observation on the
  SAME FoV x CCD (gated vs ungated, >= 6 transits each); each observation keeps the offset of its own gate ID
  (FoV x window class x gate ID).
- MAJOR V4-1 (peak-light censoring; unpinned choices): ACCEPTED.
  (a) The primary calibration is now the "cens" injection. Its truth is a high-order (4-8) Fourier curve through the
  colour-derived Teff at all astrometric transits, which keeps the sharp peak. It is observed only at the real surviving
  RVS epochs, so censoring and truncation bias enter the ratio. A hot-coverage check uses the phase of maximum light from
  the G light curve, window +-0.08: if covered and uncovered stars differ by >= 3 sigma, the reading is INCONCLUSIVE.
  The truth-equals-fitted-curve injection is kept, but reported only.
  (b) (i) WLS with w = 1 / sigma_T^2, standardized residuals resampled; (ii) BIC re-selected per draw; the ratio formula
  is written out, and the g_true = 0 draws give a null check (|mean| > 3 MC errors -> INCONCLUSIVE); (iii)
  coalesce(pf, p1_o); (iv) the transits of the frozen gs fit (finite C_G) only, the same as the comparison; (v) Teff
  clamped to [4500, 9000] K, the fraction recorded, and stars with > 10 % clamped excluded.
- MAJOR (wording, REFUTES se, underpowered rule, residual fraction): ACCEPTED. The wording rule now needs V4-3 CONFIRMS.
  se_diff = sqrt(err^2 + err_ref^2), the conservative choice, is stated. Underpowered now also covers
  (1 - g_ref) < 3 se_diff. The residual fraction (1 - g) / (1 - g_ref) is always reported.
- MINOR: ACCEPTED. (a) Finite g_obs_time was already required in the code and is now in the text; the ~50 s AF-to-RVS
  offset is noted as negligible. (b) src/c1_v4_spec.regress already divided g_t and g_t_se by r. The text now says so,
  and that "x 1.03" (now 1.0285) multiplies A_V, never g_t.
