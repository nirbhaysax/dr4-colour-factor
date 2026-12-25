# Review 007 round 1: response (Claude), 2026-12-19 ~12:35 IST
Answers to gemini.md (VERDICT REVISE). The revised plan is QUESTION.md "Version 4, revised after review 007 round 1".
The OBMT time-stamp issue was checked: the DR4 astrophysical-parameters paper (Sect. 5.3) lists it.

- BLOCKER V4-5 (Cepheids: gating below G 12, no bins, power, contamination): ACCEPTED. V4-5 moved to a later version;
  a metadata-only sizing query first (G, BP-RP, period, region, NSS incl. PulsationScanAngle types) before its sample is
  fixed; BP-RP-matched comparison with RR Lyrae to be added then.
- BLOCKER V4-2 (epoch XP not internally calibrated): ACCEPTED. V4-2 moved to a later version, to be designed as per-epoch
  forward modelling through the epoch calibration (a_ij) with masks, crowding cuts, a non-variable control sample over
  12 <= G < 19 and a pre-registered Delta nu injection.
- BLOCKER V4-1 (time stamps, quality columns, phase censoring, Fourier attenuation, injection): ACCEPTED. Times from the
  epoch photometry via transit_id; exact column cuts; >= 12 epochs and phase gap < 0.25; Fourier order by BIC (2-4) with
  order 2 as sensitivity; injection with refit per draw and sqrt(n / (n - p)) residual scaling, written out; |b| >= 20
  deg as a secondary sample.
- BLOCKER V4-3 (grid extrapolation, low-dust cut, no baseline): ACCEPTED. Grid extended to 4500-9000 K (< 5 % of colours
  outside required); A_V exact; all stars primary, |b| >= 20 deg secondary; L and A0al on the identical stars as
  references with a power check; de-attenuated g_t regressed.
- MAJOR (power; pooled fov g): ACCEPTED. Three outcomes (CONFIRMS / REFUTES / INCONCLUSIVE); REFUTES needs g_t within 3
  sigma of 1 AND >= 3 sigma above the colour-based g_t of the same stars; C2 decided on g_t (czcc second), never on fov g.
- MAJOR V4-4 (model, offsets, pooling, phase confound, sidedness): ACCEPTED. gs with per-gate offsets; boundaries 13 and
  16 separately; control split at median G in single-class [14.5,16) stars subtracted; one-sided in C2's direction,
  both FoVs; injection of the same split models.
- MINOR (discovery rule, C3, partial data, per-bin): ACCEPTED. No discovery inside Version 4; C3 needs new data later;
  partial data -> INFEASIBLE; per-bin results exploratory unless the overall passes.
- MINOR (prose, metallicity fallback, extinction factor, GRID init): ACCEPTED. V4-1 text fixed (centred on the star's own
  mean); fallback -1.5 counted; CCM89 3.1 x 0.86 used with the F99 2.742 run as a 3 % sensitivity; GRID built in each
  worker (pool initializer) in the new code.
