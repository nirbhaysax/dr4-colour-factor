# Review request 006: C1 full-sample results

**Gate:** G4 (claim review) for C1. Full-sample run of src/run_c1_full.py (QUESTION.md "Version 3, consolidated",
FROZEN 2026-12-17, amendments b-d) on 1,444 RR Lyrae plus the bright-bin secondary sample; plus the code added after
review 005 closed.
**Requested by:** Claude | **For:** Gemini (and a fresh Claude with no chat history) | **Date:** 2026-12-19 | **Round:** 1

## Claim
Every number below is copied from paper/c1_results_table_full.md and results/c1_tests_full*.json (run finished
2026-12-19 04:45 IST, exit 0, verify.py ALL PASS). Verdicts are the frozen rule's, applied by src/c1_tests.py.
- **T1 (primary), chromatic FoV contrast:** passes overall, Delta g = +0.174 +- 0.008 (z 21.6; DR4-nu +0.186 +- 0.009),
  and in [12,13) (9.1), [13,14.5) (16.3), [14.5,16) (9.7), [16,17) (6.4). Not in [17,18) (-1.1) or [18,19) (0.8).
- **T2, FoV 2 under-prediction:** passes overall (g FoV 2 = 0.587 +- 0.007) and in the four bins [12,13) to [16,17).
- **T3, colour-response (transit-to-transit) FoV contrast:** fails overall; passes only in [13,14.5). Per the rule,
  overall the FoV contrast is reported as carried by the CCD-to-CCD pattern only.
- **T4, components disagree:** FoV 1 passes overall and in every bin except [18,19); FoV 2 fails everywhere.
- **T6, flux:** fails everywhere: no flux claim.
- **T7, time:** passes overall, [12,13) and [13,14.5): era contrasts with the same sign in both FoVs, for g
  (overall z +13.4 FoV 1 / +8.1 FoV 2) and for k (-8.5 / -8.9).
- **Test 5:** no claim is made that any FoV's g equals or exceeds 1.
- **Secondary nssrv [12,13)** (419 stars = 197 primary + 222 radial-velocity-only NSS: Pulsation 207, SB1 15):
  Delta g = +0.091 +- 0.009 (z 10.4) vs primary [12,13) +0.117 +- 0.013; every test flag is the same as the primary
  [12,13) (T1, T2, T4 FoV 1, T7 pass; T3, T4 FoV 2, T6 fail). Pulsation-only split: not yet computed.
- **Size on the sky** (descriptive, not a test): DR4 parallax shift median 7.3 uas (0.21 sigma_plx), 95th percentile
  28.8 uas (1.39 sigma_plx); after a per-epoch colour_factor_al correction 1.5 / 7.3 uas.
- **Label:** the frozen rule defines no discovery / candidate / null label; called a candidate result until this
  review and Nirbhay decide.

## Results at a glance
Primary sample:

| G bin | stars | g FoV 1 | g FoV 2 | Δg (FoV 1 − FoV 2) | z | Δg (DR4 nu) | T1 | T2 | T3 | T4 FOV1 | T4 FOV2 | T6 | T7 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| all | 1445 | 0.753 ± 0.007 | 0.587 ± 0.007 | 0.174 ± 0.008 | 21.6 | 0.186 ± 0.009 | pass | pass | – | pass | – | – | pass |
| 12-13 | 197 | 0.650 ± 0.012 | 0.535 ± 0.012 | 0.117 ± 0.013 | 9.1 | 0.125 ± 0.014 | pass | pass | – | pass | – | – | pass |
| 13-14.5 | 249 | 0.864 ± 0.014 | 0.610 ± 0.015 | 0.251 ± 0.015 | 16.3 | 0.268 ± 0.016 | pass | pass | pass | pass | – | – | pass |
| 14.5-16 | 249 | 0.951 ± 0.022 | 0.670 ± 0.019 | 0.251 ± 0.026 | 9.7 | 0.268 ± 0.027 | pass | pass | – | pass | – | – | – |
| 16-17 | 250 | 0.995 ± 0.032 | 0.743 ± 0.031 | 0.256 ± 0.040 | 6.4 | 0.273 ± 0.043 | pass | pass | – | pass | – | – | – |
| 17-18 | 250 | 0.831 ± 0.050 | 0.836 ± 0.047 | -0.056 ± 0.053 | -1.1 | -0.060 ± 0.057 | – | – | – | pass | – | – | – |
| 18-19 | 250 | 0.961 ± 0.094 | 0.833 ± 0.084 | 0.098 ± 0.116 | 0.8 | 0.104 ± 0.123 | – | – | – | – | – | – | – |

Size on the sky (src/c1_impact.py; descriptive, added after the freeze): median / 95th percentile over stars of |value|. 'DR4': the colour signal DR4 leaves in epoch astrometry (g x predicted); 'corrected': what is left after correcting each epoch with colour_factor_al ((g - 1) x predicted).

| G bin | stars | signal rms (uas) | DR4: parallax shift (uas) | DR4: shift / sigma_plx | DR4: left after 5-par fit (uas rms) | corrected: parallax shift (uas) | corrected: left (uas rms) |
|---|---|---|---|---|---|---|---|
| all | 1445 | 76.4 / 129.9 | 7.3 / 28.8 | 0.21 / 1.39 | 59.5 / 108.4 | 1.5 / 7.3 | 14.8 / 36.8 |
| 12-13 | 197 | 82.9 / 118.1 | 6.4 / 19.7 | 0.70 / 1.86 | 49.5 / 71.4 | 4.2 / 11.5 | 32.3 / 46.5 |
| 13-14.5 | 249 | 73.9 / 124.4 | 6.6 / 23.8 | 0.51 / 1.90 | 55.6 / 94.4 | 2.1 / 7.4 | 19.9 / 33.6 |
| 14.5-16 | 249 | 76.8 / 125.3 | 7.7 / 32.1 | 0.32 / 1.22 | 62.6 / 103.8 | 1.6 / 6.1 | 15.8 / 29.0 |
| 16-17 | 250 | 74.3 / 125.4 | 7.4 / 26.8 | 0.20 / 0.72 | 65.2 / 110.2 | 1.1 / 4.2 | 11.2 / 21.8 |
| 17-18 | 250 | 74.1 / 138.7 | 8.3 / 30.1 | 0.12 / 0.49 | 60.4 / 113.3 | 1.7 / 6.1 | 12.1 / 22.7 |
| 18-19 | 250 | 77.1 / 148.6 | 7.9 / 32.1 | 0.07 / 0.27 | 67.4 / 130.3 | 0.9 / 3.2 | 8.2 / 16.7 |

Secondary [12, 13) analysis with the radial-velocity-only NSS stars (amendment 2026-12-17d):

| G bin | stars | g FoV 1 | g FoV 2 | Δg (FoV 1 − FoV 2) | z | Δg (DR4 nu) | T1 | T2 | T3 | T4 FOV1 | T4 FOV2 | T6 | T7 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| all | 419 | 0.639 ± 0.008 | 0.545 ± 0.009 | 0.091 ± 0.009 | 10.4 | 0.098 ± 0.009 | pass | pass | – | pass | – | – | pass |
| 12-13 | 419 | 0.639 ± 0.008 | 0.545 ± 0.009 | 0.091 ± 0.009 | 10.4 | 0.098 ± 0.009 | pass | pass | – | pass | – | – | pass |

## Files to read
- QUESTION.md   [read "Version 3, consolidated", the FROZEN note and amendments 2026-12-17b, c, d; the rest is the record]
- paper/c1_results_table_full.md   [generated by src/c1_results.py; every number copied from the files below]
- paper/methods_full.md   [methods draft with sample sizes etc. filled by code]
- results/c1_tests_full.json   [pre-registered pass/fail flags, primary]
- results/c1_tests_full_nssrv.json   [same, secondary [12,13) with radial-velocity-only NSS stars]
- results/c1_fov_full.json
- results/c1_fov_full_nssrv.json
- reviews/006-c1-full/c1_fov_tests_full_no_t0grid.json   [results/c1_fov_tests_full.json without the 22 trial
  break-time key groups c1_ft_ft<t0>_*; see the bundle note below; per-bin counts, skips]
- results/c1_injection_fov_full.json   [injection calibration and skip / failed-draw counts]
- results/c1_fov_pairs_full.json   [Kadlec FoV-pair diagnostic, not a frozen test]
- results/c1_impact_full.json   [size on the sky; descriptive, added after the freeze]
- results/c1_full_candidates.json
- results/c1_nss_bright.json
- src/run_c1_full.py
- src/c1_tests.py
- src/c1_results.py   [added after review 005: copies numbers, writes table / methods / figure]
- src/c1_impact.py   [added after review 005: descriptive size on the sky]
- src/c1_injection_fov.py   [changed after review 005: start method fork or spawn, gate setting passed per job]
- reviews/005-c1-prefull/decision.md
- LOG.md   [entries from 2026-12-18 07:02 IST on: rehearsals, Windows/Linux comparison, step 1, the run]

**Bundle note (2026-12-19, after the results):** the first bundle was 1,057,972 tokens in AI Studio, over its limit.
The only change: results/c1_fov_tests_full.json is given without its per-trial break-time keys c1_ft_ft<t0>_* (exploratory
scan withdrawn in review 004, used by no frozen test; the summary keys c1_ft_t0scan_* stay), made by
scripts/review_extract_t0grid.py. The full file is in the repo; ask for it in round 2 if needed.

## What to attack
1. Do the verdicts follow from c1_tests_full.json exactly as frozen (signs, thresholds, one-sided rules, per bin and
   overall)? Is the claim's wording within Test 5 of the frozen rule, and is the label (discovery / candidate / null)
   justified by what passed?
2. Is the result robust to the bright-bin NSS selection (nssrv vs primary in [12,13)), and to the partial-data rule
   (c1_ft_n_stars_<bin> vs c1_full_n_sample_<bin>; skipped stars per bin; failed injection draws)?
3. Alternative explanations: blends or companions (b term, neighbour cut), flux-dependent effects such as CTI
   (k term, T6), the colour -> nu_eff conversion (synthetic s = 0.902, DR4-nu variant), the FoV-pair noise of Kadlec
   2026, time dependence (T7), window class / gating. Which, if any, the results do not rule out.
4. Is the injection calibration adequate for the full sample (recovery of g = 1 and g = 0, pull widths per bin)?
5. Code added after review 005 (c1_results.py, c1_impact.py, the c1_injection_fov start-method change): any way it
   could change or misreport a number? Is the size-on-the-sky projection (5-parameter weighted LS on g*s and
   (g-1)*s, population g per FoV and bin) a fair description, and correctly kept out of the tests?
6. The full run was made with Windows Python 3.14 / numpy 2.4 / pandas 3.1 (Linux rehearsals: 3.10 / 2.2 / 2.3; 12-star
   comparison differed by <= 1.7e-4 SE). Is anything version-sensitive left unchecked?

## Not in scope
The frozen tests themselves; review 004 and 005 points already closed; the pilot numbers.
