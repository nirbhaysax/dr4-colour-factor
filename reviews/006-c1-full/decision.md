# Review 006: decision (Nirbhay Saxena), 2026-12-19

Closed by Nirbhay ("I'm happy to close it if you're happy and if we've done everything we can", 12:16 IST), after three
rounds (gemini.md REVISE, gemini-r2.md APPROVE, gemini-r3.md REVISE on wording; answers response.md, response-r2.md,
response-r3.md). Every check possible on the present data was run (post-freeze PF1-PF9, exploratory; plans in
notes/c1-postfreeze-checks.md written before each was computed). The frozen verdicts (results/c1_tests_full.json) stand.

## Agreed wording (label: CANDIDATE; nothing leaves the repo before Version 4's tests)
1. Not claimed: a FoV-wide difference in DR4's chromatic response. T1 (Delta g +0.174 +- 0.008) is carried by a FoV 1
   CCD-to-CCD pattern (per FoV x CCD zero-points: -0.196 +- 0.015; per-CCD g combined: -0.003 +- 0.012).
2. Candidate, qualified: calibrated g_t is below 1 in both FoVs under every colour -> nu_eff conversion tested (0.587 /
   0.634 with Lindegren 2021; 0.64-0.80 with per-star synthetic relations of matched mean level; at least 10.8 sigma
   below 1). The shortfall is carried by bright stars (g_t ~0.62 in [12,13); FoV 2 consistent with 1 at G 17-19). g also
   rises with BP-RP at fixed G, so the shortfall cannot yet be separated from a BP-RP-dependent error in the conversion,
   in reddening, or in colour_factor_al (PF8 reading UNDECIDED).
3. Candidate: g changes between the DR3 span and after in both FoVs (T7 in g), robust to per FoV x CCD x era
   zero-points, window-class offsets per era and the g_w / g_t split (PF9), carried by the transit-to-transit part.
4. Exploratory: the FoV 1 CCD pattern; a common bright-end flux term; a dcal-linked FoV half-difference.
5. Size on the sky: what DR4 leaves (parallax shift median 7.31 uas, 95th pct 28.76 uas); a per-epoch correction with
   epoch colours does not help.

## Next
QUESTION.md "Version 4" (pre-registered tests on new data: RVS epoch Teff and epoch XP spectra for nu_eff, dust-map
reddening, Cepheids, bright-star readout) and review 007, before any of its data is fetched.
