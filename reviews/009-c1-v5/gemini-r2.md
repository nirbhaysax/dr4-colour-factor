<!-- Gemini Helium in Google AI Studio, 2026-12-22 18:14-18:18 IST, sent by Claude at Nirbhay's request. Packet: compact-r2.md (sha256 6e737bd1...). The reply was cut off
again; part 2 continues it from the start of the cut finding. Copied from the page. -->
# Part 1

VERDICT: REVISE
Gemini

Findings

[BLOCKER] src/c1_pf17.py (solve): Sandwich covariance A @ (s.T @ s) @ A assumes star-to-star independence. Inside each small Magellanic Cloud, stars share nearly the same Gaia scans, epochs, scan angles, and time-block calibration residuals, so score vectors s_i are positively correlated across stars and s.T @ s underestimates Vy and s_err. That undermines both the 3σ/2σ reading gates and controls (iii)–(iv) (whose halves within a Cloud share scans).

Fix / test: Add a scan-epoch or sky-patch clustered sandwich covariance (plus a delete-one-time-block jackknife on s to check s_err non-parametrically) before freezing.

[BLOCKER] src/c1_v5b.py (summary, read): read() never checks s_map_chi2 (it is reported only). A Cepheid curve D_Cepheids with a completely different time-block shape from D_RRLyrae (e.g., chi2 = 100 for 18 dof) still reads SAME MISMATCH if its projected slope lies in [0.5, 1.5].

Fix / test: Add a pre-registered goodness-of-fit gate on D_Cepheids - s D_RRLyrae (e.g., p_chi2 threshold using the clustered covariance) to separate a true matching curve from a different shape.

[MAJOR] src/c1_v5b.py (slope): The iterative GLS omits the effective-variance / York derivative dW/ds, creating an errors-in-variables attenuation bias that depends on Vx and s, yet blindly divides both s and e by a hardcoded BIAS = 0.97 (even for s = 0 and half-sample controls). In Monte Carlo checks with mean-removed covariances, the bias varied from 0.975 (σ_x = 0.1) to 0.914 (σ_x = 0.2)—far from constant 0.97—and 50 fixed iterations run without a convergence check.

Fix / test: Minimize r(s, lev)^T W(s) r(s, lev) directly (exact York / profile-likelihood MLE) with the full Hessian error, and verify zero bias across s ∈ {0, 0.5, 1, 1.5} and Cloud-weighted (Vx, Vy).

[MAJOR] src/c1_pf17.py (curve_stats): [cut off here by AI Studio; continued in part 2]

# Part 2

[MAJOR] src/c1_pf17.py (curve_stats): solve(..., sl=c.T) drops the 14 CCD-row columns from R[s, s] instead of profiling them out. If the true mismatch depends on CCD row and row sampling shifts across the 20 time blocks, row-dependent mismatch leaks into D_t (and can bias PF17's non-proportionality and brightness dependence). Solve jointly over all 54 time + row columns with the row null constraint fixed and extract the marginal 40 × 40 time-block covariance to test whether chi_scaled and s shift.

[MAJOR] src/c1_v5b.py (summary, control (ii) injection_rms <= 1): Comparing the 8-injection residual i["m"] - i["p"] against the 1-draw real error bar sd is too loose. Given the empirical noise floor (rms ≈ 0.41–0.48), a systematic bias of 0.85 * real_sd in every block gives expected rms ≈ 0.96 <= 1.0, and a single block off by 4 * real_sd gives sqrt(16/20) = 0.89 <= 1.0. Test i["m"] - i["p"] via χ² against the injection's own covariance i["V"] (or lower the rms threshold relative to the noise floor).

[MAJOR] src/c1_v5b.py (summary, controls (iii) iii_clouds and (iv) iv_blend): iii_clouds compares LMC (65.6% 14.5–16) with SMC (76.9% 16–17) without G-bin matching, and both controls divide both halves by the same pooled attenuation r = i["g"] despite the code test showing a ~30% FoV 1 slope shift with brightness (1.328 ± 0.125 vs 0.894 ± 0.085). In addition, hypot(q1[1], q2[1]) treats the two slopes as independent even though both fit against the same RR Lyrae reference (x, Vx). Use subset-specific r, G-bin-match LMC vs SMC, and cancel the shared Vx variance in q1 - q2.

[MAJOR] Plan ("Reading, fixed now" and "What it cannot show"): With err = (0.08, 0.07), a half-sized mismatch (s = 0.55) still passes SAME MISMATCH 56.0% of the time, while a brightness-driven s = 1.328 ± 0.125 has an 8.4% chance of exceeding 1.5 and reading PARTLY (and true s = 0 passes COLUMN RIGHT 91.1% of the time). Also, while an additive BP/RP zero-point drift cancels in ΔC_G, a time-varying BP/RP colour scale error α(t) multiplies the measured colour factor by 1/α(t) and reproduces s = 1 identically in RR Lyrae and Cepheids without any error in colour_factor_al. State this α(t) degeneracy explicitly and check whether D_t tracks BP/RP calibration/decontamination boundaries or differs with dG/d(BP-RP).

[MINOR] src/c1_pf17.py (reduce_fit) and src/c1_v5b.py (summary): row = row - row_min lacks bounds clipping (unlike blk), curve_stats omits the MC error of r = i["g"] when scaling B / r and V, and slope()'s r @ W @ r has 18 dof (not 19), since both y and x already have weighted means removed and lev projects out 1. Note also that PF17's faint-vs-bright slopes (1.28 ± 0.12 / 0.85 ± 0.08) differ between FoV 1 and FoV 2 (~3σ), implying the mismatch is not purely a single time-only factor.

What I checked and how

Projection & sign algebra (reduce_fit, solve, curve_stats): Checked the Sherman-Morrison transit-error identity, Schur complement prior at COLOUR_COL, null space of S relative to cz1, cz2, L = I - 1 w^T mean removal (w^T L = 0), and -1e3 / 1e6 unit conversions.

Errors-in-variables slope() (Python): Simulated 1,000 draws (n = 20) with mean-removed covariances across (σ_x, σ_y, s_true); bias shifted from 0.975 (σ_x = 0.1) to 0.914 (σ_x = 0.2), K restored full rank when w_y != w_x, and mean(χ²) ≈ 18.2–20.1 (18 dof).

Control & reading probabilities (Python): Checked ii_injection bias tolerance (0.85 * real_sd → rms ≈ 0.96), combined false-alarm rate of (i), (iii), (iv) (1.27%), and reading probabilities at s = 0 (91.1%), 0.30 (69.7% PARTLY), 0.55 (56.0% SAME MISMATCH), and 1.328 ± 0.125 (8.4% PARTLY).

What I could not check

c1_fit.py (normalised_inverse_flux, _extras, COLOUR_COL, COLOUR_PRIOR_SIGMA, FitError guards), EDGE/row_min/ccd_row, and whether d is guaranteed transit-sorted before np.add.reduceat.

results/c1_v5_power.json, the simulation yielding BIAS = 0.97, and the source definitions of excess_resid and ipd_frac_multi_peak.

The PF16/PF17 runner scripts exporting (x, Vx) and whether a 54-column joint time+row fit was already checked.

Strongest alternative explanation

Even with colour_factor_al exact (s_true = 0), a time-varying multiplicative BP/RP colour-scale error α(t) (or time-varying chromatic LSF/PSF error coupling to G-flux variation) reproduces the same D_t pattern in both RR Lyrae and Cepheids, yielding SAME MISMATCH. Conversely, unprojected CCD-row mismatch leaking into the 20 time blocks—plus shared-scan correlations in the LMC/SMC that underestimate Vy and s_err—can distort s and the controls without a pure time-block error in colour_factor_al.

Model: Gemini (exact minor version identifier is not exposed to me in this environment).
