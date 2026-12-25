# ROUND 3 (last). Same rules and reply format (VERDICT line first).
Third design. Judge whether it may be FROZEN before the Cepheid epoch data are fetched. BLOCKER only for what would make a reading wrong or leave a choice open after the data are seen.
Look hardest at: (1) read() and its order; (2) summary(): indices, weights, error rule, p-values; (3) joint() and slope_xy(); (4) anything the plan leaves open.

# YOUR ROUND 2 POINTS, ANSWERED
1. BLOCKER, shared scans. **Accepted.** Error of s = max(least squares, jackknife over 20 time blocks, jackknife over 20 sky patches). On the RR Lyrae stand-in: 0.126 / 0.121 / 0.165 (FoV 1), 0.084 / 0.083 / 0.106 (FoV 2).
   A jackknife of s was chosen over a clustered covariance because 20 clusters cannot fill a 40-column matrix.
2. BLOCKER, no shape test. **Accepted.** SAME MISMATCH needs p > 0.001 for the shape; new readings RELATED MISMATCH and OTHER MISMATCH.
3. MAJOR, slope. **Accepted.** slope_xy minimises chi2(s) directly, error from delta chi2 = 1, no bias factor. Simulated mean for true 0 / 0.5 / 1 / 1.5: -0.003 / 0.499 / 1.001 / 1.497 (FoV 1), -0.005 / 0.502 / 0.996 / 1.511
   (FoV 2).
4. MAJOR, CCD rows. **Accepted and tested on the RR Lyrae (PF17b, planned and committed before the run).** All 54 columns together: readings unchanged (SHAPE), chi2 of the scaled column 456 / 477 for 18 (time only: 435 / 417).
   The joint fit is now the measurement.
5. MAJOR, injection control. **Accepted.** rms <= 0.75 and no block above 1.75 (stand-in 0.48 / 0.43, largest 1.12). On the full RR Lyrae sample: rms 0.57 / 0.56, p 0.003 / 0.015, so a small real bias exists; it is
   stated in the log and is small against chi2 of 456.
6. MAJOR, controls (iii), (iv). **Accepted.** Matched in G, own attenuation, shared reference cancelled by regressing the difference of the two curves.
7. MAJOR, readings and the colour scale. **Accepted:** size window 0.7 - 1.3 with 2 sigma; outcome rates for s = 0, 0.3, 0.5, 0.7, 1 and another pattern below. **Colour scale alpha(t), disputed with a test:**
   the fits do not use the epoch BP - RP of a transit but C_G, one quadratic colour-G relation per star evaluated at that transit's G, so a scale drift in BP - RP does not enter transit by transit. Measured anyway from 1,445
   stars, epoch colour against C_G per block: within 1.4 % of 1 in 19 of 20 blocks (first, short block 0.914 +- 0.033). The mismatch is of order 30 - 50 % of the changes of the column.
8. MINOR. Rows are 1 - 7 in all data (checked); 18 degrees of freedom used; d is sorted by transit in c1_fit.prepare. The error of the attenuation is ~1 % and common to all blocks; not added.

# PLAN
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
- SAME MISMATCH: s >= 3 sigma above 0; s +- 2 sigma reaches into 0.7 - 1.3; and the shapes agree (p > 0.001 for D_Cepheids - s D_RRLyrae, chi-square divided by the patch-jackknife inflation squared).
- RELATED MISMATCH: s >= 3 sigma above 0, but size or shape differ.
- COLUMN RIGHT FOR CEPHEIDS: |s| <= 2 sigma, sigma <= 0.15, and measured = column (p > 0.001).
- OTHER MISMATCH: none of the above, and in both fields measured differs from the column (p <= 0.001) and from the RR Lyrae shape (p <= 0.001).
- INCONCLUSIVE: anything else, or a control fails.
0.7 - 1.3 is the spread RR Lyrae show among themselves (faint on bright: 1.33 +- 0.17 / 0.92 +- 0.11).
**Controls, both fields:** (i) shuffled colours give a flat curve (p > 0.001). (ii) Injections return the column: rms <= 0.75 and no block above 1.75 real error bars. (iii) LMC and SMC: s_LMC - s_SMC within 3 sigma of 0,
compared within each G bin. (iv) Stars with more and with less extra BP + RP light: same. In (iii) and (iv) each group has its own attenuation and the error of the reference cancels.
**Reported, no claim:** the row curves; s against RR Lyrae of 14.5 <= G < 17 only; the 62 bright Cepheids; g_t with its time-block error.

**What it can and cannot show.** SAME MISMATCH: the mismatch is not special to RR Lyrae (atmospheres, colour conversion, places on the sky). It does not say where in Gaia's processing it arises: the column, another calibration step
or AGIS. A drift of the BP - RP scale is an unlikely cause: over RR Lyrae it is within 1.4 % in 19 of 20 blocks (PF17b), and the fits use colours predicted from G.
**Afterwards:** the note is written whatever the reading. No further test decides whether to publish.

# OUTCOME RATES (400 simulated data sets each; s = true size)
{"s=0.0": {"COLUMN RIGHT FOR CEPHEIDS": 0.94, "INCONCLUSIVE": 0.06}, "s=0.0_median_err": 0.059, "s=0.3": {"RELATED MISMATCH": 0.897, "INCONCLUSIVE": 0.102}, "s=0.3_median_err": 0.06, "s=0.5": {"RELATED MISMATCH": 0.965, "SAME MISMATCH": 0.035}, "s=0.5_median_err": 0.063, "s=0.7": {"SAME MISMATCH": 0.95, "RELATED MISMATCH": 0.05}, "s=0.7_median_err": 0.066, "s=1.0": {"SAME MISMATCH": 0.995, "RELATED MISMATCH": 0.005}, "s=1.0_median_err": 0.072, "other pattern": {"OTHER MISMATCH": 1.0}, "other pattern_median_err": 0.536}

# CODE TEST: RR Lyrae 14.5 <= G < 17 as "Cepheids", the other RR Lyrae as reference
{"s_err_gls1": 0.126, "s_err_time_jack1": 0.121, "s_err_patch_jack1": 0.165, "s_map1": 1.325, "e_map1": 0.165, "p_shape_map1": 0.966, "p_right_map1": 0.0, "shuffle_p1": 0.051, "injection_rms1": 0.475, "injection_max1": 1.121, "iii_clouds1": 0.226, "iii_clouds1_err": 0.288, "iv_blend1": -0.107, "iv_blend1_err": 0.238, "s_err_gls2": 0.084, "s_err_time_jack2": 0.083, "s_err_patch_jack2": 0.106, "s_map2": 0.924, "e_map2": 0.106, "p_shape_map2": 0.783, "p_right_map2": 0.0, "shuffle_p2": 0.101, "injection_rms2": 0.433, "injection_max2": 0.803, "iii_clouds2": 0.168, "iii_clouds2_err": 0.169, "iv_blend2": -0.222, "iv_blend2_err": 0.143, "reading (all four conversions)": "SAME MISMATCH"}

# CODE src/c1_pf17b.py
def joint(F, b, p, r, which):
    """Measured (b / r) and column curves of block set `which`, all 54 columns fitted together -> dict as c1_pf17.curve_stats, in cf units."""
    H = F.sum(0)
    A = np.linalg.pinv(H, rcond=1e-9, hermitian=True)
    B = b / r
    cm, cp = A @ B.sum(0), A @ p.sum(0)
    s = B - F @ cm
    own = BLOCK[which]
    V = (A @ (s.T @ s) @ A)[own, own]
    n = own.stop - own.start
    w = np.diag(H)[own] / np.diag(H)[own].sum()
    L = np.eye(n) - np.outer(np.ones(n), w)
    m, q, V = L @ cm[own], L @ cp[own], L @ V @ L.T
    W = np.linalg.pinv(V, rcond=1e-8, hermitian=True)
    g = float(q @ W @ m / (q @ W @ q))
    x = lambda h: float((m - h * q) @ W @ (m - h * q))
    return {"m": m, "p": q, "V": V, "sd": np.sqrt(np.diag(V)), "g": g, "g_err": float((q @ W @ q) ** -0.5), "chi_right": x(1.0), "chi_scaled": x(g), "chi_flat": x(0.0), "dof": n - 1,
            "p_right": float(chi2.sf(x(1.0), n - 1)), "p_scaled": float(chi2.sf(x(g), n - 2)), "p_flat": float(chi2.sf(x(0.0), n - 1)), "z": (m - g * q) / np.sqrt(np.diag(V))}


def slope_xy(y, Vy, x, Vx):
    """y = s x + level with errors in both: minimum of chi2(s) = min_level r' (Vy + s^2 Vx)^-1 r (exact, no iteration) -> s, error (delta chi2 = 1), chi2."""
    n = len(x)
    K = 1e3 * (np.trace(Vy) + np.trace(Vx)) / n * np.ones((n, n))

    def f(s):
        r = y - s * x
        return float(r @ np.linalg.solve(Vy + s * s * Vx + K, r))
    grid = np.linspace(-3, 4, 71)
    j = int(np.argmin([f(s) for s in grid]))
    s = float(minimize_scalar(f, bounds=(grid[max(j - 1, 0)], grid[min(j + 1, 70)]), method="bounded", options={"xatol": 1e-6}).x)
    m = f(s)
    e = []
    for d in (1, -1):
        h = 0.02
        while f(s + d * h) < m + 1 and h < 20:
            h *= 1.5
        e.append(abs(brentq(lambda q: f(q) - m - 1, s, s + d * h) - s) if f(s + d * h) > m + 1 else np.inf)
    return s, float(np.mean(e)), m

# CODE src/c1_v5c.py (F, b, p per star; second index 0-3 conversions map, L, av0, av2; 4 shuffled; 5+ injections)
def curve(F, b, p, ix, k, v, r):
    q = joint(F[ix, k], b[ix, k], p[ix, k], r, ("time", v))
    return (q["m"] - q["p"]) / -1e3, q["V"] / 1e6, q


def atten(F, b, p, ix, v):
    """Attenuation of the stars ix from their own injections."""
    f = lambda a: a[ix][:, 5:].reshape(-1, *a.shape[2:])
    r = joint(f(F), f(b), f(p), 1.0, ("time", v))["g"]
    return r, joint(f(F), f(b), f(p), r, ("time", v))


def jack(x):
    x = np.asarray(x, float)
    return float(np.sqrt((len(x) - 1) / len(x) * ((x - x.mean()) ** 2).sum()))


def jack_time(y, Vy, x, Vx):
    """s with each time block left out."""
    o = []
    for j in range(len(x)):
        k = np.arange(len(x)) != j
        o.append(slope_xy(y[k], Vy[np.ix_(k, k)], x[k], Vx[np.ix_(k, k)])[0])
    return jack(o)


def read(q):
    """q[v] = dict(s, e, p_shape, p_right). The rule of QUESTION.md, third design, for one conversion."""
    V = (1, 2)
    if all(q[v]["s"] >= 3 * q[v]["e"] for v in V):
        size = all(q[v]["s"] + 2 * q[v]["e"] >= 0.7 and q[v]["s"] - 2 * q[v]["e"] <= 1.3 for v in V)
        return "SAME MISMATCH" if size and all(q[v]["p_shape"] > 0.001 for v in V) else "RELATED MISMATCH"
    if all(abs(q[v]["s"]) <= 2 * q[v]["e"] and q[v]["e"] <= 0.15 and q[v]["p_right"] > 0.001 for v in V):
        return "COLUMN RIGHT FOR CEPHEIDS"
    if all(q[v]["p_right"] <= 0.001 and q[v]["p_shape"] <= 0.001 for v in V):
        return "OTHER MISMATCH"
    return "INCONCLUSIVE"


def summary(s, ref):
    z = np.load(v5b.npz())
    S = s.set_index("source_id").reindex(z["sid"])
    prim = (S.primary == 1).to_numpy()
    F, b, p = (z[k].astype(float) for k in "Fbp")
    m = np.where(prim)[0]
    n_cell = S[prim].groupby("band").size().reindex(sorted(s[s.primary == 1].band.unique())).fillna(0)
    o = {"n_planned": int(s.primary.sum()), "n_primary": len(m), "n_min_cell": int(n_cell.min())}
    enough = n_cell.min() >= v5a.MIN_CELL and len(m) >= v5a.MIN_FRAC * s.primary.sum()
    reg, gb = S.region.to_numpy(), S.gbin.to_numpy()
    patch = np.full(len(S), -1)
    for j, R in enumerate(sorted(set(reg[m]))):
        k = m[reg[m] == R]
        a = pd.qcut(S.ra.to_numpy()[k], N_PATCH[0], labels=False)
        for i in range(N_PATCH[0]):
            kk = k[a == i]
            patch[kk] = 100 * j + 10 * i + pd.qcut(S.dec.to_numpy()[kk], N_PATCH[1], labels=False)
    ex = S.excess_resid.to_numpy()
    hi = ex > S.band.map(S[prim].groupby("band").excess_resid.median()).to_numpy()
    ctl, Q = {}, {k: {} for k in CONV}
    for v in (1, 2):
        r, i = atten(F, b, p, m, v)
        x, Vx = ref(v)
        o[f"ratio{v}"] = r
        for k, name in enumerate(CONV):
            y, Vy, q = curve(F, b, p, m, k, v, r)
            sl, e0, x2 = slope_xy(y, Vy, x, Vx)
            if k == 0:                                     # extra error of stars that share scans; relative size taken over for the other conversions
                jt = jack_time(y, Vy, x, Vx)
                jp = jack([slope_xy(*curve(F, b, p, m[patch[m] != g], 0, v, r)[:2], x, Vx)[0] for g in sorted(set(patch[m]))])
                infl, infl_p = max(1.0, jt / e0, jp / e0), max(1.0, jp / e0)
                sd = q["sd"]
                o.update({f"s_err_gls{v}": e0, f"s_err_time_jack{v}": jt, f"s_err_patch_jack{v}": jp, f"D{v}": y.tolist(), f"D{v}_sd": np.sqrt(np.diag(Vy)).tolist(),
                          f"measured{v}": (q["m"] / -1e3).tolist(), f"column{v}": (q["p"] / -1e3).tolist(), f"g_scaled{v}": q["g"], f"g_scaled{v}_err": q["g_err"],
                          f"chi_right{v}": q["chi_right"], f"chi_scaled{v}": q["chi_scaled"], f"chi_flat{v}": q["chi_flat"]})
            Q[name][v] = {"s": sl, "e": e0 * infl, "p_shape": float(chi2.sf(x2 / infl_p ** 2, c.NT - 2)), "p_right": float(chi2.sf(q["chi_right"] / infl_p ** 2, c.NT - 1))}
            o.update({f"{a}_{name}{v}": u for a, u in Q[name][v].items()})
            o[f"chi2_{name}{v}"] = x2
        sh = joint(F[m, 4], b[m, 4], p[m, 0], 1.0, ("time", v))
        o[f"shuffle_p{v}"] = sh["p_flat"]
        w = np.abs(i["m"] - i["p"]) / sd
        o[f"injection_rms{v}"], o[f"injection_max{v}"] = float(np.sqrt((w ** 2).mean())), float(w.max())
        ctl[f"i_shuffle{v}"], ctl[f"ii_injection{v}"] = sh["p_flat"] > 0.001, o[f"injection_rms{v}"] <= 0.75 and w.max() <= 1.75
        # (iii), (iv): slope of the DIFFERENCE of two groups' curves on the RR Lyrae curve = s_a - s_b, so the reference's error cancels; own attenuation
        # per group; Clouds compared within each G bin
        for name, G, bins in (("iii_clouds", reg == "LMC", sorted(set(gb[m]))), ("iv_blend", hi, [None])):
            d, w = [], []
            for B in bins:
                h = prim & ((gb == B) if B is not None else True)
                (ya, Va), (yb, Vb) = (curve(F, b, p, np.where(h & t)[0], 0, v, atten(F, b, p, np.where(h & t)[0], v)[0])[:2] for t in (G, ~G))
                q = slope_xy(ya - yb, Va + Vb, x, 0 * Vx)
                e = max(q[1], jack_time(ya - yb, Va + Vb, x, 0 * Vx))
                d.append(q[0]); w.append(e ** -2)
            d, w = np.array(d), np.array(w)
            o[f"{name}{v}"], o[f"{name}{v}_err"] = float((w * d).sum() / w.sum()), float(w.sum() ** -0.5)
            ctl[f"{name}{v}"] = abs(o[f"{name}{v}"]) < 3 * o[f"{name}{v}_err"]
    R = {k: read(Q[k]) for k in CONV}
    o.update({f"control_{k}": int(u) for k, u in ctl.items()}, **{f"reading_{k}": u for k, u in R.items()})
    o["reading"] = ("NO READING (too few stars)" if not enough else "INCONCLUSIVE (control failed)" if not all(ctl.values()) else
                    R["map"] if len(set(R.values())) == 1 else "INCONCLUSIVE (depends on the colour conversion)")
    o = {f"c1_v5c_{k}": u for k, u in o.items()}
    (ROOT / f"results/c1_v5c{v5b.SUF['s']}.json").write_text(json.dumps(o, indent=1))
    return o