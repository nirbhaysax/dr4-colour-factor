# ROUND 2. Same rules and reply format as before (VERDICT line first). ## What changed since round 1
Your finding 3 (shared scans) led to two checks on the RR Lyrae themselves, planned and committed before they were run. (a) A delete-one-time-block jackknife gives g_t errors of 0.103 / 0.103, not
0.018 / 0.011: one average g_t cannot decide anything. (b) PF17 measures the colour factor directly: one free number per field and per each of 20 time blocks, shared by all 1,445 stars, each star's own
terms projected out, Gaia's column put through the same fit. The measured curve follows the column's shape (flat curve chi2 1430 / 1124 for 19 dof), but it is neither equal to it (554 / 625 for 19) nor any
multiple of it (435 / 417 for 18). Random halves of the stars agree; stars with 14.5 <= G < 17 show the mismatch of the brighter ones (slope 1.28 +- 0.12 / 0.85 +- 0.08).
So the Cepheid test was redesigned: does the same mismatch, block by block, appear in Cepheids? Shared period errors then cancel. The g_t test of round 1 is dropped as a decision.
Round 1 answers: blends: claim corrected; flux excess (BP + RP) / G is > 5 % above the colour trend for 33 of 1,214 stars and ipd_frac_multi_peak > 5 % for 27; the frozen fit has free sin / cos flux terms per star.
Dust and conversion: four conversions must agree. Multi-mode stars removed. Early stop fixed (outage > 48 h; >= 50 stars per cell and >= 60 % of the sample).

## What to attack
1. Is s (D_Cepheids = s x D_RRLyrae + level) a fair statistic? Can SAME MISMATCH appear if the column is right for Cepheids? Can a real difference be hidden?
2. Thresholds: 0.5 - 1.5, 3 sigma, 2 sigma with sigma <= 0.15, the control limits. False alarms?
3. Is the projection right (reduce_fit)? Is the sandwich covariance right when stars of a Cloud share scans? Are the level and the two null directions handled correctly?
4. Shared causes that would give SAME MISMATCH without an error in colour_factor_al: DR4 epoch BP / RP colours that drift with time, the G flux term, AGIS absorbing part of the signal. Which can be tested?
5. PF17 itself: does "the column is off by different amounts at different times" follow? What else could make it?
BLOCKER only for what must be fixed before the freeze.

# PLAN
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

# CODE TEST with RR Lyrae 14.5 <= G < 17 as "Cepheids", the others as reference
{"s_map1": 1.328, "s_map1_err": 0.125, "s_map1_chi2": 15.589, "ratio1": 0.917, "shuffle_p1": 0.061, "injection_rms1": 0.48, "iii_clouds1_z": 0.708, "iv_blend1_z": -0.17, "s_map2": 0.894, "s_map2_err": 0.085, "s_map2_chi2": 23.556, "ratio2": 0.958, "shuffle_p2": 0.11, "injection_rms2": 0.406, "iii_clouds2_z": 1.921, "iv_blend2_z": -1.757, "reading_map": "SAME MISMATCH", "reading_L": "SAME MISMATCH", "reading_av0": "SAME MISMATCH", "reading_av2": "SAME MISMATCH", "reading": "SAME MISMATCH"}

# CODE src/c1_pf17.py (NT = 20 blocks, NR = 7 rows, NS = 54 columns)
def reduce_fit(f):
    """f: result of gsplit_fit -> F, b, p (all in the units of cf = -1e3 colour_factor_al) and the star's own g_t from the same projection."""
    q = f["_null"]
    d, var, tau2, st = q["d"], q["var"], q["tau2"], q["starts"]
    xv = pd.Series(c1_fit.normalised_inverse_flux(q["flux"].loc[np.unique(q["g"])]), index=np.unique(q["g"])).reindex(q["g"]).to_numpy()
    cols, _ = c1_fit._extras(q["terms"], xv, d["C_G"].to_numpy(), d, q["nu_used"], q["win_cols"], q["g_groups"], q["g_vals"], q["k_split"])
    N = np.column_stack([q["A0"]] + cols + [d[c].to_numpy(float) for c in ("gw1", "gw2", "cz1", "cz2")])
    dnu = (d["cz1"] + d["cz2"]).to_numpy(float)
    fov = d["fov"].to_numpy()
    blk = np.clip(np.digitize(d["t_yr"], np.linspace(*EDGE, NT + 1)) - 1, 0, NT - 1)
    row = ccd_row(d["transit_id"])
    row = row - row_min
    S = np.zeros((len(d), NS))
    i = np.arange(len(d))
    S[i, (fov - 1) * NT + blk] = dnu
    S[i, 2 * NT + (fov - 1) * NR + row] = dnu
    G = d[["gt1", "gt2"]].to_numpy(float)
    X = np.column_stack([N, S, G, q["y"]])
    w = 1 / var
    a = np.add.reduceat(X * w[:, None], st)
    k = tau2 / (1 + tau2 * np.add.reduceat(w, st))
    Q = (X * w[:, None]).T @ X - (a * k[:, None]).T @ a
    n = N.shape[1]
    Q[COLOUR_COL, COLOUR_COL] += 1 / COLOUR_PRIOR_SIGMA ** 2
    R = Q[n:, n:] - Q[n:, :n] @ np.linalg.solve(Q[:n, :n], Q[:n, n:])
    s, g, y = slice(0, NS), slice(NS, NS + 2), NS + 2
    return R[s, s], R[s, y], R[s, g].sum(axis=1), np.linalg.solve(R[g, g], R[g, y])


def solve(F, B, P, sl, g):
    """Curve b - g p for the columns sl (rest left out) -> (values, sandwich covariance), level fixed to weighted mean 0."""
    Fs = F[:, sl, sl] if isinstance(sl, slice) else F[np.ix_(range(len(F)), sl, sl)]
    A = np.linalg.pinv(Fs.sum(0), rcond=1e-10, hermitian=True)
    u = (B - g * P)[:, sl]
    c = A @ u.sum(0)
    s = u - Fs @ c
    return c, A @ (s.T @ s) @ A


def curve_stats(F, B, P, both, v, r):
    """Measured (divided by the attenuation r) against column for field v; both = columns of the two fields fitted together."""
    n = (both[1].stop - both[1].start)
    ix, own = slice(both[1].start, both[2].stop), slice((v - 1) * n, v * n)
    w = np.diag(F[:, ix, ix].sum(0))[own]
    w = w / w.sum()
    L = np.eye(n) - np.outer(np.ones(n), w)                # level removed
    cm, Cm = solve(F, B / r, P, ix, 0.0)
    cp = np.linalg.pinv(F[:, ix, ix].sum(0), rcond=1e-10, hermitian=True) @ P[:, ix].sum(0)
    m, p = L @ cm[own], L @ cp[own]
    V = L @ Cm[own, own] @ L.T
    W = np.linalg.pinv(V, rcond=1e-8, hermitian=True)
    g = float(p @ W @ m / (p @ W @ p))
    x = lambda h: float((m - h * p) @ W @ (m - h * p))
    sd = np.sqrt(np.diag(V))
    return {"m": m, "p": p, "sd": sd, "V": V, "g": g, "g_err": float((p @ W @ p) ** -0.5), "chi_right": x(1.0), "chi_scaled": x(g), "chi_flat": x(0.0), "dof": n - 1,
            "p_right": float(chi2.sf(x(1.0), n - 1)), "p_scaled": float(chi2.sf(x(g), n - 2)), "p_flat": float(chi2.sf(x(0.0), n - 1)), "z": (m - g * p) / sd}

# CODE src/c1_v5b.py (index 0-3: the four conversions, 4: shuffled, 5+: injections)
def slope(y, Vy, x, Vx):
    """y = s x + level, both with errors -> (s / BIAS, error / BIAS, chi2)."""
    n = len(x)
    K, s = 1e3 * (np.trace(Vy) + np.trace(Vx)) / n * np.ones((n, n)), 1.0
    for _ in range(50):
        W = np.linalg.inv(Vy + s * s * Vx + K)
        A = np.column_stack([x, np.ones(n)])
        C = np.linalg.inv(A.T @ W @ A)
        s, lev = C @ A.T @ W @ y
    r = y - s * x - lev
    return float(s / BIAS), float(C[0, 0] ** 0.5 / BIAS), float(r @ W @ r)


def summary(s, ref):
    """ref(v) -> (D, covariance) of the RR Lyrae reference in mas um."""
    z = np.load(npz())
    S = s.set_index("source_id").reindex(z["sid"])
    prim = (S.primary == 1).to_numpy()
    n_cell = S[prim].groupby("band").size().reindex(sorted(s[s.primary == 1].band.unique())).fillna(0)
    F, b, p = (z[k].astype(float) for k in "Fbp")
    out = {"n_planned": int(s.primary.sum()), "n_primary": int(prim.sum()), "n_min_cell": int(n_cell.min())}
    enough = n_cell.min() >= v5a.MIN_CELL and prim.sum() >= v5a.MIN_FRAC * s.primary.sum()
    ctl, ok = {}, {k: {} for k in CONV}
    hi = (S.excess_resid > S.band.map(S[prim].groupby("band").excess_resid.median())).to_numpy()
    for v in (1, 2):
        m = np.where(prim)[0]
        fl = lambda a: a[m][:, 5:].reshape(-1, *a.shape[2:])
        i = c.curve_stats(fl(F), fl(b), fl(p), c.T, v, 1.0)
        r = i["g"]
        i = c.curve_stats(fl(F), fl(b), fl(p), c.T, v, r)

        def D(ix, k):
            q = c.curve_stats(F[ix, k], b[ix, k], p[ix, k], c.T, v, r)
            return (q["m"] - q["p"]) / -1e3, q["V"] / 1e6, q
        x, Vx = ref(v)
        for k, name in enumerate(CONV):
            y, Vy, q = D(m, k)
            sl, e, x2 = slope(y, Vy, x, Vx)
            ok[name][v] = (sl, e)
            out.update({f"s_{name}{v}": sl, f"s_{name}{v}_err": e, f"s_{name}{v}_chi2": x2})
            if name == "map":
                out.update({f"D{v}": y.tolist(), f"D{v}_sd": np.sqrt(np.diag(Vy)).tolist(), f"column{v}": (q["p"] / -1e3).tolist(), f"measured{v}": (q["m"] / -1e3).tolist(),
                            f"g_scaled{v}": q["g"], f"g_scaled{v}_err": q["g_err"], f"chi_right{v}": q["chi_right"], f"chi_scaled{v}": q["chi_scaled"], f"chi_flat{v}": q["chi_flat"]})
                sd = q["sd"]
        sh = c.curve_stats(F[m, 4], b[m, 4], p[m, 0], c.T, v, 1.0)
        out[f"ratio{v}"], out[f"shuffle_p{v}"] = r, sh["p_flat"]
        out[f"injection_rms{v}"] = float(np.sqrt(np.mean(((i["m"] - i["p"]) / sd) ** 2)))
        ctl[f"i_shuffle{v}"], ctl[f"ii_injection{v}"] = sh["p_flat"] > 0.001, out[f"injection_rms{v}"] <= 1
        for name, a in (("iii_clouds", (S.region == "LMC").to_numpy()), ("iv_blend", hi)):
            q1, q2 = (slope(*D(np.where(prim & t)[0], 0)[:2], x, Vx) for t in (a, ~a))
            out[f"{name}{v}_a"], out[f"{name}{v}_b"], out[f"{name}{v}_z"] = q1[:2], q2[:2], (q1[0] - q2[0]) / float(np.hypot(q1[1], q2[1]))
            ctl[f"{name}{v}"] = abs(out[f"{name}{v}_z"]) < 3

    def read(k):
        q = ok[k]
        above = all(q[v][0] >= 3 * q[v][1] for v in (1, 2))
        if above:
            return "SAME MISMATCH" if all(0.5 <= q[v][0] <= 1.5 for v in (1, 2)) else "PARTLY"
        return "COLUMN RIGHT FOR CEPHEIDS" if all(abs(q[v][0]) <= 2 * q[v][1] and q[v][1] <= 0.15 for v in (1, 2)) else "INCONCLUSIVE"
    R = {k: read(k) for k in CONV}
    out.update({f"control_{k}": int(x) for k, x in ctl.items()}, **{f"reading_{k}": x for k, x in R.items()})
    out["reading"] = ("NO READING (too few stars)" if not enough else "INCONCLUSIVE (control failed)" if not all(ctl.values()) else
                      R["map"] if len(set(R.values())) == 1 else "INCONCLUSIVE (depends on the colour conversion)")
    out = {f"c1_v5b_{k}": x for k, x in out.items()}
    (ROOT / f"results/c1_v5b{SUF['s']}.json").write_text(json.dumps(out, indent=1))
    return out