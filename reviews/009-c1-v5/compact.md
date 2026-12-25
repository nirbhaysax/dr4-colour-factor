You are an independent referee for an astronomy analysis. Your job is to find what is
wrong, not to be encouraging. Do not edit, create or delete any files except the reply
file if you are asked to write one.

Read every file listed under "Files to read". Rebuild the argument yourself from the
code and data rather than trusting the claim's wording. Try to break the claim:
alternative astrophysical explanations, selection effects, instrument or catalogue
systematics, crossmatch errors, wrong units, epochs or sign conventions, coding bugs,
and statistical problems (multiple testing, look-elsewhere, small N, unmatched
controls). If you can, recompute at least one headline number independently and say
whether it matches.

Reply in exactly this format:
VERDICT: APPROVE  or  VERDICT: REVISE  or  VERDICT: REJECT
## Findings
Numbered. Each: [BLOCKER|MAJOR|MINOR], where (file and line, or which number), what is
wrong, and the specific test that would settle it.
## What I checked and how
## What I could not check
## Strongest alternative explanation
If you found nothing wrong, say what you tried. No praise, no summary of the claim.
APPROVE means no BLOCKER or MAJOR findings remain.

This is a compact packet (you cannot open files). Left out, name them if you need them: c1_fit.py, c1_colour.py, c1_injection.py, the rest of c1_fov_tests.py, c1_postfreeze.py, c1_pf15.py, the download scripts.

# REQUEST
## Claim
None. This is a review of a test plan and its code. The candidate claim it tests (C2): in 1,445 RR Lyrae the transit-to-transit part of the chromatic
along-scan shift is 0.702 +- 0.017 (FoV 1) and 0.653 +- 0.011 (FoV 2) of what DR4's colour_factor_al predicts. Version 5 asks whether classical Cepheids in the LMC
and SMC show the same. Only Cepheid catalogue columns have been looked at. Version 5 is the last test before a short note is written, whatever it shows.

## What to attack
1. Does the test discriminate? Which named outcome could occur for a reason other than the one the plan gives? Can any reading pass whatever happens?
2. Is anything left to choose after the data are seen (samples, calibration cells, conversions, thresholds, controls, partial data)?
3. Are LMC and SMC Cepheids sound for this: unseen blends, contaminated BP/RP colours in crowded fields, the scanning of two small sky areas (all stars of a Cloud share
   their transits, so are their errors independent?), young-star dust, [M/H] -0.5 models down to log g 1.5?
4. The plan says blends can only push g up. Is that right for blends in BP/RP, in the G flux term, and for scan-angle dependent blending of the image itself?
5. Controls (i)-(v) and their thresholds: too loose, too tight, or not testing what they say? A false alarm in one of five voids the result.
6. Code: does src/c1_v5.py do what the plan says? Look for sign, unit, cell-weighting and calibration errors, and at the reading function.
7. Is "REPLICATED IN FoV 2 ONLY" a fair outcome when FoV 1 has little power?
Please mark as BLOCKER only what must be fixed before the freeze; the rest MAJOR / MINOR.

## Not in scope
The frozen verdicts of Versions 3 and 4 (reviews 006, 007, closed). The text of the note (review 008, on hold).

# PLAN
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

# NUMBERS
sizing: {"n_pass_LMC_12-14.5": 41, "n_pass_SMC_12-14.5": 21, "n_pass_LMC_14.5-16": 429, "n_pass_SMC_14.5-16": 131, "n_pass_LMC_16-17": 225, "n_pass_SMC_16-17": 437, "err_fov1_LMC": 0.047, "err_fov1_SMC": 0.053, "err_fov1_both": 0.035, "rrl_expect_fov1": 0.853, "power_sigma_fov1": 4.212, "err_fov2_LMC": 0.025, "err_fov2_SMC": 0.03, "err_fov2_both": 0.019, "rrl_expect_fov2": 0.713, "power_sigma_fov2": 15.087, "slope_ceph_min": 0.957, "slope_ceph_max": 0.992, "slope_rrl_min": 0.871, "slope_rrl_max": 0.911}
code test on 96 RR Lyrae: {"map1": 0.782, "map1_err": 0.103, "shuf1": -0.012, "shuf1_err": 0.102, "mapF1": 0.797, "holdout1": 1.027, "holdout1_err": 0.028, "map2": 0.603, "map2_err": 0.056, "shuf2": 0.062, "shuf2_err": 0.071, "mapF2": 0.637, "holdout2": 0.999, "holdout2_err": 0.014, "control_i_shuffle": 1, "control_ii_holdout": 1, "control_iii_fourier": 1, "control_iv_clouds": 1, "control_v_crowding": 1}

# CODE src/v5_common.py, sample()
def sample():
    c = pd.read_csv(ROOT / CANDS, dtype={"source_id": "int64"})
    c["nss_types"] = c.nss_types.fillna("")
    s = c[(c.type_best_classification == "DCEP") & (c.peak_to_peak_g > 0.4) & c.region.isin(list(CLOUDS)) & (c.n_neighbours_3as == 0) &
          (c.nss_types == "") & (c.astrometric_params == 95) & c.nu_eff_used_in_astrometry.notna() & (c.int_average_g >= 12) &
          (c.int_average_g < 17)].copy()
    s["gbin"] = ""
    for b, lo, hi in BINS:
        s.loc[(s.int_average_g >= lo) & (s.int_average_g < hi), "gbin"] = b
    s["primary"] = (s.gbin != "12-14.5").astype(int)
    s["band"] = s.region + "_" + s.gbin                          # the calibration cell
    d = np.zeros(len(s))
    for k, (ra, dec) in CLOUDS.items():
        m = (s.region == k).to_numpy()
        a1, d1, a2, d2 = map(np.deg2rad, (ra, dec, s.ra.to_numpy()[m], s.dec.to_numpy()[m]))
        d[m] = np.degrees(np.arccos(np.clip(np.sin(d1) * np.sin(d2) + np.cos(d1) * np.cos(d2) * np.cos(a2 - a1), -1, 1)))
    s["centre_deg"] = d
    s = s.sort_values(["band", "random_index"])
    s["frac_rank"] = (s.groupby("band").cumcount() + 0.5) / s.groupby("band").source_id.transform("size")
    # primary first, all four cells progressing at the same relative pace, so a partial download is representative
    return s.sort_values(["primary", "frac_rank"], ascending=[False, True]).reset_index(drop=True)

# CODE src/c1_fov_tests.py, gsplit_columns()
def gsplit_columns(d, nu_used):
    """review 004 r3: cf_ij dnu_i = (cf_ij - cfbar_vi) dnu_i + (cfbar_vi - <cf>_v) dnu_i + <cf>_v dnu_i, with cfbar_vi the
    mean cf over the CCDs of transit i (FoV v) and <cf>_v the star's mean over its FoV-v observations. Columns gw_v
    (within-transit, CCD-to-CCD), gt_v (transit-to-transit) and cz_v = dnu x [FoV = v] (absorbs <cf>_v dnu); all x 1e-3.
    g_w = g_t = g reproduces model (c) ("cz")."""
    d = d[np.isfinite(d["C_G"])].reset_index(drop=True).copy()
    dnu = (c1_fit.nu_from_colour(d["C_G"].to_numpy()) - nu_used) * 1e-3
    cf = d["cf"].to_numpy()
    cfbar = d.groupby("transit_id")["cf"].transform("mean").to_numpy()
    cfv = d.groupby("fov")["cf"].transform("mean").to_numpy()
    for f in (1, 2):
        m = (d["fov"] == f).to_numpy()
        d[f"gw{f}"] = (cf - cfbar) * dnu * m
        d[f"gt{f}"] = (cfbar - cfv) * dnu * m
        d[f"cz{f}"] = dnu * m
    return d

# CODE src/c1_synth_star.py, stack_deatt()
def stack_deatt(sb, g, ratio, rmc, pull):
    x = sb[np.isfinite(sb[g]) & np.isfinite(sb[g + "_se"]) & (sb[g + "_se"] > 0)]
    r = x.band.map(ratio)
    y, e = x[g] / r, x[g + "_se"] / r
    w = 1 / e ** 2
    m = float((w * y).sum() / w.sum())
    c2 = float((w * (y - m) ** 2).sum() / max(len(y) - 1, 1))
    infl = max(np.sqrt(max(c2, 0)), pull if np.isfinite(pull) else 1.0, 1.0)
    mc = float(m * rmc / r.mean())
    err = float(np.hypot(np.sqrt(1 / w.sum()) * infl, mc))
    return m, err, int(len(y))

# CODE src/c1_v5.py
ROOT = v5.ROOT
N_INJ, N_DRAWS, SEED = 50, 50, 20261230
EVI = {"LMC": 0.100, "SMC": 0.047}                       # mean E(V-I), Skowron et al. 2021 (ApJS 252, 23)
LAM_V, LAM_I, META = 547.0, 805.0, -0.5                  # nm; [M/H] grid value nearest to both clouds
SUF = {"s": ""}


def path(kind):
    return ROOT / {"inj": f"data/derived/c1_v5_inj{SUF['s']}.csv", "real": f"data/derived/c1_v5_real{SUF['s']}.csv",
                   "summary": f"results/c1_v5{SUF['s']}.json"}[kind]


def av_of(cloud):
    """A_V from E(V-I) with the CCM89 (R_V 3.1) curve used everywhere else in the project."""
    ai = float(sn.ccm89(np.array([LAM_I]), 1.0)[0] / sn.ccm89(np.array([LAM_V]), 1.0)[0])
    return EVI[cloud] / (1 - ai)


def relation(av, Ct):
    """Synthetic BP-RP -> nu_eff, shifted to Lindegren's mean over the star's transits (as V4-3)."""
    fn, _ = ss.relation(*vs.nodes(META, av))
    d = float(np.mean(fn(Ct) - vs.NU_L(Ct)))
    return lambda c: fn(c) - d


def fit_with(nu, row, tag, frame, flux, nu_used, eps):
    c1_fit.nu_from_colour = nu
    try:
        ft.rx(row, ft.gsplit_fit(frame, flux, nu_used, eps), tag, ft.GS_NAMES, ft.GS_PAIRS)
    finally:
        c1_fit.nu_from_colour = vs.NU_L


def inj_star(args):
    meta, seed = args
    try:
        st, truths = inj.star_setup(meta, exclude_gated=True)
    except c1_fit.FitError:
        return []
    rows = []
    for k, sd in enumerate(seed.spawn(N_DRAWS)):
        for tr, sk in zip(("T3", "T6"), sd.spawn(2)):
            row = {"source_id": meta.source_id, "band": meta.band, "truth": tr, "draw": k}
            try:
                d = inj.simulate(st, truths[tr], "resamp", 1.0, np.random.default_rng(sk), fourier=tr == "T3")
            except c1_fit.FitError:
                continue
            d["g_class"] = d["fov"] * 10 + d["g_class"]
            ft.rx(row, ft.gsplit_fit(d, st["flux"], st["nu_used"], st["eps_agis"]), "G", ft.GS_NAMES, ft.GS_PAIRS)
            if tr == "T3":
                dF = d.copy()
                dF["C_G"] = d["C_model"]
                ft.rx(row, ft.gsplit_fit(dF, st["flux"], st["nu_used"], st["eps_agis"]), "F", ft.GS_NAMES, ft.GS_PAIRS)
            rows.append(row)
    return rows


def real_star(args):
    meta, seed = args
    row = {k: getattr(meta, k) for k in ("source_id", "band", "region", "gbin", "primary", "centre_deg", "phot_g_mean_mag", "bp_rp")}
    if not c1_pilot.has_star(meta.source_id):
        return {**row, "star_skipped": 2}
    try:
        dg, dfo, flux, nu_used, eps = pf.prep(meta)
    except c1_fit.FitError:
        return {**row, "star_skipped": 1}
    row["star_skipped"] = 0
    Ct = dg.groupby("transit_id")["C_G"].first()
    ok = Ct[np.isfinite(Ct)].to_numpy()
    av = av_of(meta.region)
    a = (flux, nu_used, eps)
    nu_map = relation(av, ok)
    fit_with(vs.NU_L, row, "L", dfo, *a)
    fit_with(nu_map, row, "map", dfo, *a)
    fit_with(relation(0.0, ok), row, "av0", dfo, *a)
    fit_with(relation(2 * av, ok), row, "av2", dfo, *a)
    sh = dfo.copy()                                        # control (i)
    sh["C_G"] = sh["transit_id"].map(pd.Series(np.random.default_rng(seed).permutation(Ct.to_numpy()), index=Ct.index))
    fit_with(nu_map, row, "shuf", sh, *a)
    period = meta.pf if np.isfinite(meta.pf) else meta.p1_o  # control (iii)
    try:
        _, ph = c1_pilot.load_star(meta.source_id)
        dF, _ = c1_colour.add_model_colour(dfo, ph, period, order=3, col="C_G", transits=flux.index)
        fit_with(nu_map, row, "mapF", dF, *a)
    except (c1_fit.FitError, c1_colour.FitError):
        row["skip_mapF"] = 1
    p15.gse_fit(dfo, *a, row, "era")
    return row


def step_inj(s, procs, n_inj=N_INJ):
    s = s[[c1_pilot.has_star(i) for i in s.source_id]]
    s = s.sort_values(["band", "random_index"]).groupby("band", sort=False).head(n_inj)
    jobs = list(zip(p15._ns(s), np.random.SeedSequence(SEED).spawn(len(s))))
    df = pd.DataFrame([r for part in pf._pool(inj_star, jobs, procs) for r in part])
    df.to_csv(path("inj"), index=False)
    print(f"inj: {df.source_id.nunique()} of {len(s)} stars, {len(df)} rows", flush=True)


def step_real(s, procs):
    df = pd.DataFrame(pf._pool(real_star, list(zip(p15._ns(s), np.random.SeedSequence(SEED + 1).spawn(len(s)))), procs))
    df.to_csv(path("real"), index=False)
    print(f"real: {len(df)} stars; no data {int((df.star_skipped == 2).sum())}, fit impossible {int((df.star_skipped == 1).sum())}", flush=True)


def ratios(D, tag, v):
    """Per cell and overall: (mean stacked g_t at g = 1, MC error, pull SD), as PF1."""
    c, out = f"{tag}_g_t{v}", {}
    for b, sb in [("all", D)] + list(D.groupby("band")):
        x = sb[[c, c + "_se", "draw"]].dropna()
        per = np.array([pf._ivs(q, c) for _, q in x.groupby("draw")])
        out[b] = (float(per.mean()), float(per.std(ddof=1) / np.sqrt(len(per))), float(((x[c] - per.mean()) / x[c + "_se"]).std()))
    return out


def step_summary(s):
    A = pd.read_csv(path("real"), dtype={"source_id": "int64"})
    out = {"c1_v5_n_planned_primary": int(s.primary.sum()), "c1_v5_n_no_data": int((A.star_skipped == 2).sum()),
           "c1_v5_n_unfit": int((A.star_skipped == 1).sum())}
    A = A[A.star_skipped == 0]
    P = A[A.primary == 1]
    D = pd.read_csv(path("inj"), dtype={"source_id": "int64"})
    D3 = D[D.truth == "T3"]
    prim = set(s[s.primary == 1].band)
    out["c1_v5_n_primary"] = int(len(P))
    out.update({f"c1_v5_av_{k}": av_of(k) for k in EVI})
    for v in (1, 2):
        RG, RF = ratios(D3, "G", v), ratios(D3, "F", v)
        RGp = ratios(D3[D3.band.isin(prim)], "G", v)["all"]
        RFp = ratios(D3[D3.band.isin(prim)], "F", v)["all"]
        rg, rf = ({b: r[b][0] for b in r if b != "all"} for r in (RG, RF))
        out.update({f"c1_v5_ratio{v}_{b}": x[0] for b, x in RG.items()})

        def st(x, tag, k, rm=rg, R=RGp):
            g, e, n = ss.stack_deatt(x, f"{tag}_g_t{v}", rm, R[1], R[2])
            out.update({f"c1_v5_{k}{v}": g, f"c1_v5_{k}{v}_err": e, f"c1_v5_{k}{v}_n": n, f"c1_v5_{k}{v}_z1": (g - 1) / e})

        for tag in ("map", "L", "av0", "av2", "shuf"):
            st(P, tag, tag)
        st(P, "mapF", "mapF", rf, RFp)
        for k in EVI:
            st(P[P.region == k], "map", f"map_{k}_")
        far = P.centre_deg > P.region.map(P.groupby("region").centre_deg.median())
        st(P[~far], "map", "map_inner")
        st(P[far], "map", "map_outer")
        for b in sorted(A.band.unique()):
            st(A[A.band == b], "map", f"map_{b}_", rg, RG[b])
        for b in sorted(P.gbin.unique()):
            st(P[P.gbin == b], "map", f"map_{b}_")
        # control (ii): the T3 calibration applied to data simulated with a sharper colour curve (T6)
        D6 = D[(D.truth == "T6") & D.band.isin(prim)].copy()
        r = D6.band.map(rg)
        D6["x"], D6["x_se"] = D6[f"G_g_t{v}"] / r, D6[f"G_g_t{v}_se"] / r
        per = np.array([pf._ivs(q, "x") for _, q in D6.groupby("draw")])
        out[f"c1_v5_holdout{v}"], out[f"c1_v5_holdout{v}_err"] = float(per.mean()), float(per.std(ddof=1) / np.sqrt(len(per)))
        rb = P.band.map(rg)
        c = pf.deatt_contrast(P, f"era_g_gt{v}DR3", f"era_g_gt{v}post", P[f"era_t{v}_cov_g"], rb, rb, RGp[1], RGp[1], np.nan)
        out.update({f"c1_v5_era{v}{k}": x for k, x in c.items()})
        sl, se, z, _ = vs.regress(P, f"map_g_t{v}", rg)
        out[f"c1_v5_bprp{v}"], out[f"c1_v5_bprp{v}_err"], out[f"c1_v5_bprp{v}_z"] = sl, se, z
    g = lambda k: (out[f"c1_v5_{k}"], out[f"c1_v5_{k}_err"])
    zd = lambda a, b: (g(a)[0] - g(b)[0]) / np.hypot(g(a)[1], g(b)[1])
    ctl = {"i_shuffle": all(abs(g(f"shuf{v}")[0]) < 3 * g(f"shuf{v}")[1] for v in (1, 2)),
           "ii_holdout": all(abs(out[f"c1_v5_holdout{v}"] - 1) <= 0.03 for v in (1, 2)),
           "iii_fourier": abs(g("mapF2")[0] - g("map2")[0]) <= 0.10,
           "iv_clouds": abs(zd("map_LMC_2", "map_SMC_2")) < 3, "v_crowding": abs(zd("map_inner2", "map_outer2")) < 3}
    out["c1_v5_z_clouds2"], out["c1_v5_z_crowding2"] = float(zd("map_LMC_2", "map_SMC_2")), float(zd("map_inner2", "map_outer2"))
    out.update({f"c1_v5_control_{k}": int(x) for k, x in ctl.items()})
    low = {v: all(g(f"{t}{v}")[0] <= 1 - 3 * g(f"{t}{v}")[1] for t in ("map", "L")) for v in (1, 2)}
    rrl2 = json.loads((ROOT / "results/c1_v5_sizing.json").read_text())["c1_v5_rrl_expect_fov2"]
    notseen = all(abs(g(f"map{v}")[0] - 1) <= 2 * g(f"map{v}")[1] and g(f"map{v}")[1] <= 0.05 for v in (1, 2)) and \
        g("map2")[0] - rrl2 >= 3 * g("map2")[1]
    out["c1_v5_reading"] = ("INCONCLUSIVE (control failed)" if not all(ctl.values()) else "REPLICATED" if low[1] and low[2] else
                            "REPLICATED IN FoV 2 ONLY" if low[2] else "NOT SEEN IN CEPHEIDS" if notseen else "INCONCLUSIVE")
    path("summary").write_text(json.dumps(out, indent=1))
    return out