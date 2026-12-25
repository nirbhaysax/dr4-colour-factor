"""c1_v4_spec.py: V4-3 (dust-map reddening) and V4-1 (RVS epoch Teff) of QUESTION.md "Version 4, revised after review
007 round 2". Run only after Version 4 is FROZEN and src/fetch_v4_inputs.py has finished.
Grid: Castelli & Kurucz, Teff 4500-9000 K (250 K), "cycle" log g clamped to [1.5, 3.5], the star's metallicity (nearest
of -2.0..-0.5; missing -> -1.5, counted), alpha +0.4, weight A (src/c1_synth_nu.synth), A_V exact.
Extinction: SFD98 E(B-V) (maps read here without astropy; IRSA per-star values as fallback), A_V = 3.1 x 0.86 x E(B-V);
sensitivity "map103": A_V multiplied by 1.0285 (F99-based 2.742 / 2.666); g_t is never rescaled.
V4-3 cases per star: "map" (map A_V), "map103", "A0" (A_V = 0, i.e. A0al), "L" (Lindegren); synthetic relations
mean-aligned on the star's transit colours (PF8). Models gs and czcc, frozen code (c1_fit.nu_from_colour replaced for
the star's fits only).
V4-1 per star: ap_rvs_epoch Teff with the pre-registered cuts, times from the epoch photometry via transit_id (finite
g_obs_time only), WLS Fourier Teff(phase) (w = 1 / sigma^2, sigma = (teff_upper - teff_lower) / 2; BIC among allowed
orders 2-4), Teff clamped to the grid at each astrometric transit (fraction clamped recorded), nu(Teff) (grid, map A_V)
centred on the star's mean, on the transits of the frozen gs fit (finite C_G); models gs and czcc.
Phase-censoring check: phase of maximum light from the star's epoch G light curve (OLS Fourier, BIC among 2-8, >= 2.4
points per parameter); "hot-covered" if a surviving RVS epoch lies within 0.08 in phase of it.
Injections (30 draws each, BIC order re-selected per draw, standardized residuals resampled):
  "cens" (primary calibration; g_true 1 and 0): truth Teff(t) = OLS Fourier (BIC among 4-8, >= 2.4 per parameter) of
         the Teff read from each astrometric transit's C_G on the star's own grid colour-Teff relation (map A_V, not
         aligned, clamped to the grid); simulated RVS epochs = truth at the real surviving RVS epoch times + noise;
  "fit"  (reported; g_true 1): truth = the star's fitted RVS Teff curve (clamped to the grid);
  "o2"   ([12,13) stars; g_true 1): as "cens" with the order fixed at 2, calibrating the order-2 sensitivity.
Review 007 round 3 / decision.md: "cens" truth orders 2-8 (>= 2.4 per parameter), transit phase gap < 0.25 and <= 10 %
of colour-derived Teff at the grid edges, else no "cens" truth and the star is out of the primary sample (counted);
hot-coverage subsets each calibrated with their own "cens" ratio and compared as (g - colour-based g); czcc reported;
each sample needs >= 50 stars; dust reading needs a halved |slope| (map vs A0; A0 vs L for NOT DUST).
Outputs: data/derived/c1_v4_dust.csv, c1_v4_rvs.csv, c1_v4_rvs_inj.csv; results/c1_v4_dust.json, c1_v4_rvs.json.
Usage: python src/c1_v4_spec.py [dust|rvs|rvsinj|summary|all] [--procs 4]
"""
import json
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import c1_fit  # noqa: E402
import c1_fov_tests as ft  # noqa: E402
import c1_injection as inj  # noqa: E402
import c1_pilot  # noqa: E402
import c1_postfreeze as pf  # noqa: E402
import c1_synth_nu as sn  # noqa: E402
import c1_synth_star as ss  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
TEFFS = tuple(range(4500, 9001, 250))
T_LO, T_HI = float(TEFFS[0]), float(TEFFS[-1])
METALS = (-2.0, -1.5, -1.0, -0.5)
RV_FACTOR, F99 = 3.1 * 0.86, 2.742 / (3.1 * 0.86)
N_DRAWS_RVS, SEED_RVS = 30, 20261221
MIN_EPOCHS, MAX_GAP, PER_PAR = 12, 0.25, 2.4
HOT_WINDOW, MAX_CLAMPED = 0.08, 0.10
FRAC_OUT_MAX, LOW_B, LOW_AV, SE_CAP = 0.05, 20.0, 0.5, 1.5
NU_L = c1_fit.nu_from_colour
OUT = {"dust": "data/derived/c1_v4_dust.csv", "rvs": "data/derived/c1_v4_rvs.csv", "rvsinj": "data/derived/c1_v4_rvs_inj.csv"}

# ---------------------------------------------------------------- dust map
_SFD = {}


def _read_fits(path):
    b = Path(path).read_bytes()
    hdr, i = {}, 0
    while True:
        card = b[i:i + 80].decode("ascii", "replace"); i += 80
        key = card[:8].strip()
        if key == "END":
            break
        if card[8:10] == "= ":
            v = card[10:].split("/")[0].strip().strip("'").strip()
            try:
                v = float(v) if any(ch in v for ch in ".E") else int(v)
            except ValueError:
                pass
            hdr[key] = v
    start = ((i + 2879) // 2880) * 2880
    n1, n2 = int(hdr["NAXIS1"]), int(hdr["NAXIS2"])
    data = np.frombuffer(b, dtype=">f4", count=n1 * n2, offset=start).reshape(n2, n1).astype(float)
    return hdr, data


def galactic(ra, dec):
    R = np.array([[-0.0548755604162154, -0.8734370902348850, -0.4838350155487132],
                  [+0.4941094278755837, -0.4448296299600112, +0.7469822444972189],
                  [-0.8676661490190047, -0.1980763734312015, +0.4559837761750669]])
    a, d = np.deg2rad(ra), np.deg2rad(dec)
    v = np.array([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)])
    g = R @ v
    return np.rad2deg(np.arctan2(g[1], g[0])) % 360, np.rad2deg(np.arcsin(g[2]))


def ebv_map(l, b):
    """SFD98 polar ZEA lookup (SFD readme formula), bilinear interpolation."""
    key = "ngp" if b >= 0 else "sgp"
    if key not in _SFD:
        _SFD[key] = _read_fits(ROOT / f"data/raw/sfd/SFD_dust_4096_{key}.fits")
    hdr, img = _SFD[key]
    n = 1.0 if key == "ngp" else -1.0
    scale, crpix = float(hdr["LAM_SCAL"]), float(hdr["CRPIX1"])
    lr, br = np.deg2rad(l), np.deg2rad(b)
    r = scale * np.sqrt(1.0 - n * np.sin(br))
    x = r * np.cos(lr) + crpix - 1.0
    y = -n * r * np.sin(lr) + crpix - 1.0
    ny, nx = img.shape
    x = min(max(x, 0.0), nx - 1.0)                  # review 007 r3: clip to the image (edge pixels)
    y = min(max(y, 0.0), ny - 1.0)
    x0, y0 = min(int(np.floor(x)), nx - 2), min(int(np.floor(y)), ny - 2)
    fx, fy = x - x0, y - y0
    v = (img[y0, x0] * (1 - fx) * (1 - fy) + img[y0, x0 + 1] * fx * (1 - fy) +
         img[y0 + 1, x0] * (1 - fx) * fy + img[y0 + 1, x0 + 1] * fx * fy)
    return float(v)


def ebv_table(sample):
    irsa = ROOT / "data/raw/sfd/irsa_dust_per_star.csv"
    out = {}
    use_maps = all((ROOT / f"data/raw/sfd/SFD_dust_4096_{k}.fits").exists() for k in ("ngp", "sgp"))
    tab = None if use_maps else pd.read_csv(irsa, dtype={"source_id": "int64"}).set_index("source_id")["ebv_sfd"]
    for m in sample.itertuples(index=False):
        l, b = galactic(m.ra, m.dec)
        e = ebv_map(l, b) if use_maps else float(tab.get(m.source_id, np.nan))
        out[m.source_id] = (e, l, b)
    return out, ("maps" if use_maps else "irsa")


# ---------------------------------------------------------------- synthetic relation
_SPEC, _PB = {}, None


def track_logg(t):
    return min(3.5, max(1.5, sn.TRACKS["cycle"](t)))


def nodes(meta, av):
    global _PB
    if _PB is None:
        _PB = sn.passbands()
    lam_pb, S, zp = _PB
    C, nu = [], []
    for t in TEFFS:
        if (meta, t) not in _SPEC:
            _SPEC[(meta, t)] = sn.spectrum(t, track_logg(t), meta, ss.ALPHA)
        c, n = sn.synth(lam_pb, S, zp, *_SPEC[(meta, t)], av)
        C.append(c); nu.append(n["A"])
    return np.array(C), np.array(nu)


def nearest_meta(m):
    return (-1.5, 1) if not np.isfinite(m) else (float(min(METALS, key=lambda v: abs(v - m))), 0)


def star_av(e):
    return RV_FACTOR * e if np.isfinite(e) else 0.0


# ---------------------------------------------------------------- V4-3
EBV = None


def dust_star(args):
    meta, _ = args
    row = {"source_id": meta.source_id, "band": meta.band, "phot_g_mean_mag": meta.phot_g_mean_mag, "bp_rp": meta.bp_rp}
    e, l, b = EBV[meta.source_id]
    row.update({"ebv": e, "l": l, "b": b})
    try:
        dg, dfo, flux, nu_used, eps = pf.prep(meta)
    except c1_fit.FitError as ex:
        return {**row, "star_skipped": 1, "skip_reason": str(ex)}
    mg, miss = nearest_meta(meta.metallicity)
    row["meta_grid"], row["meta_missing"] = mg, miss
    Ct = dg.groupby("transit_id")["C_G"].first().to_numpy()
    Ct = Ct[np.isfinite(Ct)]
    row["n_tr_colour"] = int(len(Ct))
    cases = {"L": NU_L}
    for case, av in (("map", RV_FACTOR * e), ("map103", RV_FACTOR * e * F99), ("A0", 0.0)):
        if not np.isfinite(av):
            continue
        C, nu = nodes(mg, max(av, 0.0))
        fn, (cmin, cmax) = ss.relation(C, nu)
        delta = float(np.mean(fn(Ct) - NU_L(Ct)))
        cases[case] = (lambda c, f=fn, d=delta: f(c) - d)
        row[f"{case}_av"], row[f"{case}_frac_out"] = float(av), float(((Ct < cmin) | (Ct > cmax)).mean())
    for case, fn in cases.items():
        c1_fit.nu_from_colour = fn
        try:
            ft.rx(row, ft.gsplit_fit(dfo, flux, nu_used, eps), f"{case}_gs", ft.GS_NAMES, ft.GS_PAIRS)
            dz, zc = pf.czcc_frame(dfo, nu_used)
            ft.rec(row, pf._try(lambda: c1_fit.fit_model(dz, flux, nu_used, eps, ft.TERMS, window=True, colour_col="C_G",
                                                         g_groups="fov", k_split=True, extra_cols=zc)),
                   f"{case}_czcc", (1, 2), pf.F2)
        finally:
            c1_fit.nu_from_colour = NU_L
    row["star_skipped"] = 0
    return row


def step_dust(procs):
    global EBV
    sample = pd.read_csv(ROOT / pf.SAMPLE, dtype={"source_id": "int64"})
    EBV, src = ebv_table(sample)
    jobs = [(SimpleNamespace(**m._asdict()), i) for i, m in enumerate(sample.itertuples(index=False))]
    df = pd.DataFrame(pf._pool(dust_star, jobs, procs))
    df["ebv_source"] = src
    df.to_csv(ROOT / OUT["dust"], index=False)
    print(f"dust: {len(df)} stars ({src})", flush=True)


# ---------------------------------------------------------------- V4-1
def rvs_epochs(src_rows, ph, counts=None):
    """(t, Teff, sigma) of the epochs passing the cuts, times from the photometry by transit_id (finite only).
    counts (dict, optional) gets the epoch counts at each stage (review 007 r3)."""
    r = src_rows.copy()
    n0 = len(r)
    r = r[(0.5 * (r.teff_gspspec_upper - r.teff_gspspec_lower) < 125) &
          (0.5 * (r.logg_gspspec_upper - r.logg_gspspec_lower) < 0.25) & (r.logchisq_gspspec <= -3)]
    n1 = len(r)
    r = r[r.transit_id.isin(ph.index)]
    n2 = len(r)
    t = pd.to_numeric(ph.loc[r.transit_id, "g_obs_time"], errors="coerce").to_numpy(float)
    y = r.teff_gspspec.to_numpy(float)
    s = 0.5 * (r.teff_gspspec_upper - r.teff_gspspec_lower).to_numpy(float)
    ok = np.isfinite(t) & np.isfinite(y) & np.isfinite(s) & (s > 0)
    if counts is not None:
        counts.update({"rvs_n_raw": n0, "rvs_n_cut": n0 - n1, "rvs_n_unmatched": n1 - n2,
                       "rvs_n_nonfinite": int((~ok).sum()), "rvs_n_used": int(ok.sum())})
    return t[ok], y[ok], s[ok]


def design(t, period, order):
    ph = 2 * np.pi * np.asarray(t, float) / period
    return np.column_stack([np.ones_like(ph)] + [f(k * ph) for k in range(1, order + 1) for f in (np.cos, np.sin)])


def fourier(t, y, period, order, w=None):
    A = design(t, period, order)
    sw = np.ones(len(t)) if w is None else np.sqrt(w)
    p, *_ = np.linalg.lstsq(A * sw[:, None], y * sw, rcond=None)
    return p, y - A @ p


def eval_fourier(p, t, period):
    return design(t, period, (len(p) - 1) // 2) @ p


def choose_order(t, y, period, w=None, orders=(2, 3, 4), force=None):
    """BIC = n ln(chi2_w / n) + p ln n among the orders with >= 2.4 points per parameter (w = 1 for OLS)."""
    best = None
    ww = np.ones(len(t)) if w is None else w
    for o in ((force,) if force else orders):
        npar = 2 * o + 1
        if len(t) < PER_PAR * npar:
            continue
        p, res = fourier(t, y, period, o, w)
        bic = len(t) * np.log(max(float((ww * res ** 2).sum()) / len(t), 1e-12)) + npar * np.log(len(t))
        if best is None or bic < best[0]:
            best = (bic, o, p, res)
    return best


def max_phase_gap(t, period):
    ph = np.sort((t / period) % 1.0)
    return float(np.max(np.diff(np.r_[ph, ph[0] + 1.0])))


def star_period(meta):
    return meta.pf if np.isfinite(meta.pf) else meta.p1_o      # coalesce(pf, p1_o)


def rvs_prepare(meta, rv, counts=None):
    tr, ph = c1_pilot.load_star(meta.source_id)
    period = star_period(meta)
    if not np.isfinite(period):
        raise c1_fit.FitError("no period")
    t, y, s = rvs_epochs(rv, ph, counts)
    if len(t) < MIN_EPOCHS:
        raise c1_fit.FitError(f"{len(t)} good RVS epochs")
    if max_phase_gap(t, period) >= MAX_GAP:
        raise c1_fit.FitError("phase gap")
    return tr, ph, period, t, y, s


def hot_coverage(ph, period, t_rvs):
    """(phase of maximum light from the G light curve, smallest phase distance of a surviving RVS epoch to it)."""
    g = pd.to_numeric(ph["g_mag"], errors="coerce").to_numpy(float)
    tt = pd.to_numeric(ph["g_obs_time"], errors="coerce").to_numpy(float)
    ok = np.isfinite(g) & np.isfinite(tt)
    best = choose_order(tt[ok], g[ok], period, None, orders=range(2, 9))
    if best is None:
        return np.nan, np.nan
    grid = np.linspace(0.0, period, 1000, endpoint=False)
    phimax = float(grid[np.argmin(eval_fourier(best[2], grid, period))] / period)
    dd = np.abs((t_rvs / period) % 1.0 - phimax)
    return phimax, float(np.min(np.minimum(dd, 1.0 - dd)))


def teff_at(p, t, period):
    T = eval_fourier(p, t, period)
    return np.clip(T, T_LO, T_HI), float(np.mean((T < T_LO) | (T > T_HI)))


def nu_of_teff(meta, av):
    mg, _ = nearest_meta(meta.metallicity)
    C, nu = nodes(mg, max(av, 0.0))
    return lambda T: np.interp(T, np.array(TEFFS, float), nu)


def teff_of_colour(meta, av):
    mg, _ = nearest_meta(meta.metallicity)
    C, _ = nodes(mg, max(av, 0.0))
    o = np.argsort(C)
    return lambda c: np.interp(c, C[o], np.array(TEFFS, float)[o])


def centred(nu, tids):
    return nu - np.mean(pd.Series(nu).groupby(np.asarray(tids)).first())


def gs_with_dnu(d, flux, nu_used, eps, dnu_centred):
    d = d.copy()
    d["C_G"] = dnu_centred + nu_used            # c1_fit.nu_from_colour = identity below -> regressor cf * dnu
    c1_fit.nu_from_colour = lambda c: np.asarray(c, float)
    try:
        out = {}
        ft.rx(out, ft.gsplit_fit(d, flux, nu_used, eps), "gs", ft.GS_NAMES, ft.GS_PAIRS)
        dz, zc = pf.czcc_frame(d, nu_used)
        ft.rec(out, pf._try(lambda: c1_fit.fit_model(dz, flux, nu_used, eps, ft.TERMS, window=True, colour_col="C_G",
                                                     g_groups="fov", k_split=True, extra_cols=zc)), "czcc", (1, 2), pf.F2)
        return out
    finally:
        c1_fit.nu_from_colour = NU_L


def frozen_mask(meta):
    """The frozen gs comparison's frame: pf.prep, transits with a finite C_G."""
    dg, dfo, flux, nu_used, eps = pf.prep(meta)
    return dfo[np.isfinite(dfo["C_G"])].reset_index(drop=True), flux, nu_used, eps


RV = None
PJ = None


def rvs_star(args):
    meta, _ = args
    row = {"source_id": meta.source_id, "band": meta.band, "phot_g_mean_mag": meta.phot_g_mean_mag, "bp_rp": meta.bp_rp}
    e, l, b = EBV[meta.source_id]
    row.update({"ebv": e, "b": b})
    rv = RV.get(meta.source_id)
    if rv is None:
        return {**row, "star_skipped": 1, "skip_reason": "not in ap_rvs_epoch"}
    cnt = {}
    try:
        tr, ph, period, t, y, s = rvs_prepare(meta, rv, cnt)
        dfo, flux, nu_used, eps = frozen_mask(meta)
    except c1_fit.FitError as ex:
        return {**row, **cnt, "star_skipped": 1, "skip_reason": str(ex)}
    row.update(cnt)
    fnu = nu_of_teff(meta, star_av(e))
    row["phi_max"], row["hot_dist"] = hot_coverage(ph, period, t)
    row["hot_covered"] = int(np.isfinite(row["hot_dist"]) and row["hot_dist"] <= HOT_WINDOW)
    w = 1.0 / s ** 2
    tt = dfo["t_obs"].to_numpy(float)
    for tag, force in (("", None), ("o2_", 2)):
        best = choose_order(t, y, period, w, force=force)
        if best is None:
            continue
        _, order, p, res = best
        T_tr, fcl = teff_at(p, tt, period)
        row[f"{tag}order"], row[f"{tag}n_epochs"], row[f"{tag}frac_clamped"] = order, int(len(t)), fcl
        row[f"{tag}teff_amp"] = float(np.ptp(eval_fourier(p, np.linspace(0, period, 200), period)))
        for k, v in gs_with_dnu(dfo, flux, nu_used, eps, centred(fnu(T_tr), dfo["transit_id"])).items():
            row[tag + k] = v
    row["star_skipped"] = 0
    return row


def rvs_inj_star(args):
    meta, seed = args
    rng = np.random.default_rng(seed)
    rv = RV.get(meta.source_id)
    try:
        tr, ph, period, t, y, s = rvs_prepare(meta, rv)
        st, _ = inj.star_setup(meta, exclude_gated=True)
        dfo, *_ = frozen_mask(meta)
    except (c1_fit.FitError, TypeError):
        return []
    w = 1.0 / s ** 2
    best = choose_order(t, y, period, w)
    if best is None:
        return []
    _, order, p_fit, res = best
    scale = np.sqrt(len(t) / (len(t) - (2 * order + 1)))
    zres = res / s                                           # standardized residuals of the real WLS fit
    e, l, b = EBV[meta.source_id]
    av = star_av(e)
    fnu = nu_of_teff(meta, av)
    d0 = st["d"][st["d"]["transit_id"].isin(set(dfo["transit_id"]))].reset_index(drop=True)
    tids = np.unique(d0["transit_id"])
    seg = pd.Series(np.arange(len(tids)), index=tids).reindex(d0["transit_id"]).to_numpy()
    tt = d0["t_obs"].to_numpy(float)
    # "fit" truth: the fitted RVS curve, clamped to the grid at the RVS epochs too (review 007 r3)
    truths = {"fit": (teff_at(p_fit, tt, period)[0], teff_at(p_fit, t, period)[0], (1.0,), None)}
    # "cens" truth (review 007 r3): orders 2-8 allowed (>= 2.4 transits per parameter), the transits' own phase gap
    # must be < 0.25, and <= 10 % of the colour-derived Teff may sit at the grid edges; otherwise no "cens" truth and the
    # star leaves the primary sample (counted in the summary)
    trc = dfo.groupby("transit_id")[["t_obs", "C_G"]].first()
    t_c = trc["t_obs"].to_numpy(float)
    Tc = teff_of_colour(meta, av)(trc["C_G"].to_numpy(float))
    edge = float(np.mean((Tc <= T_LO) | (Tc >= T_HI)))
    bc = choose_order(t_c, Tc, period, None, orders=range(2, 9)) \
        if (len(t_c) >= 2 and max_phase_gap(t_c, period) < MAX_GAP and edge <= MAX_CLAMPED) else None
    if bc is not None:
        Tco, Tcr = teff_at(bc[2], tt, period)[0], teff_at(bc[2], t, period)[0]
        truths["cens"] = (Tco, Tcr, (1.0, 0.0), None)
        if meta.band == "12-13":                       # order-2 sensitivity on [12,13): its own calibration
            truths["o2"] = (Tco, Tcr, (1.0,), 2)
    rows = []
    for mode, (T_obs, T_rvs, gts, force) in truths.items():
        dnu_true = centred(fnu(T_obs), d0["transit_id"])
        for gt in gts:
            for k in range(N_DRAWS_RVS):
                d = d0.copy()
                noise = rng.normal(size=len(d)) * np.sqrt(d.sigma.to_numpy() ** 2 + st["eps"] ** 2) + \
                    st["tau"] * rng.normal(size=len(tids))[seg]
                d["w"] = gt * d.cf.to_numpy() * dnu_true * 1e-3 + noise
                ysim = T_rvs + rng.choice(zres, size=len(t)) * s * scale
                bs = choose_order(t, ysim, period, w, force=force)   # order re-selected per draw (o2: fixed 2)
                if bs is None:
                    continue
                dnu = centred(fnu(teff_at(bs[2], tt, period)[0]), d0["transit_id"])
                dd = d.copy()
                dd["g_class"] = dd["fov"] * 10 + dd["g_class"]
                dd["C_G"] = 0.0
                out = gs_with_dnu(dd, st["flux"], st["nu_used"], st["eps_agis"], dnu)
                rows.append({"source_id": meta.source_id, "band": meta.band, "mode": mode, "g_true": gt, "draw": k,
                             "order": bs[1], "cens_order": bc[1] if bc is not None else np.nan,
                             "cens_edge_frac": edge, **out})
    return rows


def load_rv():
    df = pd.read_csv(ROOT / "data/raw/v4_ap_rvs_epoch.csv", dtype={"source_id": "int64", "transit_id": "int64"})
    return {sid: g for sid, g in df.groupby("source_id")}


def step_rvs(procs, inj_too=False):
    global EBV, RV
    sample = pd.read_csv(ROOT / pf.SAMPLE, dtype={"source_id": "int64"})
    EBV, _ = ebv_table(sample)
    RV = load_rv()
    if not inj_too:
        jobs = [(SimpleNamespace(**m._asdict()), i) for i, m in enumerate(sample.itertuples(index=False))]
        pd.DataFrame(pf._pool(rvs_star, jobs, procs)).to_csv(ROOT / OUT["rvs"], index=False)
        return
    real = pd.read_csv(ROOT / OUT["rvs"], dtype={"source_id": "int64"})
    keep = set(real.loc[real.star_skipped == 0, "source_id"])
    sample = sample[sample.source_id.isin(keep)].reset_index(drop=True)
    seeds = np.random.SeedSequence(SEED_RVS).spawn(len(sample))
    jobs = [(SimpleNamespace(**m._asdict()), sd) for m, sd in zip(sample.itertuples(index=False), seeds)]
    pd.DataFrame([r for part in pf._pool(rvs_inj_star, jobs, procs) for r in part]).to_csv(ROOT / OUT["rvsinj"], index=False)


# ---------------------------------------------------------------- summary
def regress(x, col, ratio):
    """BP-RP coefficient of the per-star de-attenuated g_t (g_t / r, g_t_se / r) on G and BP-RP, WLS 1 / (se / r)^2."""
    r = x.band.map(ratio)
    y, e = x[col] / r, x[col + "_se"] / r
    ok = np.isfinite(y) & np.isfinite(e) & (e > 0)
    x, y, e = x[ok], y[ok], e[ok]
    if len(x) < 5:
        return np.nan, np.nan, np.nan, int(len(x))
    Xd = np.column_stack([np.ones(len(x)), x["phot_g_mean_mag"] - 16.0, x["bp_rp"] - 0.7])
    w = 1 / e.to_numpy() ** 2
    cov = np.linalg.inv(Xd.T @ (Xd * w[:, None]))
    p = cov @ (Xd.T @ (w * y.to_numpy()))
    c2 = float((w * (y.to_numpy() - Xd @ p) ** 2).sum() / max(len(x) - 3, 1))
    err = np.sqrt(cov[2, 2]) * max(1, np.sqrt(c2))
    return float(p[2]), float(err), float(p[2] / err), int(len(x))


def outcome(g, e, gc, ec):
    """Three outcomes over FoV 1, 2: (g, err) of the test and (gc, ec) of the reference on the same stars.
    se of a difference = sqrt(e^2 + ec^2) (conservative: the two share the astrometry)."""
    sd = [np.hypot(ei, eci) for ei, eci in zip(e, ec)]
    if all(gi + 3 * ei <= 1 for gi, ei in zip(g, e)):
        return "CONFIRMS"
    if all(abs(gi - 1) < 3 * ei for gi, ei in zip(g, e)) and \
            all((gi - gci) / si >= 3 for gi, gci, si in zip(g, gc, sd)):
        return "REFUTES"
    under = any(ei > 0.10 or (1 - gci) < 3 * si for ei, gci, si in zip(e, gc, sd))
    return "INCONCLUSIVE" + (" (underpowered)" if under else "")


def residual_fraction(g, e, gc, ec):
    """(1 - g) / (1 - gc) with a delta-method error (no covariance term)."""
    f = (1 - g) / (1 - gc)
    return float(f), float(np.hypot(e, abs(f) * ec) / abs(1 - gc))     # no 0/0 at g = 1 (review 007 r3)


def dust_reading(s, samp):
    k = lambda case, v, q: s.get(f"c1_v4d_{samp}_{case}_{v}_bprp{q}", np.nan)
    V = ("t1", "t2")
    zm = [k("map", v, "_z") for v in V]
    zl = [k("L", v, "_z") for v in V]
    z0 = [k("A0", v, "_z") for v in V]
    # precision bounds: se(map) <= 1.5 se(L) and <= 1.5 se(A0); se(A0) <= 1.5 se(L) (both FoVs)
    cap_m = all(k("map", v, "_err") <= SE_CAP * min(k("L", v, "_err"), k("A0", v, "_err")) for v in V)
    cap_0 = all(k("A0", v, "_err") <= SE_CAP * k("L", v, "_err") for v in V)
    # slope reduction (review 007 r3): in every FoV where the reference is significant, the new |slope| must be
    # below half the reference |slope| (map vs A0 for DUST EXPLAINS; A0 vs L for NOT DUST)
    red_m = all(abs(k("map", v, "")) < 0.5 * abs(k("A0", v, "")) for i, v in enumerate(V) if abs(z0[i]) >= 3)
    red_0 = all(abs(k("A0", v, "")) < 0.5 * abs(k("L", v, "")) for i, v in enumerate(V) if abs(zl[i]) >= 3)
    s[f"c1_v4d_{samp}_se_cap_map"], s[f"c1_v4d_{samp}_se_cap_A0"] = int(cap_m), int(cap_0)
    s[f"c1_v4d_{samp}_slope_reduced_map"], s[f"c1_v4d_{samp}_slope_reduced_A0"] = int(red_m), int(red_0)
    if not (np.all(np.isfinite(zm)) and np.all(np.isfinite(zl)) and np.all(np.isfinite(z0))):
        return "INFEASIBLE"
    if s.get(f"c1_v4d_{samp}_map_frac_out", 1.0) >= FRAC_OUT_MAX or \
            s.get(f"c1_v4d_{samp}_low_map_frac_out", 0.0) >= FRAC_OUT_MAX:
        return "INCONCLUSIVE (grid coverage)"
    if any(abs(z) >= 3 for z in zm):
        return "DUST DOES NOT EXPLAIN"
    if not any(abs(z) >= 3 for z in zl):
        return "INCONCLUSIVE (no colour dependence under L)"
    if all(abs(z) < 3 for z in z0) and cap_0 and red_0:
        return "NOT DUST (zero-dust relation already removes it)"
    if any(abs(z) >= 3 for z in z0) and cap_m and red_m:
        return "DUST EXPLAINS"
    return "INCONCLUSIVE"


def step_summary():
    ij = json.loads((ROOT / "results/c1_injection_fov_full.json").read_text())
    R = lambda v, b, q="mean": ij[f"c1_injfov_T3_resamp_g1_G2gsplit_{v}_{b}_{q}"]
    global PJ
    PJ = json.loads((ROOT / "results/c1_postfreeze.json").read_text())
    out = {}
    if (ROOT / OUT["dust"]).exists():
        df = pd.read_csv(ROOT / OUT["dust"], dtype={"source_id": "int64"})
        df = df[df.star_skipped == 0]
        s = {"c1_v4d_n_stars": int(len(df)), "c1_v4d_ebv_source": str(df.ebv_source.iloc[0]),
             "c1_v4d_n_meta_missing": int(df.meta_missing.sum())}
        for samp, x0 in (("all", df), ("hilat", df[df.b.abs() >= LOW_B])):
            s[f"c1_v4d_{samp}_n"] = int(len(x0))
            low = x0[(x0.b.abs() < LOW_B) | (x0.get("map_av", 0) > LOW_AV)]
            s[f"c1_v4d_{samp}_low_n"] = int(len(low))
            for case in ("map", "map103", "A0", "L"):
                if f"{case}_frac_out" in x0:
                    for tag, q in (("", x0), ("low_", low)):
                        q = q[q[f"{case}_frac_out"].notna()]     # review 007 r3: NaN rows out of both sums
                        if len(q):
                            s[f"c1_v4d_{samp}_{tag}{case}_frac_out"] = float(
                                (q[f"{case}_frac_out"] * q.n_tr_colour).sum() / q.n_tr_colour.sum())
                for v in (1, 2):                                 # czcc: second statistic, reported, never decides
                    col = f"{case}_czcc_g_{v}"
                    if col in x0:
                        rz = {bb: PJ[f"c1_pf_inj_resamp_g1_czcc_g_{v}_{bb}_mean"] for bb in pf.BANDS}
                        m, e, _ = ss.stack_deatt(x0, col, rz, PJ[f"c1_pf_inj_resamp_g1_czcc_g_{v}_all_mc_se"],
                                                 PJ[f"c1_pf_inj_resamp_g1_czcc_g_{v}_all_pull_sd_centred"])
                        s[f"c1_v4d_{samp}_{case}_czcc{v}_g"], s[f"c1_v4d_{samp}_{case}_czcc{v}_g_err"] = m, e
                for v in ("t1", "t2"):
                    col = f"{case}_gs_g_{v}"
                    if col not in x0:
                        continue
                    rmap = {bb: R(v, bb) for bb in pf.BANDS}
                    sl, se, z, n = regress(x0, col, rmap)
                    k = f"c1_v4d_{samp}_{case}_{v}"
                    s[k + "_bprp"], s[k + "_bprp_err"], s[k + "_bprp_z"], s[k + "_bprp_n"] = sl, se, z, n
                    m, e, _ = ss.stack_deatt(x0, col, rmap, R(v, "all", "mc_se"), R(v, "all", "pull_sd_centred"))
                    s[k + "_g"], s[k + "_g_err"], s[k + "_g_z1"] = m, e, (m - 1) / e
            s[f"c1_v4d_{samp}_reading_colour"] = dust_reading(s, samp)
            g = [s[f"c1_v4d_{samp}_map_{v}_g"] for v in ("t1", "t2")]
            e = [s[f"c1_v4d_{samp}_map_{v}_g_err"] for v in ("t1", "t2")]
            gc = [s[f"c1_v4d_{samp}_L_{v}_g"] for v in ("t1", "t2")]
            ec = [s[f"c1_v4d_{samp}_L_{v}_g_err"] for v in ("t1", "t2")]
            s[f"c1_v4d_{samp}_reading_c2"] = outcome(g, e, gc, ec)
            for i, v in enumerate(("t1", "t2")):
                s[f"c1_v4d_{samp}_{v}_residual_fraction"], s[f"c1_v4d_{samp}_{v}_residual_fraction_err"] = \
                    residual_fraction(g[i], e[i], gc[i], ec[i])
        # the primary dust reading is stated only if the |b| >= 20 deg sample does not contradict it
        rp, rh = s["c1_v4d_all_reading_colour"], s["c1_v4d_hilat_reading_colour"]
        s["c1_v4d_reading_colour"] = rp if not (rp == "DUST EXPLAINS" and rh == "DUST DOES NOT EXPLAIN") else \
            "INCONCLUSIVE (|b| >= 20 deg sample contradicts)"
        (ROOT / "results/c1_v4_dust.json").write_text(json.dumps(s, indent=2))
        out.update(s)
    rvp, rvi = ROOT / OUT["rvs"], ROOT / OUT["rvsinj"]
    if rvp.exists() and (not rvi.exists() or rvi.stat().st_size < 5):
        # after the freeze (2026-12-19 14:05 IST): reporting only. No star passed the cuts, so nothing was injected;
        # record the frozen INFEASIBLE outcome with the counts instead of failing on an empty injection file
        rv = pd.read_csv(rvp, dtype={"source_id": "int64"})
        s = {"c1_v4r_n_stars": int((rv.star_skipped == 0).sum()), "c1_v4r_feasible": 0,
             "c1_v4r_all_reading": "INFEASIBLE", "c1_v4r_hilat_reading": "INFEASIBLE",
             "c1_v4r_n_stars_in_ap_rvs_epoch": int((rv.skip_reason != "not in ap_rvs_epoch").sum()),
             "c1_v4r_skip_reasons": rv.loc[rv.star_skipped == 1, "skip_reason"].str.replace(r"^\d+ ", "N ", regex=True)
             .value_counts().to_dict()}
        for c in ("rvs_n_raw", "rvs_n_cut", "rvs_n_unmatched", "rvs_n_nonfinite", "rvs_n_used"):
            if c in rv:
                s[f"c1_v4r_epochs_{c[6:]}"] = int(rv[c].fillna(0).sum())
        (ROOT / "results/c1_v4_rvs.json").write_text(json.dumps(s, indent=2, default=str))
        out.update(s)
    elif rvi.exists():
        rv = pd.read_csv(ROOT / OUT["rvs"], dtype={"source_id": "int64"})
        D = pd.read_csv(ROOT / OUT["rvsinj"], dtype={"source_id": "int64"})
        froz = pd.read_csv(ROOT / pf.FITS, dtype={"source_id": "int64"})
        ok0 = rv[rv.star_skipped == 0]
        ok1 = ok0[ok0.frac_clamped <= MAX_CLAMPED]
        has_cens = set(D.loc[D["mode"] == "cens", "source_id"])
        ok = ok1[ok1.source_id.isin(has_cens)]           # review 007 r3: every primary star has its own "cens" rows
        s = {"c1_v4r_n_stars": int(len(ok)), "c1_v4r_n_clamped_out": int(len(ok0) - len(ok1)),
             "c1_v4r_n_no_cens_truth": int(len(ok1) - len(ok)),
             "c1_v4r_skip_reasons": rv.loc[rv.star_skipped == 1, "skip_reason"]
             .str.split(" ").str[-2:].str.join(" ").value_counts().to_dict(),
             "c1_v4r_n_hot_covered": int(ok.hot_covered.sum())}
        for c in ("rvs_n_raw", "rvs_n_cut", "rvs_n_unmatched", "rvs_n_nonfinite", "rvs_n_used"):
            if c in rv:
                s[f"c1_v4r_epochs_{c[6:]}"] = int(rv[c].fillna(0).sum())

        def ratio(mode, gt, col, ids):
            Dm = D[(D["mode"] == mode) & (D.g_true == gt) & D.source_id.isin(ids)]
            per = np.array([pf._ivs(sd, col) for _, sd in Dm.groupby("draw")]) if col in Dm else np.array([])
            per = per[np.isfinite(per)]
            return (float(per.mean()), float(per.std(ddof=1) / np.sqrt(len(per)))) if len(per) > 1 else (np.nan, np.nan)

        def calib(x, col, mode="cens"):
            r, rmc = ratio(mode, 1.0, col, x.source_id)
            m, e, _ = ss.stack_deatt(x, col, {bb: r for bb in pf.BANDS}, rmc, np.nan)
            return m, e, r, rmc

        def colour_ref(x, v):
            fr = froz[froz.source_id.isin(x.source_id)]
            return ss.stack_deatt(fr, f"gs_g_{v}", {bb: R(v, bb) for bb in pf.BANDS}, R(v, "all", "mc_se"),
                                  R(v, "all", "pull_sd_centred"))[:2]

        for samp, x0 in (("all", ok), ("hilat", ok[ok.b.abs() >= LOW_B])):
            s[f"c1_v4r_{samp}_n"] = int(len(x0))
            s[f"c1_v4r_{samp}_feasible"] = int(len(x0) >= 50)   # review 007 r3: each sample its own feasibility
            if len(x0) < 5:
                s[f"c1_v4r_{samp}_reading"] = "INFEASIBLE"
                continue
            g, e, gc, ec, leak, cens = [], [], [], [], False, False
            for v in ("t1", "t2"):
                k = f"c1_v4r_{samp}_{v}"
                m, er, rc, rcm = calib(x0, f"gs_g_{v}")
                r0, r0m = ratio("cens", 0.0, f"gs_g_{v}", x0.source_id)
                rf, rfm = ratio("fit", 1.0, f"gs_g_{v}", x0.source_id)
                s[k + "_ratio_cens"], s[k + "_ratio_cens_mc_se"] = rc, rcm
                s[k + "_ratio_fit"], s[k + "_ratio_fit_mc_se"] = rf, rfm
                s[k + "_null_g0_mean"], s[k + "_null_g0_mc_se"] = r0, r0m
                leak = leak or (np.isfinite(r0) and abs(r0) > 3 * r0m)
                s[k + "_g"], s[k + "_g_err"], s[k + "_g_z1"] = m, er, (m - 1) / er
                s[k + "_g_fitcal"], s[k + "_g_fitcal_err"] = calib(x0, f"gs_g_{v}", "fit")[:2]
                mc_, ec_ = colour_ref(x0, v)
                s[k + "_colour_g"], s[k + "_colour_g_err"] = mc_, ec_
                s[k + "_residual_fraction"], s[k + "_residual_fraction_err"] = residual_fraction(m, er, mc_, ec_)
                # hot-coverage check (review 007 r3): each subset calibrated with ITS OWN "cens" ratio, and compared
                # as (calibrated g_t - colour-based g_t of the same stars), so a G-band mix difference cancels
                hc, hu = x0[x0.hot_covered == 1], x0[x0.hot_covered == 0]
                if len(hc) >= 5 and len(hu) >= 5:
                    dd = {}
                    for tag, q in (("covered", hc), ("uncovered", hu)):
                        mq, eq_ = calib(q, f"gs_g_{v}")[:2]
                        cq, ecq = colour_ref(q, v)
                        dd[tag] = (mq - cq, float(np.hypot(eq_, ecq)))
                        s[k + f"_hot_{tag}_g"], s[k + f"_hot_{tag}_minus_colour"] = mq, mq - cq
                    s[k + "_hot_diff_z"] = (dd["covered"][0] - dd["uncovered"][0]) / np.hypot(dd["covered"][1],
                                                                                             dd["uncovered"][1])
                    cens = cens or abs(s[k + "_hot_diff_z"]) >= 3
                # czcc: second statistic (reported, never decides), calibrated with the same "cens" injection
                vz = v[1]
                mz, ez, _, _ = calib(x0, f"czcc_g_{vz}")
                s[f"c1_v4r_{samp}_czcc{vz}_g"], s[f"c1_v4r_{samp}_czcc{vz}_g_err"] = mz, ez
                g.append(m); e.append(er); gc.append(mc_); ec.append(ec_)
            rd = outcome(g, e, gc, ec)
            if not s[f"c1_v4r_{samp}_feasible"]:
                rd = "INFEASIBLE"
            elif leak:
                rd = "INCONCLUSIVE (null injection leaks)"
            elif cens:
                rd = "INCONCLUSIVE (phase censoring)"
            s[f"c1_v4r_{samp}_reading"] = rd
        bright = ok[ok.band == "12-13"]
        for v in ("t1", "t2"):                           # order-2 sensitivity with its own [12,13) order-2 injection
            if "o2_gs_g_" + v in bright and len(bright) >= 5:
                r, rmc = ratio("o2", 1.0, f"gs_g_{v}", bright.source_id)
                m, er, _ = ss.stack_deatt(bright, f"o2_gs_g_{v}", {bb: r for bb in pf.BANDS}, rmc, np.nan)
                s[f"c1_v4r_o2_12-13_{v}_g"], s[f"c1_v4r_o2_12-13_{v}_g_err"], s[f"c1_v4r_o2_12-13_{v}_ratio"] = m, er, r
        (ROOT / "results/c1_v4_rvs.json").write_text(json.dumps(s, indent=2, default=str))
        out.update(s)
    print({k: v for k, v in out.items() if "reading" in k or k.endswith(("_n_stars", "feasible"))}, flush=True)


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=("dust", "rvs", "rvsinj", "summary", "all"), nargs="?", default="all")
    ap.add_argument("--procs", type=int, default=4)
    a = ap.parse_args()
    if a.step in ("dust", "all"):
        step_dust(a.procs)
    if a.step in ("rvs", "all"):
        step_rvs(a.procs)
    if a.step in ("rvsinj", "all"):
        step_rvs(a.procs, inj_too=True)
    if a.step in ("summary", "all"):
        step_summary()
