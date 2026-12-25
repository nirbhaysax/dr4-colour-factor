"""killtest_sample.py: sample cuts of the kill test (QUESTION.md v1.1 "Sample cuts" + amendments b and d).

Used by src/fetch_killtest_sample.py (download order and stopping rule) and by the sample freeze.
Rules below are fixed before any kill-test epoch data were downloaded (2026-12-15).

Frozen rules (QUESTION.md):
  C1  Plavin et al. 2022 jet PA with e_PA < 10 deg; VLBI position from RFC 2026d.
  C2  Gaia DR4 counterpart within 1 arcsec of the VLBI position, with epoch astrometry and photometry.
  C3  >= 30 transits with valid AL astrometry and G flux (here: clean-epoch rule of amendment c; a transit
      counts if it passes transit_ok, has >= 1 AF CCD that is used_by_agis_al, ccd_ok and finite, and its
      g_flux passes epoch_flags.clean_flux).
  C4  Variability (v1.1): Q95/Q5 of the cleaned G flux >= 2, with >= 3 transits in both the brightest and the
      faintest flux quartile; flux from epoch_flags.clean_flux(ph, ok_transits=<astrometric transit_ok ids>)
      (amendment d point 6; review 002 r4 minor 2).
  X1  No other Gaia DR4 source within 2 arcsec of the counterpart.
  X2  High ipd_frac_multi_peak excluded. QUESTION.md says "threshold recorded at Step 0", but Step 0 did not
      record one. Claude's pick (2026-12-15, before any kill-test data): exclude ipd_frac_multi_peak > 2 (%),
      the value commonly used to clean Gaia samples of resolved doubles. Transit-level multipeak is excluded
      by the clean-epoch rule anyway.
  X3  Median G >= 13.5 (median of the epoch g_mag over the transits counted in C3).
  X5  A DR4 source that is the counterpart of more than one VLBI source (RFC components such as J0134-093A/B/D/E)
      is excluded: its jet PA is ambiguous. Claude's pick, 2026-12-15, after the cross-match, before epoch data.
  X4  J1058+0133 and J1824+5651 (Plavin 2026's showcase sources) are not in the primary sample (amendment b
      point 3); the secondary sample = primary + those of the two that pass C1-C4, X1-X3.
  Selection: the 30 brightest by median G that pass. Minimum 20; if fewer pass once every candidate has been
      examined, C4's ratio is relaxed to 1.5 and that is recorded.
  Flags (reported, not cuts): host galaxy (qso_candidates host_galaxy_flag / host_galaxy_detected), transits
      whose window class g_class differs from the source's most common one, transits with gated AF CCDs.

Download order and stopping rule (implementation; Claude's pick, 2026-12-15, before any epoch data):
  Candidates = pass C1, C2 (catalogue flags), X1, X2 at catalogue level, phot_g_mean_mag >= 12.5 (0.5 mag margin
  below the median-G cut, since a flaring source's mean-flux G is brighter than its median G). Download in
  order of catalogue phot_g_mean_mag, brightest first. Stop when >= 30 non-showcase sources pass and the next
  candidate's phot_g_mean_mag is fainter than the 30th passing source's median G + 0.3 mag; if that never
  happens, every candidate is downloaded.
"""
import numpy as np
import pandas as pd

import epoch_flags
import pc1_refit

SHOWCASE = ("J1058+0133", "J1824+5651")
E_PA_MAX = 10.0
MATCH_AS, NEIGHBOUR_AS, SEARCH_AS = 1.0, 2.0, 3.0
MULTI_PEAK_MAX = 2.0
G_MEDIAN_MIN = 13.5
G_CAT_MIN_DOWNLOAD = 12.5
MIN_TRANSITS = 30
RATIO_MIN, RATIO_RELAXED = 2.0, 1.5
N_TARGET, N_MIN = 30, 20
STOP_MARGIN_MAG = 0.3


def sep_arcsec(ra1, dec1, ra2, dec2):
    a1, d1, a2, d2 = map(np.deg2rad, (ra1, dec1, ra2, dec2))
    h = np.sin((d2 - d1) / 2) ** 2 + np.cos(d1) * np.cos(d2) * np.sin((a2 - a1) / 2) ** 2
    return np.degrees(2 * np.arcsin(np.sqrt(np.clip(h, 0, 1)))) * 3600


def counterparts(xm):
    """xm: one row per (VLBI source, DR4 source within SEARCH_AS) with columns name, source_id, ra, dec,
    sep_as. Returns one row per VLBI source with a DR4 source within MATCH_AS: the nearest one, the number
    within 1 arcsec and the number of OTHER DR4 sources within NEIGHBOUR_AS of the counterpart (X1)."""
    out = []
    for name, g in xm.groupby("name"):
        near = g[g.sep_as <= MATCH_AS].sort_values("sep_as")
        if near.empty:
            continue
        c = near.iloc[0]
        others = g[g.source_id != c.source_id]
        d = sep_arcsec(c.ra, c.dec, others.ra.to_numpy(), others.dec.to_numpy()) if len(others) else np.array([])
        out.append({"name": name, "source_id": int(c.source_id), "sep_as": float(c.sep_as),
                    "n_within_1as": int(len(near)), "n_neighbours_2as": int((d <= NEIGHBOUR_AS).sum()),
                    "nearest_neighbour_as": float(d.min()) if len(d) else np.nan})
    return pd.DataFrame(out)


def _truthy(s):
    return s.astype(str).str.strip().str.lower().isin(("true", "t", "1", "1.0", "yes"))


def candidates(cp, cat):
    """cp from counterparts(); cat: catalogue columns by source_id (fetch step 3). Adds pre-download cut
    columns and the download order."""
    df = cp.merge(cat, on="source_id", how="left")
    df["cut_x1_neighbour"] = df.n_neighbours_2as == 0
    df["cut_x2_multipeak"] = df.ipd_frac_multi_peak.fillna(np.inf) <= MULTI_PEAK_MAX
    df["cut_c2_epoch_products"] = _truthy(df.has_epoch_astrometry) & _truthy(df.has_epoch_photometry)
    df["cut_gcat_download"] = df.phot_g_mean_mag.fillna(-np.inf) >= G_CAT_MIN_DOWNLOAD
    df["cut_x5_unique_vlbi"] = ~df.source_id.duplicated(keep=False)
    df["showcase"] = df.name.isin(SHOWCASE)
    df["candidate"] = df.cut_x5_unique_vlbi & df.cut_x1_neighbour & df.cut_x2_multipeak & df.cut_c2_epoch_products & df.cut_gcat_download
    df = df.sort_values(["phot_g_mean_mag", "source_id"]).reset_index(drop=True)
    df["download_rank"] = np.where(df.candidate, df.candidate.cumsum(), -1)
    return df


def epoch_cuts(tr, ph):
    """One source's epoch astrometry (rows per transit) and photometry (indexed by transit_id) -> C3, C4, X3
    values and flags. Uses exactly the clean-epoch rule and clean_flux(ok_transits=...) of the controls."""
    d = pc1_refit.ccd_table(tr)
    good = d["used"] & d["ccd_ok"] & d["transit_ok"] & np.isfinite(d["w"]) & np.isfinite(d["sigma"]) & np.isfinite(d["cf"])
    ok_tids = np.unique(d.loc[d["transit_ok"], "transit_id"])               # astrometric transit rule
    astro_tids = np.unique(d.loc[good, "transit_id"])                       # ... with >= 1 usable AF CCD
    flux = epoch_flags.clean_flux(ph, ok_transits=ok_tids)                 # amendment d point 6
    use = flux[flux.index.isin(astro_tids)]
    n = int(len(use))
    out = {"n_transits_astro_ok": int(len(astro_tids)), "n_transits_flux_ok": int(len(flux)), "n_transits_c3": n}
    if n >= 4:
        q5, q25, q75, q95 = np.percentile(use, [5, 25, 75, 95])
        g = ph.loc[use.index, "g_mag"].astype(float)
        out.update({"flux_ratio_q95_q5": float(q95 / q5), "n_bottom_quartile": int((use <= q25).sum()),
                    "n_top_quartile": int((use >= q75).sum()), "median_g": float(np.nanmedian(g))})
    else:
        out.update({"flux_ratio_q95_q5": np.nan, "n_bottom_quartile": 0, "n_top_quartile": 0, "median_g": np.nan})
    gc = tr.set_index("transit_id").loc[lambda t: t.index.isin(use.index), "g_class"]
    mode = gc.mode().iloc[0] if len(gc) else np.nan
    gates = tr.set_index("transit_id").loc[lambda t: t.index.isin(use.index), "gates"]
    n_gated = int(sum((epoch_flags.parse_int_array(s)[1:10] > 0).any() for s in gates))
    out.update({"g_class_mode": mode, "n_transits_other_g_class": int((gc != mode).sum()),
                "n_transits_gated": n_gated})
    return out


def passes(row, ratio_min=RATIO_MIN):
    return bool(row["n_transits_c3"] >= MIN_TRANSITS and row["flux_ratio_q95_q5"] >= ratio_min
                and row["n_bottom_quartile"] >= 3 and row["n_top_quartile"] >= 3 and row["median_g"] >= G_MEDIAN_MIN)


def enough(done, next_gcat, ratio_min=RATIO_MIN):
    """Stopping rule. done: rows already examined (with epoch_cuts columns and 'showcase')."""
    p = done[done.apply(passes, axis=1, ratio_min=ratio_min) & ~done.showcase]
    if len(p) < N_TARGET:
        return False
    g30 = np.sort(p.median_g.to_numpy())[N_TARGET - 1]
    return bool(next_gcat > g30 + STOP_MARGIN_MAG)


def select(examined, all_examined):
    """Primary (30 brightest passing, showcase excluded) and secondary (primary + passing showcase).
    all_examined: True when every candidate was downloaded (needed before relaxing C4)."""
    ratio = RATIO_MIN
    ok = examined.apply(passes, axis=1, ratio_min=ratio)
    if (ok & ~examined.showcase).sum() < N_MIN and all_examined:
        ratio = RATIO_RELAXED
        ok = examined.apply(passes, axis=1, ratio_min=ratio)
    p = examined[ok & ~examined.showcase].sort_values(["median_g", "source_id"]).head(N_TARGET)
    s = pd.concat([p, examined[ok & examined.showcase]])
    return p, s, ratio
