"""v5_common.py: sample and freeze guard shared by fetch_v5_epochs.py and c1_v5.py (QUESTION.md, Version 5)."""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
CANDS, SAMPLE, PARTS = "data/raw/v5_cep_candidates.csv", "data/derived/c1_v5_sample.csv", "data/raw/v5_epoch_parts"
BLEND = "data/raw/v5_blend_meta.csv"
CLOUDS = {"LMC": (81.28, -69.78), "SMC": (13.16, -72.80)}      # circle centres of src/fetch_v5_cepheid_meta.py
BINS = (("14.5-16", 14.5, 16.0), ("16-17", 16.0, 17.0), ("12-14.5", 12.0, 14.5))
MARK = "### FROZEN VERSION 5"


def frozen():
    return any(ln.startswith(MARK) for ln in (ROOT / "QUESTION.md").read_text(encoding="utf-8").splitlines())


def require_frozen():
    if not frozen():
        raise SystemExit("Version 5 is not frozen yet (no '" + MARK + "' line in QUESTION.md). Nothing done.")


def sample():
    c = pd.read_csv(ROOT / CANDS, dtype={"source_id": "int64"})
    c["nss_types"] = c.nss_types.fillna("")
    s = c[(c.type_best_classification == "DCEP") & (c.peak_to_peak_g > 0.4) & c.region.isin(list(CLOUDS)) & (c.n_neighbours_3as == 0) &
          (c.nss_types == "") & (c.mode_best_classification != "MULTI") & (c.astrometric_params == 95) & c.nu_eff_used_in_astrometry.notna() & (c.int_average_g >= 12) &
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
    f = ROOT / BLEND
    if f.exists():      # extra BP + RP light from neighbours: flux excess (BP + RP) / G minus its colour trend (review 009, findings 1 and 7)
        b = pd.read_csv(f, dtype={"source_id": "int64"}).set_index("source_id").reindex(s.source_id)
        ex = ((b.phot_bp_mean_flux + b.phot_rp_mean_flux) / b.phot_g_mean_flux).to_numpy()
        c0, x = np.ones(len(s), bool), s.bp_rp.to_numpy()
        for _ in range(5):
            q = np.polyfit(x[c0], ex[c0], 2)
            r = ex - np.polyval(q, x)
            c0 = np.abs(r) < 3 * 1.4826 * np.median(np.abs(r[c0]))
        s["excess_resid"] = r
        s["n_blended_tr"] = sum(b[f"phot_{k}_n_{m}_transits"] for k in ("bp", "rp") for m in ("blended", "contaminated")).to_numpy()
    s = s.sort_values(["band", "random_index"])
    s["frac_rank"] = (s.groupby("band").cumcount() + 0.5) / s.groupby("band").source_id.transform("size")
    # primary first, all four cells progressing at the same relative pace, so a partial download is representative
    return s.sort_values(["primary", "frac_rank"], ascending=[False, True]).reset_index(drop=True)
