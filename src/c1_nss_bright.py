"""c1_nss_bright.py: review 005 finding 2. In the brightest bin (G 12-13) the NSS cut removes 252 of 462 candidates.
Compare the NSS-flagged candidates with the stars kept (passes = True), using only gaia_source / vari_rrlyrae columns
already in data/raw/c1_rrl_full_candidates.csv (no epoch data, no archive query): Mann-Whitney U (two-sided) and
medians for G, amplitude, BP-RP, metallicity, RUWE, period, nu_eff, matched transits; RRab fraction (finite pf).
Which NSS table each star is in needs the archive (after the epoch download: one request stream per host).
Output: results/c1_nss_bright.json. Run from the repo root:  python src/c1_nss_bright.py
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

ROOT = Path(__file__).resolve().parent.parent
COLS = ("int_average_g", "peak_to_peak_g", "bp_rp", "metallicity", "ruwe", "period", "nu_eff_used_in_astrometry",
        "astrometric_matched_transits")


def main():
    c = pd.read_csv(ROOT / "data/raw/c1_rrl_full_candidates.csv", dtype={"source_id": "int64"})
    c = c[c.band == "12-13"].copy()
    c["period"] = c.pf.where(np.isfinite(c.pf), c.p1_o)
    nss, kept = c[c.in_nss.astype(str) == "True"], c[c.passes.astype(str) == "True"]
    s = {"c1_nss_n_nss": int(len(nss)), "c1_nss_n_kept": int(len(kept)), "c1_nss_n_candidates": int(len(c))}
    for col in COLS:
        a, b = nss[col].dropna().to_numpy(float), kept[col].dropna().to_numpy(float)
        s[f"c1_nss_{col}_median_nss"], s[f"c1_nss_{col}_median_kept"] = float(np.median(a)), float(np.median(b))
        s[f"c1_nss_{col}_mw_p"] = float(mannwhitneyu(a, b, alternative="two-sided").pvalue)
    for lab, df in (("nss", nss), ("kept", kept)):
        s[f"c1_nss_frac_rrab_{lab}"] = float(np.isfinite(df.pf).mean())
        s[f"c1_nss_frac_ruwe_gt_1p4_{lab}"] = float((df.ruwe > 1.4).mean())
    (ROOT / "results/c1_nss_bright.json").write_text(json.dumps(s, indent=2))
    return s


if __name__ == "__main__":
    main()
