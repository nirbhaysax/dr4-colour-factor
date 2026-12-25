"""fetch_v5_cepheid_meta.py: metadata-only sizing query for Version 5 (Cepheids). NO epoch data, no positions over time.

1. gaiadr4.vari_cepheid x gaia_source: peak_to_peak_g > 0.3, 6 <= int_average_g < 17 (all types)
2. NSS membership with solution type; 3. other DR4 sources within 3 arcsec (as fetch_c1_rrl_full.py)
Regions (written before the query; angular distance from the centre): LMC (81.28, -69.78) < 10 deg; SMC (13.16, -72.80) < 7 deg;
M31 (10.68, +41.27) < 3 deg; M33 (23.46, +30.66) < 1.5 deg; everything else = "MW".
Each step is cached, so a rerun resumes. Output: data/raw/v5_cep_candidates.csv (+ manifest).
Run from the repo root:  python src/fetch_v5_cepheid_meta.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import killtest_sample as ks  # noqa: E402
import neighbours_box as nb  # noqa: E402
from fetch_c1_rrl_full import rows  # noqa: E402
from gaia_tap import TAP, tap_async  # noqa: E402
from manifest import write_manifest  # noqa: E402

RAW = Path("data/raw")
S1, S2, S3, OUT = (RAW / f for f in ("v5_cep_step1.csv", "v5_cep_step2.csv", "v5_cep_step3.csv", "v5_cep_candidates.csv"))
REGIONS = {"LMC": (81.28, -69.78, 10.0), "SMC": (13.16, -72.80, 7.0), "M31": (10.68, 41.27, 3.0), "M33": (23.46, 30.66, 1.5)}
Q1 = """SELECT c.source_id, c.type_best_classification, c.mode_best_classification, c.multi_mode_best_classification, c.pf, c.p1_o,
  c.int_average_g, c.int_average_bp, c.int_average_rp, c.peak_to_peak_g, c.peak_to_peak_bp, c.peak_to_peak_rp, c.metallicity,
  c.num_clean_epochs_g, c.num_clean_epochs_bp, c.num_clean_epochs_rp,
  g.random_index, g.ra, g.dec, g.l, g.b, g.parallax, g.parallax_error, g.phot_g_mean_mag, g.bp_rp, g.ruwe,
  g.ipd_frac_multi_peak, g.ipd_frac_odd_win, g.nu_eff_used_in_astrometry, g.astrometric_params, g.astrometric_matched_transits
FROM gaiadr4.vari_cepheid AS c JOIN gaiadr4.gaia_source AS g ON g.source_id = c.source_id
WHERE c.peak_to_peak_g > 0.3 AND c.int_average_g >= 6 AND c.int_average_g < 17"""
CUT = "c.peak_to_peak_g > 0.3 AND c.int_average_g >= 6 AND c.int_average_g < 17"
QN = {t: f"SELECT n.source_id, {st} AS st FROM gaiadr4.{t} AS n JOIN gaiadr4.vari_cepheid AS c ON n.source_id = c.source_id WHERE {CUT}"
      for t, st in (("nss_two_body_orbit", "n.solution_type"), ("nss_acceleration_astro", "n.solution_type"), ("nss_vim_fl", "'VIM'"))}


def main():
    if not S1.exists():
        S1.write_bytes(tap_async(Q1, poll=5))
    c = pd.read_csv(S1, dtype={"source_id": "int64"})
    print("step 1:", len(c), "Cepheids", flush=True)
    if not S2.exists():
        got = []
        for t, q in QN.items():
            got.append(rows(tap_async(q, poll=5)).assign(table=t))
        pd.concat(got).to_csv(S2, index=False)
    n = pd.read_csv(S2, dtype={"source_id": "int64"})
    print("step 2:", n.groupby(["table", "st"]).size().to_dict(), flush=True)
    want = c[(c.type_best_classification == "DCEP") & (c.peak_to_peak_g > 0.4)]
    if not nb.run(want, S3):
        return
    d = pd.read_csv(S3, dtype={"source_id": "int64"})
    c = c.merge(d, on="source_id", how="left", validate="1:1")
    c["nss_types"] = c.source_id.map(n.groupby("source_id").st.agg(lambda x: "|".join(sorted(set(map(str, x)))))).fillna("")
    reg = np.full(len(c), "MW", dtype=object)
    for k, (ra, dec, rad) in REGIONS.items():
        reg[ks.sep_arcsec(ra, dec, c.ra.to_numpy(), c.dec.to_numpy()) < rad * 3600] = k
    c["region"] = reg
    c.to_csv(OUT, index=False)
    write_manifest("v5_cep_candidates", service=TAP, output_files=[OUT], n_rows=len(c),
                   query={"q1": Q1, "nss": QN, "neighbours": "src/neighbours_box.py query(), 300 stars per job"},
                   notes="Version 5 sizing, metadata only: no epoch data fetched")
    print("DONE", c.groupby(["region", "type_best_classification"]).size().to_dict(), flush=True)


if __name__ == "__main__":
    main()
