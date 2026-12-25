"""fetch_static_meta.py: metadata only (no epoch data) for the Version 6 draft (QUESTION.md): constant stars that DR4 measured with the default colour nu_eff = 1.43 um^-1.
1. gaia_source in random sky patches (HEALPix level 4, order fixed by a seed; whole patches lie together on ESA's disks, slices of random_index do not and hit the 60 s limit): default colour, 13.2 <= G < 16.5, BP - RP known and blue (nu >= 1.53) or red (nu <= 1.33), quality cuts; 2. NSS membership; 3. other sources within 3 arcsec.
Each step is cached; rerun to go on. Output: data/raw/static_candidates.csv (+ manifest). Usage: python src/fetch_static_meta.py"""
import math
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import neighbours_box as nb  # noqa: E402
from fetch_c1_rrl_full import rows  # noqa: E402
from gaia_tap import TAP, tap_async  # noqa: E402
from manifest import write_manifest  # noqa: E402

RAW = Path(__file__).resolve().parent.parent / "data/raw"
DONE = RAW / "static_step1_patches.txt"
S1, S2, S3, OUT = (RAW / f for f in ("static_step1.csv", "static_step2.csv", "static_step3.csv", "static_candidates.csv"))
STEP, NEED = 4, {"blue": 350, "red": 250}                              # patches per query; stars wanted before steps 2 and 3 (only 1 in 8 is isolated: 9 of the first 75 blue)
ORDER = np.random.default_rng(20261223).permutation(3072)
C_OF = lambda nu: math.tan((1.76 - nu) * math.pi / 1.61) / 0.531          # BP - RP at nu_eff (Lindegren's formula)
Q1 = """SELECT source_id, ra, dec, l, b, random_index, phot_g_mean_mag, bp_rp, ruwe, ipd_frac_multi_peak, ipd_frac_odd_win, nu_eff_used_in_astrometry, pseudocolour, pseudocolour_error,
  parallax, parallax_error, astrometric_params, astrometric_matched_transits, astrometric_excess_noise, phot_variable_flag, blended, unreliable_astrometry
FROM gaiadr4.gaia_source WHERE ({ranges}) AND phot_g_mean_mag >= 13.2 AND phot_g_mean_mag < 16.5
  AND nu_eff_used_in_astrometry BETWEEN 1.42999 AND 1.43001 AND (bp_rp <= {blue:.4f} OR bp_rp >= {red:.4f})"""
NSS = ("nss_two_body_orbit", "nss_acceleration_astro", "nss_vim_fl")


def good(c):
    t = lambda k: c[k].astype(str).str.lower().isin(("true", "t", "1"))
    return c[(c.astrometric_params == 95) & (c.ruwe < 1.2) & (c.ipd_frac_multi_peak <= 1) & ~t("blended") & ~t("unreliable_astrometry") & (c.phot_variable_flag.astype(str) != "VARIABLE") & (c.astrometric_matched_transits >= 40)]


def main(max_s=150):
    t0 = time.time()
    c = pd.read_csv(S1, dtype={"source_id": "int64"}) if S1.exists() else pd.DataFrame()
    while time.time() - t0 < max_s:
        a = int(DONE.read_text()) if DONE.exists() else 0
        r = " OR ".join(f"source_id BETWEEN {int(q) << 51} AND {((int(q) + 1) << 51) - 1}" for q in ORDER[a:a + STEP])
        g = rows(tap_async(Q1.format(ranges=r, blue=C_OF(1.53), red=C_OF(1.33)), poll=5))
        assert len(g) < 45000, "reply near the silent limit of 50,000 rows"
        g["patch_end"] = a + STEP
        DONE.write_text(str(a + STEP))
        c = pd.concat([c, g]) if len(c) else g
        c.to_csv(S1, index=False)
        k = good(c)
        n = {"blue": int((k.bp_rp < 1).sum()), "red": int((k.bp_rp > 1).sum())}
        print(f"{a + STEP} patches: {len(c)} with the default colour and a blue or red BP-RP; good: {n}; {time.time() - t0:.0f} s", flush=True)
        if all(n[q] >= NEED[q] for q in NEED):
            break
        time.sleep(4)
    else:
        print("time is up; rerun to go on")
        return
    k = good(c)
    k = pd.concat([k[k.bp_rp < 1].sort_values("random_index").head(NEED["blue"]), k[k.bp_rp > 1].sort_values("random_index").head(NEED["red"])])
    if not S2.exists():
        ids, got = ", ".join(map(str, k.source_id)), []
        for t in NSS:
            got.append(rows(tap_async(f"SELECT source_id FROM gaiadr4.{t} WHERE source_id IN ({ids})", poll=4)).assign(table=t))
            time.sleep(3)
        pd.concat(got).to_csv(S2, index=False)
    n = set(pd.read_csv(S2, dtype={"source_id": "int64"}).source_id)
    if not nb.run(k, S3):
        return
    d = pd.read_csv(S3, dtype={"source_id": "int64"})
    k = k.merge(d, on="source_id", how="left", validate="1:1")
    k["in_nss"] = k.source_id.isin(n)
    k["group"] = ["blue" if x < 1 else "red" for x in k.bp_rp]
    k["passes"] = ~k.in_nss & (k.n_neighbours_3as == 0)
    k.to_csv(OUT, index=False)
    write_manifest("static_candidates", service=TAP, query={"step1": Q1, "nss": NSS, "need": NEED, "step": STEP}, output_files=[S1, S2, S3, OUT], n_rows=len(k), notes="Version 6 draft; metadata only")
    print(k.groupby("group").passes.agg(["size", "sum"]))


if __name__ == "__main__":
    main()
