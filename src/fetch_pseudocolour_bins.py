"""fetch_pseudocolour_bins.py: catalogue check (audit 2026-12-23), no epoch data. DR4 solves every star's colour again from its positions with colour_factor_al (pseudocolour). For stars that were measured with the
default colour (nu_eff = 1.43) the pseudocolour must bring back the true colour if the column is the full response of a position to a wrong colour. Means per 0.1 mag of BP - RP, for default-colour stars and for stars
measured with their own colour (reference), 13.2 <= G < 16, computed by the archive in slices of random_index. -> data/raw/pseudocolour_bins.csv (+ manifest). Usage: python src/fetch_pseudocolour_bins.py"""
import sys
import time
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fetch_c1_rrl_full import rows  # noqa: E402
from gaia_tap import TAP, tap_async  # noqa: E402
from manifest import write_manifest  # noqa: E402

OUT = Path(__file__).resolve().parent.parent / "data/raw/pseudocolour_bins.csv"
Q = """SELECT ROUND(bp_rp * 10) AS c10, COUNT(*) AS n, AVG(bp_rp) AS bp_rp, AVG(nu_eff_used_in_astrometry) AS nu_used, AVG(pseudocolour) AS pc, AVG(pseudocolour * pseudocolour) AS pc2, AVG(pseudocolour_error) AS pc_err,
  AVG(phot_g_mean_mag) AS g
FROM gaiadr4.gaia_source WHERE random_index BETWEEN {a} AND {b} AND phot_g_mean_mag >= 13.2 AND phot_g_mean_mag < 16 AND bp_rp > -0.3 AND bp_rp < 4 AND ruwe < 1.2 AND ipd_frac_multi_peak <= 1
  AND astrometric_params = 95 AND nu_eff_used_in_astrometry {sel} GROUP BY ROUND(bp_rp * 10)"""
SEL = {"default": ("BETWEEN 1.42999 AND 1.43001", 200_000_000, 5), "own": ("NOT BETWEEN 1.42999 AND 1.43001", 6_000_000, 1)}


def main():
    got = []
    for k, (sel, step, n) in SEL.items():
        for i in range(n):
            t0 = time.time()
            g = rows(tap_async(Q.format(a=i * step, b=(i + 1) * step - 1, sel=sel), poll=5))
            print(k, i, len(g), "bins,", int(g.n.sum()), "stars,", round(time.time() - t0), "s", flush=True)
            got.append(g.assign(group=k, slice=i))
            pd.concat(got).to_csv(OUT, index=False)
            time.sleep(4)
    write_manifest("pseudocolour_bins", service=TAP, query={"q": Q, "sel": {k: v[0] for k, v in SEL.items()}}, output_files=[OUT], n_rows=len(pd.concat(got)), notes="audit 2026-12-23; aggregated by the archive")


if __name__ == "__main__":
    main()
