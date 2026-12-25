"""neighbours_box.py: other DR4 sources within 3 arcsec, asked for in a small box round each star, so no reply can come near the
archive's silent row limit (50,000 rows, found 2026-12-22: whole level-12 pixels in crowded fields were cut off without a warning)."""
import time

import numpy as np
import pandas as pd

import killtest_sample as ks
from fetch_c1_rrl_full import HPX_SHIFT, rows
from gaia_tap import tap_async
from healpix_nested import cone_pixels

ROW_GUARD, RAD, BOX = 20000, 3.0, 3.3   # arcsec


def query(ch):
    out = []
    for ra, dec in zip(ch.ra, ch.dec):
        d, r = BOX / 3600, BOX / 3600 / np.cos(np.deg2rad(dec))
        assert r < ra < 360 - r, "box would cross RA 0"
        for p in cone_pixels(ra, dec, BOX * 1.5):
            out.append(f"(source_id BETWEEN {p * HPX_SHIFT} AND {(p + 1) * HPX_SHIFT - 1} AND ra BETWEEN {ra - r:.7f} AND {ra + r:.7f} "
                       f"AND dec BETWEEN {dec - d:.7f} AND {dec + d:.7f})")
    return "SELECT source_id, ra, dec, phot_g_mean_mag FROM gaiadr4.gaia_source WHERE " + " OR ".join(out)


def run(want, path, max_s=120, batch=300):
    """Appends to path; returns True when every star of want is done."""
    done = set(pd.read_csv(path, dtype={"source_id": "int64"}).source_id) if path.exists() else set()
    todo, t0 = want[~want.source_id.isin(done)], time.time()
    for i in range(0, len(todo), batch):
        if time.time() - t0 > max_s:
            print(f"{len(todo) - i} stars to do; rerun to go on", flush=True)
            return False
        ch = todo.iloc[i:i + batch]
        g = rows(tap_async(query(ch), poll=4))
        assert len(g) < ROW_GUARD, "reply near the row limit"
        assert set(ch.source_id) <= set(g.source_id), "every star must at least match itself"
        r = []
        for sid, ra, dec in zip(ch.source_id, ch.ra, ch.dec):
            x = g[g.source_id != sid]
            sp = ks.sep_arcsec(ra, dec, x.ra.to_numpy(), x.dec.to_numpy())
            k = sp <= RAD
            r.append((sid, int(k.sum()), float(sp[k].min()) if k.any() else np.nan,
                      float(x.phot_g_mean_mag.to_numpy()[k].min()) if k.any() else np.nan))
        pd.DataFrame(r, columns=["source_id", "n_neighbours_3as", "nearest_as", "brightest_g"]).to_csv(
            path, mode="a", header=not path.exists(), index=False)
        time.sleep(3)
    return True
