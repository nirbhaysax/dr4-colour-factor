"""check_colour_flags.py: did DR4 really use ONE colour per star, on every visit of the stars in the two final fits? (data check, 23 Dec 2026; no fit)
Reads transit_proc_flags of the epoch astrometry (bits as in the DR4 documentation, Sect. 25.3.1, table epoch_astrometry): bit 7 = a default colour, bit 8 = an epoch (transit-level) colour, bit 9 = a
single-parameter colour (nu_eff) was used to measure the image position. If bit 8 were set, Gaia would already have followed the star's colour on that visit, and colour_factor_al would look too large in our test.
Also checks that nu_eff_used_in_astrometry is the same on every visit of a star.
Needs numpy, pandas and the epoch data in data/raw/. Usage: python src/check_colour_flags.py -> results/colour_flags.json (about 40 s)"""
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
COLS = ["source_id", "transit_id", "transit_proc_flags", "nu_eff_used_in_astrometry"]


def stars(name):
    """The stars of the final fit: all RR Lyrae of the reduced file; the primary Cepheids (14.5 <= G < 17)."""
    sid = np.load(ROOT / f"data/derived/reduced_{name}.npz")["source_id"]
    if name == "cepheids":
        s = pd.read_csv(ROOT / "data/derived/c1_v5_sample.csv", dtype={"source_id": "int64"})
        sid = np.intersect1d(sid, s.loc[s["primary"].astype(str).isin(["1", "True"]), "source_id"])
    return sid


def check(name, parts):
    sid = stars(name)
    d = pd.concat([pd.read_csv(ROOT / f"data/raw/{parts}/{s}_astrometry.csv", usecols=COLS, dtype={"source_id": "int64", "transit_id": "int64"}) for s in sid], ignore_index=True)
    f = d["transit_proc_flags"].astype("int64").to_numpy() & 0xFFFF                 # stored as a signed 16-bit number
    bit = lambda n: (f >> n) & 1 == 1
    n_nu = d.groupby("source_id")["nu_eff_used_in_astrometry"].nunique()
    return {"stars": int(len(sid)), "visits": int(len(d)), "epoch_colour_visits": int(bit(8).sum()), "single_parameter_colour_visits": int(bit(9).sum()), "default_colour_visits": int(bit(7).sum()),
            "default_colour_stars": sorted(str(x) for x in d.loc[bit(7), "source_id"].unique()), "default_colour_nu_eff_used": sorted({round(float(x), 4) for x in d.loc[bit(7), "nu_eff_used_in_astrometry"]}),
            "stars_with_changing_nu_eff_used": int((n_nu != 1).sum())}


if __name__ == "__main__":
    o = {"rrl": check("rrl", "c1_full_epoch_parts"), "cepheids": check("cepheids", "v5_epoch_parts")}
    o["visits_total"] = o["rrl"]["visits"] + o["cepheids"]["visits"]
    o["epoch_colour_visits_total"] = o["rrl"]["epoch_colour_visits"] + o["cepheids"]["epoch_colour_visits"]
    (ROOT / "results/colour_flags.json").write_text(json.dumps(o, indent=1), encoding="utf-8")
    print(json.dumps(o, indent=1))
