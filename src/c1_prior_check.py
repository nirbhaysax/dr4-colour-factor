"""c1_prior_check.py: does the Gaussian prior on the pseudo-colour parameter change g or k? (review 003, finding 3(i))

Refits the 150 pilot stars with the primary colour (colour vs G, c1_colour.add_g_colour) and M_all (b, k, g), three
ways: ESA's prior sigma (0.085e-3, as everywhere else: "x1"), 100x looser ("x100") and no prior ("none"). The prior
is changed by wrapping flare_fit._block_gls for the duration of the fit (used by both the GLS and the REML noise fit).
Per-star results -> data/derived/c1_prior_check_fits.csv; stacks (as src/c1_pilot_colour.py) and per-star differences
-> results/c1_prior_check.json. The "x1" fit must reproduce G2_g / G2_k of results/c1_pilot_colour.json.
Run from the repo root:  python src/c1_prior_check.py
"""
import contextlib
import functools
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import c1_colour  # noqa: E402
import c1_fit  # noqa: E402
import c1_pilot  # noqa: E402
import flare_fit  # noqa: E402
from c1_pilot_colour import _par, _stack  # noqa: E402
from pc1_refit import COLOUR_PRIOR_SIGMA  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
PRIORS = {"x1": COLOUR_PRIOR_SIGMA, "x100": 100 * COLOUR_PRIOR_SIGMA, "none": None}
_ORIG = flare_fit._block_gls


@contextlib.contextmanager
def colour_prior(sigma):
    """Use prior sigma `sigma` (None = no prior) in every GLS of flare_fit and c1_fit inside the block."""
    patched = functools.partial(_ORIG, prior_sigma=sigma)
    flare_fit._block_gls, c1_fit._block_gls = patched, patched
    try:
        yield
    finally:
        flare_fit._block_gls, c1_fit._block_gls = _ORIG, _ORIG


def one_star(meta):
    tr, ph = c1_pilot.load_star(meta.source_id)
    d, flux, nu_used, eps = c1_fit.prepare(tr, ph)
    dg, _ = c1_colour.add_g_colour(d, ph, transits=flux.index)
    r = {"source_id": meta.source_id, "band": meta.band}
    for name, sigma in PRIORS.items():
        with colour_prior(sigma):
            f = c1_fit.fit_model(dg, flux, nu_used, eps, ("b", "k", "g"), colour_col="C_G")
        for n in ("g", "k"):
            r[f"{name}_{n}"], r[f"{name}_{n}_se"] = _par(f, n)
    return r


def summarise(df):
    s = {"c1_prior_n_stars": int(len(df)), "c1_prior_sigma_x1": COLOUR_PRIOR_SIGMA}
    for b, sb in [("all", df)] + list(df.groupby("band")):
        for name in PRIORS:
            for n in ("g", "k"):
                st = _stack(sb, f"{name}_{n}")
                for k in ("", "_err", "_chi2dof"):
                    s[f"c1_prior_{name}_{n}_{b}{k}"] = st[k]
        for name in ("x100", "none"):
            for n in ("g", "k"):
                dlt = (sb[f"{name}_{n}"] - sb[f"x1_{n}"]) / sb[f"x1_{n}_se"]
                s[f"c1_prior_{name}_minus_x1_{n}_{b}_maxabs_sigma"] = float(dlt.abs().max())
                s[f"c1_prior_{name}_minus_x1_{n}_{b}_median_sigma"] = float(dlt.median())
    return s


def main():
    sample = pd.read_csv(ROOT / "data/raw/c1_rrl_pilot_sample.csv", dtype={"source_id": "int64"})
    df = pd.DataFrame([one_star(m) for m in sample.itertuples()])
    s = summarise(df)
    df.to_csv(ROOT / "data/derived/c1_prior_check_fits.csv", index=False)
    (ROOT / "results/c1_prior_check.json").write_text(json.dumps(s, indent=2))
    return df, s


if __name__ == "__main__":
    main()
