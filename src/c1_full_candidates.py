"""c1_full_candidates.py: counts per bin of the C1 full-sample selection and the full-sample nu_eff slope ratio
(QUESTION.md "Version 3, consolidated", run line: src/c1_fov.py --nu-ratio-json results/c1_full_candidates.json).

Input: data/raw/c1_rrl_full_candidates.csv, data/raw/c1_rrl_full_sample.csv (src/fetch_c1_rrl_full.py).
Output: results/c1_full_candidates.json: c1_nu_* exactly as c1_pilot_colour.nu_check (all candidates with finite
nu_eff_used_in_astrometry and bp_rp), and per bin c1_full_n_<what>_<bin> for: candidates, in_nss, neighbours (>= 1
DR4 source within 3"), in_pilot, no_nu, params_not95, passing, sample.
Run from the repo root:  python src/c1_full_candidates.py
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import c1_pilot_colour  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
CANDS, SAMPLE = "data/raw/c1_rrl_full_candidates.csv", "data/raw/c1_rrl_full_sample.csv"


def main():
    c = pd.read_csv(ROOT / CANDS, dtype={"source_id": "int64"})
    s = pd.read_csv(ROOT / SAMPLE, dtype={"source_id": "int64"})
    out = c1_pilot_colour.nu_check(CANDS)
    for b, cb in [("all", c)] + list(c.groupby("band")):
        sb = s if b == "all" else s[s.band == b]
        out[f"c1_full_n_candidates_{b}"] = int(len(cb))
        out[f"c1_full_n_in_nss_{b}"] = int(cb.in_nss.sum())
        out[f"c1_full_n_neighbours_{b}"] = int((cb.n_neighbours_3as > 0).sum())
        out[f"c1_full_n_in_pilot_{b}"] = int(cb.in_pilot.sum())
        out[f"c1_full_n_no_nu_{b}"] = int((~cb.nu_ok).sum())
        out[f"c1_full_n_params_not95_{b}"] = int((~cb.params_ok).sum())
        out[f"c1_full_n_passing_{b}"] = int(cb.passes.sum())
        out[f"c1_full_n_sample_{b}"] = int(len(sb))
    (ROOT / "results/c1_full_candidates.json").write_text(json.dumps(out, indent=2))
    print({k: v for k, v in out.items() if k.endswith("_all") or "ratio" in k})
    return out


if __name__ == "__main__":
    main()
