"""c1_full_smoke.py: smoke test of the full-sample pipeline on the first real [12,13) RR Lyrae (draft item 7a; review
004 r2/r3). Needs data/raw/c1_rrl_full_sample.csv and the stars' epoch parts (python src/fetch_c1_rrl_full.py --smoke 10).

Runs src/c1_fov_tests.py (gate cut on, every model) and src/c1_injection_fov.py (2 draws per scenario) on those stars
without writing their result files, and writes counts only to data/derived/c1_full_smoke.json: stars and fits skipped
per model, gated AF observations per star, window classes seen, transits per FoV. It passes if nothing raises; skips
are counted, not errors. No headline numbers.
Run from the repo root:  python src/c1_full_smoke.py
"""
import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import c1_fit  # noqa: E402
import c1_fov_tests  # noqa: E402
import c1_injection_fov  # noqa: E402
import c1_pilot  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
BIN, N_DRAWS = "12-13", 2


def main():
    warnings.filterwarnings("ignore")
    full = pd.read_csv(ROOT / "data/raw/c1_rrl_full_sample.csv", dtype={"source_id": "int64"})
    s = full[(full.band == BIN) & full.source_id.map(c1_pilot.has_star)].sort_values("rank_passing")
    sub = ROOT / "data/derived/c1_full_smoke_sample.csv"
    s.to_csv(sub, index=False)
    out = {"n_stars": int(len(s)), "bin": BIN}
    per_star = []
    for m in s.itertuples():
        tr, ph = c1_pilot.load_star(m.source_id)
        row = {"source_id": int(m.source_id)}
        try:
            d = c1_fit.prepare(tr, ph, exclude_gated=False)[0]
            row.update(n_obs=int(len(d)), n_gated=int((d["gate"].fillna(0) != 0).sum()),
                       window_classes=sorted(int(w) for w in d["g_class"].unique()),
                       transits_fov1=int(d.loc[d.fov == 1, "transit_id"].nunique()),
                       transits_fov2=int(d.loc[d.fov == 2, "transit_id"].nunique()))
        except c1_fit.FitError as e:
            row["prepare_error"] = str(e)
        per_star.append(row)
    out["per_star"] = per_star
    df, _ = c1_fov_tests.main(sample_csv=str(sub.relative_to(ROOT)), exclude_gated=True, stars=len(s))
    out["fov_tests_stars_skipped"] = int(df["star_skipped"].fillna(0).sum()) if "star_skipped" in df else 0
    out["fov_tests_fit_skips"] = {m: int(df[f"skip_{m}"].sum()) for m in c1_fov_tests.MODELS if f"skip_{m}" in df}
    ij, _ = c1_injection_fov.main(n_draws=N_DRAWS, stars=len(s), n_proc=1, sample_csv=str(sub.relative_to(ROOT)),
                                  exclude_gated=True)
    bad = ij["setup_failed"].fillna(0) == 1 if "setup_failed" in ij else pd.Series(False, index=ij.index)
    out["inj_stars_skipped"] = int(ij.loc[bad, "source_id"].nunique())
    ok = ij[~bad]
    out["inj_fit_failures"] = {e: int((~np.isfinite(ok[g])).sum()) for e, g, _ in c1_injection_fov.PARAMS if g in ok}
    (ROOT / "data/derived/c1_full_smoke.json").write_text(json.dumps(out, indent=2))
    print(json.dumps({k: v for k, v in out.items() if k != "per_star"}, indent=1))
    print("PASS: no uncaught error")


if __name__ == "__main__":
    main()
