"""run_c1_full.py: the C1 full-sample analysis exactly as QUESTION.md "Version 3, consolidated" (FROZEN 2026-12-17,
run line) prescribes, in order; each step is skipped if its output exists (use --force STEP to redo one).

  0. sample with epoch data on disk -> data/derived/c1_full_analysis_sample.csv (partial-data rule: draft item 8;
     counts per bin are in results/c1_fov_tests_full.json, c1_ft_n_stars_<bin>, against c1_full_candidates.json)
  1. src/c1_fov_tests.py --sample <that> --exclude-gated --suffix _full                     (~2 h for 1,444 stars)
  2. src/c1_injection_fov.py --sample <that> --exclude-gated --suffix _full, 4 processes   (~11 h for 1,444 stars)
  3. src/c1_fov.py --suffix _full --nu-ratio-json results/c1_full_candidates.json
  4. src/c1_tests.py --suffix _full (the pre-registered pass/fail flags)
  5. src/c1_fov_pairs.py --sample <that> --exclude-gated --suffix _full: Kadlec (2026) FoV-pair diagnostic
     (review 005 finding 5; not one of the frozen tests)
  6. (QUESTION.md amendment 2026-12-17d) if data/raw/c1_rrl_nssrv_sample.csv exists and all its stars have epoch data:
     the secondary [12,13) analysis "nssrv" (primary [12,13) stars + radial-velocity-only NSS stars): steps 1-4 with
     suffix _full_nssrv on data/derived/c1_full_nssrv_sample.csv
  6b. src/c1_impact.py --sample <that> --exclude-gated --suffix _full: size of the chromatic signal on the sky and its
     leak into parallax and proper motion (descriptive, added 2026-12-18 after the freeze; no pass/fail)
  7. src/c1_results.py --suffix _full: headline numbers (results/c1_results_full.json), table and filled methods
     (paper/c1_results_table_full.md, paper/methods_full.md), figure results/figures/c1_results_full.png; rerun every
     time, as it only copies numbers from the files above
  8. verify.py (must print ALL PASS)
The primary sample is data/raw/c1_rrl_full_sample.csv plus data/raw/c1_rrl_full_topup.csv ([16,17) filled to 250,
amendment 2026-12-17d) when that exists.
Run from the repo root (or a Claude Science cell):  python src/run_c1_full.py [--force fov_tests|injection|fov|tests|pairs|nssrv_...]
"""
import subprocess
import sys
import time
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import c1_fov  # noqa: E402
import c1_fov_pairs  # noqa: E402
import c1_fov_tests  # noqa: E402
import c1_impact  # noqa: E402
import c1_injection_fov  # noqa: E402
import c1_pilot  # noqa: E402
import c1_results  # noqa: E402
import c1_tests  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
SUF = "_full"
SAMPLE = "data/derived/c1_full_analysis_sample.csv"
OUT = {"fov_tests": "results/c1_fov_tests_full.json", "injection": "results/c1_injection_fov_full.json",
       "fov": "results/c1_fov_full.json", "tests": "results/c1_tests_full.json",
       "pairs": "results/c1_fov_pairs_full.json", "impact": "results/c1_impact_full.json",
       "nssrv_fov_tests": "results/c1_fov_tests_full_nssrv.json", "nssrv_injection": "results/c1_injection_fov_full_nssrv.json",
       "nssrv_fov": "results/c1_fov_full_nssrv.json", "nssrv_tests": "results/c1_tests_full_nssrv.json"}
NSSRV_SAMPLE = "data/derived/c1_full_nssrv_sample.csv"


def step(name, fn, force):
    if (ROOT / OUT[name]).exists() and name not in force:
        print(f"{name}: {OUT[name]} exists, skipped", flush=True)
        return
    t = time.time()
    fn()
    print(f"{name}: done in {(time.time() - t) / 60:.1f} min -> {OUT[name]}", flush=True)


def main(force=(), procs=None):
    """procs: injection worker processes (default c1_injection.N_PROC). Results do not depend on it: every star has
    its own seed (SeedSequence.spawn) and pool.map keeps the order."""
    import platform
    import numpy as np
    import c1_injection
    procs = int(procs or c1_injection.N_PROC)
    print(f"python {sys.version.split()[0]} on {platform.platform()}; numpy {np.__version__}, pandas {pd.__version__}; "
          f"injection processes {procs}", flush=True)
    full = pd.read_csv(ROOT / "data/raw/c1_rrl_full_sample.csv", dtype={"source_id": "int64"})
    topup = ROOT / "data/raw/c1_rrl_full_topup.csv"          # amendment 2026-12-17d
    if topup.exists():
        full = pd.concat([full, pd.read_csv(topup, dtype={"source_id": "int64"})], ignore_index=True)
    have = full[full.source_id.map(c1_pilot.has_star)]
    have.to_csv(ROOT / SAMPLE, index=False)
    print(f"stars with epoch data: {len(have)} of {len(full)}; per bin {have.groupby('band').size().to_dict()}", flush=True)
    step("fov_tests", lambda: c1_fov_tests.main(sample_csv=SAMPLE, exclude_gated=True, suffix=SUF), force)
    step("injection", lambda: c1_injection_fov.main(sample_csv=SAMPLE, exclude_gated=True, suffix=SUF, n_proc=procs),
         force)
    step("fov", lambda: c1_fov.main(SUF, "results/c1_full_candidates.json"), force)
    step("tests", lambda: c1_tests.main(SUF), force)
    step("pairs", lambda: c1_fov_pairs.main(sample_csv=SAMPLE, exclude_gated=True, suffix=SUF), force)
    nssrv = ROOT / "data/raw/c1_rrl_nssrv_sample.csv"          # amendment 2026-12-17d, secondary analysis
    if nssrv.exists():
        ns = pd.read_csv(nssrv, dtype={"source_id": "int64"})
        if ns.source_id.map(c1_pilot.has_star).all():
            sec = pd.concat([have[have.band == "12-13"], ns], ignore_index=True)
            sec.to_csv(ROOT / NSSRV_SAMPLE, index=False)
            print(f"nssrv secondary sample: {len(sec)} stars ({len(ns)} radial-velocity-only NSS)", flush=True)
            S2 = SUF + "_nssrv"
            step("nssrv_fov_tests", lambda: c1_fov_tests.main(sample_csv=NSSRV_SAMPLE, exclude_gated=True, suffix=S2), force)
            step("nssrv_injection", lambda: c1_injection_fov.main(sample_csv=NSSRV_SAMPLE, exclude_gated=True, suffix=S2,
                                                                  n_proc=procs), force)
            step("nssrv_fov", lambda: c1_fov.main(S2, "results/c1_full_candidates.json"), force)
            step("nssrv_tests", lambda: c1_tests.main(S2), force)
        else:
            print("nssrv: epoch data incomplete, secondary analysis not run", flush=True)
    step("impact", lambda: c1_impact.main(sample_csv=SAMPLE, exclude_gated=True, suffix=SUF), force)
    c1_results.main(SUF)                                   # step 7: always redone (copies numbers only)
    r = subprocess.run([sys.executable, "-I", "verify.py"], cwd=ROOT, capture_output=True, text=True)
    last = r.stdout.strip().splitlines()[-1] if r.stdout.strip() else r.stderr[-300:]
    print("verify.py:", last, flush=True)
    return last


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--force", nargs="*", default=[])
    ap.add_argument("--procs", type=int, default=None, help="injection worker processes (results do not depend on it)")
    a = ap.parse_args()
    main(tuple(a.force), a.procs)
