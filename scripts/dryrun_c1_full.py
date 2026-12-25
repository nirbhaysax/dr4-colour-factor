"""dryrun_c1_full.py: rehearse src/run_c1_full.py end to end on a few stars, in a throwaway copy of the repo.

Copies the repo to DEST (not .git, scratch/, notes/, and only the chosen stars' files of data/raw/c1_full_epoch_parts,
which the download may still be writing), cuts the primary sample to --per-band stars per G band whose epoch files are
complete (both files, unchanged for 15 min), drops the top-up, and writes a stand-in data/raw/c1_rrl_nssrv_sample.csv
of --nssrv further [12,13) stars from the full sample (plumbing only: the real secondary sample comes from
src/fetch_c1_followup.py). Then runs run_c1_full.main() in the copy with --draws injection draws per scenario, which
also runs the copy's verify.py; its c1_full_n_sample_<bin> recounts fail by design (the sample file was cut), any
other failure makes the dry run fail. Nothing in the real repo is written; DEST may be deleted afterwards.

Usage (repo root):  python scripts/dryrun_c1_full.py DEST [--per-band 3] [--nssrv 3] [--draws 3]
"""
import argparse
import functools
import shutil
import sys
import time
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parent.parent
PARTS = "data/raw/c1_full_epoch_parts"


def complete(sid, min_age_s=900):
    fs = [REPO / PARTS / f"{sid}_{k}.csv" for k in ("astrometry", "photometry")]
    return all(f.exists() and time.time() - f.stat().st_mtime > min_age_s for f in fs)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dest")
    ap.add_argument("--per-band", type=int, default=3)
    ap.add_argument("--nssrv", type=int, default=3)
    ap.add_argument("--draws", type=int, default=3)
    a = ap.parse_args()
    dest = Path(a.dest).resolve()
    if dest.exists() or dest == REPO or REPO in dest.parents:
        raise SystemExit(f"{dest}: must be a new folder outside the repo")
    full = pd.read_csv(REPO / "data/raw/c1_rrl_full_sample.csv", dtype={"source_id": "int64"})
    ok = full[full.source_id.map(complete)]
    prim = ok.groupby("band", group_keys=False).head(a.per_band)
    rest = ok[~ok.source_id.isin(prim.source_id) & (ok.band == "12-13")].head(a.nssrv)
    print(f"dry run: {len(prim)} primary stars {prim.groupby('band').size().to_dict()}, {len(rest)} stand-in nssrv",
          flush=True)

    ign = shutil.ignore_patterns(".git", "scratch", "notes", "__pycache__", "Claude outputs", "c1_full_epoch_parts")
    shutil.copytree(REPO, dest, ignore=ign)
    (dest / PARTS).mkdir()
    for sid in pd.concat([prim, rest]).source_id:
        for k in ("astrometry", "photometry"):
            shutil.copy2(REPO / PARTS / f"{sid}_{k}.csv", dest / PARTS)
    prim.to_csv(dest / "data/raw/c1_rrl_full_sample.csv", index=False)
    (dest / "data/raw/c1_rrl_full_topup.csv").unlink(missing_ok=True)
    rest.to_csv(dest / "data/raw/c1_rrl_nssrv_sample.csv", index=False)
    sys.path.insert(0, str(dest / "src"))
    import c1_injection_fov
    import run_c1_full
    old = [dest / o for o in run_c1_full.OUT.values()] + [f for pat in ("*_full.csv", "*_full_nssrv.csv")
                                                          for f in (dest / "data/derived").glob(pat)]
    for f in old:                                      # the copy starts from no full-run outputs
        f.unlink(missing_ok=True)
    c1_injection_fov.main = functools.partial(c1_injection_fov.main, n_draws=a.draws)
    t = time.time()
    last = run_c1_full.main()
    print(f"dry run finished in {(time.time() - t) / 60:.1f} min; verify.py: {last}", flush=True)
    # The copy's sample file was cut to a few stars, so verify.py's recount of c1_full_candidates.json
    # (c1_full_n_sample_<bin>, made from the uncut file) must fail; any other failure is a real problem.
    import subprocess
    r = subprocess.run([sys.executable, "-I", "verify.py"], cwd=dest, capture_output=True, text=True)
    fails = [ln for ln in r.stdout.splitlines() if ln.startswith("FAIL")]
    other = [ln for ln in fails if not ln.startswith("FAIL  c1_full_candidates:c1_full_n_sample_")]
    print(f"verify.py: {len(fails)} failures, {len(fails) - len(other)} expected (sample cut for the dry run), "
          f"{len(other)} unexpected", flush=True)
    for ln in other:
        print("  " + ln, flush=True)
    if other:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
