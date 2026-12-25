"""fetch_static_epochs.py: DR4 epoch ASTROMETRY (no photometry needed) of the constant stars of the Version 6 draft (data/raw/static_candidates.csv, passes; 40 blue, 20 red, blue first, by random_index).
One request stream, 10 stars per request, resumes where it stopped; waits 10 / 20 / 40 min after repeated failures; stops on HTTP 403 (exit code 3). Usage: python src/fetch_static_epochs.py [--blue 40] [--red 20]"""
import argparse
import datetime as dt
import sys
import time
import urllib.error
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fetch_c1_rrl_full as F  # noqa: E402
from gaia_tap import DATALINK, datalink_csv  # noqa: E402
from manifest import write_manifest  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
PARTS, LOG = ROOT / "data/raw/static_epoch_parts", ROOT / "logs/static_download.log"


def say(x):
    print(x, flush=True)
    with open(LOG, "a", encoding="utf-8") as f:
        f.write(x + "\n")


def main(blue, red, batch=10, max_s=1e9):
    if "## Version 6" not in (ROOT / "QUESTION.md").read_text(encoding="utf-8"):
        sys.exit("no plan for Version 6 in QUESTION.md")
    PARTS.mkdir(parents=True, exist_ok=True)
    c = pd.read_csv(ROOT / "data/raw/static_candidates.csv", dtype={"source_id": "int64"})
    c = c[c.passes].sort_values("random_index")
    ids = list(c[c.group == "blue"].source_id.head(blue)) + list(c[c.group == "red"].source_id.head(red))
    f = lambda s: PARTS / f"{s}_astrometry.csv"
    todo = [s for s in ids if not f(s).exists()]
    say(f"=== constant stars: {len(ids)} wanted, {len(todo)} to fetch, {dt.datetime.now():%Y-%m-%d %H:%M} ===")
    t0 = time.time()
    for i in range(0, len(todo), batch):
        if time.time() - t0 > max_s:
            say("time is up; run again to go on")
            sys.exit(2)
        ch = todo[i:i + batch]
        for wait in (10, 20, 40, None):
            try:
                body, _ = datalink_csv(ch, "EPOCH_ASTROMETRY")
                head, by = F._split_by_source(body)
                break
            except urllib.error.HTTPError as e:
                if e.code == 403:
                    say("HTTP 403: stopping (AGENTS.md: ask Nirbhay)")
                    sys.exit(3)
                err = f"HTTP {e.code}"
            except RuntimeError as e:
                err = str(e)[:160]
            if wait is None:
                say(f"still failing ({err}); run again to go on")
                sys.exit(2)
            say(f"failed ({err}); waiting {wait} min")
            time.sleep(60 * wait)
        for s in ch:
            tmp = f(s).with_suffix(".tmp")
            tmp.write_text("\n".join([head] + by.get(int(s), [])) + "\n", encoding="utf-8")
            tmp.replace(f(s))
        n = i + len(ch)
        el = (time.time() - t0) / 60
        say(f"{n}/{len(todo)} stars, {el:.0f} min, about {el / n * (len(todo) - n):.0f} min left")
    if all(f(s).exists() for s in ids):
        write_manifest("static_epoch_astrometry", service=DATALINK, query={"RETRIEVAL_TYPE": "EPOCH_ASTROMETRY", "RELEASE": "Gaia DR4", "ID": "static_candidates.csv, passes, by random_index", "blue": blue, "red": red},
                       output_files=[f(s) for s in ids], n_rows=len(ids), notes="Version 6 draft")
        say("=== complete ===")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--blue", type=int, default=40)
    ap.add_argument("--red", type=int, default=20)
    ap.add_argument("--batch", type=int, default=10, help="stars per request")
    ap.add_argument("--max-s", type=float, default=1e9, help="start no new request after this many seconds")
    a = ap.parse_args()
    main(a.blue, a.red, a.batch, a.max_s)
