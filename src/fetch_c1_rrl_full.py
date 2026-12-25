"""fetch_c1_rrl_full.py: C1 full sample (QUESTION.md "Version 3, consolidated", FROZEN 2026-12-17, and amendment
2026-12-17b; details in notes/c1-full-sample-draft.md items 1, 2, 7a, 8).

Rule: gaiadr4.vari_rrlyrae with peak_to_peak_g > 0.5 mag; bins by int_average_g [12,13), [13,14.5), [14.5,16), [16,17),
[17,18), [18,19); per bin, candidates in gaia_source.random_index order; a candidate passes if it is not a pilot star
(data/raw/c1_rrl_pilot_sample.csv), has no NSS solution (nss_two_body_orbit, nss_acceleration_astro, nss_vim_fl), no
other DR4 source within 3 arcsec, finite nu_eff_used_in_astrometry and astrometric_params = 95; the first 250 that pass
per bin (a bin with fewer takes all it has). No RUWE cut.

Steps (each skipped if its output exists; resumable):
  1. per bin, the first CANDIDATES[bin] RR Lyrae by random_index (async TAP, vari_rrlyrae x gaia_source)
  2. NSS membership; 3. neighbours within 3 arcsec (level-12 HEALPix source_id ranges, as the pilot)
  -> data/raw/c1_rrl_full_candidates.csv (all candidates, cut flags), data/raw/c1_rrl_full_sample.csv (the sample)
  4. (--epoch) DataLink EPOCH_ASTROMETRY and EPOCH_PHOTOMETRY, one source and product per request, into
     data/raw/c1_full_epoch_parts/ (read by c1_pilot.load_star). Order: bins interleaved by rank (1st star of every
     bin, then the 2nd, ...) so a partial download covers every bin (draft item 8). A manifest per bin when complete.
  (--smoke N) step 4 for the first N passing stars of [12,13) only: the smoke test before the full download
     (draft item 7a); then run src/c1_full_smoke.py on them.
Progress (--epoch): one line per star (done / total, %, stars per hour in this run, time left, expected finish), the
same in the console window title (Windows), and logs/c1_full_progress.json rewritten after every star; all output also
appended to logs/c1_full_download.log. A star that still fails after gaia_tap.http's own retries is retried after
10, 20 and 40 min; then the script stops (exit code 2; rerun to resume). HTTP 403: stop at once (exit code 3; per
AGENTS.md, ask Nirbhay).
--batch N (with --epoch): N sources per DataLink request (still one request stream), the reply split into one part
file per source by its source_id column, lines kept as sent. The first batch also re-fetches one star already on disk
and stops (exit code 4) unless its split lines equal the single-source file's (same header, same set of rows).
A source with no rows gets a header-only part, as a single request would give.
Run from the repo root:  python src/fetch_c1_rrl_full.py [--smoke 10 | --epoch [--batch 10]]
"""
import argparse
import csv
import datetime as dt
import io
import json
import os
import sys
import time
import urllib.error
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import killtest_sample as ks  # noqa: E402
from fetch_killtest_sample import HPX_SHIFT  # noqa: E402
from healpix_nested import cone_pixels  # noqa: E402
from gaia_tap import DATALINK, TAP, datalink_csv, tap_async, tap_sync  # noqa: E402
from manifest import write_manifest  # noqa: E402

RAW = Path("data/raw")
BINS = ((12.0, 13.0), (13.0, 14.5), (14.5, 16.0), (16.0, 17.0), (17.0, 18.0), (18.0, 19.0))
N_PER_BIN = 250
CANDIDATES = {(12.0, 13.0): 1000}           # all of [12,13) (results/c1_counts.json: 462 before cuts); others below
CANDIDATES_DEFAULT = 500                    # pilot pass rate 302/450 = 0.67 -> ~335 passing
AMP_MIN, ISOLATION_AS, ASTROMETRIC_PARAMS = 0.5, 3.0, 95
NSS_TABLES = ("nss_two_body_orbit", "nss_acceleration_astro", "nss_vim_fl")
STEP12 = RAW / "c1_rrl_full_step12.csv"   # candidates + NSS flags, cached so a rerun does not repeat steps 1-2
CANDS, SAMPLE, PILOT = RAW / "c1_rrl_full_candidates.csv", RAW / "c1_rrl_full_sample.csv", RAW / "c1_rrl_pilot_sample.csv"
PARTS = RAW / "c1_full_epoch_parts"

ADQL_BIN = """SELECT TOP {n} r.source_id, r.pf, r.p1_o, r.int_average_g, r.int_average_bp, r.int_average_rp,
  r.peak_to_peak_g, r.peak_to_peak_bp, r.peak_to_peak_rp, r.metallicity,
  g.random_index, g.ra, g.dec, g.phot_g_mean_mag, g.bp_rp, g.ruwe, g.ipd_frac_multi_peak, g.ipd_frac_odd_win,
  g.nu_eff_used_in_astrometry, g.astrometric_params, g.astrometric_matched_transits
FROM gaiadr4.vari_rrlyrae AS r JOIN gaiadr4.gaia_source AS g ON g.source_id = r.source_id
WHERE r.peak_to_peak_g > {amp} AND r.int_average_g >= {lo} AND r.int_average_g < {hi}
ORDER BY g.random_index"""
ADQL_NSS = "SELECT source_id FROM gaiadr4.{t} WHERE source_id IN ({ids})"
ADQL_HPX = "SELECT source_id, ra, dec, phot_g_mean_mag FROM gaiadr4.gaia_source WHERE {ranges}"


def label(lo, hi):
    return f"{lo:g}-{hi:g}"


def rows(body):
    return pd.read_csv(io.BytesIO(body), dtype={"source_id": "int64"})


def select():
    if SAMPLE.exists():
        return pd.read_csv(SAMPLE, dtype={"source_id": "int64"})
    pilot = set(pd.read_csv(PILOT, dtype={"source_id": "int64"}).source_id)
    queries = [ADQL_BIN.format(n=CANDIDATES.get((lo, hi), CANDIDATES_DEFAULT), amp=AMP_MIN, lo=lo, hi=hi)
               for lo, hi in BINS]
    if STEP12.exists():
        c = pd.read_csv(STEP12, dtype={"source_id": "int64"})
        print(f"steps 1-2: read {STEP12} ({len(c)} candidates)", flush=True)
    else:
        parts = []
        for (lo, hi), q in zip(BINS, queries):
            b = rows(tap_async(q)).assign(band=label(lo, hi))
            print(f"step 1: bin {label(lo, hi)}: {len(b)} candidates", flush=True)
            parts.append(b)
        c = pd.concat(parts, ignore_index=True)
        ids = [str(s) for s in c.source_id]
        in_nss = set()
        for t in NSS_TABLES:
            for i in range(0, len(ids), 500):
                in_nss |= set(rows(tap_sync(ADQL_NSS.format(t=t, ids=", ".join(ids[i:i + 500])))).source_id)
        c["in_nss"] = c.source_id.isin(in_nss)
        print(f"step 2: {int(c.in_nss.sum())} candidates have an NSS solution", flush=True)
        c.to_csv(STEP12, index=False)
    nn, nearest = [], []
    for i in range(0, len(c), 150):
        ch = c.iloc[i:i + 150]
        pix = sorted(set(p for ra, dec in zip(ch.ra, ch.dec) for p in cone_pixels(ra, dec, ISOLATION_AS)))
        ranges = " OR ".join(f"source_id BETWEEN {p * HPX_SHIFT} AND {(p + 1) * HPX_SHIFT - 1}" for p in pix)
        g = rows(tap_sync(ADQL_HPX.format(ranges=ranges)))
        for sid, ra, dec in zip(ch.source_id, ch.ra, ch.dec):
            other = g.source_id.to_numpy() != sid
            s = ks.sep_arcsec(ra, dec, g.ra.to_numpy()[other], g.dec.to_numpy()[other])
            nn.append(int((s <= ISOLATION_AS).sum()))
            nearest.append(float(s.min()) if len(s) else np.nan)
        print(f"step 3: neighbours {min(i + 150, len(c))}/{len(c)}", flush=True)
    c["n_neighbours_3as"], c["nearest_as"] = nn, nearest
    c["in_pilot"] = c.source_id.isin(pilot)
    c["nu_ok"] = np.isfinite(pd.to_numeric(c.nu_eff_used_in_astrometry, errors="coerce"))
    c["params_ok"] = pd.to_numeric(c.astrometric_params, errors="coerce") == ASTROMETRIC_PARAMS
    c["passes"] = ~c.in_nss & (c.n_neighbours_3as == 0) & ~c.in_pilot & c.nu_ok & c.params_ok
    c = c.sort_values(["band", "random_index"])
    c["rank_in_band"] = c.groupby("band").cumcount() + 1
    c.to_csv(CANDS, index=False)
    s = c[c.passes].groupby("band", sort=False).head(N_PER_BIN).copy()
    s["rank_passing"] = s.groupby("band").cumcount() + 1
    s.to_csv(SAMPLE, index=False)
    write_manifest("c1_rrl_full_candidates", service=TAP, output_files=[CANDS], n_rows=len(c),
                   query={"bins": queries, "nss": [ADQL_NSS.format(t=t, ids="<candidate ids>") for t in NSS_TABLES],
                          "neighbours": ADQL_HPX.format(ranges="<level-12 HEALPix source_id ranges>")},
                   notes="C1 full sample candidates with cut flags (QUESTION.md v3 consolidated + amendment 2026-12-17b)")
    write_manifest("c1_rrl_full_sample", service=TAP, query="selection from data/raw/c1_rrl_full_candidates.csv",
                   output_files=[SAMPLE], n_rows=len(s),
                   notes=f"first {N_PER_BIN} passing per bin (or all): no NSS, no DR4 source within {ISOLATION_AS} "
                         f"arcsec, not a pilot star, finite nu_eff, astrometric_params = {ASTROMETRIC_PARAMS}")
    print(f"sample: {len(s)} RR Lyrae; per bin {s.groupby('band').size().to_dict()}; "
          f"passing fractions {c.groupby('band').passes.mean().round(2).to_dict()}", flush=True)
    return s


def order(s):
    """Bins interleaved by rank among passing stars (draft item 8)."""
    return s.sort_values(["rank_passing", "int_average_g"]).reset_index(drop=True)


LOGS = Path("logs")
PROGRESS = LOGS / "c1_full_progress.json"
OUTER_WAITS_MIN = (10, 20, 40)


class Tee:
    """Write to the console and append to a log file."""
    def __init__(self, stream, path):
        self.stream, self.f = stream, open(path, "a", encoding="utf-8")

    def write(self, x):
        self.stream.write(x)
        self.f.write(x)
        self.f.flush()

    def flush(self):
        self.stream.flush()


def _title(text):
    if os.name == "nt":
        try:
            import ctypes
            ctypes.windll.kernel32.SetConsoleTitleW(text)
        except Exception:
            pass


def _have(sid):
    return all((PARTS / f"{sid}_{k}.csv").exists() for k in ("astrometry", "photometry"))


def _check_csv(body):
    """2026-12-18: a reply that is not clean CSV (an HTML error page glued into it, a cut-off row) raises RuntimeError,
    which download() treats as a temporary failure (wait, retry); nothing of it is written."""
    text = body.decode("utf-8", errors="replace")
    low = text[:200000].lower()
    if "<!doctype" in low or "<html" in low:
        raise RuntimeError("reply contains an HTML page, not only CSV")
    rows = list(csv.reader(text.splitlines()))
    if not rows:
        raise RuntimeError("empty reply")
    n = len(rows[0])
    short = sum(1 for r in rows[1:] if r and len(r) != n)
    if short:
        raise RuntimeError(f"{short} CSV rows with a wrong number of fields")
    return text


def _fetch_star(sid):
    for kind, rtype in (("astrometry", "EPOCH_ASTROMETRY"), ("photometry", "EPOCH_PHOTOMETRY")):
        f = PARTS / f"{sid}_{kind}.csv"
        if f.exists():
            continue
        body, _ = datalink_csv([int(sid)], rtype)
        _check_csv(body)
        tmp = f.with_suffix(".tmp")
        tmp.write_bytes(body)
        tmp.replace(f)


def _split_by_source(body):
    """DataLink CSV (header once) -> header, {source_id: [lines in the order sent]}."""
    lines = _check_csv(body).splitlines()
    header, rows = lines[0], [ln for ln in lines[1:] if ln.strip()]
    col = next(csv.reader([header])).index("source_id")
    out = {}
    for ln in rows:
        out.setdefault(int(next(csv.reader([ln]))[col]), []).append(ln)
    return header, out


def _fetch_batch(sids, check_sid=None):
    """Fetch EPOCH_ASTROMETRY and EPOCH_PHOTOMETRY for sids in one request each and write one part per source.
    check_sid: a source already on disk, fetched in the same request and compared with its file (not rewritten)."""
    ids = [int(x) for x in sids] + ([int(check_sid)] if check_sid is not None else [])
    for kind, rtype in (("astrometry", "EPOCH_ASTROMETRY"), ("photometry", "EPOCH_PHOTOMETRY")):
        body, _ = datalink_csv(ids, rtype)
        header, by_sid = _split_by_source(body)
        if check_sid is not None:
            old = (PARTS / f"{check_sid}_{kind}.csv").read_text(encoding="utf-8").splitlines()
            old_rows = sorted(ln for ln in old[1:] if ln.strip())
            if old[0] != header or old_rows != sorted(by_sid.get(int(check_sid), [])):
                print(f"CHECK FAILED: batched {kind} of {check_sid} differs from its single-source file "
                      f"(header equal: {old[0] == header}; rows {len(old_rows)} vs "
                      f"{len(by_sid.get(int(check_sid), []))}). Stopping; tell Claude.", flush=True)
                sys.exit(4)
            print(f"check passed: batched {kind} of {check_sid} = single-source file ({len(old_rows)} rows)", flush=True)
        for sid in sids:
            f = PARTS / f"{sid}_{kind}.csv"
            if f.exists():
                continue
            tmp = f.with_suffix(".tmp")
            tmp.write_text("\n".join([header] + by_sid.get(int(sid), [])) + "\n", encoding="utf-8")
            tmp.replace(f)


def download(s, label_="", batch=1):
    PARTS.mkdir(parents=True, exist_ok=True)
    LOGS.mkdir(exist_ok=True)
    t_start, total = time.time(), len(s)
    done0 = sum(_have(sid) for sid in s.source_id)
    n_new, n_retries = 0, 0
    pending = [sid for sid in s.source_id if not _have(sid)]
    have = [sid for sid in s.source_id if _have(sid)]
    chunks = [pending[i:i + batch] for i in range(0, len(pending), batch)]
    for k, chunk in enumerate(chunks):
        sid = chunk[-1]
        check = have[0] if (batch > 1 and k == 0 and have) else None
        t0 = time.time()
        for attempt in range(len(OUTER_WAITS_MIN) + 1):
            try:
                if batch > 1:
                    _fetch_batch(chunk, check)
                else:
                    _fetch_star(sid)
                break
            except urllib.error.HTTPError as e:
                if e.code == 403:
                    print(f"HTTP 403 for {sid}: stopping (AGENTS.md: ask Nirbhay).", flush=True)
                    sys.exit(3)
                err = f"HTTP {e.code}"
            except RuntimeError as e:
                err = str(e)[:200]
            if attempt == len(OUTER_WAITS_MIN):
                print(f"{sid} still failing ({err}); stopping. Rerun the same command to resume.", flush=True)
                sys.exit(2)
            n_retries += 1
            print(f"{sid} failed ({err}); waiting {OUTER_WAITS_MIN[attempt]} min before retrying", flush=True)
            time.sleep(60 * OUTER_WAITS_MIN[attempt])
        n_new += len(chunk)
        done = done0 + n_new
        el_h = (time.time() - t_start) / 3600
        rate = n_new / el_h if el_h > 0 else float("nan")
        left_h = (total - done) / rate if rate > 0 else float("nan")
        eta = dt.datetime.now() + dt.timedelta(hours=left_h) if left_h == left_h else None
        line = (f"[{done:4d}/{total}] {100 * done / total:5.1f}% | {rate:5.1f} stars/h | {left_h:5.1f} h left"
                f" | finish ~{eta:%a %H:%M} | last {len(chunk)} in {time.time() - t0:.0f} s")
        print(f"step 4{label_}: {line}", flush=True)
        _title(f"C1 download {done}/{total} ({100 * done / total:.0f}%), {left_h:.1f} h left")
        tmp = PROGRESS.with_suffix(".tmp")
        tmp.write_text(json.dumps({"done": done, "total": total, "percent": round(100 * done / total, 2),
                                   "new_this_run": n_new, "stars_per_hour": round(rate, 2),
                                   "hours_left": round(left_h, 2), "expected_finish": f"{eta:%Y-%m-%d %H:%M}",
                                   "last_source_id": int(sid), "last_star_s": round(time.time() - t0, 1),
                                   "retries_this_run": n_retries, "run_started": dt.datetime.fromtimestamp(t_start)
                                   .strftime("%Y-%m-%d %H:%M"), "updated": f"{dt.datetime.now():%Y-%m-%d %H:%M:%S}",
                                   "label": label_ or "full"}, indent=1))
        tmp.replace(PROGRESS)
    for b, sb in s.groupby("band"):
        files = [PARTS / f"{sid}_{kind}.csv" for sid in sb.source_id for kind in ("astrometry", "photometry")]
        if all(f.exists() for f in files):
            write_manifest(f"c1_full_epoch_{b}{label_}", service=DATALINK, output_files=files, n_rows=len(sb),
                           query={"RETRIEVAL_TYPE": "EPOCH_ASTROMETRY and EPOCH_PHOTOMETRY", "RELEASE": "Gaia DR4",
                                  "DATA_STRUCTURE": "DATAMODEL_GAIA", "FORMAT": "csv", "VALID_DATA": "false",
                                  "ID": f"source_ids of bin {b} in {SAMPLE}, up to {batch} per request "
                                        "(earlier parts: 1 per request; split by source_id)"},
                           notes=f"{len(sb)} RR Lyrae, bin {b} (C1 full sample{label_})")


def main():
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group()
    g.add_argument("--epoch", action="store_true")
    g.add_argument("--smoke", type=int, default=0)
    ap.add_argument("--batch", type=int, default=1)
    a = ap.parse_args()
    RAW.mkdir(parents=True, exist_ok=True)
    s = select()
    if a.smoke:
        download(s[s.band == label(*BINS[0])].sort_values("rank_passing").head(a.smoke), "_smoke")
    elif a.epoch:
        LOGS.mkdir(exist_ok=True)
        sys.stdout = Tee(sys.stdout, LOGS / "c1_full_download.log")
        sys.stderr = Tee(sys.stderr, LOGS / "c1_full_download.log")
        print(f"=== epoch download started {dt.datetime.now():%Y-%m-%d %H:%M} ===", flush=True)
        download(order(s), batch=a.batch)
        print(f"=== epoch download complete {dt.datetime.now():%Y-%m-%d %H:%M} ===", flush=True)


if __name__ == "__main__":
    main()
