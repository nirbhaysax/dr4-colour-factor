"""gaia_tap.py: small standard-library helpers for the Gaia ESA archive (TAP sync/async, DataLink).

One request stream, timeouts on every call, back-off on 408/429/503, stop on 403 (AGENTS.md).
"""
import io
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
import zipfile

TAP = "https://gea.esac.esa.int/tap-server/tap"
DATALINK = "https://gea.esac.esa.int/data-server/data"


def http(url, data=None, timeout=300, retries=4, method=None):
    err = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, data=data, method=method)
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read(), r.geturl()
        except urllib.error.HTTPError as e:
            if e.code == 403:
                raise
            if e.code == 400:  # malformed query: retrying cannot help
                raise RuntimeError(f"HTTP 400: {e.read()[:600]!r}") from None
            err = f"HTTP {e.code}: {e.read()[:200]!r}"
            wait = 120 * (attempt + 1) if e.code in (408, 429, 503) else 30
        except (urllib.error.URLError, TimeoutError, ConnectionError) as e:
            err, wait = repr(e), 30 * (attempt + 1)
        print(f"  attempt {attempt + 1}: {err}", file=sys.stderr)
        if attempt + 1 < retries:
            time.sleep(wait)
    raise RuntimeError(f"failed after {retries} tries: {url} ({err})")


def tap_sync(adql, fmt="csv"):
    data = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": fmt,
                                   "QUERY": adql}).encode()
    return http(f"{TAP}/sync", data=data)[0]


def tap_async(adql, fmt="csv", poll=10, max_wait=3600):
    """Submit an async job, poll until COMPLETED, return the result bytes."""
    data = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": fmt,
                                   "PHASE": "RUN", "QUERY": adql}).encode()
    _, job_url = http(f"{TAP}/async", data=data)
    job_url = job_url.rstrip("/")
    if job_url.endswith("/async"):
        raise RuntimeError("async submit did not redirect to a job URL")
    print(f"  async job: {job_url}", file=sys.stderr)
    t0 = time.time()
    while True:
        phase = http(f"{job_url}/phase", timeout=60)[0].decode().strip()
        if phase == "COMPLETED":
            return http(f"{job_url}/results/result")[0]
        if phase in ("ERROR", "ABORTED"):
            raise RuntimeError(f"async job {phase}: {http(job_url, timeout=60)[0][:1500]!r}")
        if time.time() - t0 > max_wait:
            raise RuntimeError(f"async job still {phase} after {max_wait}s: {job_url}")
        time.sleep(poll)


def datalink_csv(source_ids, retrieval_type, release="Gaia DR4", structure="DATAMODEL_GAIA"):
    """Fetch a DataLink product for a list of source_ids; return one CSV (header once)."""
    params = {"RETRIEVAL_TYPE": retrieval_type, "ID": ",".join(str(s) for s in source_ids),
              "RELEASE": release, "DATA_STRUCTURE": structure, "FORMAT": "csv",
              "VALID_DATA": "false"}
    body, _ = http(DATALINK, data=urllib.parse.urlencode(params).encode(), timeout=900)
    parts = []
    if body[:2] == b"PK":
        z = zipfile.ZipFile(io.BytesIO(body))
        for name in sorted(z.namelist()):
            parts.append(z.read(name).decode("utf-8"))
    else:
        parts.append(body.decode("utf-8"))
    header, rows = None, []
    for p in parts:
        lines = [ln for ln in p.splitlines() if ln.strip()]
        if not lines:
            continue
        if header is None:
            header = lines[0]
        elif lines[0] != header:
            raise RuntimeError("DataLink parts have different headers")
        rows.extend(lines[1:])
    return (header + "\n" + "\n".join(rows) + "\n").encode("utf-8"), len(parts)
