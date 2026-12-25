"""fetch_tap_schema.py: live Gaia DR4 TAP_SCHEMA (table + column list) for Step 0.

Standard library only. Run from the repo root:  python src/fetch_tap_schema.py
Writes data/raw/dr4_tap_tables.csv, data/raw/dr4_tap_columns.csv and a manifest each.
Skips files that already exist.
"""
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from manifest import write_manifest  # noqa: E402

SERVICE = "https://gea.esac.esa.int/tap-server/tap"
QUERIES = {
    "dr4_tap_tables": """
SELECT table_name, table_type, description
FROM tap_schema.tables
WHERE schema_name = 'gaiadr4'
ORDER BY table_name
""",
    "dr4_tap_columns": """
SELECT table_name, column_name, datatype, arraysize, unit, ucd, indexed, description
FROM tap_schema.columns
WHERE table_name LIKE 'gaiadr4.%'
ORDER BY table_name, column_index
""",
}


def tap_sync_csv(adql, timeout=300, retries=3):
    data = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL",
                                   "FORMAT": "csv", "QUERY": adql}).encode()
    for attempt in range(retries):
        try:
            req = urllib.request.Request(f"{SERVICE}/sync", data=data)
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            if e.code == 403:
                raise
            wait = 120 * (attempt + 1)
        except (urllib.error.URLError, TimeoutError) as e:
            wait = 30 * (attempt + 1)
            err = e
        print(f"attempt {attempt + 1} failed, waiting {wait}s", file=sys.stderr)
        time.sleep(wait)
    raise RuntimeError("TAP query failed after retries")


def main():
    for name, adql in QUERIES.items():
        out = Path("data/raw") / f"{name}.csv"
        if out.exists():
            print(f"{out} exists, skipping")
            continue
        body = tap_sync_csv(adql)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_bytes(body)
        n_rows = max(body.decode("utf-8", "replace").count("\n") - 1, 0)
        write_manifest(name, service=SERVICE, query=adql, output_files=[out], n_rows=n_rows,
                       notes="Step 0 live schema check (QUESTION.md v1.1)")
        print(f"saved {out} (~{n_rows} rows)")


if __name__ == "__main__":
    main()
