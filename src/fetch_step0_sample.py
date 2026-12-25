"""fetch_step0_sample.py: Step 0 live checks on one Gaia-CRF4 quasar.

Standard library only. Run from the repo root:  python src/fetch_step0_sample.py
1. TAP: DR4 ref_epoch, and the catalogue_id counts in gaia_crf4_external_names.
2. TAP: CRF4 names containing '0851' in the radio/blazar catalogues. OJ 287 (0851+202) is NOT
   in gaia_crf4_external_names, so the format check uses the radio source 0851-367 instead.
3. DataLink: its EPOCH_ASTROMETRY and EPOCH_PHOTOMETRY (CSV) to confirm columns and the
   transit_id join. Skips files that already exist; writes a manifest per file.
"""
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from manifest import write_manifest  # noqa: E402

TAP = "https://gea.esac.esa.int/tap-server/tap"
DATALINK = "https://gea.esac.esa.int/data-server/data"
RAW = Path("data/raw")

QUERIES = {
    "dr4_ref_epoch": "SELECT TOP 5 ref_epoch, COUNT(*) AS n FROM gaiadr4.gaia_source "
                     "WHERE random_index < 100000 GROUP BY ref_epoch",
    "dr4_crf4_name_catalogues": "SELECT catalogue_id, COUNT(*) AS n, MIN(source_name_in_catalogue) AS example "
                                "FROM gaiadr4.gaia_crf4_external_names GROUP BY catalogue_id ORDER BY catalogue_id",
    "dr4_step0_sample_source": """
SELECT n.catalogue_id, n.source_name_in_catalogue, g.source_id, g.ra, g.dec, g.phot_g_mean_mag,
       g.ref_epoch, g.astrometric_params, g.pmra, g.pmdec, g.parallax,
       g.astrometric_matched_transits, g.ruwe, g.ipd_frac_multi_peak
FROM gaiadr4.gaia_crf4_external_names AS n
JOIN gaiadr4.gaia_source AS g ON g.source_id = n.source_id
WHERE n.catalogue_id IN (3, 4, 5, 25, 30, 34, 35, 36) AND n.source_name_in_catalogue LIKE '%0851%'
""",
}


def get(url, data=None, timeout=300, retries=3):
    for attempt in range(retries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, data=data), timeout=timeout) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            if e.code == 403:
                raise
            print(f"HTTP {e.code}: {e.read()[:300]!r}", file=sys.stderr)
            wait = 120 * (attempt + 1)
        except (urllib.error.URLError, TimeoutError) as e:
            print(f"{e}", file=sys.stderr)
            wait = 30 * (attempt + 1)
        if attempt + 1 < retries:
            time.sleep(wait)
    raise RuntimeError(f"failed: {url}")


def tap(adql):
    data = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv",
                                   "QUERY": adql}).encode()
    return get(f"{TAP}/sync", data=data)


def save(name, body, service, query, notes=""):
    out = RAW / f"{name}.csv"
    out.write_bytes(body)
    n = max(body.decode("utf-8", "replace").count("\n") - 1, 0)
    write_manifest(name, service=service, query=query, output_files=[out], n_rows=n, notes=notes)
    print(f"saved {out}")
    return out


def main():
    RAW.mkdir(parents=True, exist_ok=True)
    for name, adql in QUERIES.items():
        if not (RAW / f"{name}.csv").exists():
            save(name, tap(adql), TAP, adql, notes="Step 0 live check")
    import csv
    rows = list(csv.DictReader(open(RAW / "dr4_step0_sample_source.csv", encoding="utf-8")))
    print("\n".join(f"{r['catalogue_id']:>3} {r['source_name_in_catalogue']:28s} {r['source_id']} G={r['phot_g_mean_mag']}" for r in rows))
    ids = sorted({r["source_id"] for r in rows if r["source_name_in_catalogue"] == "0851-367"})
    if len(ids) != 1:
        sys.exit(f"expected one source_id for 0851-367, got {ids}")
    sid = ids[0]
    print("0851-367 source_id:", sid)
    for rtype in ["EPOCH_ASTROMETRY", "EPOCH_PHOTOMETRY"]:
        name = f"dr4_step0_{rtype.lower()}"
        if (RAW / f"{name}.csv").exists():
            continue
        params = {"RETRIEVAL_TYPE": rtype, "ID": sid, "RELEASE": "Gaia DR4",
                  "DATA_STRUCTURE": "DATAMODEL_GAIA", "FORMAT": "csv", "VALID_DATA": "false"}
        url = f"{DATALINK}?{urllib.parse.urlencode(params)}"
        body = get(url)
        if body[:2] == b"PK":  # zipped response
            import io, zipfile
            z = zipfile.ZipFile(io.BytesIO(body))
            body = z.read(z.namelist()[0])
        save(name, body, DATALINK, url, notes=f"source_id {sid}")


if __name__ == "__main__":
    main()
