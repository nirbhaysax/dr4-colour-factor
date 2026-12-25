"""fetch_pc1b_bright.py: bright-quasar supplement to Positive Controls 1 and 2.

Why: the PC1 sample came out G = 17.15-19.0, so the bright end that the blazar kill test uses
(G 13.5-17: other window classes, gating) was untested (LOG.md, 2026-12-15).
Selection rule (fixed before fitting; Claude's pick, 2026-12-15). Two earlier rules were dropped
before any epoch data were fetched: PC1's CRF4 slice held only 3 sources this bright, and a
random_index scan of gaia_source timed out (HTTP 408) even in chunks of 1.5M.
  ICRF3 sources in DR4 (gaia_crf4_external_names, catalogue_id = 3, ICRF designations), looked up
  in gaia_source: 13.5 <= phot_g_mean_mag < 17, ruwe < 1.4; the first N by random_index (N = 20 on 2026-12-15,
  raised to 60 the same day after review 002 asked for more bright-noise sources; the first 20 are unchanged).
  ICRF3 sources are radio-loud (many blazars). Fine for PC1 (astrometry reproduction); for PC2 any
  real flux-driven shift is uncorrelated with the simulated light curves, i.e. extra noise.
Downloads: catalogue astrometry (same columns as PC1) and DataLink EPOCH_ASTROMETRY, one source per
request (resumable). Run from the repo root.
"""
import csv
import io
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from fetch_pc1_quasars import COLS  # noqa: E402  (same columns as PC1)
from gaia_tap import DATALINK, TAP, datalink_csv, tap_sync  # noqa: E402
from manifest import write_manifest  # noqa: E402

RAW = Path("data/raw")
N = 60
G_MIN, G_MAX = 13.5, 17.0
SAMPLE = RAW / "pc1b_sample.csv"
EPOCH = RAW / "pc1b_epoch_astrometry.csv"
PARTS = RAW / "pc1b_epoch_parts"

ADQL_ICRF = """SELECT source_id, source_name_in_catalogue FROM gaiadr4.gaia_crf4_external_names
WHERE catalogue_id = 3"""
ADQL_SOURCE = "SELECT " + COLS + "\nFROM gaiadr4.gaia_source\nWHERE source_id IN ({ids})"
ADQL_CRF4 = """SELECT source_id, source_category, in_crf3, in_crf4 FROM gaiadr4.gaia_crf4
WHERE source_id IN ({ids})"""


def rows_of(body):
    return list(csv.DictReader(io.StringIO(body.decode("utf-8"))))


def main():
    RAW.mkdir(parents=True, exist_ok=True)
    if not SAMPLE.exists():
        icrf = {r["source_id"]: r["source_name_in_catalogue"] for r in rows_of(tap_sync(ADQL_ICRF))}
        ids = sorted(icrf)
        rows = []
        for i in range(0, len(ids), 500):
            rows += rows_of(tap_sync(ADQL_SOURCE.format(ids=", ".join(ids[i:i + 500]))))
        keep = [r for r in rows if r["phot_g_mean_mag"] and r["ruwe"]
                and G_MIN <= float(r["phot_g_mean_mag"]) < G_MAX and float(r["ruwe"]) < 1.4]
        n_pass = len(keep)
        keep = sorted(keep, key=lambda r: int(r["random_index"]))[:N]
        crf = {r["source_id"]: r for r in rows_of(tap_sync(ADQL_CRF4.format(ids=", ".join(r["source_id"] for r in keep))))}
        for r in keep:
            r["icrf_name"] = icrf[r["source_id"]]
            for k in ("source_category", "in_crf3", "in_crf4"):
                r[k] = crf.get(r["source_id"], {}).get(k, "")
        with open(SAMPLE, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(keep[0].keys()))
            w.writeheader()
            w.writerows(keep)
        write_manifest("pc1b_sample", service=TAP + "/sync",
                       query={"icrf_ids": ADQL_ICRF, "astrometry": ADQL_SOURCE.format(ids="<ICRF3 ids, 500 per query>"),
                              "crf4": ADQL_CRF4.format(ids="<selected ids>")},
                       output_files=[SAMPLE], n_rows=len(keep),
                       notes=f"{len(ids)} ICRF3 sources, {len(rows)} in gaia_source, {n_pass} pass "
                             f"{G_MIN}<=G<{G_MAX}, ruwe<1.4; first {N} by random_index")
        print(f"saved {SAMPLE}: {len(keep)} of {n_pass} passing ({len(ids)} ICRF3, {len(rows)} in gaia_source)")
    ids = [r["source_id"] for r in csv.DictReader(open(SAMPLE, encoding="utf-8"))]
    if not EPOCH.exists():
        PARTS.mkdir(exist_ok=True)
        for k, sid in enumerate(ids):
            part = PARTS / f"src_{k:02d}.csv"
            if not part.exists():
                part.write_bytes(datalink_csv([sid], "EPOCH_ASTROMETRY")[0])
                print(f"saved {part}", flush=True)
        texts = [(PARTS / f"src_{k:02d}.csv").read_text(encoding="utf-8").splitlines() for k in range(len(ids))]
        EPOCH.write_text("\n".join([texts[0][0]] + [ln for t in texts for ln in t[1:] if ln.strip()]) + "\n",
                         encoding="utf-8")
        rows = list(csv.DictReader(open(EPOCH, encoding="utf-8")))
        got = {r["source_id"] for r in rows}
        write_manifest("pc1b_epoch_astrometry", service=DATALINK,
                       query={"RETRIEVAL_TYPE": "EPOCH_ASTROMETRY", "RELEASE": "Gaia DR4",
                              "DATA_STRUCTURE": "DATAMODEL_GAIA", "FORMAT": "csv", "VALID_DATA": "false",
                              "ID": "source_ids in pc1b_sample.csv, 1 per request"},
                       output_files=[EPOCH], n_rows=len(rows), notes=f"{len(got)} of {len(ids)} sources")
        print(f"saved {EPOCH}: {len(rows)} transits, {len(got)} of {len(ids)} sources")


if __name__ == "__main__":
    main()
