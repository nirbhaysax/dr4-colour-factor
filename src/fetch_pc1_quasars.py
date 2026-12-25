"""fetch_pc1_quasars.py: data for Positive Control 1 (QUESTION.md v1.1, G2).

Selection rule (fixed before looking at any epoch data; Claude's pick, 2026-12-15):
  1. Gaia-CRF4 members (gaia_crf4.in_crf4 = true) with MOD(source_id, 997) = 0: a pseudo-random,
     all-sky slice (the archive aborts anonymous jobs after 60 s, so a full join + sort is not possible).
  2. Look those up in gaia_source; keep 14 <= phot_g_mean_mag <= 19 and ruwe < 1.4.
  3. Take the first N = 50 by gaia_source.random_index.
Downloads: the slice's catalogue astrometry (errors, correlations) and the DataLink
EPOCH_ASTROMETRY product for the 50 (all transits, VALID_DATA=false).
Run from the repo root:  python src/fetch_pc1_quasars.py   (skips files that exist)
"""
import csv
import io
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from gaia_tap import DATALINK, TAP, datalink_csv, tap_sync  # noqa: E402
from manifest import write_manifest  # noqa: E402

RAW = Path("data/raw")
N = 50
BATCH = 1
MODULUS = 997
SLICE = RAW / "pc1_crf4_slice.csv"
SAMPLE = RAW / "pc1_sample.csv"
EPOCH = RAW / "pc1_epoch_astrometry.csv"

ADQL_SLICE = f"""
SELECT source_id, source_category, in_crf3
FROM gaiadr4.gaia_crf4
WHERE in_crf4 = 'true' AND MOD(source_id, {MODULUS}) = 0
"""
COLS = """source_id, random_index, ref_epoch, ra, dec, ra_error, dec_error, parallax, parallax_error,
pmra, pmra_error, pmdec, pmdec_error, pseudocolour, pseudocolour_error, astrometric_params,
nu_eff_used_in_astrometry, ra_dec_corr, ra_parallax_corr, ra_pmra_corr, ra_pmdec_corr,
dec_parallax_corr, dec_pmra_corr, dec_pmdec_corr, parallax_pmra_corr, parallax_pmdec_corr,
pmra_pmdec_corr, astrometric_n_obs_al, astrometric_n_good_obs_al, astrometric_matched_transits,
astrometric_chi2_al, astrometric_gof_al, astrometric_excess_noise, ruwe, phot_g_mean_mag, bp_rp,
ipd_frac_multi_peak"""
ADQL_SOURCE = "SELECT " + COLS + "\nFROM gaiadr4.gaia_source\nWHERE source_id IN ({ids})"


def read_csv_bytes(b):
    return list(csv.DictReader(io.StringIO(b.decode("utf-8"))))


def main():
    RAW.mkdir(parents=True, exist_ok=True)
    if not SLICE.exists():
        body = tap_sync(ADQL_SLICE)
        SLICE.write_bytes(body)
        write_manifest("pc1_crf4_slice", service=TAP + "/sync", query=ADQL_SLICE,
                       output_files=[SLICE], n_rows=len(read_csv_bytes(body)),
                       notes="step 1 of the PC1 selection rule")
    slice_rows = list(csv.DictReader(open(SLICE, encoding="utf-8")))
    cat = {r["source_id"]: r for r in slice_rows}
    print(f"CRF4 slice: {len(slice_rows)} sources")

    if not SAMPLE.exists():
        ids = [r["source_id"] for r in slice_rows]
        rows = []
        for i in range(0, len(ids), 500):
            rows += read_csv_bytes(tap_sync(ADQL_SOURCE.format(ids=", ".join(ids[i:i + 500]))))
        found = len(rows)
        keep = [r for r in rows if r["phot_g_mean_mag"] and r["ruwe"]
                and 14 <= float(r["phot_g_mean_mag"]) <= 19 and float(r["ruwe"]) < 1.4]
        keep.sort(key=lambda r: int(r["random_index"]))
        keep = keep[:N]
        if len(keep) < N:
            sys.exit(f"only {len(keep)} pass the cuts")
        for r in keep:
            r["source_category"] = cat[r["source_id"]]["source_category"]
            r["in_crf3"] = cat[r["source_id"]]["in_crf3"]
        with open(SAMPLE, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(keep[0].keys()))
            w.writeheader()
            w.writerows(keep)
        write_manifest("pc1_sample", service=TAP + "/sync",
                       query=ADQL_SOURCE.format(ids="<source_ids from pc1_crf4_slice.csv, 500 per query>"),
                       output_files=[SAMPLE], n_rows=len(keep),
                       notes=f"{found} of {len(ids)} slice sources found in gaia_source; cuts "
                             f"14<=G<=19, ruwe<1.4; first {N} by random_index")
        print(f"saved {SAMPLE}: {len(keep)} sources ({found} slice sources in gaia_source)")

    ids = [r["source_id"] for r in csv.DictReader(open(SAMPLE, encoding="utf-8"))]
    if not EPOCH.exists():
        # Resumable: batches of BATCH sources (1: multi-source requests were dropped by the busy archive), each saved to PARTS/ before the next (each request
        # takes minutes while the archive is busy). Re-run the script until it reports done.
        parts_dir = RAW / "pc1_epoch_parts"
        parts_dir.mkdir(exist_ok=True)
        batches = [ids[i:i + BATCH] for i in range(0, len(ids), BATCH)]
        for k, b in enumerate(batches):
            part = parts_dir / f"batch_{k:02d}.csv"
            if part.exists():
                continue
            body, _ = datalink_csv(b, "EPOCH_ASTROMETRY")
            part.write_bytes(body)
            print(f"saved {part}")
        texts = [(parts_dir / f"batch_{k:02d}.csv").read_text(encoding="utf-8").splitlines()
                 for k in range(len(batches))]
        if any(t[0] != texts[0][0] for t in texts):
            sys.exit("batch headers differ")
        EPOCH.write_text("\n".join([texts[0][0]] + [ln for t in texts for ln in t[1:] if ln.strip()]) + "\n",
                         encoding="utf-8")
        rows = list(csv.DictReader(open(EPOCH, encoding="utf-8")))
        got = {r["source_id"] for r in rows}
        write_manifest("pc1_epoch_astrometry", service=DATALINK,
                       query={"RETRIEVAL_TYPE": "EPOCH_ASTROMETRY", "RELEASE": "Gaia DR4",
                              "DATA_STRUCTURE": "DATAMODEL_GAIA", "FORMAT": "csv",
                              "VALID_DATA": "false", "ID": f"source_ids in pc1_sample.csv, {BATCH} per request"},
                       output_files=[EPOCH], n_rows=len(rows),
                       notes=f"{len(got)} of {len(ids)} sources returned")
        print(f"saved {EPOCH}: {len(rows)} transits, {len(got)} of {len(ids)} sources")

if __name__ == "__main__":
    main()
