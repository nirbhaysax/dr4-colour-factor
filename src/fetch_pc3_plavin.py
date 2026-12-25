"""fetch_pc3_plavin.py: data for Positive Control 3 (QUESTION.md v1.1, G2).

The two example blazars of Plavin 2026 (ApJL, doi:10.3847/2041-8213/ae84d1, Fig. 8):
J1058+0133 and J1824+5651 (RFC names). Steps:
1. Their VLBI positions from data/raw/rfc_2026d_cat.txt (src/fetch_vlbi_catalogues.py).
2. Gaia DR4 counterparts: gaia_source within 1 arcsec of the VLBI position (QUESTION.md cut 2).
3. DataLink EPOCH_ASTROMETRY and EPOCH_PHOTOMETRY, one request per source and product.
Run from the repo root (after fetch_vlbi_catalogues.py). Skips files that exist.
"""
import csv
import io
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from gaia_tap import DATALINK, TAP, datalink_csv, tap_sync  # noqa: E402
from manifest import write_manifest  # noqa: E402
from rfc import read_rfc  # noqa: E402

RAW = Path("data/raw")
NAMES = ["J1058+0133", "J1824+5651"]
MATCHES = RAW / "pc3_matches.csv"
ADQL_CONE = """SELECT source_id, ra, dec, phot_g_mean_mag, bp_rp, ruwe, ipd_frac_multi_peak, ipd_frac_odd_win,
  astrometric_matched_transits, pmra, pmdec, parallax, astrometric_excess_noise,
  DISTANCE(POINT(ra, dec), POINT({ra}, {dec})) * 3600000 AS sep_mas
FROM gaiadr4.gaia_source
WHERE 1 = CONTAINS(POINT(ra, dec), CIRCLE({ra}, {dec}, {r}))"""


def main():
    rfc = read_rfc(RAW / "rfc_2026d_cat.txt").set_index("name")
    if not MATCHES.exists():
        out, queries = [], []
        for nm in NAMES:
            q = ADQL_CONE.format(ra=repr(float(rfc.loc[nm, "ra_deg"])), dec=repr(float(rfc.loc[nm, "dec_deg"])), r=1 / 3600)
            queries.append(q)
            rows = list(csv.DictReader(io.StringIO(tap_sync(q).decode("utf-8"))))
            for r in rows:
                r.update({"rfc_name": nm, "rfc_comnam": rfc.loc[nm, "comnam"],
                          "rfc_ra": rfc.loc[nm, "ra_deg"], "rfc_dec": rfc.loc[nm, "dec_deg"],
                          "n_within_1as": len(rows)})
            out += rows
        with open(MATCHES, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(out[0].keys()))
            w.writeheader()
            w.writerows(out)
        write_manifest("pc3_matches", service=TAP + "/sync", query=queries, output_files=[MATCHES],
                       n_rows=len(out), notes="DR4 sources within 1 arcsec of the RFC 2026d positions")
        print(f"saved {MATCHES}: {len(out)} rows")
    rows = list(csv.DictReader(open(MATCHES, encoding="utf-8")))
    for nm in NAMES:
        m = [r for r in rows if r["rfc_name"] == nm]
        if len(m) != 1:
            sys.exit(f"{nm}: {len(m)} DR4 sources within 1 arcsec; resolve by hand before going on")
        sid = m[0]["source_id"]
        for rtype in ("EPOCH_ASTROMETRY", "EPOCH_PHOTOMETRY"):
            name = f"pc3_{nm.replace('+', 'p')}_{rtype.lower()}"
            out = RAW / f"{name}.csv"
            if out.exists():
                continue
            body, _ = datalink_csv([sid], rtype)
            out.write_bytes(body)
            write_manifest(name, service=DATALINK,
                           query={"RETRIEVAL_TYPE": rtype, "RELEASE": "Gaia DR4", "DATA_STRUCTURE": "DATAMODEL_GAIA",
                                  "FORMAT": "csv", "VALID_DATA": "false", "ID": sid},
                           output_files=[out], n_rows=body.count(b"\n") - 1, notes=f"{nm} = DR4 {sid}")
            print(f"saved {out}", flush=True)


if __name__ == "__main__":
    main()
