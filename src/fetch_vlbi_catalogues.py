"""fetch_vlbi_catalogues.py: radio inputs for the blazar sample (QUESTION.md v1.1, sample cut 1).

1. Radio Fundamental Catalog, release rfc_2026d (VLBI positions), from astrogeo.org.
   Dataset DOI 10.25966/dhrk-zh08; paper Petrov & Kovalev 2025, ApJS 276, 38 (doi:10.3847/1538-4365/ad8c36).
2. Parsec-scale jet directions for 9220 AGN: Plavin, Kovalev & Pushkarev 2022, ApJS 260, 4
   (doi:10.3847/1538-4365/ac6352), VizieR J/ApJS/260/4/table2 (dataset doi:10.26093/cds/vizier.22600004),
   all rows and columns as VizieR ASU TSV (its header carries the column descriptions). Plavin 2026
   reads the same table. Tried at CDS first, then at the official VizieR mirror at IDIA (CDS was
   unavailable on 2026-12-15).
Each file gets a manifest; files that exist are skipped. A failed source is reported and the
others still run.
Run from the repo root:  python src/fetch_vlbi_catalogues.py
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from gaia_tap import http  # noqa: E402
from manifest import write_manifest  # noqa: E402

RAW = Path("data/raw")
ASU = "viz-bin/asu-tsv?-source=J/ApJS/260/4/table2&-out.max=unlimited&-out.all=1"
FILES = {  # name: ([urls tried in order], file name, bytes the file must contain)
    "rfc_2026d_cat": (["https://astrogeo.org/sol/rfc/rfc_2026d/rfc_2026d_cat.txt"], "rfc_2026d_cat.txt",
                      b"VLBI SOURCE POSITION CATALOGUE"),
    "jetdir_plavin2022_table2": (["https://vizier.cds.unistra.fr/" + ASU, "https://vizier.idia.ac.za/" + ASU],
                                 "jetdir_plavin2022_table2.tsv", b"J/ApJS/260/4/table2"),
}


def main():
    RAW.mkdir(parents=True, exist_ok=True)
    failed = []
    for name, (urls, fname, must_contain) in FILES.items():
        out = RAW / fname
        if out.exists():
            print(f"{out} exists, skipping")
            continue
        body = None
        for url in urls:
            try:
                b, final = http(url, timeout=300, retries=2)
            except Exception as e:  # report and try the next
                failed.append(f"{name}: {url}: {e}"[:300])
                continue
            if b.lstrip()[:15].lower().startswith((b"<!doctype", b"<html")) or must_contain not in b[:20000]:
                failed.append(f"{name}: {url}: HTML/unexpected page, not the data file")
                continue
            body = b
            break
        if body is None:
            continue
        out.write_bytes(body)
        n = body.count(b"\n")
        write_manifest(name, service=url, query="GET", output_files=[out], n_rows=n,
                       notes=f"downloaded from {final}; earlier attempts: {failed[-1:] if failed and name in failed[-1] else 'none'}")
        print(f"saved {out} ({len(body)} bytes, {n} lines)")
    for f in failed:
        print("attempt failed:", f)
    missing = [n for n, (_, fn, _) in FILES.items() if not (RAW / fn).exists()]
    print("missing:", missing or "none")
    return 1 if missing else 0


if __name__ == "__main__":
    sys.exit(main())
