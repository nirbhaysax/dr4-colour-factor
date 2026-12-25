"""fetch_c1_counts.py: candidate counts for the C1 full-sample rule (review 003 finding 4(iii)).

Histograms (0.5 mag in int_average_g) of
  1. gaiadr4.vari_rrlyrae with peak_to_peak_g > 0.5 (the pilot's amplitude cut), G 10-20;
  2. gaiadr4.vari_cepheid by type_best_classification, peak_to_peak_g > 0.3, G 6-20 (second population, bright end).
Counts only (before the isolation and NSS cuts; the pilot's pass fractions were 0.83 / 0.63 / 0.56 by band).
Outputs: data/raw/c1_counts_rrl.csv, data/raw/c1_counts_cep.csv (+ manifests). Skips a file that exists.
Run from the repo root:  python src/fetch_c1_counts.py   (standard library only)
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from gaia_tap import TAP, tap_sync  # noqa: E402
from manifest import write_manifest  # noqa: E402

RAW = Path("data/raw")
Q = {
    # ADQL on the Gaia archive groups only by plain columns, so the bin is computed in a subquery.
    "c1_counts_rrl": """SELECT t.g_bin, COUNT(*) AS n
FROM (SELECT FLOOR(int_average_g * 2) / 2.0 AS g_bin
      FROM gaiadr4.vari_rrlyrae
      WHERE peak_to_peak_g > 0.5 AND int_average_g >= 10 AND int_average_g < 20) AS t
GROUP BY t.g_bin
ORDER BY t.g_bin""",
    "c1_counts_cep": """SELECT t.cep_type, t.g_bin, COUNT(*) AS n
FROM (SELECT type_best_classification AS cep_type, FLOOR(int_average_g * 2) / 2.0 AS g_bin
      FROM gaiadr4.vari_cepheid
      WHERE peak_to_peak_g > 0.3 AND int_average_g >= 6 AND int_average_g < 20) AS t
GROUP BY t.cep_type, t.g_bin
ORDER BY t.cep_type, t.g_bin""",
}


def main():
    for name, q in Q.items():
        out = RAW / f"{name}.csv"
        if out.exists():
            print(f"{out} exists, skipped")
            continue
        body = tap_sync(q)
        out.write_bytes(body)
        n = body.decode().count("\n") - 1
        write_manifest(name, service=TAP, query=q, output_files=[out.as_posix()], n_rows=n,
                       notes="review 003 finding 4(iii): candidate counts before isolation/NSS cuts")
        print(f"{out}: {n} rows")


if __name__ == "__main__":
    main()
