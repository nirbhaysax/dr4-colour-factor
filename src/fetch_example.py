"""Example fetch script: copy to src/fetch_<name>.py and edit.

Every download in the project is a script like this, never a one-off notebook
cell. It skips work already done, saves the data, and writes a manifest so the
exact query can be re-run later.

Run from the repo root:  python src/fetch_example.py
"""
from pathlib import Path

from manifest import write_manifest  # src/manifest.py, copied in by new_project.py

NAME = "example_gaia_sample"
OUT = Path("data/raw") / f"{NAME}.csv"

ADQL = """
SELECT TOP 100 source_id, ra, dec, parallax, parallax_error, phot_g_mean_mag, ruwe
FROM gaiadr3.gaia_source
WHERE parallax_over_error > 10 AND phot_g_mean_mag < 12
"""
SERVICE = "https://gea.esac.esa.int/tap-server/tap"


def main():
    if OUT.exists():
        print(f"{OUT} already exists, skipping (delete it to re-fetch)")
        return
    from astroquery.gaia import Gaia  # pip install astroquery

    job = Gaia.launch_job_async(ADQL)
    table = job.get_results()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    table.write(OUT, format="csv", overwrite=False)
    write_manifest(NAME, service=SERVICE, query=ADQL, output_files=[OUT],
                   n_rows=len(table), notes="example query; replace")
    print(f"saved {len(table)} rows to {OUT}")


if __name__ == "__main__":
    main()
