"""fetch_v5_blend_meta.py: catalogue counts of blended / contaminated BP and RP transits of the Version 5 candidates that pass the cuts (review 009,
findings 1 and 7). Catalogue columns only, no epoch data. Output: data/raw/v5_blend_meta.csv (+ manifest)."""
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import v5_common as v5  # noqa: E402
from fetch_c1_rrl_full import rows  # noqa: E402
from gaia_tap import TAP, tap_async  # noqa: E402
from manifest import write_manifest  # noqa: E402

OUT = Path("data/raw/v5_blend_meta.csv")
COLS = sys.argv[1].split(",")
if not OUT.exists():
    ids = [str(i) for i in v5.sample().source_id]
    q = "SELECT source_id, " + ", ".join(COLS) + " FROM gaiadr4.all_source_photometry WHERE source_id IN ({ids})"
    d = pd.concat([rows(tap_async(q.format(ids=", ".join(ids[i:i + 400])), poll=4)) for i in range(0, len(ids), 400)], ignore_index=True)
    assert set(map(str, d.source_id)) == set(ids) and d.source_id.is_unique
    d.to_csv(OUT, index=False)
    write_manifest("v5_blend_meta", service=TAP, query=q, output_files=[OUT], n_rows=len(d), notes="Version 5: blending counts, catalogue only")
print(len(pd.read_csv(OUT)), "rows")
