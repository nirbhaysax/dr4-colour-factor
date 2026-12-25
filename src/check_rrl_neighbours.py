"""check_rrl_neighbours.py: repeat the 3 arcsec isolation cut of ALL RR Lyrae candidates with neighbours_box.py (2026-12-22), because the
original query could have been cut off at the archive's row limit. Outputs: data/raw/c1_rrl_neighbours_recheck.csv,
results/c1_rrl_neighbours_recheck.json. Run from the repo root; rerun until it says DONE."""
import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import neighbours_box as nb  # noqa: E402

f = Path("data/raw/c1_rrl_neighbours_recheck.csv")
rd = lambda p: pd.read_csv(p, dtype={"source_id": "int64"})
c, s, pil = rd("data/raw/c1_rrl_full_candidates.csv"), rd("data/raw/c1_rrl_full_sample.csv"), rd("data/raw/c1_rrl_pilot_sample.csv")
topup = rd("data/raw/c1_rrl_full_topup.csv")
cols = ["source_id", "ra", "dec"]
want = pd.concat([x[cols] for x in (c, s, pil, topup)]).drop_duplicates("source_id")
if nb.run(want, f):
    n = rd(f).set_index("source_id")
    m = c.merge(n.add_suffix("_new"), left_on="source_id", right_index=True)
    used = rd("data/derived/c1_pf15_real.csv").source_id.unique()
    out = {"c1_nbr_n_candidates": len(m), "c1_nbr_n_changed": int((m.n_neighbours_3as != m.n_neighbours_3as_new).sum()),
           "c1_nbr_n_wrongly_isolated_candidates": int(((m.n_neighbours_3as == 0) & (m.n_neighbours_3as_new > 0)).sum()),
           "c1_nbr_n_used_stars": len(used), "c1_nbr_n_used_checked": int(pd.Index(used).isin(n.index).sum()),
           "c1_nbr_n_used_with_neighbour": int((n.reindex(used).n_neighbours_3as > 0).sum()),
           "c1_nbr_n_pilot_with_neighbour": int((n.reindex(pil.source_id).n_neighbours_3as > 0).sum())}
    Path("results/c1_rrl_neighbours_recheck.json").write_text(json.dumps(out, indent=1))
    print("DONE", out)
