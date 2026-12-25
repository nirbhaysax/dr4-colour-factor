"""c1_within_visit.py: does the DR4 column fit between the CCDs of one visit? (audit of 24 December 2026; descriptive, not planned)
The single-star fits of Version 4 ("gs" model, colours converted with the dust map and each star's metallicity) already contain this factor: g_w scales the part of colour_factor_al that differs between the CCDs of a visit
(g_v in Appendix A of the paper; 1 = the column is right). Here the values of all stars are averaged per field of view as in src/c1_synth_star.py: weights from the errors of the stars, each magnitude bin divided by the share
of a simulated signal that the fit returns (results/c1_injection_fov_full.json). Error: scatter between stars.
Usage: python src/c1_within_visit.py -> results/c1_within_visit.json"""
import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import c1_postfreeze as pf  # noqa: E402
from c1_synth_star import ROOT, stack_deatt  # noqa: E402

d = pd.read_csv(ROOT / "data/derived/c1_v4_dust.csv", dtype={"source_id": "int64"})
I = json.loads((ROOT / "results/c1_injection_fov_full.json").read_text())
R = lambda w, b, q: I[f"c1_injfov_T3_resamp_g1_G2gsplit_{w}_{b}_{q}"]
o = {}
for case in ("map", "L"):
    for v in (1, 2):
        m, e, n = stack_deatt(d[d[f"skip_{case}_gs"].fillna(1) == 0] if f"skip_{case}_gs" in d else d, f"{case}_gs_g_w{v}", {b: R(f"w{v}", b, "mean") for b in pf.BANDS}, R(f"w{v}", "all", "mc_se"), R(f"w{v}", "all", "pull_sd_centred"))
        o.update({f"c1_wv_{case}{v}": m, f"c1_wv_{case}{v}_err": e, f"c1_wv_{case}{v}_n": n})
(ROOT / "results/c1_within_visit.json").write_text(json.dumps(o, indent=1))
print(json.dumps(o, indent=1))
