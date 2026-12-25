"""c1_v5_blend_summary.py: how blended is the Version 5 primary sample, from catalogue columns -> results/c1_v5_blend.json (review 009, finding 1)."""
import json

import v5_common as v5

s = v5.sample()
p = s[s.primary == 1]
q = p.excess_resid
o = {"c1_v5_n_primary_sample": len(p), "c1_v5_excess_resid_p16": float(q.quantile(.16)), "c1_v5_excess_resid_p84": float(q.quantile(.84)),
     "c1_v5_excess_resid_p95": float(q.quantile(.95)), "c1_v5_n_excess_gt_0p05": int((q > .05).sum()), "c1_v5_n_excess_gt_0p10": int((q > .10).sum()),
     "c1_v5_n_with_blended_transits": int((p.n_blended_tr > 0).sum()), "c1_v5_ipd_multi_gt_5pc": int((p.ipd_frac_multi_peak > 0.05).sum()),
     **{f"c1_v5_n_{b}": int(n) for b, n in s.band.value_counts().items()}}
(v5.ROOT / "results/c1_v5_blend.json").write_text(json.dumps(o, indent=1))
print(o)
