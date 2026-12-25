"""c1_v5_sizing.py: counts, expected precision and colour-conversion slopes for the Version 5 draft. Catalogue data and model spectra only;
no Cepheid epoch data. Inputs: data/raw/v5_cep_candidates.csv, the RR Lyrae sample tables, data/derived/c1_pf15_real.csv, results/c1_pf15.json,
data/raw/synth. Output: results/c1_v5_sizing.json. Run from the repo root: python src/c1_v5_sizing.py
Expected error of a Cepheid cell = calibrated g_t error of the RR Lyrae bin (PF15 "map", C_w) x (median BP-minus-RP amplitude ratio) x
sqrt(median transit ratio) x sqrt(star ratio): an estimate, not a promise."""
import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
os.chdir(ROOT)
import c1_synth_nu as sn  # noqa: E402
import c1_synth_star as ss  # noqa: E402

rd = lambda p: pd.read_csv(p, dtype={"source_id": "int64"})
out = {}
c = rd("data/raw/v5_cep_candidates.csv")
c["nss_types"] = c.nss_types.fillna("")
c["damp"] = c.peak_to_peak_bp - c.peak_to_peak_rp
q = c[(c.type_best_classification == "DCEP") & (c.peak_to_peak_g > 0.4) & (c.mode_best_classification != "MULTI")].copy()  # MULTI: review 009
q["pass_"] = (q.n_neighbours_3as == 0) & (q.nss_types == "") & (q.astrometric_params == 95) & q.nu_eff_used_in_astrometry.notna()
p = q[q.pass_]
CELLS = (("12-14.5", 12, 14.5), ("14.5-16", 14.5, 16), ("16-17", 16, 17))
for b, lo, hi in CELLS:
    for reg in ("LMC", "SMC", "MW"):
        a, x = (t[(t.region == reg) & (t.int_average_g >= lo) & (t.int_average_g < hi)] for t in (q, p))
        out.update({f"c1_v5_n_cand_{reg}_{b}": len(a), f"c1_v5_n_pass_{reg}_{b}": len(x), f"c1_v5_bprp_{reg}_{b}": float(x.bp_rp.median()),
                    f"c1_v5_colour_amp_{reg}_{b}": float(x.damp.median()), f"c1_v5_transits_{reg}_{b}": float(x.astrometric_matched_transits.median())})
real, pf = rd("data/derived/c1_pf15_real.csv"), json.load(open("results/c1_pf15.json"))
s = pd.concat([rd("data/raw/c1_rrl_full_sample.csv"), rd("data/raw/c1_rrl_full_topup.csv")]).drop_duplicates("source_id")
s["damp"] = s.peak_to_peak_bp - s.peak_to_peak_rp
m = real.merge(s[["source_id", "damp", "astrometric_matched_transits"]], on="source_id", how="left")
for v in (1, 2):
    w, gw = {"LMC": 0.0, "SMC": 0.0}, 0.0
    for b, lo, hi in CELLS[1:]:
        r = m[m.band == b]
        for reg in w:
            x = p[(p.region == reg) & (p.int_average_g >= lo) & (p.int_average_g < hi)]
            e = pf[f"c1_pf15_map_old{v}_{b}_err"] * (r.damp.median() / x.damp.median()) * np.sqrt(
                r.astrometric_matched_transits.median() / x.astrometric_matched_transits.median() * r[f"map_old_g_t{v}"].notna().sum() / len(x))
            w[reg] += e ** -2
            gw += e ** -2 * pf[f"c1_pf15_map_old{v}_{b}"]
    tot = sum(w.values())
    out.update({f"c1_v5_err_fov{v}_{k}": float(x ** -0.5) for k, x in w.items()})
    out[f"c1_v5_err_fov{v}_both"] = float(tot ** -0.5)
    out[f"c1_v5_rrl_expect_fov{v}"] = float(gw / tot)          # RR Lyrae g_t in the same bins, Cepheid weights
    out[f"c1_v5_power_sigma_fov{v}"] = float((1 - gw / tot) * tot ** 0.5)
lam, S, zp = sn.passbands()


def slope(lg, mh, av, Ts):
    o = [sn.synth(lam, S, zp, *sn.spectrum(t, lg, mh, ss.ALPHA), av) for t in Ts]
    C, nu = np.array([x[0] for x in o]), np.array([x[1]["A"] for x in o])
    return float(np.polyfit(C, nu, 1)[0] / np.polyfit(C, sn.nu_lindegren(C), 1)[0])


ce = [slope(lg, mh, av, range(5000, 6751, 250)) for lg in (1.5, 2.0, 2.5) for mh in (-0.5, -1.0) for av in (0.0, 0.15, 0.3, 0.6)]
rr = [slope(lg, -1.5, av, range(6000, 7501, 250)) for lg in (2.5, 3.0) for av in (0.0, 0.15, 0.3, 0.6)]
out.update({"c1_v5_slope_ceph_min": min(ce), "c1_v5_slope_ceph_max": max(ce), "c1_v5_slope_rrl_min": min(rr), "c1_v5_slope_rrl_max": max(rr)})
Path("results/c1_v5_sizing.json").write_text(json.dumps(out, indent=1))
for k, v in out.items():
    if "MW" not in k:
        print(k, round(v, 3))
