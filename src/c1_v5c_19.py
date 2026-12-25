"""c1_v5c_19.py: the frozen Version 5 test (src/c1_v5c.py, not changed) with two repairs that the data forced. Written and committed before any Cepheid result was seen: QUESTION.md, "Version 5, deviation 1".
1. The first of the 20 time blocks (2014.55 - 2014.83) is left out in both fields, for the Cepheids, the RR Lyrae reference and all controls. No Cepheid has a usable observation there: AGIS used nothing before about 2014.79,
   and the Clouds were not observed in the two weeks that are left. The frozen code gave the empty block the value 0 with the error 0 and stopped ("Singular matrix"). 19 blocks are left, so one degree of freedom less.
2. The cutoff below which a direction counts as "not measured" goes from 1e-9 to 1e-6 of the largest eigenvalue: the Cepheid matrices are stored in single precision, so directions that are exactly zero show up at up to 2e-9,
   while the smallest real one is at 0.1. (RR Lyrae reference: double precision, smallest real one 0.03.)
Everything else is the frozen code: samples, fits, errors, limits, readings.
Usage: python src/c1_v5c_19.py check     RR Lyrae stand-in: repair 2 alone must give back results/c1_v5c_standin.json; then both repairs -> results/c1_v5c_standin19.json
       python src/c1_v5c_19.py summary   the Cepheids -> results/c1_v5c.json"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import c1_pf17 as c  # noqa: E402
import c1_pf17b as pb  # noqa: E402
import c1_postfreeze as pf  # noqa: E402
import c1_v5b as v5b  # noqa: E402
import c1_v5c as t  # noqa: E402
import v5_common as v5  # noqa: E402

_pinv = np.linalg.pinv
ROOT = v5.ROOT


def repair(blocks19):
    np.linalg.pinv = lambda a, rcond=1e-15, hermitian=False: _pinv(a, rcond=1e-6 if rcond == 1e-9 else rcond, hermitian=hermitian)
    a = int(blocks19)
    pb.BLOCK[("time", 1)], pb.BLOCK[("time", 2)] = slice(a, 20), slice(20 + a, 40)
    c.NT = 20 - a


def standin(suffix):
    """as the frozen 'standin' step"""
    v5b.npz = lambda: ROOT / "data/derived/c1_v5b_standin.npz"
    v5b.SUF["s"] = suffix
    s = pd.read_csv(ROOT / pf.SAMPLE, dtype={"source_id": "int64"})
    s = s[(s.phot_g_mean_mag >= 14.5) & (s.phot_g_mean_mag < 17)].reset_index(drop=True)
    s["region"], s["primary"] = np.where(s.index % 2, "LMC", "SMC"), 1
    s["gbin"] = np.where(s.phot_g_mean_mag < 16, "14.5-16", "16-17")
    s["band"], s["excess_resid"] = s.region + "_" + s.gbin, np.random.default_rng(1).normal(size=len(s))
    used = set(s.source_id)
    return t.summary(s, t.rrl_ref(lambda sid: np.array([j for j, q in enumerate(sid) if q not in used])))


if __name__ == "__main__":
    if sys.argv[1] == "check":
        old = json.loads((ROOT / "results/c1_v5c_standin.json").read_text())
        repair(False)
        new = standin("_standin20")
        d = {k: abs(new[k] - old[k]) / (abs(old[k]) + 1e-12) for k in old if isinstance(old[k], (int, float))}
        k = max(d, key=d.get)
        print("repair 2 alone, largest relative change of any number:", k, f"{d[k]:.1e}", "| readings", old["c1_v5c_reading"], "->", new["c1_v5c_reading"])
        repair(True)
        n19 = standin("_standin19")
        for v in (1, 2):
            print(f"field {v}: 20 blocks s = {old[f'c1_v5c_s_map{v}']:.3f} +- {old[f'c1_v5c_e_map{v}']:.3f}; 19 blocks s = {n19[f'c1_v5c_s_map{v}']:.3f} +- {n19[f'c1_v5c_e_map{v}']:.3f}")
        print("19 blocks, controls:", {k[15:]: n19[k] for k in n19 if "control" in k}, "| reading", n19["c1_v5c_reading"])
    else:
        v5.require_frozen()
        repair(True)
        t.show(t.summary(pd.read_csv(ROOT / v5.SAMPLE, dtype={"source_id": "int64"}), t.rrl_ref()))
