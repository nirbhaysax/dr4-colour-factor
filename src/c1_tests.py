"""c1_tests.py: the pre-registered tests of QUESTION.md "Version 3, consolidated" (FROZEN 2026-12-17), applied by code
to results/c1_fov<SUF>.json. Written before any full-sample result was seen. Per bin b ("all" first, then each G bin):

T1 PRIMARY chromatic FoV contrast: c1_fov_fov_gdiff_<b>_z >= 3.
T2 FoV 2 under-prediction: c1_fov_fov_2_<b>_g_z1, ..._g_dr4nu_z1, c1_fov_gs_t2_<b>_g_z1, ..._g_dr4nu_z1 all <= -3.
T3 colour-response FoV contrast: c1_fov_gsfovt_gdiff_<b>_z >= 3.
T4 components disagree, per FoV v: c1_fov_gswt<v>_gdiff_<b>_z >= 3.
T6 flux: c1_fov_czfov_kdiff_<b>_z <= -3 and c1_fov_cz_1_<b>_k < 0 and c1_fov_cz_2_<b>_k > 0.
T7 time: (era1 and era2 g contrasts both >= 3 sigma or both <= -3 sigma) or (the same for k)
   [c1_fov_era<v>_gdiff_<b>_z, c1_fov_era<v>_kdiff_<b>_z].
(Test 5 of the rule is a restriction on wording, not a statistic.)
Output results/c1_tests<SUF>.json: c1_t<n>_<b>_pass (1/0) and the statistics used (copied, not recomputed).
The pilot run (SUF "") only shows the code working; the pilot found the hypotheses, so its "passes" are not results.
Run from the repo root:  python src/c1_tests.py [--suffix _full]
"""
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
Z = 3.0


def evaluate(fv):
    bins = ["all"] + sorted({k.split("_")[4] for k in fv if k.startswith("c1_fov_fov_gdiff_") and k.count("_") == 4
                             } - {"all"}, key=lambda x: float(x.split("-")[0]))     # review 006 r1 (minor 5): numeric
    out = {}
    for b in bins:
        g = lambda k: fv[k.format(b=b)]
        st = {"t1_z": g("c1_fov_fov_gdiff_{b}_z"),
              "t2_fov2_z1": g("c1_fov_fov_2_{b}_g_z1"), "t2_fov2_dr4_z1": g("c1_fov_fov_2_{b}_g_dr4nu_z1"),
              "t2_gt2_z1": g("c1_fov_gs_t2_{b}_g_z1"), "t2_gt2_dr4_z1": g("c1_fov_gs_t2_{b}_g_dr4nu_z1"),
              "t3_z": g("c1_fov_gsfovt_gdiff_{b}_z"), "t4_fov1_z": g("c1_fov_gswt1_gdiff_{b}_z"),
              "t4_fov2_z": g("c1_fov_gswt2_gdiff_{b}_z"), "t6_z": g("c1_fov_czfov_kdiff_{b}_z"),
              "t6_k1": g("c1_fov_cz_1_{b}_k"), "t6_k2": g("c1_fov_cz_2_{b}_k"),
              "t7_g_era1_z": g("c1_fov_era1_gdiff_{b}_z"), "t7_g_era2_z": g("c1_fov_era2_gdiff_{b}_z"),
              "t7_k_era1_z": g("c1_fov_era1_kdiff_{b}_z"), "t7_k_era2_z": g("c1_fov_era2_kdiff_{b}_z")}
        same = lambda a, c: (a >= Z and c >= Z) or (a <= -Z and c <= -Z)
        flags = {"t1": st["t1_z"] >= Z,
                 "t2": all(st[k] <= -Z for k in ("t2_fov2_z1", "t2_fov2_dr4_z1", "t2_gt2_z1", "t2_gt2_dr4_z1")),
                 "t3": st["t3_z"] >= Z, "t4_fov1": st["t4_fov1_z"] >= Z, "t4_fov2": st["t4_fov2_z"] >= Z,
                 "t6": st["t6_z"] <= -Z and st["t6_k1"] < 0 and st["t6_k2"] > 0,
                 "t7": same(st["t7_g_era1_z"], st["t7_g_era2_z"]) or same(st["t7_k_era1_z"], st["t7_k_era2_z"])}
        for k, v in st.items():
            out[f"c1_{k}_{b}"] = v
        for k, v in flags.items():
            out[f"c1_{k}_{b}_pass"] = int(v)
    return out


def main(suffix=""):
    fv = json.loads((ROOT / f"results/c1_fov{suffix}.json").read_text())
    out = evaluate(fv)
    (ROOT / f"results/c1_tests{suffix}.json").write_text(json.dumps(out, indent=2))
    return out


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--suffix", default="")
    main(ap.parse_args().suffix)
