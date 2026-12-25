"""note_numbers.py: every number in paper/note.tex, copied by code from results/*.json (standard library only).
Writes results/note_numbers.json; then: python scripts/make_numbers_tex.py results/note_numbers.json paper/numbers.tex
  python src/note_numbers.py          write
  python src/note_numbers.py --check  compare the file on disk with the sources; exit 1 on any difference
"""
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
J = {}


def src(f):
    if f not in J:
        J[f] = json.loads((ROOT / f"results/{f}.json").read_text(encoding="utf-8"))
    return J[f]


def v(x):
    return x["value"] if isinstance(x, dict) else x


# key in the note: (file, key, format[, error key[, scale]])
ITEMS = {
    "n_stars": ("c1_v4_dust", "c1_v4d_n_stars", "d"),
    "gt_pre": ("c1_v4_dust", "c1_v4d_all_map_t1_g", ".3f", "c1_v4d_all_map_t1_g_err"),
    "gt_fol": ("c1_v4_dust", "c1_v4d_all_map_t2_g", ".3f", "c1_v4d_all_map_t2_g_err"),
    "gt_pre_lind": ("c1_v4_dust", "c1_v4d_all_L_t1_g", ".3f", "c1_v4d_all_L_t1_g_err"),
    "gt_fol_lind": ("c1_v4_dust", "c1_v4d_all_L_t2_g", ".3f", "c1_v4d_all_L_t2_g_err"),
    "slope_pre": ("c1_v4_dust", "c1_v4d_all_map_t1_bprp", ".2f", "c1_v4d_all_map_t1_bprp_err"),
    "slope_fol": ("c1_v4_dust", "c1_v4d_all_map_t2_bprp", ".2f", "c1_v4d_all_map_t2_bprp_err"),
    "slope_pre_z": ("c1_v4_dust", "c1_v4d_all_map_t1_bprp_z", ".1f"),
    "slope_fol_z": ("c1_v4_dust", "c1_v4d_all_map_t2_bprp_z", ".1f"),
    "hilat_pre": ("c1_v4_dust", "c1_v4d_hilat_map_t1_g", ".3f", "c1_v4d_hilat_map_t1_g_err"),
    "hilat_fol": ("c1_v4_dust", "c1_v4d_hilat_map_t2_g", ".3f", "c1_v4d_hilat_map_t2_g_err"),
    "era_pre": ("c1_t7ccd", "c1_t7c_gse_t1_all", ".2f", "c1_t7c_gse_t1_all_err"),
    "era_fol": ("c1_t7ccd", "c1_t7c_gse_t2_all", ".2f", "c1_t7c_gse_t2_all_err"),
    "delta_g": ("c1_results_full", "c1_res_all_gdiff", ".3f", "c1_res_all_gdiff_err"),
    "ratio_pre": ("c1_fov_full", "c1_fov_gs_t1_all_ratio", ".2f"),
    "ratio_fol": ("c1_fov_full", "c1_fov_gs_t2_all_ratio", ".2f"),
    "faint_fol": ("note_fig", "note_gt2_17-18", ".2f", "note_gt2_17-18_err"),
    "bright_pre": ("note_fig", "note_gt1_12-13", ".2f", "note_gt1_12-13_err"),
    "bright_fol": ("note_fig", "note_gt2_12-13", ".2f", "note_gt2_12-13_err"),
    "faint_pre": ("note_fig", "note_gt1_17-18", ".2f", "note_gt1_17-18_err"),
    "plx_med": ("c1_impact_full", "c1_imp_dr4_plx_all_median", ".1f"),
    "plx_hi": ("c1_impact_full", "c1_imp_dr4_plx_all_p95", ".0f"),
    "noise_pre": ("c1_pf14", "c1_pf14_fov1_max_attenuation", ".2f"),
    "noise_fol": ("c1_pf14", "c1_pf14_fov2_wc1_max_attenuation", ".2f"),
}


def build():
    out = {}
    for k, (f, key, fm, *rest) in ITEMS.items():
        e = {"value": v(src(f)[key]), "source": f"results/{f}.json:{key}"}
        if fm != "d":
            e["fmt"] = fm
        if rest:
            e["err"] = v(src(f)[rest[0]])
        out[k] = e
    return out


if __name__ == "__main__":
    p, new = ROOT / "results/note_numbers.json", build()
    if "--check" in sys.argv:
        old = json.loads(p.read_text(encoding="utf-8"))
        bad = [k for k in sorted(set(old) | set(new)) if old.get(k) != new.get(k)]
        print(f"{'FAIL' if bad else 'PASS'}  note_numbers: {len(new)} numbers match their sources" + (f"; differ: {bad}" if bad else ""))
        sys.exit(bool(bad))
    p.write_text(json.dumps(new, indent=1), encoding="utf-8")
    print(f"wrote {len(new)} numbers")
