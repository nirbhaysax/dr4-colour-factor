"""c1_results.py: the C1 results section, written by code from the run outputs (AGENTS.md rule 3).

Reads results/c1_fov<S>.json, c1_tests<S>.json and c1_fov_tests<S>.json (and, when present, the same files with
suffix <S>_nssrv, the secondary [12,13) analysis of amendment 2026-12-17d), plus c1_full_candidates.json,
c1_nss_bright.json, c1_synth_nu.json and c1_synth_nu_weighted.json. Writes
  results/c1_results<S>.json         headline numbers per G bin, each {"value", "source": "<file>:<key>"}, copied
                                     from its source file, never recomputed (verify.py checks each copy)
  paper/c1_results_table<S>.md       per bin: stars fitted, g per FoV, the FoV contrast Delta g (c1_fov's joint estimate,
                                     not the difference of the two g columns; Lindegren nu and DR4 nu) with its z, and
                                     the pre-registered T1-T7 flags
  paper/methods<S>.md                paper/methods-draft.md with every {key} filled from those files
  results/figures/c1_results<S>.png  g per FoV and the contrast's z, per G bin
The pilot run (no suffix) only shows the code working: the pilot found the hypotheses, so its flags are not results.
Run from the repo root:  python src/c1_results.py [--suffix _full]
"""
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
TESTS = ("t1", "t2", "t3", "t4_fov1", "t4_fov2", "t6", "t7")
FIXED = ("c1_full_candidates", "c1_nss_bright", "c1_synth_nu", "c1_synth_nu_weighted")


def load(name):
    p = RES / f"{name}.json"
    return json.loads(p.read_text(encoding="utf-8")) if p.exists() else None


def bin_key(b):
    return (-1.0,) if b == "all" else (float(b.split("-")[0]),)


def bins_of(fv):
    return sorted({k.split("_")[4] for k in fv if k.startswith("c1_fov_fov_gdiff_") and k.count("_") == 4},
                  key=bin_key)


def headline(suffix, tag=""):
    """Headline numbers of one run (suffix) as {key: {"value", "source"}}; tag prefixes the keys (e.g. "nssrv_")."""
    fv, ts, ft = load(f"c1_fov{suffix}"), load(f"c1_tests{suffix}"), load(f"c1_fov_tests{suffix}")
    if fv is None or ts is None or ft is None:
        return {}, []
    out = {}

    def put(key, file, src, js):
        if src in js:
            out[f"c1_res_{tag}{key}"] = {"value": js[src], "source": f"results/{file}.json:{src}"}

    bins = bins_of(fv)
    for b in bins:
        put(f"{b}_n_stars", f"c1_fov_tests{suffix}", f"c1_ft_n_stars_{b}", ft)
        for v in (1, 2):
            for q in ("g", "g_err", "g_z1", "g_dr4nu", "g_dr4nu_err", "g_dr4nu_z1"):
                put(f"{b}_fov{v}_{q}", f"c1_fov{suffix}", f"c1_fov_fov_{v}_{b}_{q}", fv)
        for q in ("", "_err", "_z", "_dr4nu", "_dr4nu_err"):
            put(f"{b}_gdiff{q}", f"c1_fov{suffix}", f"c1_fov_fov_gdiff_{b}{q}", fv)
        for t in TESTS:
            put(f"{b}_{t}_pass", f"c1_tests{suffix}", f"c1_{t}_{b}_pass", ts)
    return out, bins


def fmt(v, nd=3):
    if isinstance(v, bool) or isinstance(v, int):
        return str(int(v))
    if isinstance(v, float):
        if v != v:
            return "n/a"
        return f"{v:.{nd}f}" if abs(v) >= 1e-3 or v == 0 else f"{v:.2e}"
    return str(v)


def table(res, bins, tag=""):
    g = lambda k: res.get(f"c1_res_{tag}{k}", {}).get("value", float("nan"))
    head = ("| G bin | stars | g FoV 1 | g FoV 2 | Δg (FoV 1 − FoV 2) | z | Δg (DR4 nu) | "
            + " | ".join(t.upper().replace("_", " ") for t in TESTS) + " |")
    rows = [head, "|" + "---|" * (7 + len(TESTS))]
    # review 006 r1 (minor 4): one G bin only (nssrv): its "all" row would repeat it
    for b in (bins if len([x for x in bins if x != "all"]) > 1 else [x for x in bins if x != "all"]):
        rows.append(f"| {b} | {fmt(g(f'{b}_n_stars'))} "
                    f"| {fmt(g(f'{b}_fov1_g'))} ± {fmt(g(f'{b}_fov1_g_err'))} "
                    f"| {fmt(g(f'{b}_fov2_g'))} ± {fmt(g(f'{b}_fov2_g_err'))} "
                    f"| {fmt(g(f'{b}_gdiff'))} ± {fmt(g(f'{b}_gdiff_err'))} | {fmt(g(f'{b}_gdiff_z'), 1)} "
                    f"| {fmt(g(f'{b}_gdiff_dr4nu'))} ± {fmt(g(f'{b}_gdiff_dr4nu_err'))} | "
                    + " | ".join("pass" if g(f"{b}_{t}_pass") == 1 else "–" for t in TESTS) + " |")
    return "\n".join(rows)


def fill_methods(text, sources, bins):
    """Replace {key} by its value from the first source file that has it; {..._<bin>} by a per-bin list."""
    def look(key):
        for js in sources:
            if js is not None and key in js:
                return js[key]
        return None

    def rep(m):
        key = m.group(1)
        if "<bin>" in key and "<" not in key.replace("<bin>", ""):
            vals = [(b, look(key.replace("<bin>", b))) for b in bins]
            return "; ".join(f"[{b}) {fmt(v)}".replace("-", ", ", 1) if b != "all" else f"all {fmt(v)}"
                             for b, v in vals if v is not None) or m.group(0)
        v = look(key)
        return fmt(v) if v is not None else m.group(0)
    return re.sub(r"\{(c1_[A-Za-z0-9_.<>\-]+)\}", rep, text)


def figure(res, bins, path, res2=None, tag2=""):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8,
                         "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False,
                         "axes.spines.right": False, "xtick.direction": "out", "ytick.direction": "out",
                         "legend.frameon": False, "savefig.dpi": 400, "savefig.bbox": "tight"})
    bb = [b for b in bins if b != "all"]
    g = lambda r, t, k: r.get(f"c1_res_{t}{k}", {}).get("value", float("nan"))
    x = list(range(len(bb)))
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.2, 2.6))
    for v, dx, mk, col in ((1, -0.1, "o", "#1f5aa6"), (2, 0.1, "s", "#c4561d")):
        a1.errorbar([i + dx for i in x], [g(res, "", f"{b}_fov{v}_g") for b in bb],
                    yerr=[g(res, "", f"{b}_fov{v}_g_err") for b in bb], fmt=mk, ms=4, color=col, capsize=2,
                    lw=1, label=f"FoV {v} (preceding)" if v == 1 else f"FoV {v} (following)")
    a2.errorbar(x, [g(res, "", f"{b}_gdiff_z") for b in bb], fmt="o", ms=4, color="black", lw=1,
                label="primary sample")
    if res2:
        for i, b in enumerate(bb):
            if f"c1_res_{tag2}{b}_gdiff_z" in res2:
                for v, dx, col in ((1, -0.1, "#1f5aa6"), (2, 0.1, "#c4561d")):
                    a1.errorbar(i + dx + 0.25, g(res2, tag2, f"{b}_fov{v}_g"), yerr=g(res2, tag2, f"{b}_fov{v}_g_err"),
                                fmt="D", ms=4, mfc="white", color=col, capsize=2, lw=1)
                a2.plot(i + 0.25, g(res2, tag2, f"{b}_gdiff_z"), "D", ms=4, mfc="white", color="black",
                        label="[12, 13) with RV-only NSS stars")
    a1.axhline(1, color="#6B6B6B", lw=0.8, ls="--")
    a1.text(-0.45, 1.04, "g = 1: DR4 calibration exact", fontsize=7, color="#6B6B6B", ha="left", va="bottom",
            )
    for z in (3, -3):
        a2.axhline(z, color="#6B6B6B", lw=0.8, ls="--")
    a2.axhline(0, color="#6B6B6B", lw=0.6)
    for a in (a1, a2):
        a.set_xticks(x)
        a.set_xticklabels([f"[{b.replace('-', ', ')})" for b in bb], rotation=30, ha="right")
        a.set_xlabel("G bin (mag)")
        a.margins(x=0.08)
    a1.set_ylabel("chromatic scale factor g")
    a2.set_ylabel("FoV contrast z = Δg / σ")
    a1.set_title("Measured / predicted chromatic shift, per FoV", loc="left")
    a2.set_title("T1: FoV 1 vs FoV 2 (pass if z ≥ 3)", loc="left")
    a1.legend(loc="best")
    a2.legend(loc="best")
    for a, letter in ((a1, "a"), (a2, "b")):
        a.text(-0.16, 1.06, letter, transform=a.transAxes, fontweight="bold", fontsize=10, va="bottom")
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path)
    plt.close(fig)


def main(suffix=""):
    res, bins = headline(suffix)
    if not res:
        raise SystemExit(f"no c1_fov{suffix} / c1_tests{suffix} / c1_fov_tests{suffix} results to report")
    res2, bins2 = headline(suffix + "_nssrv", tag="nssrv_")
    allres = {**res, **res2}
    (RES / f"c1_results{suffix}.json").write_text(json.dumps(allres, indent=2), encoding="utf-8")
    md = [f"# C1 results{suffix or ' (pilot: code check only, not results)'}", "",
          "Written by src/c1_results.py from results/*.json; do not edit by hand.", "",
          "Primary sample:", "", table(res, bins)]
    imp = load(f"c1_impact{suffix}")
    if imp:
        md += ["", "Size on the sky (src/c1_impact.py; descriptive, added after the freeze): median / 95th percentile "
               "over stars of |value|. 'DR4': the colour signal DR4 leaves in epoch astrometry (g x predicted); "
               "'corrected': what is left after correcting each epoch with colour_factor_al ((g - 1) x predicted). IDEALISED "
               "(review 006 r1): smooth colour C_G, model (a)'s population g and no CCD zero-points; realistic "
               "variants in results/c1_postfreeze_impact.json leave more.", "",
               "| G bin | stars | signal rms (uas) | DR4: parallax shift (uas) | DR4: shift / sigma_plx | "
               "DR4: left after 5-par fit (uas rms) | corrected: parallax shift (uas) | corrected: left (uas rms) |",
               "|---|---|---|---|---|---|---|---|"]
        ib = ["all"] + sorted({k.split("_")[3] for k in imp if k.startswith("c1_imp_n_") and k != "c1_imp_n_stars_skipped"} - {"all"},
                              key=bin_key)
        for b in ib:
            mp = lambda q, nd=1: f"{fmt(imp[f'c1_imp_{q}_{b}_median'], nd)} / {fmt(imp[f'c1_imp_{q}_{b}_p95'], nd)}"
            md.append(f"| {b} | {imp[f'c1_imp_n_{b}']} | {mp('s_rms')} | {mp('dr4_plx')} | {mp('dr4_plx_over_err', 2)} "
                      f"| {mp('dr4_resid_rms')} | {mp('corr_plx')} | {mp('corr_resid_rms')} |")
    if res2:
        md += ["", "Secondary [12, 13) analysis with the radial-velocity-only NSS stars (amendment 2026-12-17d):", "",
               table(res2, bins2, tag="nssrv_")]
    (ROOT / "paper").mkdir(exist_ok=True)
    (ROOT / f"paper/c1_results_table{suffix}.md").write_text("\n".join(md) + "\n", encoding="utf-8")
    srcs = [load(f"c1_fov_tests{suffix}"), load(f"c1_tests{suffix}"), load(f"c1_fov{suffix}")] + [load(f) for f in FIXED]
    draft = (ROOT / "paper/methods-draft.md").read_text(encoding="utf-8")
    filled = fill_methods(draft, srcs, bins)
    left = sorted(set(re.findall(r"\{(c1_[A-Za-z0-9_.\-]+)\}", filled)))
    (ROOT / f"paper/methods{suffix}.md").write_text(
        f"<!-- Generated by src/c1_results.py{' --suffix ' + suffix if suffix else ''} from paper/methods-draft.md; "
        "edit the draft, not this file. -->\n" + filled, encoding="utf-8")
    figure(res, bins, RES / f"figures/c1_results{suffix}.png", res2, "nssrv_")
    print(f"c1_results{suffix}: {len(allres)} headline numbers, bins {bins}"
          f"{', nssrv bins ' + str(bins2) if res2 else ''}; methods keys left unfilled: {left or 'none'}", flush=True)
    return allres


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--suffix", default="")
    main(ap.parse_args().suffix)
