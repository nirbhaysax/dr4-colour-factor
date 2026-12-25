"""c1_pilot.py: C1 pilot fits and the pilot decision (QUESTION.md version 2 + LOG 2026-12-16 clarification).

Per star: M0, M_b, M_k, M_g, M_all (= b + k + g) and the secondary model (M_all + window-class offsets).
Primary per-star statistics (clarified before the pilot fits, after a code test on one star): Wald of b (2 dof),
k (1 dof) and g (1 dof) from M_all, with p = max(p_perm, p_sim) from 200 draws each (c1_fit.null_walds).
Pilot decision: (i) stacked g (inverse-variance mean of M_all's g) differs from 0 at > 3 sigma; (ii) number of stars with
p(k) < 0.01 or p(b) < 0.01 exceeds the binomial expectation at p < 0.01; (iii) Spearman p < 0.01 for |k|/sigma_k or
sqrt(Wald_b) against amplitude, colour swing or band.
Writes data/derived/c1_pilot_fits.csv and results/c1_pilot.json.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
import c1_fit  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
RAW, DER, RES = ROOT / "data/raw", ROOT / "data/derived", ROOT / "results"
N_DRAWS, SEED = 200, 20261216
SETS = {"b": ["bE", "bN"], "k": ["k"], "g": ["g"]}


_COMBINED = {}


PART_DIRS = ("c1_epoch_parts", "c1_full_epoch_parts", "v5_epoch_parts")       # pilot, full sample (src/fetch_c1_rrl_full.py)


def _part(sid, kind):
    for d in PART_DIRS:
        f = RAW / d / f"{sid}_{kind}.csv"
        if f.exists():
            return f
    return None


def has_star(sid):
    """True if epoch data for `sid` exist (per-star parts, pilot or full sample, or the combined pilot files)."""
    if _part(sid, "photometry") is not None:
        return True
    if (RAW / "c1_epoch_photometry.csv").exists():
        return sid in set(_combined()[1].source_id)
    return False


def _combined():
    if not _COMBINED:
        dt = {"source_id": "int64", "transit_id": "int64"}
        _COMBINED["tr"] = pd.read_csv(RAW / "c1_epoch_astrometry.csv", dtype=dt)
        _COMBINED["ph"] = pd.read_csv(RAW / "c1_epoch_photometry.csv", dtype=dt)
    return _COMBINED["tr"], _COMBINED["ph"]


def load_star(sid):
    """Epoch astrometry (rows per transit) and photometry (indexed by transit_id) of one star: per-star parts if
    present (cloud copy), else the combined data/raw/c1_epoch_{astrometry,photometry}.csv."""
    part = _part(sid, "astrometry")
    if part is not None:
        tr = pd.read_csv(part, dtype={"source_id": "int64", "transit_id": "int64"})
        ph = pd.read_csv(_part(sid, "photometry"), dtype={"transit_id": "int64"})
    else:
        tra, pha = _combined()
        tr = tra[tra.source_id == sid].reset_index(drop=True)
        ph = pha[pha.source_id == sid].reset_index(drop=True)
    return tr, ph.set_index("transit_id")


def one_star(sid, meta, rng):
    tr, ph = load_star(sid)
    d, flux, nu_used, eps = c1_fit.prepare(tr, ph)
    row = {"source_id": sid, "band": meta.band, "G": meta.int_average_g, "amp_g": meta.peak_to_peak_g,
           "period_d": meta.pf if np.isfinite(meta.pf) else meta.p1_o, "nu_used": nu_used,
           "n_transits_used": int(d.transit_id.nunique()), "frac_colour": float(np.isfinite(d.C).mean()),
           "colour_swing": float(np.nanstd(d.groupby("transit_id").C.first())),
           "flux_ratio_q95_q5": float(np.percentile(flux.loc[d.transit_id.unique()], 95) /
                                      np.percentile(flux.loc[d.transit_id.unique()], 5)),
           "n_window_classes": int(d.groupby("g_class").transit_id.nunique().ge(c1_fit.MIN_WIN_TRANSITS).sum())}
    for tag, terms, win in (("M0", (), False), ("Mb", ("b",), False), ("Mk", ("k",), False), ("Mg", ("g",), False),
                            ("Mall", ("b", "k", "g"), False), ("Mwin", ("b", "k", "g"), True)):
        f = c1_fit.fit_model(d, flux, nu_used, eps, terms, window=win)
        row[f"{tag}_rchi2"], row[f"{tag}_eps"], row[f"{tag}_tau"] = f["rchi2"], f["eps"], f["tau"]
        row[f"{tag}_ntr"] = f["n_transits"]
        for n, e, v in zip(f["names"], f["est"], np.diag(f["cov"])):
            if not n.startswith("win"):
                row[f"{tag}_{n}"], row[f"{tag}_{n}_se"] = float(e), float(np.sqrt(v))
        if tag == "Mall":
            nw = c1_fit.null_walds(f, list(SETS.values()), n_draws=N_DRAWS, rng=rng)
            for j, (s, names) in enumerate(SETS.items()):
                w = c1_fit.wald(f["est"], f["cov"], f["names"], names)
                pp, ps = c1_fit.pval(w, nw["perm"][:, j]), c1_fit.pval(w, nw["sim"][:, j])
                row.update({f"wald_{s}": w, f"p_{s}_perm": pp, f"p_{s}_sim": ps, f"p_{s}": max(pp, ps)})
        if tag == "Mwin":
            row["Mwin_n_offsets"] = len(f["win_cols"])
    return row


def summarise(df):
    s = {"c1_pilot_n_stars": int(len(df))}
    w = 1 / df.Mall_g_se ** 2
    g = float((w * df.Mall_g).sum() / w.sum()); ge = float(1 / np.sqrt(w.sum()))
    s.update({"c1_pilot_g_stack": g, "c1_pilot_g_stack_err": ge, "c1_pilot_g_stack_z0": g / ge,
              "c1_pilot_g_stack_z1": (g - 1) / ge,
              "c1_pilot_g_chi2_dof": float((((df.Mall_g - g) / df.Mall_g_se) ** 2).sum() / (len(df) - 1)),
              "c1_pilot_g_median": float(df.Mall_g.median())})
    hit = (df.p_k < 0.01) | (df.p_b < 0.01)
    p0 = 1 - 0.99 ** 2
    s.update({"c1_pilot_n_pk_lt_001": int((df.p_k < 0.01).sum()), "c1_pilot_n_pb_lt_001": int((df.p_b < 0.01).sum()),
              "c1_pilot_n_pg_lt_001": int((df.p_g < 0.01).sum()), "c1_pilot_n_kb_hit": int(hit.sum()),
              "c1_pilot_kb_expected": float(p0 * len(df)),
              "c1_pilot_kb_binom_p": float(stats.binomtest(int(hit.sum()), len(df), p0, alternative="greater").pvalue)})
    band_rank = df.band.map({b: i for i, b in enumerate(sorted(df.band.unique()))})
    trend_p = []
    for yname, yv in (("kz", np.abs(df.Mall_k / df.Mall_k_se)), ("bw", np.sqrt(df.wald_b))):
        for xname, xv in (("amp", df.amp_g), ("colswing", df.colour_swing), ("band", band_rank)):
            r, p = stats.spearmanr(xv, yv)
            s[f"c1_pilot_spearman_{yname}_{xname}_r"], s[f"c1_pilot_spearman_{yname}_{xname}_p"] = float(r), float(p)
            trend_p.append(p)
    s["c1_pilot_decision_i"] = bool(abs(g / ge) > 3)
    s["c1_pilot_decision_ii"] = bool(s["c1_pilot_kb_binom_p"] < 0.01)
    s["c1_pilot_decision_iii"] = bool(min(trend_p) < 0.01)
    s["c1_pilot_continue"] = bool(s["c1_pilot_decision_i"] or s["c1_pilot_decision_ii"] or s["c1_pilot_decision_iii"])
    for b, gb in df.groupby("band"):
        wb = 1 / gb.Mall_g_se ** 2
        s[f"c1_pilot_g_stack_band_{b}"] = float((wb * gb.Mall_g).sum() / wb.sum())
        s[f"c1_pilot_g_stack_band_{b}_err"] = float(1 / np.sqrt(wb.sum()))
    return s


def main(only_available=False):
    sample = pd.read_csv(RAW / "c1_rrl_pilot_sample.csv", dtype={"source_id": "int64"})
    rng = np.random.default_rng(SEED)
    rows = []
    for meta in sample.itertuples():
        if not has_star(meta.source_id):
            if only_available:
                continue
            raise FileNotFoundError(f"no epoch data for {meta.source_id}")
        rows.append(one_star(meta.source_id, meta, rng))
    df = pd.DataFrame(rows)
    s = summarise(df)
    if not only_available:
        df.to_csv(DER / "c1_pilot_fits.csv", index=False)
        (RES / "c1_pilot.json").write_text(json.dumps(s, indent=2))
    return df, s


if __name__ == "__main__":
    main()
