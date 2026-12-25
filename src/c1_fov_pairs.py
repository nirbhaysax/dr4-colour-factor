"""c1_fov_pairs.py: Kadlec (2026, Zenodo 10.5281/zenodo.25021502) visit-varying FoV test on the C1 RR Lyrae.

Kadlec finds, in ultra-red stars, that along-scan residuals of a preceding-FoV transit and the following-FoV transit
106 min later are anticorrelated (per-star Pearson r106 ~ -0.5), mostly varying from visit to visit, and that within a
star the FoV half-difference correlates with the change in colour_factor_al. If such FoV-antisymmetric noise were
present in RR Lyrae and correlated with colour change, it could bias the per-FoV chromatic scale g of C1.
Per pilot star (same data, cuts and colour as src/c1_fov_tests.py), two models are fitted with src/c1_fit.fit_model:
  M0   = DR4 5 astrometric parameters + ESA pseudo-colour (Kadlec's M0);
  Mfov = the C1 "fov" model (b, k and g per FoV, window-class offsets per FoV).
Residuals r = y - A p (GLS with the fitted noise) are averaged per transit (weights 1/var). Pairs of transits:
  P->F: FoV 1 then FoV 2, 90-125 min later (the 106.5-min basic-angle lag); F->P: FoV 2 then FoV 1, 235-275 min;
  same: same FoV, 340-380 min (one spin). Per star with >= 5 pairs: Pearson r of the paired residuals. Fitted null:
  N_SIM white-noise realisations (the star's fitted var and transit noise tau, same design and GLS) give the r expected
  from the fit's projection alone; per star its mean. Colour coupling over P->F pairs: Spearman of the half-difference
  (r_F - r_P)/2 with dC (C_G change, F minus P) and with dCAL (change of transit-mean colour_factor_al).
Item 2 (Kadlec reports opposite mean signs of colour_factor_al in the two FoVs): per star, mean colour_factor_al
(mas um, = -cf/1e3) per FoV over the CCDs in the Mfov fit.
Review 005 (finding 5): the colour-coupling rho's also get a fitted null (mean over the same N_SIM draws, whose
simulated residuals are paired with the star's real dC / dCAL), reported as excess = rho - rho_null; and a
(n_pairs - 1)-weighted mean beside the unweighted one. Options --sample, --exclude-gated, --suffix (as
c1_fov_tests.py); src/run_c1_full.py runs it on the full sample as a diagnostic (not one of the frozen tests).
Outputs: data/derived/c1_fov_pairs_stars<S>.csv (per star), data/derived/c1_fov_pairs_pairs<S>.csv (per P->F pair),
results/c1_fov_pairs<S>.json (summaries; verify.py recomputes them from the star CSV).
Run from the repo root:  python src/c1_fov_pairs.py [--sample CSV] [--exclude-gated] [--suffix S]
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import c1_colour  # noqa: E402
import c1_fit  # noqa: E402
import c1_fov_tests as ft  # noqa: E402
import c1_pilot  # noqa: E402
from flare_fit import _block_gls, normalised_inverse_flux  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
LAGS = {"PF": (1, 2, 90.0, 125.0), "FP": (2, 1, 235.0, 275.0), "same": (None, None, 340.0, 380.0)}
MIN_PAIRS = 5
N_SIM = 100
SEED = 20261217


def design(fit):
    """Full design matrix and fixed noise of a fit_model result (as c1_fit.null_walds)."""
    nd = fit["_null"]
    d, g = nd["d"], nd["g"]
    tids = np.unique(g)
    x_t = pd.Series(normalised_inverse_flux(nd["flux"].loc[tids]), index=tids)
    cols, _ = c1_fit._extras(nd["terms"], x_t.reindex(g).to_numpy(), d[nd["colour_col"]].to_numpy(), d, nd["nu_used"],
                             nd["win_cols"], nd["g_groups"], nd["g_vals"], nd["k_split"])
    return np.column_stack([nd["A0"]] + cols), nd


def transit_means(d, res, var):
    w = 1.0 / var
    t = pd.DataFrame({"tid": d["transit_id"].to_numpy(), "rw": res * w, "w": w, "t": d["t_obs"].to_numpy(),
                      "fov": d["fov"].to_numpy(), "C": d["C_G"].to_numpy(), "cal": -d["cf"].to_numpy() / 1e3})
    a = t.groupby("tid").agg(rw=("rw", "sum"), w=("w", "sum"), t=("t", "first"), fov=("fov", "first"),
                             C=("C", "first"), cal=("cal", "mean"))
    a["r"] = a["rw"] / a["w"]
    return a.sort_values("t")


def pairs(a, lag):
    f1, f2, lo, hi = LAGS[lag]
    t, fov = a["t"].to_numpy() * 1440.0, a["fov"].to_numpy()
    i, j = np.nonzero(((t[None, :] - t[:, None]) >= lo) & ((t[None, :] - t[:, None]) <= hi))
    keep = (fov[i] == f1) & (fov[j] == f2) if f1 is not None else fov[i] == fov[j]
    return i[keep], j[keep]


def pearson(x, y):
    return float(np.corrcoef(x, y)[0, 1]) if len(x) >= MIN_PAIRS and np.std(x) > 0 and np.std(y) > 0 else np.nan


def spearman(x, y):
    return pearson(pd.Series(x).rank().to_numpy(), pd.Series(y).rank().to_numpy())


def lag_rs(a, res_tr):
    return {lag: pearson(res_tr[i], res_tr[j]) if len(i) >= MIN_PAIRS else np.nan
            for lag, (i, j) in ((lg, pairs(a, lg)) for lg in LAGS)}


def one(meta, rng, exclude_gated=False):
    tr, ph = c1_pilot.load_star(meta.source_id)
    d, flux, nu_used, eps = c1_fit.prepare(tr, ph, exclude_gated=exclude_gated)
    dg, fitg = c1_colour.add_g_colour(d, ph, transits=flux.index)
    if fitg["n"] < ft.MIN_COLOURS:
        raise c1_fit.FitError("too few colours")
    dfo = dg[np.isfinite(dg["C_G"])].reset_index(drop=True)
    dfo["g_class"] = dfo["fov"] * 10 + dfo["g_class"]
    row = {"source_id": meta.source_id, "band": meta.band}
    out_pairs = []
    for tag, kw in (("M0", dict(terms=(), window=False)),
                    ("Mfov", dict(terms=ft.TERMS, window=True, colour_col="C_G", g_groups="fov", k_split=True))):
        f = c1_fit.fit_model(dfo, flux, nu_used, eps, **kw)
        A, nd = design(f)
        p = _block_gls(A, nd["y"], nd["starts"], nd["var"], nd["tau2"])[0]
        a = transit_means(nd["d"], nd["y"] - A @ p, nd["var"])
        for lag, r in lag_rs(a, a["r"].to_numpy()).items():
            row[f"{tag}_r_{lag}"] = r
            row[f"{tag}_n_{lag}"] = int(len(pairs(a, lag)[0]))
        # fitted null: white noise with the fitted var and tau through the same GLS
        seg = np.cumsum(np.r_[0, np.diff(nd["g"]) != 0])
        sims = {lag: [] for lag in LAGS}
        i, j = pairs(a, "PF")
        dC = a["C"].to_numpy()[j] - a["C"].to_numpy()[i]
        dcal = a["cal"].to_numpy()[j] - a["cal"].to_numpy()[i]
        rho_sim = {"dC": [], "dcal": []}
        for _ in range(N_SIM):
            ys = rng.normal(0, np.sqrt(nd["var"])) + np.sqrt(nd["tau2"]) * rng.normal(size=len(nd["starts"]))[seg]
            ps = _block_gls(A, ys, nd["starts"], nd["var"], nd["tau2"])[0]
            rs = transit_means(nd["d"], ys - A @ ps, nd["var"])["r"].to_numpy()
            for lag, r in lag_rs(a, rs).items():
                sims[lag].append(r)
            hds = (rs[j] - rs[i]) / 2
            rho_sim["dC"].append(spearman(hds, dC))
            rho_sim["dcal"].append(spearman(hds, dcal))
        for lag in LAGS:
            row[f"{tag}_rnull_{lag}"] = float(np.nanmean(sims[lag])) if np.isfinite(sims[lag]).any() else np.nan
        hd = (a["r"].to_numpy()[j] - a["r"].to_numpy()[i]) / 2
        row[f"{tag}_rho_hd_dC"], row[f"{tag}_rho_hd_dcal"] = spearman(hd, dC), spearman(hd, dcal)
        for c in ("dC", "dcal"):
            v = np.array(rho_sim[c], float)
            row[f"{tag}_rhonull_hd_{c}"] = float(np.nanmean(v)) if np.isfinite(v).any() else np.nan
        row[f"{tag}_n_pairs_hd"] = int(len(i))
        row[f"{tag}_rms_hd"] = float(np.sqrt(np.mean(hd ** 2))) if len(hd) else np.nan
        out_pairs.append(pd.DataFrame({"source_id": meta.source_id, "model": tag, "hd": hd, "dC": dC, "dcal": dcal}))
        if tag == "Mfov":
            cal = -nd["d"]["cf"].to_numpy() / 1e3
            for v in (1, 2):
                m = nd["d"]["fov"].to_numpy() == v
                row[f"cal_mean_fov{v}"] = float(cal[m].mean())
                row[f"cal_sd_fov{v}"] = float(cal[m].std())
            if "g@1" not in f["names"] or "g@2" not in f["names"]:     # review 005 r2: one FoV lost to the cuts
                raise c1_fit.FitError("g not fitted in both fields of view")
            row["g_fov1"] = float(f["est"][f["names"].index("g@1")])
            row["g_fov2"] = float(f["est"][f["names"].index("g@2")])
    return row, pd.concat(out_pairs, ignore_index=True)


def summarise(st):
    s = {"c1_fp_n_stars": int(len(st))}
    for tag in ("M0", "Mfov"):
        for lag in LAGS:
            ok = st[f"{tag}_r_{lag}"].notna()
            r, rn = st.loc[ok, f"{tag}_r_{lag}"], st.loc[ok, f"{tag}_rnull_{lag}"]
            k = f"c1_fp_{tag}_{lag}"
            s[k + "_n"] = int(ok.sum())
            s[k + "_r_mean"], s[k + "_rnull_mean"] = float(r.mean()), float(rn.mean())
            dif = (r - rn).to_numpy()
            s[k + "_excess_mean"] = float(dif.mean())
            s[k + "_excess_se"] = float(dif.std(ddof=1) / np.sqrt(len(dif)))
            s[k + "_excess_z"] = s[k + "_excess_mean"] / s[k + "_excess_se"]
        for c in ("dC", "dcal"):
            ok = st[f"{tag}_rho_hd_{c}"].notna() & st[f"{tag}_rhonull_hd_{c}"].notna()
            v, vn = st.loc[ok, f"{tag}_rho_hd_{c}"], st.loc[ok, f"{tag}_rhonull_hd_{c}"]
            w = (st.loc[ok, f"{tag}_n_pairs_hd"] - 1).to_numpy(float)
            k = f"c1_fp_{tag}_rho_hd_{c}"
            s[k + "_n"], s[k + "_median"] = int(ok.sum()), float(v.median())
            s[k + "_mean"], s[k + "_se"] = float(v.mean()), float(v.std(ddof=1) / np.sqrt(len(v)))
            s[k + "_null_mean"] = float(vn.mean())
            ex = (v - vn).to_numpy()
            s[k + "_excess_mean"], s[k + "_excess_se"] = float(ex.mean()), float(ex.std(ddof=1) / np.sqrt(len(ex)))
            s[k + "_excess_z"] = s[k + "_excess_mean"] / s[k + "_excess_se"]
            s[k + "_excess_wmean"] = float((w * ex).sum() / w.sum())
        s[f"c1_fp_{tag}_rms_hd_median"] = float(st[f"{tag}_rms_hd"].median())
    for v in (1, 2):
        s[f"c1_fp_cal_mean_fov{v}_median"] = float(st[f"cal_mean_fov{v}"].median())
        s[f"c1_fp_cal_mean_fov{v}_mean"] = float(st[f"cal_mean_fov{v}"].mean())
        s[f"c1_fp_cal_sd_fov{v}_median"] = float(st[f"cal_sd_fov{v}"].median())
    s["c1_fp_frac_cal_sign_opposite"] = float((np.sign(st["cal_mean_fov1"]) != np.sign(st["cal_mean_fov2"])).mean())
    return s


def main(sample_csv="data/raw/c1_rrl_pilot_sample.csv", exclude_gated=False, suffix=""):
    sample = pd.read_csv(ROOT / sample_csv, dtype={"source_id": "int64"})
    sample = sample[[c1_pilot.has_star(s) for s in sample.source_id]]
    rng = np.random.default_rng(SEED)
    rows, prs, n_skip = [], [], 0
    for m in sample.itertuples():
        try:
            r, p = one(m, rng, exclude_gated)
        except c1_fit.FitError:
            n_skip += 1
            continue
        rows.append(r); prs.append(p)
    st, pr = pd.DataFrame(rows), pd.concat(prs, ignore_index=True)
    st.to_csv(ROOT / f"data/derived/c1_fov_pairs_stars{suffix}.csv", index=False)
    pr.to_csv(ROOT / f"data/derived/c1_fov_pairs_pairs{suffix}.csv", index=False)
    s = summarise(st)
    s["c1_fp_n_skipped"] = n_skip
    s["c1_fp_exclude_gated"] = int(bool(exclude_gated))
    (ROOT / f"results/c1_fov_pairs{suffix}.json").write_text(json.dumps(s, indent=2))
    return s


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", default="data/raw/c1_rrl_pilot_sample.csv")
    ap.add_argument("--exclude-gated", action="store_true")
    ap.add_argument("--suffix", default="")
    a = ap.parse_args()
    main(a.sample, a.exclude_gated, a.suffix)
