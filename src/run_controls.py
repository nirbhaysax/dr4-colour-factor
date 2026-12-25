"""run_controls.py: regenerate every G2 control product from data/raw (review 002).

    python src/run_controls.py            # full run (~30-40 min on 2 cores)
    python src/run_controls.py --figures  # only redraw figures from data/derived
    python src/run_controls.py --jetpa    # only redo the jet-PA sky check (updates results.json)

Writes:
  data/derived/pc1_refit.csv, pc1b_refit.csv      PC1 per source: catalogue, ESA (A_*), ours with DR4's
                                                  noise model and AGIS's CCD selection (B_*), ours as used
                                                  in the kill test: free noise + clean-epoch rule (F_*)
  data/derived/pc2_pool.csv, pc2b_pool.csv        PC2 injection fits (faint CRF4 / bright ICRF3 noise)
  data/derived/pc2_null_draws.npz                 their red-noise null draws (large; not in git)
  data/derived/pc2_kill_samples.csv               kill-test p-values of simulated 30-source samples
  data/derived/pc2_calibration.csv                PC2 error calibration with source-bootstrap 68% intervals
  data/derived/jetpa_sky.csv                      jet PA vs sky position (review 002 r2 minor 3)
  data/derived/pc3_summary.csv, pc3_per_transit.csv
  results/results.json                            all control numbers (overwritten)
  results/figures/pc1_refit_vs_catalogue.png, pc2_controls.png, pc3_plavin_blazars.png
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import flare_fit  # noqa: E402
import pc1_refit  # noqa: E402
import pc2_injection  # noqa: E402
import pc3_plavin  # noqa: E402
import rfc  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
RAW, DER, RES = ROOT / "data/raw", ROOT / "data/derived", ROOT / "results"
PLAVIN = ["J1058+0133", "J1824+5651"]
POOLS = {"pc2": ("pc1_sample.csv", "pc1_epoch_astrometry.csv", "pc2_pool.csv"),
         "pc2b": ("pc1b_sample.csv", "pc1b_epoch_astrometry.csv", "pc2b_pool.csv")}
OBLIQUITY = np.deg2rad(23.4392911)


# ------------------------------------------------------------------ PC1
def pc1_table(sample_csv, epoch_csv):
    cat = pd.read_csv(sample_csv, dtype={"source_id": "int64"}).set_index("source_id")
    ep = pc1_refit.load_epoch(epoch_csv)
    out = []
    for sid, tr in ep.groupby("source_id"):
        c = cat.loc[sid]
        row = {"source_id": sid}
        row["cat_dra"], row["cat_ddec"] = pc1_refit.catalogue_offsets(c["ra"], c["dec"], tr["ra0"].iloc[0], tr["dec0"].iloc[0])
        for k in ["pmra", "pmdec", "parallax", "pmra_error", "pmdec_error", "parallax_error", "pseudocolour",
                  "phot_g_mean_mag", "ruwe", "astrometric_excess_noise"]:
            row["cat_" + k] = c[k]
        eps = float(tr["agis_source_excess_noise"].iloc[0])
        row["eps_agis"] = eps
        row.update(pc1_refit.fit_A(tr, sid))
        d = pc1_refit.ccd_table(tr)
        for tag, noise, clean in (("B", "agis", False), ("F", "free", True)):
            r = flare_fit.fit(d, eps, noise=noise, clean=clean)
            p, cov = r["params"], r["cov"]
            row.update({f"{tag}_dra": p[0], f"{tag}_ddec": p[1], f"{tag}_plx": p[2], f"{tag}_pmra": p[3],
                        f"{tag}_pmdec": p[4], f"{tag}_colour": p[5], f"{tag}_err_pmra": np.sqrt(cov[3, 3]),
                        f"{tag}_err_pmdec": np.sqrt(cov[4, 4]), f"{tag}_rchi2": r["rchi2"], f"{tag}_eps": r["eps"],
                        f"{tag}_tau": r["tau"], f"{tag}_n_clipped": r["n_clipped"], f"{tag}_n_obs": r["n_obs"]})
        out.append(row)
    return pd.DataFrame(out)


def pc1_numbers(df, prefix):
    s = {f"{prefix}_n_sources": int(len(df))}
    for est in ("A", "B", "F"):
        dpos = np.hypot(df[f"{est}_dra"] - df.cat_dra, df[f"{est}_ddec"] - df.cat_ddec)
        s[f"{prefix}_{est}_median_dpos_mas"] = float(np.median(dpos))
        s[f"{prefix}_{est}_median_abs_dpmra_masyr"] = float(np.median(np.abs(df[f"{est}_pmra"] - df.cat_pmra)))
        s[f"{prefix}_{est}_median_abs_dpmdec_masyr"] = float(np.median(np.abs(df[f"{est}_pmdec"] - df.cat_pmdec)))
    for est in ("B", "F"):
        s[f"{prefix}_{est}_median_rchi2"] = float(np.median(df[f"{est}_rchi2"]))
    s[f"{prefix}_F_median_eps_mas"] = float(np.median(df.F_eps))
    return s


# ------------------------------------------------------------------ PC2
def pc2_numbers(pool, kill, prefix):
    ss = pc2_injection.single_source_summary(pool)
    s = {f"{prefix}_n_fits": int(len(pool))}
    for key, tag in (("rand_0.5", "0p5"), ("rand_1.0", "1p0"), ("scan_1.0", "scan"), ("bursty_1.0", "bursty"),
                     ("ecl_1.0", "ecl")):
        s[f"{prefix}_along_ratio_{tag}"] = ss[key]["along_ratio"]
        s[f"{prefix}_std_z_{tag}"] = ss[key]["std_z"]
        s[f"{prefix}_frac_pa20_snr5_{tag}"] = ss[key]["frac_pa_within_20_snr_ge5"]
    s[f"{prefix}_null_std_z"] = ss["none_0.0"]["std_z"]
    s[f"{prefix}_null_frac_wald_p05"] = ss["none_0.0"]["frac_wald2_p05"]
    for sc, g in kill.groupby("scenario"):
        s[f"{prefix}_kill_avoided_{sc}"] = float(g.kill_avoided.mean())
    return s


def pc2_calibration_rows(pool, prefix):
    """Bootstrap intervals for data/derived/pc2_calibration.csv (not in results.json: random resampling)."""
    ss = pc2_injection.single_source_summary(pool)
    rows = []
    for key, e in ss.items():
        rows.append({"pool": prefix, "kind": key, "std_z": e["std_z"], "std_z_ci68_lo": e["std_z_ci68"][0],
                     "std_z_ci68_hi": e["std_z_ci68"][1], "along_ratio": e.get("along_ratio", np.nan),
                     "along_ratio_ci68_lo": e.get("along_ratio_ci68", [np.nan, np.nan])[0],
                     "along_ratio_ci68_hi": e.get("along_ratio_ci68", [np.nan, np.nan])[1]})
    return rows


# ------------------------------------------------------------------ jet PA vs sky position
def jetpa_sky():
    """Plavin+2022 jet PAs with RFC positions: is 2*PA uniform, and independent of Dec and ecliptic
    latitude? (review 002 r2 minor 3). Writes a per-source table; numbers are recomputed in verify.py."""
    jet = rfc.read_jetdir(RAW / "jetdir_plavin2022_table2.tsv")
    pos = rfc.read_rfc(RAW / "rfc_2026d_cat.txt")[["name", "ra_deg", "dec_deg"]]
    t = jet.merge(pos, on="name", how="inner")
    t = t[t.e_pa_deg < 10].copy()
    ra, dec = np.deg2rad(t.ra_deg), np.deg2rad(t.dec_deg)
    t["ecl_lat_deg"] = np.degrees(np.arcsin(np.sin(dec) * np.cos(OBLIQUITY) - np.cos(dec) * np.sin(OBLIQUITY) * np.sin(ra)))
    t[["name", "ra_deg", "dec_deg", "ecl_lat_deg", "pa_deg", "e_pa_deg"]].to_csv(DER / "jetpa_sky.csv", index=False)
    return t


def jetpa_numbers(t):
    a = np.deg2rad(2 * t.pa_deg)
    n = len(t)
    C, S = np.cos(a).mean(), np.sin(a).mean()
    R = np.hypot(C, S)
    out = {"jetpa_n": int(n), "jetpa_axial_R": float(R), "jetpa_rayleigh_p": float(np.exp(-n * R * R))}
    for coord, edges in (("dec", [-90, -30, 0, 30, 90]), ("ecl", [-90, -30, 0, 30, 90])):
        col = "dec_deg" if coord == "dec" else "ecl_lat_deg"
        worst = 0.0
        for lo, hi in zip(edges[:-1], edges[1:]):
            m = (t[col] >= lo) & (t[col] < hi)
            Rb = np.hypot(np.cos(a[m]).mean(), np.sin(a[m]).mean())
            worst = max(worst, float(Rb * np.sqrt(m.sum())))      # ~ sqrt(Rayleigh z) per bin
        out[f"jetpa_{coord}_bins_max_R_sqrtn"] = worst
    return out


# ------------------------------------------------------------------ PC3
def pc3_tables():
    jet = rfc.read_jetdir(RAW / "jetdir_plavin2022_table2.tsv").set_index("name")
    rows, pers = [], []
    for nm in PLAVIN:
        tag = nm.replace("+", "p")
        tr, ph, d, eps = pc3_plavin.load_source(RAW / f"pc3_{tag}_epoch_astrometry.csv",
                                                RAW / f"pc3_{tag}_epoch_photometry.csv")
        jpa = float(jet.loc[nm, "pa_deg"])
        for wname, win in pc3_plavin.WINDOWS.items():
            s, per = pc3_plavin.analyse(d, eps, ph, jpa, win)
            s.update({"source": nm, "window": wname, "jet_pa": jpa, "jet_pa_err": float(jet.loc[nm, "e_pa_deg"])})
            rows.append(s)
            pers.append(per.assign(source=nm, window=wname))
    return pd.DataFrame(rows), pd.concat(pers)


def pc3_numbers(t):
    s = {}
    for _, r in t.iterrows():
        k = ("J1058" if r.source.startswith("J1058") else "J1824") + "_" + r.window.lower()
        s[f"pc3_{k}_b_par_mas"] = float(r.b_par)
        s[f"pc3_{k}_b_par_err_mas"] = float(r.b_par_err)
        s[f"pc3_{k}_dpa_deg"] = float(r.dpa_to_downstream)
        s[f"pc3_{k}_rchi2"] = float(r.rchi2)
    return s


# ------------------------------------------------------------------ figures (plain matplotlib)
def make_figures():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    figs = {}
    c1, c2 = "#1f5fa8", "#c0640a"
    pc1 = pd.concat([pd.read_csv(DER / "pc1_refit.csv"), pd.read_csv(DER / "pc1b_refit.csv")])
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.9))
    for ax, (a, d), tol, ylab in ((axes[0], ("dra", "ddec"), 0.05, "Refit − catalogue (mas)"),
                                  (axes[1], ("pmra", "pmdec"), 0.01, "Refit − catalogue (mas/yr)")):
        ya, yd = pc1[f"B_{a}"] - pc1["cat_" + a], pc1[f"B_{d}"] - pc1["cat_" + d]
        lim = 1.12 * max(np.abs(ya).max(), np.abs(yd).max(), tol)
        ax.axhspan(-tol, tol, color="0.90", zorder=0)
        ax.axhline(0, color="0.6", lw=0.6)
        ax.scatter(pc1.cat_phot_g_mean_mag, ya, s=12, color=c1, label="RA component (α*)", zorder=3)
        ax.scatter(pc1.cat_phot_g_mean_mag, yd, s=14, marker="^", facecolor="none", edgecolor=c2, lw=0.9,
                   label="Dec component (δ)", zorder=3)
        ax.set_ylim(-lim, lim); ax.set_xlabel("Gaia G (mag)"); ax.set_ylabel(ylab); ax.margins(x=0.04)
    med_p = np.median(np.hypot(pc1.B_dra - pc1.cat_dra, pc1.B_ddec - pc1.cat_ddec))
    axes[0].set_title(f"Position: median offset {med_p:.1g} mas")
    axes[1].set_title("Proper motion")
    h = axes[0].get_legend_handles_labels()[0] + [Patch(color="0.90", label="PC1 tolerance")]
    fig.legend(handles=h, loc="lower center", ncol=3, fontsize=8, bbox_to_anchor=(0.5, -0.01))
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    figs["pc1_refit_vs_catalogue.png"] = fig
    ks = pd.read_csv(DER / "pc2_kill_samples.csv", keep_default_na=False, na_values=[""])
    cal = pd.read_csv(DER / "pc2_calibration.csv")
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(7.2, 3.3), gridspec_kw={"width_ratios": [1, 1.6]})
    keys, labs = ["none_0.0", "rand_0.5", "rand_1.0", "bursty_1.0"], ["|b| = 0", "0.5 mas", "1 mas", "bursty"]
    for i, (pref, lab, col, mk) in enumerate((("pc2", "faint (G 17–19)", c1, "o"), ("pc2b", "bright (G 13.5–17)", c2, "s"))):
        cc = cal[cal.pool == pref].set_index("kind").reindex(keys)
        xs = np.arange(len(keys)) + (i - 0.5) * 0.2
        ax1.errorbar(xs, cc.std_z, yerr=[cc.std_z - cc.std_z_ci68_lo, cc.std_z_ci68_hi - cc.std_z], fmt=mk,
                     color=col, ms=5, label=lab)
    ax1.axhspan(0.9, 1.1, color="0.90", zorder=0); ax1.axhline(1, color="0.6", lw=0.6)
    ax1.set_xticks(range(len(keys))); ax1.set_xticklabels(labs)
    ax1.set_ylim(0.8, 1.3); ax1.set_ylabel("Spread of (fit − truth) / error")
    ax1.set_title("Error bars: honest within ±10%?"); ax1.legend(loc="upper left", fontsize=8)
    order = ["nosignal", "random_0.5mas", "random_1mas", "scanaxis_1mas", "skyjet_scan_1mas", "skyjet_ecl_1mas",
             "aligned_0.5mas", "aligned_1mas", "aligned_mixed_mis20", "aligned_bursty_1mas"]
    labels = ["no signal", "random 0.5", "random 1", "scan axis 1", "sky jets, scan 1", "sky jets, ecl. N 1",
              "aligned 0.5", "aligned 1", "mixed, 20° off", "bursty 1"]
    for i, (pref, col, mk) in enumerate((("pc2", c1, "o"), ("pc2b", c2, "s"))):
        g = ks[ks["pool"] == pref].groupby("scenario").kill_avoided.mean().reindex(order)
        ax2.plot(np.arange(len(order)) + (i - 0.5) * 0.2, g.values, mk, color=col, ms=5, ls="none")
    ax2.axhline(0.06, color="0.55", ls="--", lw=0.8); ax2.axhline(0.9, color="0.55", ls=":", lw=0.8)
    ax2.set_xticks(range(len(order))); ax2.set_xticklabels(labels, rotation=35, ha="right")
    ax2.set_ylim(-0.03, 1.05); ax2.set_ylabel("Fraction of samples where\nthe idea survives")
    ax2.set_title("30-source kill test (full null)")
    fig.tight_layout()
    figs["pc2_controls.png"] = fig
    t = pd.read_csv(DER / "pc3_summary.csv"); per = pd.read_csv(DER / "pc3_per_transit.csv")
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.1))
    for ax, nm in zip(axes, PLAVIN):
        p = per[(per.source == nm) & (per.window == "DR4")]
        s = t[(t.source == nm) & (t.window == "DR4")].iloc[0]
        late = p.jyear > pc3_plavin.DR3_WINDOW_JYEAR[1]
        ax.errorbar(p.x[late], p.s_along[late], yerr=p.s_err[late], fmt="o", ms=3.5, color=c1, ecolor="#9db6d6",
                    elinewidth=0.7, label="after DR3 (2017.4+)")
        ax.errorbar(p.x[~late], p.s_along[~late], yerr=p.s_err[~late], fmt="s", ms=3.5, mfc="white", mec=c2,
                    ecolor="#e3b48a", elinewidth=0.7, label="DR3 window (2014.6–2017.4)")
        xx = np.linspace(p.x.min(), p.x.max(), 50)
        ax.plot(xx, s.b_par * xx, color="k", lw=1, label="fitted b (all DR4; + = downstream)")
        ax.axhline(0, color="0.7", lw=0.6, zorder=0)
        ax.set_xlabel("Scaled 1/flux (fainter →)"); ax.set_title(f"{nm}: b = {s.b_par:.2f} ± {s.b_par_err:.2f} mas")
        ax.margins(0.04)
    axes[0].set_ylabel("Along-jet offset per transit (mas)")
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=3, fontsize=8, bbox_to_anchor=(0.5, -0.01))
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    figs["pc3_plavin_blazars.png"] = fig
    return figs


def _value(v):
    if isinstance(v, int):
        return v
    v = float(v)
    return round(v, 7) if (v == 0 or abs(v) >= 1e-3 or not np.isfinite(v)) else float(f"{v:.7g}")


def write_results(nums, update=False):
    path = RES / "results.json"
    res = json.loads(path.read_text(encoding="utf-8")) if update else {}
    res.update({k: {"value": _value(v), "source": "src/run_controls.py"} for k, v in nums.items()})
    path.write_text(json.dumps(res, indent=2), encoding="utf-8")
    print(f"results.json: {len(res)} numbers")


def main(figures_only=False, processes=2):
    DER.mkdir(parents=True, exist_ok=True)
    (RES / "figures").mkdir(parents=True, exist_ok=True)
    if not figures_only:
        nums = {}
        for prefix, (sample, epoch) in (("pc1", ("pc1_sample.csv", "pc1_epoch_astrometry.csv")),
                                        ("pc1b", ("pc1b_sample.csv", "pc1b_epoch_astrometry.csv"))):
            t = pc1_table(RAW / sample, RAW / epoch)
            t.to_csv(DER / f"{prefix}_refit.csv", index=False)
            nums.update(pc1_numbers(t, prefix))
            print(f"{prefix}: done", flush=True)
        kills, calib, all_draws = [], [], {}
        jets = jetpa_sky()
        for prefix, (sample, epoch, poolfile) in POOLS.items():
            pool, draws = pc2_injection.run_pool(RAW / sample, RAW / epoch, jets, processes=processes)
            pool.to_csv(DER / poolfile, index=False)
            all_draws[prefix] = draws
            print(f"{prefix}: pool {len(pool)}", flush=True)
            k = pd.concat([pc2_injection.sample_kill_tests(pool, draws, sc, processes=processes)
                           for sc in pc2_injection.SCENARIOS]).assign(pool=prefix)
            kills.append(k)
            nums.update(pc2_numbers(pool, k, prefix))
            calib += pc2_calibration_rows(pool, prefix)
            print(f"{prefix}: kill tests done", flush=True)
        np.savez_compressed(DER / "pc2_null_draws.npz", **all_draws)
        pd.concat(kills).to_csv(DER / "pc2_kill_samples.csv", index=False)
        pd.DataFrame(calib).to_csv(DER / "pc2_calibration.csv", index=False)
        nums.update(jetpa_numbers(jets))
        t3, per3 = pc3_tables()
        t3.to_csv(DER / "pc3_summary.csv", index=False)
        per3.to_csv(DER / "pc3_per_transit.csv", index=False)
        nums.update(pc3_numbers(t3))
        write_results(nums)
    import matplotlib.pyplot as plt
    for name, fig in make_figures().items():
        fig.savefig(RES / "figures" / name, dpi=300, bbox_inches="tight")
        plt.close(fig)
    return True


if __name__ == "__main__":
    if "--jetpa" in sys.argv:       # recompute only the jet-PA sky check and update results.json
        write_results(jetpa_numbers(jetpa_sky()), update=True)
    else:
        main(figures_only="--figures" in sys.argv)
