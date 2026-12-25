"""c1_synth_nu.py: synthetic test of the colour -> nu_eff relation along an RR Lyrae cycle (plan approved 2026-12-17).

Why: the C1 regressor uses nu(C) = 1.76 - (1.61/pi) atan(0.531 C) (Lindegren et al. 2021, Eq. 3) to turn each transit's
BP-RP colour C into an effective wavenumber. If, for a pulsating star, the true d nu_eff / d C is s times the formula's,
then the measured g is s x the true g (g_true = g / s), the same factor in both fields of view.
Inputs (src/fetch_synth_inputs.py, manifests/synth_inputs.json): Gaia (E)DR3 passbands and VEGAMAG zero points
(Riello et al. 2021); Castelli & Kurucz 2003 ATLAS9 fluxes from SVO.
Method, per model spectrum F_lambda (erg/s/cm2/A), reddened by CCM89 (R_V = 3.1) with A_V in AVS:
  photon-weighted counts I_X = int F lambda S_X dlambda; C = -2.5 log10(I_BP / I_RP) + ZP_BP - ZP_RP (VEGAMAG);
  nu_eff = int w / lambda dlambda / int w dlambda [um^-1] with three weights: "A" (primary; Gaia's definition, the
  detected photons in BP and RP) w = F lambda (S_BP + S_RP); "B" w = F lambda S_G; "C" w = F lambda on 330-1050 nm.
Tracks (7 grid nodes, Teff 6000-7500 K): "cycle" log g = nearest 0.5 of 2.0 + (Teff - 6000)/1500 (hot phases more
compact); "g2.0", "g2.5", "g3.0" fixed log g. Per track and variant: OLS slope of nu vs C, the formula's OLS slope at the
same C values, their ratio s, the mean offset nu - nu(C), and the C range.
PRIMARY (fixed before any result was computed): weight A, [M/H] = -1.5, alpha = +0.4, A_V = 0.3, cycle track.
Outputs: data/derived/c1_synth_nu_grid.csv (one row per model and A_V), results/c1_synth_nu.json.
Run from the repo root:  python src/c1_synth_nu.py
"""
import json
import re
import zipfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
RAW = ROOT / "data/raw/synth"
PB = "GaiaEDR3_passbands_zeropoints_version2/"
METALS, ALPHAS, AVS = (-2.0, -1.5, -1.0, -0.5), (0.0, 0.4), (0.0, 0.3, 1.0)
TEFFS = tuple(range(6000, 7501, 250))
TRACKS = {"cycle": lambda t: round(2 * (2.0 + (t - 6000) / 1500)) / 2,
          "g2.0": lambda t: 2.0, "g2.5": lambda t: 2.5, "g3.0": lambda t: 3.0}
DEFS = ("A", "B", "C")
PRIMARY = ("A", "cycle", -1.5, 0.4, 0.3)
R_V = 3.1


def nu_lindegren(c):
    return 1.76 - (1.61 / np.pi) * np.arctan(0.531 * np.asarray(c, float))


def passbands():
    z = zipfile.ZipFile(RAW / "GaiaEDR3_passbands_zeropoints.zip")
    a = np.loadtxt(z.open(PB + "passband.dat"))
    lam = a[:, 0]                                    # nm
    S = {k: np.where(a[:, i] > 99, 0.0, a[:, i]) for k, i in (("G", 1), ("BP", 3), ("RP", 5))}
    zp = z.read(PB + "zeropt.dat").decode("latin-1").splitlines()[0].split()
    return lam, S, {"G": float(zp[0]), "BP": float(zp[2]), "RP": float(zp[4])}


def spectrum(teff, logg, meta, alpha):
    f = RAW / "kurucz" / f"t{teff}_g{logg:.1f}_m{meta:+.1f}_a{alpha:.1f}.xml"
    rows = re.findall(r"<TD>([^<]+)</TD><TD>([^<]+)</TD></TR>", f.read_text(encoding="utf-8", errors="replace"))
    a = np.array([(float(x), float(y)) for x, y in rows])
    return a[:, 0] / 10.0, a[:, 1]                  # nm, erg/s/cm2/A


def ccm89(lam_nm, av):
    x = 1000.0 / lam_nm                              # um^-1
    a, b = np.zeros_like(x), np.zeros_like(x)
    ir = (x >= 0.3) & (x < 1.1)
    a[ir], b[ir] = 0.574 * x[ir] ** 1.61, -0.527 * x[ir] ** 1.61
    op = (x >= 1.1) & (x <= 3.3)
    y = x[op] - 1.82
    a[op] = (1 + 0.17699 * y - 0.50447 * y ** 2 - 0.02427 * y ** 3 + 0.72085 * y ** 4 + 0.01979 * y ** 5
             - 0.77530 * y ** 6 + 0.32999 * y ** 7)
    b[op] = (1.41338 * y + 2.28305 * y ** 2 + 1.07233 * y ** 3 - 5.38434 * y ** 4 - 0.62251 * y ** 5
             + 5.30260 * y ** 6 - 2.09002 * y ** 7)
    return av * (a + b / R_V)


def synth(lam_pb, S, zp, lam_s, F, av):
    Fi = np.interp(lam_pb, lam_s, F) * 10 ** (-0.4 * ccm89(lam_pb, av))
    ph = Fi * lam_pb                                 # photon flux per unit wavelength (arbitrary units)
    I = {k: np.trapz(ph * S[k], lam_pb) for k in ("BP", "RP")}
    C = -2.5 * np.log10(I["BP"] / I["RP"]) + zp["BP"] - zp["RP"]
    inv = 1000.0 / lam_pb                            # um^-1
    flat = ((lam_pb >= 330) & (lam_pb <= 1050)).astype(float)
    w = {"A": ph * (S["BP"] + S["RP"]), "B": ph * S["G"], "C": ph * flat}
    return C, {k: float(np.trapz(v * inv, lam_pb) / np.trapz(v, lam_pb)) for k, v in w.items()}


def ols(x, y):
    x, y = np.asarray(x), np.asarray(y)
    return float(((x - x.mean()) * (y - y.mean())).sum() / ((x - x.mean()) ** 2).sum())


def main():
    lam_pb, S, zp = passbands()
    rows = []
    for meta in METALS:
        for alpha in ALPHAS:
            for logg in (2.0, 2.5, 3.0):
                for teff in TEFFS:
                    lam_s, F = spectrum(teff, logg, meta, alpha)
                    for av in AVS:
                        C, nu = synth(lam_pb, S, zp, lam_s, F, av)
                        rows.append({"teff": teff, "logg": logg, "meta": meta, "alpha": alpha, "av": av, "C": C,
                                     **{f"nu_{k}": nu[k] for k in DEFS}})
    import csv
    out_csv = ROOT / "data/derived/c1_synth_nu_grid.csv"
    with open(out_csv, "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0]))
        wr.writeheader()
        for r in rows:
            wr.writerow({k: (f"{v:.10g}" if isinstance(v, float) else v) for k, v in r.items()})
    # re-read so the summary uses exactly the CSV values (as verify.py does)
    with open(out_csv) as fh:
        rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(fh)]
    idx = {(r["teff"], r["logg"], r["meta"], r["alpha"], r["av"]): r for r in rows}
    s = {"c1_synth_zp_bp_minus_rp": zp["BP"] - zp["RP"]}
    ratios = {d: [] for d in DEFS}
    for d in DEFS:
        for tr, fg in TRACKS.items():
            for meta in METALS:
                for alpha in ALPHAS:
                    for av in AVS:
                        pts = [idx[(float(t), fg(t), meta, alpha, av)] for t in TEFFS]
                        C = [p["C"] for p in pts]
                        nu = [p[f"nu_{d}"] for p in pts]
                        sl, slL = ols(C, nu), ols(C, nu_lindegren(C))
                        k = f"c1_synth_{d}_{tr}_m{meta:+.1f}_a{alpha:.1f}_av{av:.1f}"
                        s[k + "_slope"], s[k + "_slope_lindegren"], s[k + "_ratio"] = sl, slL, sl / slL
                        s[k + "_offset"] = float(np.mean(np.array(nu) - nu_lindegren(C)))
                        s[k + "_cmin"], s[k + "_cmax"] = float(min(C)), float(max(C))
                        ratios[d].append(sl / slL)
        s[f"c1_synth_{d}_ratio_min"], s[f"c1_synth_{d}_ratio_max"] = float(min(ratios[d])), float(max(ratios[d]))
        s[f"c1_synth_{d}_ratio_median"] = float(np.median(ratios[d]))
        s[f"c1_synth_{d}_n_variants"] = len(ratios[d])
    d, tr, meta, alpha, av = PRIMARY
    pk = f"c1_synth_{d}_{tr}_m{meta:+.1f}_a{alpha:.1f}_av{av:.1f}"
    s["c1_synth_primary_ratio"], s["c1_synth_primary_offset"] = s[pk + "_ratio"], s[pk + "_offset"]
    s["c1_synth_primary_slope"], s["c1_synth_primary_slope_lindegren"] = s[pk + "_slope"], s[pk + "_slope_lindegren"]
    s["c1_synth_primary_cmin"], s["c1_synth_primary_cmax"] = s[pk + "_cmin"], s[pk + "_cmax"]
    (ROOT / "results/c1_synth_nu.json").write_text(json.dumps(s, indent=2))
    return s


if __name__ == "__main__":
    main()
