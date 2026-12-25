"""fetch_c1_followup.py: archive steps of QUESTION.md Amendment 2026-12-17d (review 005), run only after the main
epoch download has finished (one request stream per host).

  --nss-detail   For every [12,13) candidate that failed the NSS cut: its nss_two_body_orbit rows (source_id,
                 nss_solution_type) and membership of nss_acceleration_astro and nss_vim_fl
                 -> data/raw/c1_nss_detail.csv; prints the count per solution type (names only, no epoch data).
  --spectro-types logged | "T1,T2"  The solution types judged radial-velocity-only ("logged": RV_ONLY_TYPES, the
                 decision of 2026-12-18 in LOG.md; any other type seen that is not Orbital*/AstroSpectro*/Eclipsing*
                 stops the script) (decided from the names, written in LOG.md
                 first) -> data/raw/c1_rrl_nssrv_sample.csv: [12,13) NSS candidates whose NSS rows are all of these
                 types, not in the other two tables, and passing every other cut.
  --topup        [16,17): candidates after the first 500 by random_index (TOPUP_QUERY in all), same cuts (NSS,
                 neighbours, pilot, nu_eff, astrometric_params), the first passing ones up to 250 in all
                 -> data/raw/c1_rrl_full_topup.csv (rank_passing continues after the 247).
  --epoch        Epoch data for the stars of c1_rrl_nssrv_sample.csv and c1_rrl_full_topup.csv (as
                 fetch_c1_rrl_full.py step 4, --batch N), into data/raw/c1_full_epoch_parts/.
Each step writes a manifest. Run from the repo root, in this order:
  python src/fetch_c1_followup.py --nss-detail --topup
  (Claude/Nirbhay decide the types, LOG.md entry)
  python src/fetch_c1_followup.py --spectro-types "<types>" --epoch --batch 10
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fetch_c1_rrl_full as F  # noqa: E402
from manifest import write_manifest  # noqa: E402

DETAIL, NSSRV, TOPUP = F.RAW / "c1_nss_detail.csv", F.RAW / "c1_rrl_nssrv_sample.csv", F.RAW / "c1_rrl_full_topup.csv"
BRIGHT, TOPUP_BIN = "12-13", (16.0, 17.0)
TOPUP_QUERY = 700
ADQL_TWO_BODY = "SELECT source_id, {col} AS nss_solution_type FROM gaiadr4.nss_two_body_orbit WHERE source_id IN ({ids})"
ADQL_COLS = "SELECT TOP 1 * FROM gaiadr4.nss_two_body_orbit"
TYPE_COLS = ("solution_type", "nss_solution_type")     # DR4 papers write solution_type; DR3 used nss_solution_type


FLAG_COLS = ("in_nss", "in_pilot", "nu_ok", "params_ok", "passes")


def _flag(v):
    """review 005 r2: CSV flags read as text are 'True'/'False' (a NaN would make astype(bool) wrong)."""
    return v.astype(str).str.strip() == "True"


def candidates():
    c = pd.read_csv(F.CANDS, dtype={"source_id": "int64"})
    for col in FLAG_COLS:
        c[col] = _flag(c[col])
    return c


def other_cuts(c):
    """Every cut except NSS (as fetch_c1_rrl_full.select)."""
    return (c.n_neighbours_3as == 0) & ~_flag(c.in_pilot) & _flag(c.nu_ok) & _flag(c.params_ok)


def nss_detail():
    c = candidates()
    b = c[(c.band == BRIGHT) & c.in_nss]
    ids = ", ".join(str(s) for s in b.source_id)
    cols = set(F.rows(F.tap_sync(ADQL_COLS)).columns)
    col = next((c for c in TYPE_COLS if c in cols), None)
    if col is None:
        sys.exit(f"nss_two_body_orbit has none of {TYPE_COLS}; columns: {sorted(cols)}")
    tb = F.rows(F.tap_sync(ADQL_TWO_BODY.format(col=col, ids=ids)))
    other = {t: set(F.rows(F.tap_sync(F.ADQL_NSS.format(t=t, ids=ids))).source_id)
             for t in ("nss_acceleration_astro", "nss_vim_fl")}
    det = b[["source_id"]].merge(tb, on="source_id", how="left")
    for t, s in other.items():
        det[f"in_{t}"] = det.source_id.isin(s)
    det.to_csv(DETAIL, index=False)
    write_manifest("c1_nss_detail", service=F.TAP, output_files=[DETAIL], n_rows=len(det),
                   query={"two_body": ADQL_TWO_BODY.format(col=col, ids="<[12,13) NSS candidate ids>"),
                          "others": F.ADQL_NSS.format(t="<nss_acceleration_astro | nss_vim_fl>", ids="<ids>")},
                   notes="QUESTION.md amendment 2026-12-17d: NSS detail of the [12,13) candidates removed by the NSS cut")
    print(f"{len(b)} [12,13) NSS candidates; rows per nss_two_body_orbit solution type:")
    print(det.nss_solution_type.fillna("<not in nss_two_body_orbit>").value_counts().to_string())
    for t in other:
        print(f"in {t}: {int(det[f'in_{t}'].groupby(det.source_id).first().sum())} stars")


RV_ONLY_TYPES = ("SB1", "SB1C", "SB1ScanAngleK1", "SB1ScanAngleK12", "SB2", "SB2C", "SB2ScanAngleK1", "SB2ScanAngleK12",
                 "Pulsation", "PulsationScanAngleK1", "PulsationScanAngleK12")   # decided 2026-12-18 06:30 IST, LOG.md
NOT_RV_ONLY_PREFIXES = ("Orbital", "AstroSpectro", "Eclipsing")                 # astrometric or photometric component


def nssrv(types):
    c, det = candidates(), pd.read_csv(DETAIL, dtype={"source_id": "int64"})
    seen = set(det.nss_solution_type.dropna())
    unknown = sorted(t for t in seen if t not in types and not t.startswith(NOT_RV_ONLY_PREFIXES))
    if unknown:
        sys.exit(f"solution types not covered by the logged decision: {unknown}; decide and log them first")
    acc = [t for t in det.columns if t.startswith("in_nss_")]
    per = det.groupby("source_id").agg(n_rows=("nss_solution_type", "size"),
                                       all_rv=("nss_solution_type", lambda v: v.notna().all() and v.isin(types).all()),
                                       **{a: (a, "any") for a in acc})
    rv_only = per.index[per.all_rv & ~per[acc].any(axis=1)]
    s = c[(c.band == BRIGHT) & c.source_id.isin(rv_only) & other_cuts(c)].copy()
    s["sample"] = "nssrv"
    s.to_csv(NSSRV, index=False)
    write_manifest("c1_rrl_nssrv_sample", service=F.TAP, query=f"selection from {DETAIL} and {F.CANDS}",
                   output_files=[NSSRV], n_rows=len(s),
                   notes=f"amendment 2026-12-17d secondary sample: radial-velocity-only NSS types {list(types)}")
    print(f"nssrv: {len(rv_only)} radial-velocity-only NSS stars, {len(s)} also pass every other cut")


def topup():
    have = pd.read_csv(F.SAMPLE, dtype={"source_id": "int64"})
    lab = F.label(*TOPUP_BIN)
    n_have = int((have.band == lab).sum())
    need = F.N_PER_BIN - n_have
    if need <= 0:
        print(f"{lab}: {n_have} stars, nothing to top up"); return
    old = candidates()
    seen = set(old.source_id[old.band == lab])
    q = F.ADQL_BIN.format(n=TOPUP_QUERY, amp=F.AMP_MIN, lo=TOPUP_BIN[0], hi=TOPUP_BIN[1])
    c = F.rows(F.tap_async(q)).assign(band=lab)
    c = c[~c.source_id.isin(seen)].sort_values("random_index").reset_index(drop=True)
    ids = ", ".join(str(s) for s in c.source_id)
    in_nss = set()
    for t in F.NSS_TABLES:
        in_nss |= set(F.rows(F.tap_sync(F.ADQL_NSS.format(t=t, ids=ids))).source_id)
    c["in_nss"] = c.source_id.isin(in_nss)
    nn = []
    for i in range(0, len(c), 150):
        ch = c.iloc[i:i + 150]
        pix = sorted(set(p for ra, dec in zip(ch.ra, ch.dec) for p in F.cone_pixels(ra, dec, F.ISOLATION_AS)))
        ranges = " OR ".join(f"source_id BETWEEN {p * F.HPX_SHIFT} AND {(p + 1) * F.HPX_SHIFT - 1}" for p in pix)
        g = F.rows(F.tap_sync(F.ADQL_HPX.format(ranges=ranges)))
        for sid, ra, dec in zip(ch.source_id, ch.ra, ch.dec):
            other = g.source_id.to_numpy() != sid
            nn.append(int((F.ks.sep_arcsec(ra, dec, g.ra.to_numpy()[other], g.dec.to_numpy()[other])
                           <= F.ISOLATION_AS).sum()))
    pilot = set(pd.read_csv(F.PILOT, dtype={"source_id": "int64"}).source_id)
    c["n_neighbours_3as"] = nn
    c["in_pilot"] = c.source_id.isin(pilot)
    c["nu_ok"] = np.isfinite(pd.to_numeric(c.nu_eff_used_in_astrometry, errors="coerce"))
    c["params_ok"] = pd.to_numeric(c.astrometric_params, errors="coerce") == F.ASTROMETRIC_PARAMS
    c["passes"] = ~c.in_nss & other_cuts(c)
    s = c[c.passes].head(need).copy()
    s["rank_passing"] = n_have + np.arange(1, len(s) + 1)
    s.to_csv(TOPUP, index=False)
    write_manifest("c1_rrl_full_topup", service=F.TAP, query={"bin": q, "nss": "as fetch_c1_rrl_full",
                                                              "neighbours": "as fetch_c1_rrl_full"},
                   output_files=[TOPUP], n_rows=len(s),
                   notes=f"amendment 2026-12-17d: {lab} filled to {F.N_PER_BIN} (candidates after the first 500 by "
                         f"random_index: {len(c)} new, {int(c.passes.sum())} pass)")
    print(f"{lab}: {n_have} + {len(s)} top-up stars ({len(c)} new candidates, {int(c.passes.sum())} pass)")


def epoch(batch):
    F.LOGS.mkdir(exist_ok=True)
    sys.stdout = F.Tee(sys.stdout, F.LOGS / "c1_followup_step2.log")
    sys.stderr = F.Tee(sys.stderr, F.LOGS / "c1_followup_step2.log")
    parts = [pd.read_csv(f, dtype={"source_id": "int64"}) for f in (NSSRV, TOPUP) if f.exists()]
    s = pd.concat(parts, ignore_index=True)
    if "rank_passing" not in s:
        s["rank_passing"] = 0
    s["rank_passing"] = s["rank_passing"].fillna(0)
    F.download(F.order(s), "_followup", batch=batch)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--nss-detail", action="store_true")
    ap.add_argument("--topup", action="store_true")
    ap.add_argument("--spectro-types", default=None)
    ap.add_argument("--epoch", action="store_true")
    ap.add_argument("--batch", type=int, default=10)
    a = ap.parse_args()
    if a.nss_detail:
        nss_detail()
    if a.topup:
        topup()
    if a.spectro_types:
        types = RV_ONLY_TYPES if a.spectro_types == "logged" else [t.strip() for t in a.spectro_types.split(",") if t.strip()]
        nssrv(list(types))
    if a.epoch:
        epoch(a.batch)


if __name__ == "__main__":
    main()
