"""fetch_c1_rrl_pilot.py: pilot sample for C1 (QUESTION.md version 2, "Pilot sample (kill test, frozen rule)").

Rule: gaiadr4.vari_rrlyrae with peak_to_peak_g > 0.5 mag; bands by int_average_g: [13.5, 15.5), [15.5, 16.5),
[16.5, 18.5); exclude sources in nss_two_body_orbit, nss_acceleration_astro or nss_vim_fl and sources with any other
DR4 gaia_source entry within 3 arcsec; order by gaia_source.random_index within each band; first 50 that pass per band.
No RUWE cut.

Steps (each skipped if its output exists; resumable):
  1. per band, the first CANDIDATES_PER_BAND RRL by random_index (async TAP join vari_rrlyrae x gaia_source)
  2. NSS membership of those candidates (source_id IN lists)
  3. neighbours within 3 arcsec (level-12 HEALPix source_id ranges, as fetch_killtest_sample)
  -> data/raw/c1_rrl_candidates.csv (all candidates with cut flags), data/raw/c1_rrl_pilot_sample.csv (the 150)
  4. (--epoch) DataLink EPOCH_ASTROMETRY and EPOCH_PHOTOMETRY, one source and product per request, parts in
     data/raw/c1_epoch_parts/; combined data/raw/c1_epoch_{astrometry,photometry}.csv with manifests when complete.
Run from the repo root:  python src/fetch_c1_rrl_pilot.py [--epoch]
"""
import argparse
import io
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import killtest_sample as ks  # noqa: E402
from fetch_killtest_sample import HPX_SHIFT, _pixels  # noqa: E402
from gaia_tap import DATALINK, TAP, datalink_csv, tap_async, tap_sync  # noqa: E402
from manifest import write_manifest  # noqa: E402

RAW = Path("data/raw")
BANDS = ((13.5, 15.5), (15.5, 16.5), (16.5, 18.5))
N_PER_BAND, CANDIDATES_PER_BAND = 50, 150
AMP_MIN, ISOLATION_AS = 0.5, 3.0
NSS_TABLES = ("nss_two_body_orbit", "nss_acceleration_astro", "nss_vim_fl")
CANDS, SAMPLE = RAW / "c1_rrl_candidates.csv", RAW / "c1_rrl_pilot_sample.csv"
PARTS = RAW / "c1_epoch_parts"
EP = {"astrometry": RAW / "c1_epoch_astrometry.csv", "photometry": RAW / "c1_epoch_photometry.csv"}

ADQL_BAND = """SELECT TOP {n} r.source_id, r.pf, r.p1_o, r.int_average_g, r.int_average_bp, r.int_average_rp,
  r.peak_to_peak_g, r.peak_to_peak_bp, r.peak_to_peak_rp, r.metallicity,
  g.random_index, g.ra, g.dec, g.phot_g_mean_mag, g.bp_rp, g.ruwe, g.ipd_frac_multi_peak, g.ipd_frac_odd_win,
  g.nu_eff_used_in_astrometry, g.astrometric_params, g.astrometric_matched_transits
FROM gaiadr4.vari_rrlyrae AS r JOIN gaiadr4.gaia_source AS g ON g.source_id = r.source_id
WHERE r.peak_to_peak_g > {amp} AND r.int_average_g >= {lo} AND r.int_average_g < {hi}
ORDER BY g.random_index"""
ADQL_NSS = "SELECT source_id FROM gaiadr4.{t} WHERE source_id IN ({ids})"
ADQL_HPX = "SELECT source_id, ra, dec, phot_g_mean_mag FROM gaiadr4.gaia_source WHERE {ranges}"


def rows(body):
    return pd.read_csv(io.BytesIO(body), dtype={"source_id": "int64"})


def select():
    if SAMPLE.exists():
        return pd.read_csv(SAMPLE, dtype={"source_id": "int64"})
    queries, parts = [], []
    for lo, hi in BANDS:
        q = ADQL_BAND.format(n=CANDIDATES_PER_BAND, amp=AMP_MIN, lo=lo, hi=hi)
        queries.append(q)
        b = rows(tap_async(q)).assign(band=f"{lo}-{hi}")
        print(f"step 1: band {lo}-{hi}: {len(b)} candidates", flush=True)
        parts.append(b)
    c = pd.concat(parts, ignore_index=True)
    ids = [str(s) for s in c.source_id]
    in_nss = set()
    for t in NSS_TABLES:
        for i in range(0, len(ids), 500):
            in_nss |= set(rows(tap_sync(ADQL_NSS.format(t=t, ids=", ".join(ids[i:i + 500])))).source_id)
    c["in_nss"] = c.source_id.isin(in_nss)
    print(f"step 2: {int(c.in_nss.sum())} candidates have an NSS solution", flush=True)
    nn, nearest = [], []
    for i in range(0, len(c), 150):
        ch = c.iloc[i:i + 150]
        pix = sorted(set(p for ra, dec in zip(ch.ra, ch.dec) for p in _pixels(ra, dec)))
        ranges = " OR ".join(f"source_id BETWEEN {p * HPX_SHIFT} AND {(p + 1) * HPX_SHIFT - 1}" for p in pix)
        g = rows(tap_sync(ADQL_HPX.format(ranges=ranges)))
        for sid, ra, dec in zip(ch.source_id, ch.ra, ch.dec):
            other = g.source_id.to_numpy() != sid
            s = ks.sep_arcsec(ra, dec, g.ra.to_numpy()[other], g.dec.to_numpy()[other])
            nn.append(int((s <= ISOLATION_AS).sum()))
            nearest.append(float(s.min()) if len(s) else np.nan)
        print(f"step 3: neighbours {min(i + 150, len(c))}/{len(c)}", flush=True)
    c["n_neighbours_3as"], c["nearest_as"] = nn, nearest
    c["passes"] = ~c.in_nss & (c.n_neighbours_3as == 0)
    c = c.sort_values(["band", "random_index"])
    c["rank_in_band"] = c.groupby("band").cumcount() + 1
    c.to_csv(CANDS, index=False)
    s = c[c.passes].groupby("band", sort=False).head(N_PER_BAND)
    if (s.groupby("band").size() < N_PER_BAND).any():
        sys.exit(f"a band has fewer than {N_PER_BAND} passing candidates: raise CANDIDATES_PER_BAND and rerun")
    s.to_csv(SAMPLE, index=False)
    write_manifest("c1_rrl_candidates", service=TAP, output_files=[CANDS], n_rows=len(c),
                   query={"bands": queries, "nss": [ADQL_NSS.format(t=t, ids="<candidate ids>") for t in NSS_TABLES],
                          "neighbours": ADQL_HPX.format(ranges="<level-12 HEALPix source_id ranges>")},
                   notes=f"first {CANDIDATES_PER_BAND} per band by random_index with cut flags (QUESTION.md v2)")
    write_manifest("c1_rrl_pilot_sample", service=TAP, query="selection from data/raw/c1_rrl_candidates.csv",
                   output_files=[SAMPLE], n_rows=len(s),
                   notes=f"first {N_PER_BAND} passing per band (no NSS solution, no DR4 source within {ISOLATION_AS} arcsec)")
    print(f"sample: {len(s)} RR Lyrae; passing fractions per band: "
          f"{c.groupby('band').passes.mean().round(2).to_dict()}", flush=True)
    return s


def download(s):
    PARTS.mkdir(parents=True, exist_ok=True)
    t_start, n_new = time.time(), 0
    for k, sid in enumerate(s.source_id):
        t0 = time.time()
        for kind, rtype in (("astrometry", "EPOCH_ASTROMETRY"), ("photometry", "EPOCH_PHOTOMETRY")):
            f = PARTS / f"{sid}_{kind}.csv"
            if f.exists():
                continue
            body, _ = datalink_csv([int(sid)], rtype)
            tmp = f.with_suffix(".tmp")
            tmp.write_bytes(body)
            tmp.replace(f)
            n_new += 1
        print(f"step 4: {k + 1}/{len(s)} {sid} ({time.time() - t0:.0f} s; elapsed {(time.time() - t_start) / 60:.1f} min)",
              flush=True)
    for kind, out in EP.items():
        texts = [(PARTS / f"{sid}_{kind}.csv").read_text(encoding="utf-8").splitlines() for sid in s.source_id]
        if any(t[0] != texts[0][0] for t in texts):
            sys.exit(f"{kind}: part headers differ")
        out.write_text("\n".join([texts[0][0]] + [ln for t in texts for ln in t[1:] if ln.strip()]) + "\n",
                       encoding="utf-8")
        n = sum(len(t) - 1 for t in texts)
        write_manifest(f"c1_epoch_{kind}", service=DATALINK, output_files=[out], n_rows=n,
                       query={"RETRIEVAL_TYPE": f"EPOCH_{kind.upper()}", "RELEASE": "Gaia DR4",
                              "DATA_STRUCTURE": "DATAMODEL_GAIA", "FORMAT": "csv", "VALID_DATA": "false",
                              "ID": "source_ids in data/raw/c1_rrl_pilot_sample.csv, 1 per request"},
                       notes=f"{len(s)} RR Lyrae (C1 pilot)")
        print(f"saved {out}: {n} transits", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--epoch", action="store_true")
    a = ap.parse_args()
    RAW.mkdir(parents=True, exist_ok=True)
    s = select()
    if a.epoch:
        download(s)


if __name__ == "__main__":
    main()
