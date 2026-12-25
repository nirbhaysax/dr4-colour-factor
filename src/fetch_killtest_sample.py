"""fetch_killtest_sample.py: data for the kill-test sample (QUESTION.md v1.1 sample cuts + amendments b-d).
Cuts, download order and stopping rule: src/killtest_sample.py (fixed before any kill-test epoch data).

Steps (each skips outputs that exist; resumable; one request stream to the archive):
  1. Jets: Plavin et al. 2022 (data/raw/jetdir_plavin2022_table2.tsv) with e_PA < 10 deg, joined by name to
     RFC 2026d positions (data/raw/rfc_2026d_cat.txt), as run_controls.jetpa_sky. -> data/derived/killtest_jets.csv
  2. Cross-match: every DR4 gaia_source row within 3 arcsec of each VLBI position. The ESA TAP service did not
     finish an uploaded-table positional join (timed out at 120 s for 2 rows) and a cone search takes ~15 s, so
     the query selects by source_id ranges: source_id // 2^35 is the source's level-12 nested HEALPix index, and
     each VLBI position's 3.2 arcsec cone touches 1-4 such pixels (astropy-healpix). POSITIONS_PER_QUERY
     positions per query; exact separations computed here. Parts in data/raw/killtest_xmatch_parts/.
     -> data/raw/killtest_xmatch.csv
  2b. Chance-match rate: the same match for every 5th position shifted 1.5 arcmin north (reported only).
     -> data/raw/killtest_xmatch_offset.csv
  3. Catalogue: for every counterpart within 1 arcsec, gaia_source columns, all_source_flags (has_epoch_*),
     qso_candidates (host-galaxy flags), vari_agn (variability summaries, for reporting only), 500 ids per
     query. -> data/raw/killtest_catalogue.csv; candidates and download order -> data/derived/killtest_candidates.csv
  4. Epoch data (only with --epoch; long): DataLink EPOCH_ASTROMETRY and EPOCH_PHOTOMETRY, one source and one
     product per request (multi-product requests return HTTP 500; multi-source requests were dropped earlier),
     in download order until killtest_sample.enough(); the showcase sources reuse data/raw/pc3_* files.
     Parts in data/raw/killtest_epoch_parts/; after each source the cut values go to
     data/derived/killtest_examined.csv. When finished: combined data/raw/killtest_epoch_{astrometry,photometry}.csv
     with manifests.
Run from the repo root:  python src/fetch_killtest_sample.py [--epoch] [--max-sources N]
"""
import argparse
import csv
import io
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import killtest_sample as ks  # noqa: E402
import pc1_refit  # noqa: E402
import rfc  # noqa: E402
from gaia_tap import DATALINK, TAP, datalink_csv, tap_sync  # noqa: E402
from manifest import write_manifest  # noqa: E402

RAW, DER = Path("data/raw"), Path("data/derived")
JETS = DER / "killtest_jets.csv"
XM_PARTS, XM = RAW / "killtest_xmatch_parts", RAW / "killtest_xmatch.csv"
CAT = RAW / "killtest_catalogue.csv"
CANDS = DER / "killtest_candidates.csv"
EP_PARTS = RAW / "killtest_epoch_parts"
EXAMINED = DER / "killtest_examined.csv"
EP_ASTRO, EP_PHOT = RAW / "killtest_epoch_astrometry.csv", RAW / "killtest_epoch_photometry.csv"
POSITIONS_PER_QUERY = 150
HPX_LEVEL, HPX_SHIFT = 12, 2 ** 35
CONE_AS = 3.2       # a little wider than SEARCH_AS so that pixel edges cannot lose a source

ADQL_XM = "SELECT source_id, ra, dec, phot_g_mean_mag FROM gaiadr4.gaia_source WHERE {ranges}"
ADQL_SRC = """SELECT source_id, ra, dec, ref_epoch, phot_g_mean_mag, bp_rp, ruwe, ipd_frac_multi_peak, ipd_frac_odd_win,
  astrometric_matched_transits, astrometric_n_good_obs_al, astrometric_excess_noise, astrometric_params,
  phot_g_n_obs, phot_variable_flag, classprob_dsc_combmod_quasar, random_index
FROM gaiadr4.gaia_source WHERE source_id IN ({ids})"""
ADQL_FLAGS = """SELECT source_id, has_epoch_astrometry, has_epoch_photometry, in_qso_candidates
FROM gaiadr4.all_source_flags WHERE source_id IN ({ids})"""
ADQL_QSO = """SELECT source_id, gaia_crf_source, host_galaxy_detected, host_galaxy_flag, radius_hostgalaxy,
  redshift_qsoc FROM gaiadr4.qso_candidates WHERE source_id IN ({ids})"""
ADQL_VARI = """SELECT source_id, fractional_variability_g, trimmed_range_over_median_flux
FROM gaiadr4.vari_agn WHERE source_id IN ({ids})"""


def rows_of(body):
    return pd.read_csv(io.BytesIO(body), dtype={"source_id": "int64"})


# ------------------------------------------------------------------ step 1
def step_jets():
    if JETS.exists():
        return pd.read_csv(JETS)
    jet = rfc.read_jetdir(RAW / "jetdir_plavin2022_table2.tsv")
    pos = rfc.read_rfc(RAW / "rfc_2026d_cat.txt")[["name", "ra_deg", "dec_deg", "era_mas", "edec_mas"]]
    pos = pos.sort_values("era_mas").drop_duplicates("name")       # RFC lists 2 names twice: keep the better position
    t = jet.merge(pos, on="name", how="inner")
    t = t[t.e_pa_deg < ks.E_PA_MAX].sort_values("name").reset_index(drop=True)
    t.to_csv(JETS, index=False)
    print(f"step 1: {len(t)} jets with e_PA < {ks.E_PA_MAX} deg and an RFC position")
    return t


# ------------------------------------------------------------------ step 2
def _pixels(ra, dec):
    import astropy.units as u
    from astropy_healpix import HEALPix
    hp = HEALPix(nside=2 ** HPX_LEVEL, order="nested")
    return sorted(set(hp.cone_search_lonlat(ra * u.deg, dec * u.deg, radius=CONE_AS * u.arcsec).tolist()))


def step_xmatch(jets):
    if XM.exists():
        return pd.read_csv(XM, dtype={"source_id": "int64"})
    XM_PARTS.mkdir(parents=True, exist_ok=True)
    chunks = [jets.iloc[i:i + POSITIONS_PER_QUERY] for i in range(0, len(jets), POSITIONS_PER_QUERY)]
    for k, ch in enumerate(chunks):
        part = XM_PARTS / f"chunk_{k:03d}.csv"
        if part.exists():
            continue
        pix = sorted(set(p for ra, dec in zip(ch.ra_deg, ch.dec_deg) for p in _pixels(ra, dec)))
        ranges = " OR ".join(f"source_id BETWEEN {p * HPX_SHIFT} AND {(p + 1) * HPX_SHIFT - 1}" for p in pix)
        t0 = time.time()
        body = tap_sync(ADQL_XM.format(ranges=ranges))
        g = rows_of(body)
        out = []
        for name, ra, dec in zip(ch.name, ch.ra_deg, ch.dec_deg):
            s = ks.sep_arcsec(ra, dec, g.ra.to_numpy(), g.dec.to_numpy())
            m = g[s <= ks.SEARCH_AS].assign(name=name, sep_as=s[s <= ks.SEARCH_AS])
            out.append(m)
        res = pd.concat(out)[["name", "source_id", "ra", "dec", "phot_g_mean_mag", "sep_as"]]
        res.to_csv(part, index=False)
        print(f"step 2: chunk {k + 1}/{len(chunks)}: {len(pix)} pixels, {len(g)} DR4 rows, {len(res)} within "
              f"{ks.SEARCH_AS} arcsec ({time.time() - t0:.0f} s)", flush=True)
    xm = pd.concat([pd.read_csv(XM_PARTS / f"chunk_{k:03d}.csv", dtype={"source_id": "int64"})
                    for k in range(len(chunks))])
    xm.to_csv(XM, index=False)
    write_manifest("killtest_xmatch", service=TAP + "/sync",
                   query={"adql": ADQL_XM.format(ranges="<source_id ranges of the level-12 HEALPix pixels touching "
                                                       f"a {CONE_AS} arcsec cone around each of "
                                                       f"{POSITIONS_PER_QUERY} VLBI positions>"),
                          "positions": str(JETS), "kept": f"separation <= {ks.SEARCH_AS} arcsec (computed locally)"},
                   output_files=[XM], n_rows=len(xm),
                   notes=f"{len(jets)} VLBI positions in {len(chunks)} queries; {xm.name.nunique()} have a DR4 source "
                         f"within {ks.SEARCH_AS} arcsec")
    return xm


# ------------------------------------------------------------------ step 2b (chance matches)
XM_OFF_PARTS, XM_OFF = RAW / "killtest_xmatch_offset_parts", RAW / "killtest_xmatch_offset.csv"
OFFSET_ARCMIN, OFFSET_EVERY = 1.5, 5


def step_xmatch_offset(jets):
    """Chance-match rate (astro-research red-team checklist): the same match for every OFFSET_EVERY-th VLBI
    position shifted 1.5 arcmin north. Reported only; no cut depends on it."""
    if XM_OFF.exists():
        return pd.read_csv(XM_OFF, dtype={"source_id": "int64"})
    XM_OFF_PARTS.mkdir(parents=True, exist_ok=True)
    sub = jets.iloc[::OFFSET_EVERY].copy()
    sub["dec_deg"] = sub.dec_deg + OFFSET_ARCMIN / 60.0
    sub = sub[sub.dec_deg < 90]
    chunks = [sub.iloc[i:i + POSITIONS_PER_QUERY] for i in range(0, len(sub), POSITIONS_PER_QUERY)]
    for k, ch in enumerate(chunks):
        part = XM_OFF_PARTS / f"chunk_{k:03d}.csv"
        if part.exists():
            continue
        pix = sorted(set(p for ra, dec in zip(ch.ra_deg, ch.dec_deg) for p in _pixels(ra, dec)))
        ranges = " OR ".join(f"source_id BETWEEN {p * HPX_SHIFT} AND {(p + 1) * HPX_SHIFT - 1}" for p in pix)
        g = rows_of(tap_sync(ADQL_XM.format(ranges=ranges)))
        out = []
        for name, ra, dec in zip(ch.name, ch.ra_deg, ch.dec_deg):
            s = ks.sep_arcsec(ra, dec, g.ra.to_numpy(), g.dec.to_numpy())
            out.append(g[s <= ks.SEARCH_AS].assign(name=name, sep_as=s[s <= ks.SEARCH_AS]))
        pd.concat(out)[["name", "source_id", "ra", "dec", "phot_g_mean_mag", "sep_as"]].to_csv(part, index=False)
        print(f"step 2b: chunk {k + 1}/{len(chunks)}", flush=True)
    xo = pd.concat([pd.read_csv(XM_OFF_PARTS / f"chunk_{k:03d}.csv", dtype={"source_id": "int64"})
                    for k in range(len(chunks))])
    xo.to_csv(XM_OFF, index=False)
    write_manifest("killtest_xmatch_offset", service=TAP + "/sync",
                   query={"adql": ADQL_XM.format(ranges="<as killtest_xmatch>"),
                          "positions": f"every {OFFSET_EVERY}th row of {JETS}, Dec + {OFFSET_ARCMIN} arcmin"},
                   output_files=[XM_OFF], n_rows=len(xo), notes=f"{len(sub)} offset positions (chance-match rate)")
    return xo


# ------------------------------------------------------------------ step 3
def step_catalogue(xm):
    cp = ks.counterparts(xm)
    if not CAT.exists():
        ids = [str(s) for s in sorted(cp.source_id.unique())]
        parts = {k: [] for k in ("src", "flags", "qso", "vari")}
        for i in range(0, len(ids), 500):
            idl = ", ".join(ids[i:i + 500])
            for k, q in (("src", ADQL_SRC), ("flags", ADQL_FLAGS), ("qso", ADQL_QSO), ("vari", ADQL_VARI)):
                parts[k].append(rows_of(tap_sync(q.format(ids=idl))))
            print(f"step 3: {min(i + 500, len(ids))}/{len(ids)} counterparts", flush=True)
        cat = pd.concat(parts["src"])
        for k in ("flags", "qso", "vari"):
            cat = cat.merge(pd.concat(parts[k]), on="source_id", how="left")
        cat.to_csv(CAT, index=False)
        write_manifest("killtest_catalogue", service=TAP + "/sync",
                       query={"gaia_source": ADQL_SRC, "all_source_flags": ADQL_FLAGS, "qso_candidates": ADQL_QSO,
                              "vari_agn": ADQL_VARI, "ids": "counterparts within 1 arcsec (killtest_sample.counterparts), "
                                                            "500 per query"},
                       output_files=[CAT], n_rows=len(cat), notes=f"{len(ids)} counterparts")
    cat = pd.read_csv(CAT, dtype={"source_id": "int64"})
    cands = ks.candidates(cp, cat)
    cands.to_csv(CANDS, index=False)
    return cands


# ------------------------------------------------------------------ step 4
def _epoch_files(name, sid):
    if name in ks.SHOWCASE:
        tag = name.replace("+", "p")
        return RAW / f"pc3_{tag}_epoch_astrometry.csv", RAW / f"pc3_{tag}_epoch_photometry.csv"
    return EP_PARTS / f"{sid}_astrometry.csv", EP_PARTS / f"{sid}_photometry.csv"


def _examine(row):
    fa, fp = _epoch_files(row["name"], row["source_id"])
    tr = pc1_refit.load_epoch(fa)
    ph = pd.read_csv(fp, dtype={"transit_id": "int64"}).set_index("transit_id")
    return {"name": row["name"], "source_id": int(row["source_id"]), "phot_g_mean_mag": row["phot_g_mean_mag"],
            "showcase": bool(row["showcase"]), "download_rank": int(row["download_rank"]),
            "n_transits_astro_file": int(len(tr)), "n_transits_phot_file": int(len(ph)), **ks.epoch_cuts(tr, ph)}


def step_epoch(cands, max_sources=None):
    EP_PARTS.mkdir(parents=True, exist_ok=True)
    todo = cands[cands.candidate].sort_values("download_rank")
    done = pd.read_csv(EXAMINED) if EXAMINED.exists() else pd.DataFrame()
    seen = set(done.source_id) if len(done) else set()
    n_new = 0
    for i, (_, row) in enumerate(todo.iterrows()):
        if len(done) and ks.enough(done, row["phot_g_mean_mag"]):
            print(f"step 4: stopping rule met before rank {row['download_rank']} (G_cat {row['phot_g_mean_mag']:.2f})")
            return done, True
        if row["source_id"] in seen:
            continue
        if max_sources is not None and n_new >= max_sources:
            return done, False
        fa, fp = _epoch_files(row["name"], row["source_id"])
        t0 = time.time()
        for f, rtype in ((fa, "EPOCH_ASTROMETRY"), (fp, "EPOCH_PHOTOMETRY")):
            if not f.exists():
                body, _ = datalink_csv([int(row["source_id"])], rtype)
                tmp = f.with_suffix(".tmp")
                tmp.write_bytes(body)
                tmp.replace(f)
        ex = _examine(row)
        done = pd.concat([done, pd.DataFrame([ex])], ignore_index=True)
        done.to_csv(EXAMINED, index=False)
        seen.add(row["source_id"])
        n_new += 1
        npass = int((done.apply(ks.passes, axis=1) & ~done.showcase).sum())
        print(f"step 4: rank {row['download_rank']} {row['name']} G_cat {row['phot_g_mean_mag']:.2f}: "
              f"C3 {ex['n_transits_c3']}, ratio {ex['flux_ratio_q95_q5']:.2f}, median G {ex['median_g']:.2f} -> "
              f"{'PASS' if ks.passes(ex) else 'fail'}; {npass} passing ({time.time() - t0:.0f} s)", flush=True)
    return done, True


def combine(done):
    """Combined epoch files + manifests (downloaded sources only; showcase data stay in data/raw/pc3_*)."""
    ids = [int(s) for s, sc in zip(done.source_id, done.showcase) if not sc]
    for out, kind, rtype in ((EP_ASTRO, "astrometry", "EPOCH_ASTROMETRY"), (EP_PHOT, "photometry", "EPOCH_PHOTOMETRY")):
        texts = [(EP_PARTS / f"{s}_{kind}.csv").read_text(encoding="utf-8").splitlines() for s in ids]
        if any(t[0] != texts[0][0] for t in texts):
            sys.exit(f"{kind}: part headers differ")
        out.write_text("\n".join([texts[0][0]] + [ln for t in texts for ln in t[1:] if ln.strip()]) + "\n", encoding="utf-8")
        n = sum(len(t) - 1 for t in texts)
        write_manifest(f"killtest_epoch_{kind}", service=DATALINK,
                       query={"RETRIEVAL_TYPE": rtype, "RELEASE": "Gaia DR4", "DATA_STRUCTURE": "DATAMODEL_GAIA",
                              "FORMAT": "csv", "VALID_DATA": "false",
                              "ID": "source_ids in data/derived/killtest_examined.csv (showcase excluded), 1 per request"},
                       output_files=[out], n_rows=n, notes=f"{len(ids)} sources, download order and stopping rule of "
                                                           "src/killtest_sample.py")
        print(f"saved {out}: {n} transits, {len(ids)} sources")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--epoch", action="store_true", help="step 4: download epoch data (long)")
    ap.add_argument("--max-sources", type=int, default=None, help="stop step 4 after N new sources (testing)")
    a = ap.parse_args()
    RAW.mkdir(parents=True, exist_ok=True)
    DER.mkdir(parents=True, exist_ok=True)
    jets = step_jets()
    xm = step_xmatch(jets)
    cands = step_catalogue(xm)
    xo = step_xmatch_offset(jets)
    n_off = len(jets.iloc[::OFFSET_EVERY])
    print(f"chance matches: {xo[xo.sep_as <= ks.MATCH_AS].name.nunique()} of {n_off} offset positions have a DR4 "
          f"source within {ks.MATCH_AS} arcsec")
    c = cands
    print(f"VLBI sources with a DR4 counterpart within 1 arcsec: {len(c)}; unique VLBI match: "
          f"{int(c.cut_x5_unique_vlbi.sum())}; no neighbour within 2 arcsec: "
          f"{int((c.cut_x5_unique_vlbi & c.cut_x1_neighbour).sum())}; + multipeak <= {ks.MULTI_PEAK_MAX}: "
          f"{int((c.cut_x5_unique_vlbi & c.cut_x1_neighbour & c.cut_x2_multipeak).sum())}; + epoch products: "
          f"{int((c.cut_x5_unique_vlbi & c.cut_x1_neighbour & c.cut_x2_multipeak & c.cut_c2_epoch_products).sum())}; "
          f"+ G_cat >= {ks.G_CAT_MIN_DOWNLOAD} (candidates): {int(c.candidate.sum())}")
    if not a.epoch:
        return
    done, finished = step_epoch(cands, a.max_sources)
    if finished:
        combine(done)


if __name__ == "__main__":
    main()
