"""fetch_g4_nss_agn.py: G4 check (QUESTION.md version 2): AGN inside the Gaia DR4 non-single-star (NSS) tables.

Frozen rule (QUESTION.md v2, "G4 check"): AGN set = gaia_crf4 in_crf4 = true, plus the 6,604 RFC x DR4 counterparts
(data/derived/killtest_candidates.csv). Count AGN-set sources in nss_acceleration_astro, nss_two_body_orbit and
nss_vim_fl; "clean" = |parallax / parallax_error| < 3 using the NSS solution's own parallax, and no other DR4 source
within 2 arcsec. Fewer than 10 clean AGN in total -> G4 stops.

Steps (each skipped if its output exists):
  1. server-side joins NSS table x gaia_crf4 (in_crf4 = 'true'), async TAP, one per table
  2. NSS table x the VLBI counterparts, source_id IN (...) 500 per query
  3. neighbours within 2 arcsec of every matched source (level-12 HEALPix source_id ranges, as fetch_killtest_sample)
Outputs: data/raw/g4_nss_crf4.csv, data/raw/g4_nss_vlbi.csv, data/raw/g4_neighbours.csv (+ manifests),
         data/derived/g4_nss_agn.csv (one row per AGN-set source x NSS table, with the clean flags), counts printed.
Run from the repo root:  python src/fetch_g4_nss_agn.py
"""
import io
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import killtest_sample as ks  # noqa: E402
from fetch_killtest_sample import HPX_SHIFT, _pixels  # noqa: E402
from gaia_tap import TAP, tap_async, tap_sync  # noqa: E402
from manifest import write_manifest  # noqa: E402

RAW, DER = Path("data/raw"), Path("data/derived")
TABLES = ("nss_acceleration_astro", "nss_two_body_orbit", "nss_vim_fl")
CRF, VLBI, NEIGH = RAW / "g4_nss_crf4.csv", RAW / "g4_nss_vlbi.csv", RAW / "g4_neighbours.csv"
OUT = DER / "g4_nss_agn.csv"
NEIGH_AS = 2.0
COLS = "n.source_id, n.solution_type, n.parallax, n.parallax_error, n.significance"
ADQL_CRF = """SELECT '{t}' AS nss_table, {cols}, c.source_category
FROM gaiadr4.{t} AS n JOIN gaiadr4.gaia_crf4 AS c ON c.source_id = n.source_id
WHERE c.in_crf4 = 'true'"""
ADQL_IDS = "SELECT '{t}' AS nss_table, {cols} FROM gaiadr4.{t} AS n WHERE n.source_id IN ({ids})"
ADQL_POS = "SELECT source_id, ra, dec, phot_g_mean_mag FROM gaiadr4.gaia_source WHERE source_id IN ({ids})"
ADQL_HPX = "SELECT source_id, ra, dec, phot_g_mean_mag FROM gaiadr4.gaia_source WHERE {ranges}"


def rows(body):
    return pd.read_csv(io.BytesIO(body), dtype={"source_id": "int64"})


def step_crf():
    if CRF.exists():
        return pd.read_csv(CRF, dtype={"source_id": "int64"})
    parts = []
    for t in TABLES:
        q = ADQL_CRF.format(t=t, cols=COLS)
        parts.append(rows(tap_async(q)))
        print(f"step 1: {t} x gaia_crf4: {len(parts[-1])} rows", flush=True)
    df = pd.concat(parts)
    df.to_csv(CRF, index=False)
    write_manifest("g4_nss_crf4", service=TAP + "/async", query=[ADQL_CRF.format(t=t, cols=COLS) for t in TABLES],
                   output_files=[CRF], n_rows=len(df), notes="G4 check step 1 (QUESTION.md v2)")
    return df


def step_vlbi():
    if VLBI.exists():
        return pd.read_csv(VLBI, dtype={"source_id": "int64"})
    c = pd.read_csv(DER / "killtest_candidates.csv", dtype={"source_id": "int64"})
    ids = [str(s) for s in sorted(c.source_id.unique())]
    parts = []
    for t in TABLES:
        for i in range(0, len(ids), 500):
            parts.append(rows(tap_sync(ADQL_IDS.format(t=t, cols=COLS, ids=", ".join(ids[i:i + 500])))))
        print(f"step 2: {t} x VLBI counterparts: {sum(len(p) for p in parts if len(p) and p.nss_table.iloc[0] == t)} rows",
              flush=True)
    df = pd.concat(parts)
    df.to_csv(VLBI, index=False)
    write_manifest("g4_nss_vlbi", service=TAP + "/sync",
                   query={"adql": ADQL_IDS.format(t="<table>", cols=COLS, ids="<500 ids>"), "tables": list(TABLES),
                          "ids": "source_id of data/derived/killtest_candidates.csv (6,599 distinct)"},
                   output_files=[VLBI], n_rows=len(df), notes="G4 check step 2 (QUESTION.md v2)")
    return df


def step_neighbours(ids):
    if NEIGH.exists():
        return pd.read_csv(NEIGH, dtype={"source_id": "int64"})
    ids = sorted(set(int(s) for s in ids))
    pos = pd.concat([rows(tap_sync(ADQL_POS.format(ids=", ".join(map(str, ids[i:i + 500])))))
                     for i in range(0, len(ids), 500)])
    out = []
    for i in range(0, len(pos), 150):
        ch = pos.iloc[i:i + 150]
        pix = sorted(set(p for ra, dec in zip(ch.ra, ch.dec) for p in _pixels(ra, dec)))
        ranges = " OR ".join(f"source_id BETWEEN {p * HPX_SHIFT} AND {(p + 1) * HPX_SHIFT - 1}" for p in pix)
        g = rows(tap_sync(ADQL_HPX.format(ranges=ranges)))
        for sid, ra, dec in zip(ch.source_id, ch.ra, ch.dec):
            s = ks.sep_arcsec(ra, dec, g.ra.to_numpy(), g.dec.to_numpy())
            m = (s <= NEIGH_AS) & (g.source_id.to_numpy() != sid)
            out.append({"source_id": sid, "ra": ra, "dec": dec, "n_neighbours_2as": int(m.sum()),
                        "nearest_as": float(s[g.source_id.to_numpy() != sid].min()) if (g.source_id != sid).any() else np.nan})
        print(f"step 3: neighbours {min(i + 150, len(pos))}/{len(pos)}", flush=True)
    df = pd.DataFrame(out)
    df.to_csv(NEIGH, index=False)
    write_manifest("g4_neighbours", service=TAP + "/sync",
                   query={"positions": ADQL_POS.format(ids="<matched ids, 500 per query>"),
                          "neighbours": ADQL_HPX.format(ranges="<level-12 HEALPix source_id ranges, 150 sources per query>")},
                   output_files=[NEIGH], n_rows=len(df), notes=f"other DR4 sources within {NEIGH_AS} arcsec")
    return df


def main():
    RAW.mkdir(parents=True, exist_ok=True)
    DER.mkdir(parents=True, exist_ok=True)
    crf = step_crf().assign(in_agn_crf4=True)
    vlbi = step_vlbi().assign(in_agn_vlbi=True)
    key = ["nss_table", "source_id", "solution_type"]
    both = pd.concat([crf, vlbi], ignore_index=True)
    both[["in_agn_crf4", "in_agn_vlbi"]] = both[["in_agn_crf4", "in_agn_vlbi"]].fillna(False).astype(bool)
    m = both.groupby(key, as_index=False, dropna=False).agg(
        parallax=("parallax", "first"), parallax_error=("parallax_error", "first"),
        significance=("significance", "first"), source_category=("source_category", "first"),
        in_agn_crf4=("in_agn_crf4", "any"), in_agn_vlbi=("in_agn_vlbi", "any"))
    nb = step_neighbours(m.source_id)
    m = m.merge(nb, on="source_id", how="left")
    plx_sig = np.abs(m.parallax / m.parallax_error)
    m["clean_parallax"] = plx_sig < 3          # NaN parallax (acceleration/orbit solutions always have one) -> False
    m["clean_isolated"] = m.n_neighbours_2as == 0
    m["clean"] = m.clean_parallax & m.clean_isolated
    m.to_csv(OUT, index=False)
    print("\nper table: all / clean (distinct sources)")
    for t, g in m.groupby("nss_table"):
        print(f"  {t}: {g.source_id.nunique()} / {g[g.clean].source_id.nunique()}  "
              f"(VLBI: {g[g.in_agn_vlbi].source_id.nunique()} / {g[g.in_agn_vlbi & g.clean].source_id.nunique()})")
    n_clean = m[m.clean].source_id.nunique()
    print(f"clean AGN in any NSS table: {n_clean} (rule: < 10 -> G4 stops)")


if __name__ == "__main__":
    main()
