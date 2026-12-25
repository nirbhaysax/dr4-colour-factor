"""rfc.py: read the Radio Fundamental Catalog text file (fixed-width, byte ranges from its header).

    from rfc import read_rfc
    df = read_rfc("data/raw/rfc_2026d_cat.txt")   # name, comnam, ra_deg, dec_deg, era_mas, edec_mas, corr, ...
"""
import pandas as pd

# 1-based inclusive byte ranges from the file's "Byte-by-byte Description"
COLSPECS = {"name": (5, 14), "comnam": (17, 24), "rah": (27, 28), "ram": (30, 31), "ras": (33, 41),
            "design": (43, 43), "ded": (44, 45), "dem": (47, 48), "des": (50, 57),
            "era_mas": (60, 65), "edec_mas": (67, 72), "corr": (76, 81), "nobs": (83, 89),
            "fx_short_jy": (149, 154), "fx_unres_jy": (163, 168), "mean_epoch": (215, 222)}


def read_rfc(path):
    lines = [ln.rstrip("\n") for ln in open(path, encoding="utf-8", errors="replace")
             if ln.startswith(("RFC ", "N   ", "C   ", "U   ")) or (ln[:1] != "#" and len(ln) > 100)]
    rows = []
    for ln in lines:
        r = {k: ln[a - 1:b].strip() for k, (a, b) in COLSPECS.items()}
        rows.append(r)
    df = pd.DataFrame(rows)
    num = [c for c in df if c not in ("name", "comnam", "design")]
    df[num] = df[num].apply(pd.to_numeric, errors="coerce")
    sign = df["design"].map({"-": -1.0}).fillna(1.0)
    df["ra_deg"] = 15.0 * (df.rah + df.ram / 60 + df.ras / 3600)
    df["dec_deg"] = sign * (df.ded + df.dem / 60 + df.des / 3600)
    return df[["name", "comnam", "ra_deg", "dec_deg", "era_mas", "edec_mas", "corr", "nobs",
               "fx_short_jy", "fx_unres_jy", "mean_epoch"]]


def read_jetdir(path):
    """Plavin, Kovalev & Pushkarev 2022 jet directions (VizieR J/ApJS/260/4/table2, ASU TSV).
    Returns name (J2000 RFC name), pa_deg (-180..180, east of north), e_pa_deg, corr flag, freq."""
    lines = [ln.rstrip("\n") for ln in open(path, encoding="utf-8") if ln.strip() and not ln.startswith("#")]
    header = lines[0].split("\t")
    rows = [ln.split("\t") for ln in lines[3:]]          # skip the units and dashes lines
    df = pd.DataFrame(rows, columns=header)
    df = df.apply(lambda c: c.str.strip())
    out = pd.DataFrame({"name": df["Name"], "freq": df["Freq"],
                        "pa_deg": pd.to_numeric(df["PA"]), "e_pa_deg": pd.to_numeric(df["e_PA"]),
                        "corr_flag": df["Corr"]})
    return out
