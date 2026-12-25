"""c1_counts_summary.py: candidate counts per full-sample bin -> results/c1_counts.json (review 003 finding 4(iii)).

Inputs: data/raw/c1_counts_rrl.csv and c1_counts_cep.csv from src/fetch_c1_counts.py (catalogue counts BEFORE the
isolation / NSS cuts and before excluding the 150 pilot stars). For each draft bin (notes/c1-full-sample-draft.md) it
reports the RR Lyrae count, the pass fraction needed to reach 250 stars, and Cepheid counts by type.
The pilot's measured pass fractions (LOG.md 2026-12-16: 0.83 / 0.63 / 0.56 for G 13.5-15.5 / 15.5-16.5 / 16.5-18.5)
are for comparison only; they are not applied here. Standard library only.
Run from the repo root:  python src/c1_counts_summary.py
"""
import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
BINS = ((10.0, 12.0), (12.0, 13.0), (13.0, 14.5), (14.5, 16.0), (16.0, 17.0), (17.0, 18.0), (18.0, 19.0))
N_TARGET = 250


def label(lo, hi):
    return f"{lo:g}-{hi:g}"


def summarise(rrl_rows, cep_rows):
    s = {"c1_counts_n_target": N_TARGET}
    for lo, hi in BINS:
        k = label(lo, hi)
        n = sum(int(r["n"]) for r in rrl_rows if lo <= float(r["g_bin"]) < hi)
        s[f"c1_counts_rrl_{k}"] = n
        s[f"c1_counts_rrl_{k}_pass_needed"] = (N_TARGET / n) if n else None
        for t in ("DCEP", "T2CEP", "ACEP"):
            s[f"c1_counts_cep_{t}_{k}"] = sum(int(r["n"]) for r in cep_rows
                                              if r["cep_type"] == t and lo <= float(r["g_bin"]) < hi)
    return s


def main():
    raw = ROOT / "data/raw"
    rrl = list(csv.DictReader(open(raw / "c1_counts_rrl.csv")))
    cep = list(csv.DictReader(open(raw / "c1_counts_cep.csv")))
    s = summarise(rrl, cep)
    (ROOT / "results/c1_counts.json").write_text(json.dumps(s, indent=1) + "\n")
    return s


if __name__ == "__main__":
    for k, v in main().items():
        print(k, v)
