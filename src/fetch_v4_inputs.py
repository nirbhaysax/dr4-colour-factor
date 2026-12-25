"""fetch_v4_inputs.py: inputs of QUESTION.md "Version 4, revised after review 007 round 1" (V4-1, V4-3).
Run ONLY after Version 4 is FROZEN. Standard library only; one request stream per host; each file skipped if present.
  1. Castelli & Kurucz 2003 models from SVO (as src/fetch_synth_inputs.py), extended grid Teff 4500-9000 K (250 K),
     log g 1.5-3.5, [M/H] -2.0..-0.5, alpha +0.4 only: data/raw/synth/kurucz/ (files already there are kept).
  2. SFD98 dust maps (north and south galactic polar ZEA projections, 4096 px) from the sfddata repository on GitHub:
     data/raw/sfd/SFD_dust_4096_{ngp,sgp}.fits. If that fails: the IRSA DUST service per primary star
     (data/raw/sfd/irsa_dust_per_star.csv: SFD E(B-V) at each position).
  3. gaiadr4.ap_rvs_epoch rows of the 1,447 primary stars (all columns), TAP async in batches of 300:
     data/raw/v4_ap_rvs_epoch.csv
Manifests: manifests/v4_kurucz_ext.json, v4_sfd.json, v4_ap_rvs_epoch.json.
Run from the repo root:  python -I src/fetch_v4_inputs.py   (scripts/run_v4_fetch.cmd)
"""
import csv
import html
import io
import re
import sys
import time
import urllib.parse
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fetch_synth_inputs as fs  # noqa: E402
import gaia_tap  # noqa: E402
from manifest import write_manifest  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
SAMPLE = ROOT / "data/derived/c1_full_analysis_sample.csv"
GRID = {"teff_min": 4500, "teff_max": 9000, "logg_min": 1.5, "logg_max": 3.5, "meta_min": -2.0, "meta_max": -0.5}
SFD = {k: f"https://raw.githubusercontent.com/kbarbary/sfddata/master/SFD_dust_4096_{k}.fits" for k in ("ngp", "sgp")}
IRSA = "https://irsa.ipac.caltech.edu/cgi-bin/DUST/nph-dust"


def sample_rows():
    with open(SAMPLE, newline="") as fh:
        return list(csv.DictReader(fh))


def kurucz():
    out = ROOT / "data/raw/synth/kurucz"
    q = out / "ssap_query_v4.xml"
    qurl = fs.SSAP + "?" + urllib.parse.urlencode({"model": "Kurucz2003all", "REQUEST": "queryData", **GRID})
    fs.get(qurl, q)
    files, urls, n = [q], [qurl], 0
    for row in re.findall(r"<TR>(.*?)</TR>", q.read_text(encoding="utf-8", errors="replace"), re.S):
        tds = re.findall(r"<TD>(.*?)</TD>", row, re.S)
        teff, logg, meta, alpha = float(tds[0]), float(tds[1]), float(tds[2]), float(tds[5])
        if teff % 250 or logg % 0.5 or alpha != 0.4:
            continue
        ref = html.unescape(re.findall(r"<!\[CDATA\[(.*?)\]\]>", row)[0])
        f = out / f"t{int(teff)}_g{logg:.1f}_m{meta:+.1f}_a{alpha:.1f}.xml"
        new = not f.exists()
        if fs.get(ref, f):
            files.append(f); urls.append(ref); n += 1
            if new:
                time.sleep(0.3)
    write_manifest("v4_kurucz_ext", service="SVO Theoretical Spectra SSAP (Kurucz2003all)", query={"grid": GRID},
                   output_files=files, n_rows=n, notes="Version 4 grid, alpha +0.4 (files already present kept)")
    print(f"kurucz: {n} spectra in the 4500-9000 K grid", flush=True)


def sfd():
    out = ROOT / "data/raw/sfd"
    files, ok = [], True
    for k, u in SFD.items():
        f = out / f"SFD_dust_4096_{k}.fits"
        try:
            fs.get(u, f)
            if f.read_bytes()[:6] != b"SIMPLE":
                f.rename(f.with_suffix(".notfits"))
                raise RuntimeError("not a FITS file")
            files.append(f)
        except Exception as e:  # noqa: BLE001
            print(f"sfd map {k}: {e}; falling back to IRSA per star", flush=True)
            ok = False
    if ok:
        write_manifest("v4_sfd", service="GitHub kbarbary/sfddata (SFD98 maps)", query={"urls": list(SFD.values())},
                       output_files=files, n_rows=2, notes="SFD98 E(B-V) maps, 4096 px ZEA, north and south")
        print("sfd: maps fetched", flush=True)
        return
    f = out / "irsa_dust_per_star.csv"
    done = set()
    if f.exists():
        done = {r["source_id"] for r in csv.DictReader(open(f, newline=""))}
    rows = sample_rows()
    with open(f, "a", newline="") as fh:
        w = csv.writer(fh)
        if not done:
            w.writerow(["source_id", "ra", "dec", "ebv_sfd"])
        for r in rows:
            if r["source_id"] in done:
                continue
            q = IRSA + "?" + urllib.parse.urlencode({"locstr": f"{r['ra']} {r['dec']} equ j2000", "regSize": "2.0"})
            x = gaia_tap.http(q, timeout=60)[0].decode("utf-8", "replace")
            m = re.search(r"<refPixelValueSFD>\s*([0-9.eE+-]+)", x)
            w.writerow([r["source_id"], r["ra"], r["dec"], m.group(1) if m else ""])
            fh.flush()
            time.sleep(0.5)
    write_manifest("v4_sfd", service="IRSA DUST (SFD98 refPixelValueSFD)", query={"url": IRSA},
                   output_files=[f], n_rows=len(rows), notes="fallback: SFD98 E(B-V) per primary star")
    print("sfd: IRSA values per star written", flush=True)


def rvs():
    ids = [r["source_id"] for r in sample_rows()]
    out = ROOT / "data/raw/v4_ap_rvs_epoch.csv"
    if out.exists():
        print("rvs: exists, skipped"); return
    parts = []
    for i in range(0, len(ids), 300):
        adql = f"SELECT * FROM gaiadr4.ap_rvs_epoch WHERE source_id IN ({','.join(ids[i:i + 300])})"
        b = gaia_tap.tap_async(adql).decode("utf-8")
        parts.append(b if not parts else b.split("\n", 1)[1])
        print(f"rvs: batch {i // 300 + 1}: {b.count(chr(10)) - 1} rows", flush=True)
    tmp = out.with_suffix(".tmp")
    tmp.write_text("".join(p if p.endswith("\n") else p + "\n" for p in parts), encoding="utf-8")
    tmp.replace(out)
    n = sum(1 for _ in csv.DictReader(io.StringIO(out.read_text(encoding="utf-8"))))
    write_manifest("v4_ap_rvs_epoch", service="Gaia ESA archive TAP (gaiadr4.ap_rvs_epoch)",
                   query={"adql": "SELECT * FROM gaiadr4.ap_rvs_epoch WHERE source_id IN (<primary sample>)"},
                   output_files=[out], n_rows=n, notes="V4-1 input; time stamps NOT used (OBMT issue)")
    print(f"rvs: {n} rows", flush=True)


if __name__ == "__main__":
    kurucz()
    sfd()
    rvs()
    print("fetch_v4_inputs: done", flush=True)
