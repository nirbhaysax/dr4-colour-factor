"""fetch_synth_inputs.py: inputs of the synthetic nu_eff test (src/c1_synth_nu.py; plan approved 2026-12-17).

Revised 2026-12-17 after the first run: the ESA FTP host answered 503 and STScI closed connections without a reply,
so the models come from the Spanish Virtual Observatory (same Castelli & Kurucz 2003 ATLAS9 grid) and the primary
passbands are the (E)DR3 ones on www.cosmos.esa.int (the nu_eff used in DR4 astrometry was computed from DR3 BP/RP
spectra). The DR4 passbands are tried as an optional check (non-fatal; 503 -> wait 2, 4, 6 min).
Downloads (each skipped if present), standard library only, one request at a time per host:
  1. Gaia (E)DR3 passbands + zero points (ESA): data/raw/synth/GaiaEDR3_passbands_zeropoints.zip
  2. [optional] Gaia DR4 passbands (ESA FTP): data/raw/synth/gaia-dr4-passbands.zip
  3. Castelli & Kurucz 2003 models from SVO (SSAP, model Kurucz2003all): Teff 5750-8000 K (250 K), log g 1.5-3.5
     (0.5), [M/H] -2.0, -1.5, -1.0, -0.5, alpha 0 and +0.4: data/raw/synth/kurucz/t<T>_g<g>_m<M>_a<a>.xml (VOTable),
     plus the SSAP query reply data/raw/synth/kurucz/ssap_query.xml
Writes manifests/synth_inputs.json. Run from the repo root:  python src/fetch_synth_inputs.py
"""
import html
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from manifest import write_manifest  # noqa: E402

OUT = Path("data/raw/synth")
EDR3 = ("https://www.cosmos.esa.int/documents/29201/4226701/GaiaEDR3_passbands_zeropoints.zip/"
        "b03ab6ac-8b02-9850-7586-7dd7cdbc84c9?t=1603980987171")
DR4 = "http://anonftp.cosmos.esa.int/pub/GAIA_PUBLIC_DATA/Gaia_DR4/gaia-dr4-passbands.zip"
SSAP = "https://svo2.cab.inta-csic.es/theory/newov2/ssap.php"
GRID = {"teff_min": 5750, "teff_max": 8000, "logg_min": 1.5, "logg_max": 3.5, "meta_min": -2.0, "meta_max": -0.5}
UA = {"User-Agent": "dr4-project2 research script (Nirbhay Saxena; github nirbhaysax)"}


def get(url, dest, tries=3, fatal=True):
    if dest.exists():
        return True
    dest.parent.mkdir(parents=True, exist_ok=True)
    err = None
    for k in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=120) as r:
                body = r.read()
            tmp = dest.with_suffix(dest.suffix + ".tmp")
            tmp.write_bytes(body)
            tmp.replace(dest)
            return True
        except urllib.error.HTTPError as e:
            err = f"HTTP {e.code}"
            if e.code == 404:
                break
            if e.code == 403:
                sys.exit(f"HTTP 403 from {url}: stopping (AGENTS.md: ask Nirbhay)")
            time.sleep(120 * (k + 1) if e.code in (429, 503) else 10)
        except (urllib.error.URLError, TimeoutError, ConnectionError) as e:
            err = repr(e)[:120]
            time.sleep(10 * (k + 1))
    if fatal:
        raise RuntimeError(f"failed: {url} ({err})")
    print(f"optional download skipped: {url} ({err})", flush=True)
    return False


def main():
    files, urls = [], []
    p = OUT / "GaiaEDR3_passbands_zeropoints.zip"
    get(EDR3, p)
    files.append(p); urls.append(EDR3)
    p4 = OUT / "gaia-dr4-passbands.zip"
    if get(DR4, p4, fatal=False):
        files.append(p4); urls.append(DR4)
    q = OUT / "kurucz" / "ssap_query.xml"
    qurl = SSAP + "?" + urllib.parse.urlencode({"model": "Kurucz2003all", "REQUEST": "queryData", **GRID})
    get(qurl, q)
    files.append(q); urls.append(qurl)
    x = q.read_text(encoding="utf-8", errors="replace")
    n = 0
    for row in re.findall(r"<TR>(.*?)</TR>", x, re.S):
        tds = re.findall(r"<TD>(.*?)</TD>", row, re.S)
        teff, logg, meta, alpha = float(tds[0]), float(tds[1]), float(tds[2]), float(tds[5])
        if teff % 250 or logg % 0.5 or alpha not in (0.0, 0.4):
            continue
        ref = html.unescape(re.findall(r"<!\[CDATA\[(.*?)\]\]>", row)[0])
        f = OUT / "kurucz" / f"t{int(teff)}_g{logg:.1f}_m{meta:+.1f}_a{alpha:.1f}.xml"
        if get(ref, f):
            files.append(f); urls.append(ref); n += 1
        time.sleep(0.3)
    write_manifest("synth_inputs", service="ESA cosmos (passbands); SVO Theoretical Spectra SSAP (Kurucz2003all)",
                   query={"urls": urls}, output_files=files, n_rows=len(files),
                   notes=f"Gaia (E)DR3 passbands (+DR4 if reachable); {n} Castelli & Kurucz 2003 spectra from SVO")
    print(f"{len(files)} files ({n} spectra)")


if __name__ == "__main__":
    main()
