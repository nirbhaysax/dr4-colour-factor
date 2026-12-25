"""make_overleaf_zip.py: packs the paper for Overleaf (New project > Upload project). Standard library only. Two files:
  paper/rrlyrae-note-overleaf.zip   the short RNAAS version, all of paper/overleaf/
  paper/rrlyrae-full-overleaf.zip   the full version: paper/full/ (main.tex, figures 2 - 4) with numbers.tex, figure1.pdf and the class from paper/overleaf/; refs.bib = refs.bib + refs_extra.bib
Stops if numbers.tex is not up to date with the results. The AASTeX class and reference style (aastex701.cls, aasjournalv7.bst; AAS, LaTeX Project Public License, unchanged from CTAN, 23 Dec 2026) are inside, so that it
compiles whatever Overleaf has installed. Usage: python scripts/make_overleaf_zip.py"""
import subprocess
import sys
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SRC, OUT = ROOT / "paper/overleaf", ROOT / "paper/rrlyrae-note-overleaf.zip"
FULL = ROOT / "paper/rrlyrae-full-overleaf.zip"
FILES = ["main.tex", "numbers.tex", "refs.bib", "figure1.pdf", "figure1_data.csv", "aastex701.cls", "aasjournalv7.bst"]

if __name__ == "__main__":
    if subprocess.run([sys.executable, str(ROOT / "src/paper_numbers.py"), "--check"]).returncode:
        sys.exit("STOP: run src/paper_numbers.py first")
    with zipfile.ZipFile(OUT, "w", zipfile.ZIP_DEFLATED) as z:
        for f in FILES:
            z.write(SRC / f, f)
    with zipfile.ZipFile(FULL, "w", zipfile.ZIP_DEFLATED) as z:
        for f in sorted(p for p in (ROOT / "paper/full").iterdir() if p.name == "main.tex" or p.name.startswith("figure")):
            z.write(f, f.name)
        for f in FILES[1:]:
            if f != "refs.bib":
                z.write(SRC / f, f)
        z.writestr("refs.bib", (SRC / "refs.bib").read_text(encoding="utf-8").rstrip() + "\n" + (ROOT / "paper/full/refs_extra.bib").read_text(encoding="utf-8"))
    print(FULL.relative_to(ROOT), FULL.stat().st_size, "bytes")
    print(OUT.relative_to(ROOT), OUT.stat().st_size, "bytes;", (SRC / "main.tex").read_text(encoding="utf-8").split("\n")[1][:70])
