"""review_extract.py: copy a subset of keys of results JSONs into one file for a review bundle (review 004 r3: the
full JSONs made the AI Studio bundle ~824k tokens, near Gemini's 1M limit). Values are copied, never retyped.

    python scripts/review_extract.py OUT.json results/a.json:PATTERN [results/b.json:PATTERN ...]

PATTERN is a regular expression matched (re.search) against each key. Standard library only.
"""
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def main(out, specs):
    res = {}
    for spec in specs:
        path, pat = spec.split(":", 1)
        js = json.loads((ROOT / path).read_text(encoding="utf-8"))
        sub = {k: v for k, v in js.items() if re.search(pat, k)}
        res[path] = sub
        print(f"{path}: {len(sub)} of {len(js)} keys")
    (ROOT / out).write_text(json.dumps(res, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:])
