"""make_compact_review.py: short text packet of review 009 that fits in a chat box (no attachment possible). Exact copies of the plan and the
new code; the shared library files are left out and named. Output: reviews/009-c1-v5/compact.md and its SHA-256."""
import hashlib
import json
from pathlib import Path

R = Path(__file__).resolve().parent.parent
rd = lambda p: (R / p).read_text(encoding="utf-8").replace("\r\n", "\n")


def func(path, name):
    t = rd(path)
    a = t.index(f"def {name}(")
    b = t.find("\n\n\n", a)
    return t[a:b if b > 0 else None].strip()


req = rd("reviews/009-c1-v5/request.md")
q = rd("QUESTION.md")
code = rd("src/c1_v5.py")
siz, sta = (json.loads(rd(f"results/{n}.json")) for n in ("c1_v5_sizing", "c1_v5_standin"))
sz = {k[6:]: round(v, 3) for k, v in siz.items() if "err_" in k or "expect" in k or "power" in k or "slope" in k or ("n_pass" in k and "MW" not in k)}
st = {k[6:]: round(v, 3) for k, v in sta.items() if "control" in k or "holdout" in k or k[6:] in (
    "map1", "map2", "map1_err", "map2_err", "shuf1", "shuf2", "shuf1_err", "shuf2_err", "mapF1", "mapF2")}
T = "\n\n".join([
    rd("reviews/_templates/reviewer_brief.md").strip(),
    "This is a compact packet (you cannot open files). Left out, name them if you need them: c1_fit.py, c1_colour.py, c1_injection.py, the rest of "
    "c1_fov_tests.py, c1_postfreeze.py, c1_pf15.py, the download scripts.",
    "# REQUEST\n" + req[req.index("## Claim"):req.index("## Files to read")].strip() + "\n\n" + req[req.index("## What to attack"):].strip(),
    "# PLAN\n" + q[q.index("## Version 5 (2026-12-22, DRAFT"):].strip(),
    "# NUMBERS\nsizing: " + json.dumps(sz) + "\ncode test on 96 RR Lyrae: " + json.dumps(st),
    "# CODE src/v5_common.py, sample()\n" + func("src/v5_common.py", "sample"),
    "# CODE src/c1_fov_tests.py, gsplit_columns()\n" + func("src/c1_fov_tests.py", "gsplit_columns"),
    "# CODE src/c1_synth_star.py, stack_deatt()\n" + func("src/c1_synth_star.py", "stack_deatt"),
    "# CODE src/c1_v5.py\n" + code[code.index("ROOT = v5.ROOT"):code.index("def standin(")].strip()])
T = "\n".join(x.rstrip() for x in T.splitlines())
assert T.isascii()
(R / "reviews/009-c1-v5/compact.md").write_bytes(T.encode())
print(len(T), hashlib.sha256(T.encode()).hexdigest())
