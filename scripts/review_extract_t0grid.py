"""review_extract_t0grid.py: copy of a c1_fov_tests JSON without the per-trial break-time keys c1_ft_ft<t0>_* (the 22-point
T0_GRID scan of src/c1_fov_tests.py; exploratory, withdrawn in review 004, used by no frozen test, c1_fov, c1_tests or
c1_results). The scan's summary keys c1_ft_t0scan_* stay. Made only to fit a review bundle under AI Studio's 1M-token
limit; the full file stays in results/.
    python scripts/review_extract_t0grid.py results/c1_fov_tests_full.json reviews/006-c1-full/c1_fov_tests_full_no_t0grid.json
"""
import json
import re
import sys

src, dst = sys.argv[1], sys.argv[2]
d = json.load(open(src))
keep = {k: v for k, v in d.items() if not re.match(r"c1_ft_ft\d{4}\.\d_", k)}
json.dump(keep, open(dst, "w"), indent=0)
print(f"{src}: {len(d)} keys -> {dst}: {len(keep)} keys ({len(d) - len(keep)} trial break-time keys left out)")
