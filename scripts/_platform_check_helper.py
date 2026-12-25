"""_platform_check_helper.py (run by scripts/compare_platforms.cmd on Windows, and by Claude on the Linux VM):
fits 6 pilot and 6 bright full-sample stars with the primary per-star fits (c1_fov_tests, gated observations dropped)
and runs 2 injection draws per scenario on 4 of them, writing the per-star tables to
scratch/platform_check/<tag>/. Comparing the two machines' tables shows whether library versions change the numbers.
Changes nothing outside scratch/ (gitignored). Usage: python -I scripts/_platform_check_helper.py <tag>"""
import platform
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import c1_fov_tests  # noqa: E402
import c1_injection_fov  # noqa: E402
import c1_pilot  # noqa: E402


def main(tag):
    out = ROOT / "scratch" / "platform_check" / tag
    out.mkdir(parents=True, exist_ok=True)
    pilot = pd.read_csv(ROOT / "data/raw/c1_rrl_pilot_sample.csv", dtype={"source_id": "int64"}).head(6)
    full = pd.read_csv(ROOT / "data/raw/c1_rrl_full_sample.csv", dtype={"source_id": "int64"})
    bright = full[(full.band == "12-13") & full.source_id.map(c1_pilot.has_star)].head(6)
    sample = pd.concat([pilot, bright], ignore_index=True)
    sample.to_csv(out / "sample.csv", index=False)
    rel = str((out / "sample.csv").relative_to(ROOT))
    ft, _ = c1_fov_tests.main(sample_csv=rel, exclude_gated=True, stars=len(sample))
    ft.to_csv(out / "fov_tests.csv", index=False)
    inj, _ = c1_injection_fov.main(n_draws=2, stars=4, n_proc=2, sample_csv=rel, exclude_gated=True)
    inj.to_csv(out / "injection.csv", index=False)
    (out / "versions.txt").write_text(f"python {sys.version.split()[0]} {platform.platform()}\nnumpy {np.__version__}\n"
                                      f"pandas {pd.__version__}\n", encoding="utf-8")
    print(f"platform check written to {out}: {len(ft)} star fits, {len(inj)} injection rows")


if __name__ == "__main__":
    main(sys.argv[1])
