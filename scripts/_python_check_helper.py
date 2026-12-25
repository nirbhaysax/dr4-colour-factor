"""_python_check_helper.py (run by scripts/check_windows_python.cmd): can this Python run the C1 analysis offline (scripts/run_c1_full.cmd)? Prints the Python
version, processor count, multiprocessing start methods, package versions, and whether the analysis code imports.
Changes nothing. Run from the repo root (scripts/check_windows_python.cmd does)."""
import multiprocessing as mp
import os
import platform
import sys
from pathlib import Path

ok = True
print("python", sys.version.split()[0], platform.platform())
print("cpus", os.cpu_count(), "| start methods", mp.get_all_start_methods())
for m in ("numpy", "pandas", "scipy", "matplotlib"):
    try:
        print(m, __import__(m).__version__)
    except Exception as e:                  # report, never stop: this is a check
        ok = False
        print(m, "MISSING", e)
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
try:
    import c1_impact, c1_results, run_c1_full  # noqa: F401,E401
    print("analysis code imports OK")
except Exception as e:
    ok = False
    print("analysis code import FAILED:", type(e).__name__, e)
print("RESULT", "OK" if ok else "PROBLEM")
