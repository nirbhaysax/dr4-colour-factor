"""fetch_v5_epochs.py: epoch astrometry and photometry of the Version 5 Cepheids (sample rule in src/v5_common.py). Refuses to run
before QUESTION.md carries the FROZEN VERSION 5 line. Uses the downloader of fetch_c1_rrl_full.py (batches of 10, one request stream,
back-off, stop on 403, resumes; the first batch after a restart is checked against a file already on disk).
Exit codes as there. Run: scripts/run_v5_download.cmd (or python src/fetch_v5_epochs.py)."""
import datetime as dt
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fetch_c1_rrl_full as F  # noqa: E402
import v5_common as v5  # noqa: E402
from manifest import write_manifest  # noqa: E402

v5.require_frozen()
s = v5.sample()
Path(v5.SAMPLE).parent.mkdir(parents=True, exist_ok=True)
s.to_csv(v5.SAMPLE, index=False)
F.LOGS.mkdir(exist_ok=True)
F.PARTS, F.PROGRESS = Path(v5.PARTS), F.LOGS / "v5_progress.json"
F._title = lambda text, _t=F._title: _t(text.replace("C1 download", "Version 5 download"))


def manifest(name, **k):
    k["notes"] = "Version 5: DCEP in the LMC / SMC, cell " + name.split("epoch_")[1].replace("_v5", "")
    k["query"]["ID"] = f"source_ids of this cell in {v5.SAMPLE}, up to 10 per request (split by source_id)"
    write_manifest(name.replace("c1_full", "v5").removesuffix("_v5"), **k)


F.write_manifest = manifest
sys.stdout = F.Tee(sys.stdout, F.LOGS / "v5_download.log")
sys.stderr = F.Tee(sys.stderr, F.LOGS / "v5_download.log")
print(f"=== Version 5 download started {dt.datetime.now():%Y-%m-%d %H:%M}: {len(s)} Cepheids ===", flush=True)
F.download(s, "_v5", batch=10)
print(f"=== Version 5 download complete {dt.datetime.now():%Y-%m-%d %H:%M} ===", flush=True)
