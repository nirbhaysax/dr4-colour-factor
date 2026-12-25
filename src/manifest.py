"""manifest.py: record exactly how each dataset was fetched.

Copied into each project's src/ by new_project.py. Standard library only.

    from manifest import write_manifest
    write_manifest("dr4_nss_sample", service=URL, query=ADQL,
                   output_files=["data/raw/dr4_nss_sample.csv"], n_rows=1234)

Writes manifests/<name>.json with the query text, service, UTC time, row count,
file sizes, sha256 checksums and the git commit of the code that ran it.
"""
import datetime as _dt
import hashlib
import json
import platform
import subprocess
from pathlib import Path


def _sha256(path, chunk=1 << 20):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(chunk), b""):
            h.update(block)
    return h.hexdigest()


def _git_commit():
    try:
        out = subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True,
                             text=True, timeout=10, stdin=subprocess.DEVNULL)
        dirty = subprocess.run(["git", "status", "--porcelain"], capture_output=True,
                               text=True, timeout=10, stdin=subprocess.DEVNULL)
        if out.returncode == 0:
            return out.stdout.strip() + ("+uncommitted" if dirty.stdout.strip() else "")
    except (OSError, subprocess.SubprocessError):
        pass
    return None


def write_manifest(name, service, query, output_files, n_rows=None, notes="",
                   manifest_dir="manifests"):
    files = []
    for p in output_files:
        p = Path(p)
        files.append({"path": p.as_posix(), "bytes": p.stat().st_size,
                      "sha256": _sha256(p)})
    record = {
        "name": name,
        "fetched_utc": _dt.datetime.now(_dt.timezone.utc).isoformat(timespec="seconds"),
        "service": service,
        "query": query.strip() if isinstance(query, str) else query,
        "n_rows": n_rows,
        "files": files,
        "code_commit": _git_commit(),
        "python": platform.python_version(),
        "notes": notes,
    }
    out = Path(manifest_dir) / f"{name}.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(record, indent=2), encoding="utf-8")
    return out
