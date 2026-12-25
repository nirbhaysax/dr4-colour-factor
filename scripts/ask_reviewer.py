"""ask_reviewer.py: send a review packet to Gemini (Antigravity CLI) or Claude (Claude Code).

Run from anywhere inside the project repo:

    python scripts/ask_reviewer.py reviews/003-controls --to gemini
    python scripts/ask_reviewer.py reviews/003-controls --to claude
    python scripts/ask_reviewer.py reviews/003-controls --dry-run   # just build prompt.md

What it does:
  1. Builds reviews/NNN-x/prompt.md = reviewer brief + request.md
     (with --inline, also the contents of every file listed under "## Files to read").
  2. Calls `agy -p` or `claude -p` in the repo root, read-only (never skips permissions),
     with stdin closed and a timeout.
  3. Saves the reply to gemini.md / claude-fresh.md (never overwrites: -r2, -r3, ...)
     and reports the VERDICT line.

Exit codes: 0 ok · 2 setup problem · 3 empty reply (use mailbox mode) · 4 timeout.
Standard library only. Needs `agy` (signed in once interactively) or `claude` on PATH.
"""
import argparse
import datetime as dt
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

DEFAULT_BRIEF = """\
You are an independent referee for an astronomy analysis. Your job is to find what is
wrong, not to be encouraging. Do not edit, create or delete any files except the reply
file if you are asked to write one.

Read every file listed under "Files to read". Rebuild the argument yourself from the
code and data rather than trusting the claim's wording. Try to break the claim:
alternative astrophysical explanations, selection effects, instrument or catalogue
systematics, crossmatch errors, wrong units, epochs or sign conventions, coding bugs,
and statistical problems (multiple testing, look-elsewhere, small N, unmatched
controls). If you can, recompute at least one headline number independently and say
whether it matches.

Reply in exactly this format:
VERDICT: APPROVE  or  VERDICT: REVISE  or  VERDICT: REJECT
## Findings
Numbered. Each: [BLOCKER|MAJOR|MINOR], where (file and line, or which number), what is
wrong, and the specific test that would settle it.
## What I checked and how
## What I could not check
## Strongest alternative explanation
If you found nothing wrong, say what you tried. No praise, no summary of the claim.
APPROVE means no BLOCKER or MAJOR findings remain.
"""

INLINE_CAP_CHARS = 60_000       # per file, when --inline
TEXT_SUFFIXES = {".py", ".md", ".txt", ".csv", ".tsv", ".json", ".tex", ".sql", ".adql",
                 ".ipynb", ".yaml", ".yml", ".cfg", ".toml", ".r", ".ecsv"}
VERDICT_RE = re.compile(r"VERDICT:\s*\**\s*(APPROVE|REVISE|REJECT)", re.IGNORECASE)


def find_root(start: Path) -> Path:
    for p in [start, *start.parents]:
        if (p / ".git").exists() or (p / "STATE.md").exists():
            return p
    return Path.cwd()


def parse_timeout(text: str) -> int:
    m = re.fullmatch(r"(\d+)\s*([smh]?)", text.strip())
    if not m:
        sys.exit(f"bad --timeout {text!r}; use e.g. 900s, 20m, 1h")
    n, unit = int(m.group(1)), m.group(2) or "s"
    return n * {"s": 1, "m": 60, "h": 3600}[unit]


def listed_files(request_text: str):
    """Paths listed as '- path' under a '## Files to read' heading."""
    files, inside = [], False
    for line in request_text.splitlines():
        if line.startswith("## "):
            inside = line.strip().lower().startswith("## files to read")
            continue
        m = re.match(r"\s*[-*]\s+`?([^`\s\[]+)`?", line) if inside else None
        if m:
            files.append(m.group(1))
    return files


def inline_block(root: Path, rel: str) -> str:
    p = root / rel
    if not p.exists():
        return f"\n### {rel}\n(MISSING: file not found)\n"
    if p.is_dir() or p.suffix.lower() not in TEXT_SUFFIXES:
        return f"\n### {rel}\n(not inlined: directory or binary file; read it yourself if you can)\n"
    text = p.read_text(encoding="utf-8", errors="replace")
    note = ""
    if p.suffix.lower() in {".csv", ".tsv", ".ecsv"}:
        lines = text.splitlines()
        if len(lines) > 60:
            note = f"(showing first 50 of {len(lines) - 1} data rows)\n"
            text = "\n".join(lines[:51])
    if len(text) > INLINE_CAP_CHARS:
        note += f"(truncated to first {INLINE_CAP_CHARS} characters of {len(text)})\n"
        text = text[:INLINE_CAP_CHARS]
    return f"\n### {rel}\n{note}```\n{text}\n```\n"


def build_prompt(root: Path, review_dir: Path, inline: bool) -> Path:
    request = (review_dir / "request.md").read_text(encoding="utf-8")
    brief_file = root / "reviews" / "_templates" / "reviewer_brief.md"
    brief = brief_file.read_text(encoding="utf-8") if brief_file.exists() else DEFAULT_BRIEF
    parts = [brief.strip(), "\n---\n", request.strip(), "\n"]
    files = listed_files(request)
    if inline and files:
        parts.append("\n---\n## Contents of the listed files\n")
        parts += [inline_block(root, f) for f in files]
    elif files:
        parts.append("\n---\nAll paths above are relative to the repository root, "
                     "which is your current working folder. Open and read each one.\n")
    prompt_path = review_dir / "prompt.md"
    prompt_path.write_text("".join(parts), encoding="utf-8")
    missing = [f for f in files if not (root / f).exists()]
    if missing:
        print("WARNING: listed files not found: " + ", ".join(missing), file=sys.stderr)
    return prompt_path


def out_path(review_dir: Path, base: str) -> Path:
    p = review_dir / f"{base}.md"
    n = 2
    while p.exists():
        p = review_dir / f"{base}-r{n}.md"
        n += 1
    return p


def extract_reply(stdout: str):
    """Return (text, status) from JSON output of agy/claude, or raw text."""
    stdout = stdout.strip()
    if not stdout:
        return "", None
    candidates = [stdout] + [ln for ln in reversed(stdout.splitlines()) if ln.strip().startswith("{")]
    for c in candidates:
        try:
            d = json.loads(c)
        except json.JSONDecodeError:
            continue
        if isinstance(d, dict):
            text = d.get("response") or d.get("result") or d.get("text") or ""
            status = d.get("status") or d.get("subtype")
            if d.get("is_error"):
                status = f"{status} (is_error)"
            return str(text), status
    return stdout, "raw-text"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("review_dir", help="folder containing request.md, e.g. reviews/003-controls")
    ap.add_argument("--to", choices=["gemini", "claude"], default="gemini")
    ap.add_argument("--model", help="model slug (see `agy models`, or a Claude model name)")
    ap.add_argument("--effort", help="agy only: low|medium|high|xhigh|max")
    ap.add_argument("--timeout", default="20m", help="e.g. 900s, 20m (default 20m)")
    ap.add_argument("--inline", action="store_true",
                    help="paste listed files into the prompt instead of letting the reviewer open them")
    ap.add_argument("--sandbox", action="store_true", help="agy only: pass --sandbox")
    ap.add_argument("--dry-run", action="store_true", help="only write prompt.md and show the command")
    args = ap.parse_args()

    review_dir = Path(args.review_dir).resolve()
    if not (review_dir / "request.md").exists():
        print(f"no request.md in {review_dir}", file=sys.stderr)
        return 2
    root = find_root(review_dir)
    prompt_path = build_prompt(root, review_dir, args.inline)
    rel_prompt = prompt_path.relative_to(root).as_posix()

    base = "gemini" if args.to == "gemini" else "claude-fresh"
    target = out_path(review_dir, base)
    rel_target = target.relative_to(root).as_posix()

    if args.inline:
        message = prompt_path.read_text(encoding="utf-8")
        if sys.platform.startswith("win") and len(message) > 30_000:
            print("WARNING: prompt is long for a Windows command line; drop --inline "
                  "if the call fails.", file=sys.stderr)
    else:
        message = (f"Read the file {rel_prompt} (relative to the current folder) and follow its "
                   f"instructions exactly, reading every file it lists. Do not modify any files. "
                   f"Give the complete review, starting with the VERDICT line, as your final answer.")

    exe_name = "agy" if args.to == "gemini" else "claude"
    exe = shutil.which(exe_name)
    timeout_s = parse_timeout(args.timeout)
    if args.to == "gemini":
        cmd = [exe or exe_name, "--output-format", "json", "--print-timeout", f"{timeout_s}s"]
        if args.model:
            cmd += ["--model", args.model]
        if args.effort:
            cmd += ["--effort", args.effort]
        if args.sandbox:
            cmd += ["--sandbox"]
        cmd += ["-p", message]          # -p last: it consumes the next token as the prompt
    else:
        cmd = [exe or exe_name, "--output-format", "json"]
        if args.model:
            cmd += ["--model", args.model]
        cmd += ["-p", message]

    mailbox = (f"Mailbox fallback: open Antigravity (or a Claude session) on {root} and say:\n"
               f"  \"Do the review in {rel_prompt}. Write your answer to {rel_target}. "
               f"Don't edit other files.\"")

    if args.dry_run:
        shown = message if len(message) < 300 else message[:300] + "..."
        print(f"wrote {rel_prompt}\nwould run (in {root}):\n  "
              + " ".join(cmd[:-1]) + f" {json.dumps(shown)}\n\n{mailbox}")
        return 0
    if exe is None:
        print(f"`{exe_name}` not found on PATH.\n{mailbox}", file=sys.stderr)
        return 2

    started = dt.datetime.now(dt.timezone.utc)
    print(f"asking {args.to} ({exe_name}) ... up to {args.timeout}", file=sys.stderr)
    try:
        proc = subprocess.run(cmd, cwd=root, stdin=subprocess.DEVNULL, capture_output=True,
                              text=True, encoding="utf-8", errors="replace",
                              timeout=timeout_s + 60)
    except subprocess.TimeoutExpired:
        print(f"timed out after {args.timeout}.\n{mailbox}", file=sys.stderr)
        return 4

    reply, status = extract_reply(proc.stdout)
    if not reply.strip():
        err_file = review_dir / f"{base}.stderr.txt"
        err_file.write_text(f"exit={proc.returncode}\n--- stderr ---\n{proc.stderr}\n"
                            f"--- stdout ---\n{proc.stdout}\n", encoding="utf-8")
        print(f"empty reply (exit {proc.returncode}, status {status}). Details: "
              f"{err_file.relative_to(root).as_posix()}\n"
              f"Known agy issue when called from another program; see "
              f"references/cross-review.md.\n{mailbox}", file=sys.stderr)
        return 3

    header = (f"<!-- reviewer: {args.to} via {exe_name} -p; model: {args.model or 'default'}; "
              f"started: {started.isoformat(timespec='seconds')}; status: {status}; "
              f"exit: {proc.returncode}; prompt: {rel_prompt} -->\n\n")
    target.write_text(header + reply.strip() + "\n", encoding="utf-8")
    m = VERDICT_RE.search(reply)
    verdict = m.group(1).upper() if m else "MISSING (ask the reviewer to restate in the required format)"
    print(f"saved {rel_target}\nVERDICT: {verdict}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
