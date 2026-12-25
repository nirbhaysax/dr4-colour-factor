"""make_review_bundle.py: pack a review into ONE self-contained file for Gemini in Google AI Studio.

AI Studio has larger limits than Antigravity but cannot open the repo folder, so everything the
reviewer needs goes into one Markdown file: the reviewer brief, request.md, and every text file
listed under "## Files to read". Big CSV/TSV files become a summary (row count, columns, numeric
ranges, first rows). Images are listed for uploading next to the bundle.

    python scripts/make_review_bundle.py reviews/002-controls            (uses request.md)
    python scripts/make_review_bundle.py reviews/002-controls --round 2  (uses request-r2.md)
    -> reviews/002-controls/bundle_for_ai_studio.md (+ prints the images to attach)

Then: open aistudio.google.com, new chat, attach the bundle and the listed images, send
"Do the review in the attached bundle. Reply only with the review." Paste the reply into
reviews/NNN/gemini.md (or gemini-r2.md for round 2). Standard library only.
"""
import csv
import json
import statistics
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
FULL_TEXT_LIMIT = 60_000        # characters; larger tables are summarised
JSON_LIMIT = 800_000            # results JSONs are numbers the reviewer recomputes: never cut below this (review 003 r2)
TEXT_EXT = {".md", ".py", ".json", ".txt", ".toml", ".cfg", ".yml", ".yaml", ".tex", ".bib"}
TABLE_EXT = {".csv", ".tsv"}
IMAGE_EXT = {".png", ".jpg", ".jpeg", ".gif", ".pdf"}
FROM = {}


def files_to_read(request):
    out, on = [], False
    for line in request.splitlines():
        if line.startswith("## "):
            on = line.strip().lower() == "## files to read"
            continue
        if on and line.startswith("- "):
            out.append(line[2:].split()[0])
    return out


def summarise_table(path, n_head=15):
    delim = "\t" if path.suffix == ".tsv" else ","
    lines = [ln for ln in path.read_text(encoding="utf-8", errors="replace").splitlines()
             if ln.strip() and not ln.startswith("#")]
    rows = list(csv.reader(lines, delimiter=delim))
    header, body = rows[0], rows[1:]
    out = [f"Rows: {len(body)}. Columns ({len(header)}): {', '.join(header)}", "", "Numeric columns:"]
    for j, name in enumerate(header):
        vals = []
        for r in body:
            try:
                vals.append(float(r[j]))
            except (ValueError, IndexError):
                pass
        if len(vals) >= max(3, 0.5 * len(body)):
            out.append(f"- {name}: n={len(vals)} min={min(vals):.6g} median={statistics.median(vals):.6g} "
                       f"max={max(vals):.6g} mean={statistics.fmean(vals):.6g}")
    out += ["", f"First {min(n_head, len(body))} rows:", "```", delim.join(header)]
    out += [delim.join(r) for r in body[:n_head]] + ["```"]
    return "\n".join(out)


def main(review_dir, rnd=1):
    rdir = (ROOT / review_dir).resolve()
    request = (rdir / ("request.md" if rnd == 1 else f"request-r{rnd}.md")).read_text(encoding="utf-8")
    brief_path = ROOT / "reviews/_templates/reviewer_brief.md"
    brief = brief_path.read_text(encoding="utf-8") if brief_path.exists() else ""
    parts = ["# Review bundle (self-contained) for Google AI Studio", "",
             "You cannot open the project folder. Everything you need is below: the reviewer brief, the "
             "request, and the contents of every file the request lists (large tables are summarised: "
             "row count, column statistics, first rows). Figures are attached separately as images. "
             "If something you need is not here, say so under 'What I could not check' rather than "
             "guessing.", "", "---", "", brief.strip(), "", "---", "", request.strip(), "", "---", "",
             "# Files"]
    images, missing = [], []
    FROM.update({ln[2:].split()[0]: ln.split("[from:", 1)[1].split("]", 1)[0].strip()
                 for ln in request.splitlines() if ln.startswith("- ") and "[from:" in ln})
    for rel in files_to_read(request):
        p = ROOT / rel
        if not p.exists():
            missing.append(rel)
            continue
        if p.suffix.lower() in IMAGE_EXT:
            images.append(rel)
            parts += ["", f"## {rel}", "", "(image: attached separately)"]
            continue
        text = p.read_text(encoding="utf-8", errors="replace")
        frm = FROM.get(rel)             # review 006 r1: "[from: <heading>]" on the request line keeps the file from it
        if frm and frm in text:
            text = f"[file shown from the line '{frm}' on]\n" + text[text.index(frm):]
        if p.suffix.lower() in TABLE_EXT and len(text) > FULL_TEXT_LIMIT:
            parts += ["", f"## {rel} (summary; full file {len(text)} characters)", "", summarise_table(p)]
        elif p.suffix.lower() in TEXT_EXT | TABLE_EXT:
            lang = {".py": "python", ".json": "json", ".csv": "csv", ".tsv": "tsv"}.get(p.suffix.lower(), "")
            limit = JSON_LIMIT if p.suffix.lower() == ".json" else FULL_TEXT_LIMIT
            if p.suffix.lower() == ".json" and len(text) > FULL_TEXT_LIMIT:
                text = json.dumps(json.loads(text), separators=(",", ":")).replace(',"', ',\n"')   # one key per line
            if len(text) > limit:
                text = text[:limit] + f"\n... [cut: file has {len(text)} characters]"
            parts += ["", f"## {rel}", "", f"```{lang}", text.rstrip(), "```"]
        else:
            parts += ["", f"## {rel}", "", "(binary file, not included)"]
    out = rdir / "bundle_for_ai_studio.md"
    bundle = "\n".join(parts) + "\n"
    out.write_text(bundle, encoding="utf-8")
    # review 004 r3: AI Studio counted ~824k tokens for 1.10M characters (JSON numbers tokenise at ~1.3 characters per
    # token, not 4); estimate conservatively and warn near Gemini's 1M-token context
    est = int(len(bundle) / 1.3)
    print(f"wrote {out.relative_to(ROOT)}: {len(bundle)} characters (~{est} tokens, upper estimate)")
    if est > 800_000:
        print("WARNING: close to or over the 1M-token limit; drop or summarise files from the request's list")
    if images:
        print("attach these images too:\n  " + "\n  ".join(images))
    if missing:
        print("MISSING (listed but not found):\n  " + "\n  ".join(missing))
        return 1
    return 0


if __name__ == "__main__":
    args = sys.argv[1:]
    rnd = int(args[args.index("--round") + 1]) if "--round" in args else 1
    rdir = next((a for a in args if not a.startswith("--") and not a.isdigit()), "reviews/002-controls")
    sys.exit(main(rdir, rnd))
