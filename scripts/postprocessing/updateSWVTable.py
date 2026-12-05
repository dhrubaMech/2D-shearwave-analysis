"""
Keeps a markdown table of every shear wave speed result.

    python scripts/postprocessing/updateSWVTable.py
    python scripts/postprocessing/updateSWVTable.py --dir analysis --md analysis/SWV_RESULTS.md

It reads every <dir>/*/swv.json written by analyzeSWV.py (one row per dr) and appends the rows that are not yet
in the table. The table itself is the memory: each row ends with a hidden tag built from the case's parameters
and from its results, so
  - a row that is already in the table is skipped,
  - a new case is appended,
  - a case that is already in the table but now gives different numbers (more samples, a re-run, a changed
    analysis) is appended again and marked "result updated". The older row stays.
Rows are never edited or removed by this script. Text you write above or below the table is kept.
analyzeSWV.py runs this at its end, so a result is in the table before the next analysis can replace swv.json.
"""
import os, re, sys, json, glob, hashlib, argparse

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DEFAULT_DIR = os.path.join(ROOT, "analysis")

COLUMNS = ["Analysed", "f (MHz)", "pf", "orientation", "Lfib", "rho", "drag", "kb", "dr", "N samples",
           "c down (m/s)", "c up (m/s)", "c mean (m/s)", "crest median (m/s)", "setup", "note"]

INTRO = """# Shear wave speed results

One row per case and `dr`, added by `scripts/postprocessing/updateSWVTable.py` from the `swv.json` files in this folder.
A result already in the table is skipped. If the same case later gives a different result (more samples, a re-run,
a changed analysis), a new row is added and marked "result updated"; the older row stays. The script never edits or
removes rows, so you can add notes above or below the table.

Speeds come from cross-correlating neighbouring depths of the kymograph; the number after the +/- is the standard
error of the depth-time fit. "crest median" is the median speed of the tracked crests. `kb` is the bending factor
of the config (kb = factor * Ks). `setup` is the settings fingerprint of the run folders and links to the case's
`swv.json`, which holds every parameter.

"""

TAG = re.compile(r"<!--swv:([0-9a-f]+):([0-9a-f]+)-->")


def short(text):
    return hashlib.sha1(text.encode()).hexdigest()[:10]

def num(v, spec=".4g"):
    return "-" if v is None else format(v, spec)

def withSe(v, se):
    if v is None:
        return "-"
    return f"{v:.4g} ± {se:.2g}" if se is not None else f"{v:.4g}"

def makeRow(doc, run, jsonPath, mdDir):
    " the table cells for one dr of one case, and the ids that identify it "
    p = doc["parameters"]
    swv = run["swv"]
    down = swv["branches"].get("down") ; up = swv["branches"].get("up")
    cells = {
        "Analysed"          : doc["analyzed_at"][:16].replace("T", " "),
        "f (MHz)"           : num(p["frequency_MHz"], "g"),
        "pf"                : str(p["pf"]),
        "orientation"       : str(p["orientation"]),
        "Lfib"              : str(p["Lfib"]),
        "rho"               : str(p["rho"]),
        "drag"              : str(p["drag"]),
        "kb"                : num(p["kb_factor"], ".4g") if p.get("kb_factor") is not None else "n/a",
        "dr"                : format(run["dr"], "g"),
        "N samples"         : str(run["n_samples"]),
        "c down (m/s)"      : withSe(down and down["speed_m_per_s"], down and down["speed_se_m_per_s"]),
        "c up (m/s)"        : withSe(up and up["speed_m_per_s"], up and up["speed_se_m_per_s"]),
        "c mean (m/s)"      : num(swv["mean_m_per_s"]),
        "crest median (m/s)": num(swv["crest_median_m_per_s"]),
    }
    link = os.path.relpath(jsonPath, mdDir).replace("\\", "/")
    cells["setup"] = f"[{p['settings_hash'] or 'legacy'}]({link})"
    notes = []
    if p["settings_hash"] is None:
        notes.append("legacy run")
    if swv["n_branches"] == 0:
        notes.append("no fit")
    elif swv["n_branches"] == 1:
        notes.append("one branch")

    parameterKey = f"{doc['case_id']}|dr{cells['dr']}"
    resultText = "|".join(cells[c] for c in ("N samples", "c down (m/s)", "c up (m/s)", "c mean (m/s)", "crest median (m/s)"))
    return {"when": doc["analyzed_at"], "case": doc["case_id"], "dr": run["dr"], "cells": cells, "notes": notes,
            "key": short(parameterKey), "id": short(parameterKey + "||" + resultText)}

def collectRows(analysisDir, mdDir):
    rows = []
    for path in sorted(glob.glob(os.path.join(analysisDir, "*", "swv.json"))):
        with open(path, encoding="utf-8") as fh:
            doc = json.load(fh)
        for run in doc["runs"]:
            rows.append(makeRow(doc, run, path, mdDir))
    rows.sort(key=lambda r: (r["when"], r["case"], -r["dr"]))
    return rows

def formatRow(row, extraNote=None):
    cells = dict(row["cells"])
    notes = ([extraNote] if extraNote else []) + row["notes"]
    cells["note"] = ", ".join(notes) + f" <!--swv:{row['id']}:{row['key']}-->"
    return "| " + " | ".join(cells[c] for c in COLUMNS) + " |"

def update(analysisDir=DEFAULT_DIR, mdPath=None):
    " appends the rows that are not in the table yet; returns how many were added "
    mdPath = mdPath or os.path.join(analysisDir, "SWV_RESULTS.md")
    mdDir = os.path.dirname(os.path.abspath(mdPath))
    rows = collectRows(analysisDir, mdDir)

    if os.path.exists(mdPath):
        with open(mdPath, encoding="utf-8") as fh:
            lines = fh.read().splitlines()
    else:
        lines = INTRO.splitlines()

    knownIds = set() ; knownKeys = set()
    for line in lines:
        for rowId, keyId in TAG.findall(line):
            knownIds.add(rowId) ; knownKeys.add(keyId)

    new = [r for r in rows if r["id"] not in knownIds]
    if not new:
        print(f"[ {os.path.basename(mdPath)}: nothing new, all {len(rows)} results are already in the table ]")
        return 0

    newLines = [formatRow(r, "result updated" if r["key"] in knownKeys else None) for r in new]
    lastRow = max((i for i, line in enumerate(lines) if line.lstrip().startswith("|")), default=None)
    if lastRow is None:
        header = "| " + " | ".join(COLUMNS) + " |"
        divider = "|" + "|".join("---" for _ in COLUMNS) + "|"
        if lines and lines[-1].strip():
            lines.append("")
        lines += [header, divider] + newLines
    else:
        lines[lastRow+1:lastRow+1] = newLines

    os.makedirs(mdDir, exist_ok=True)
    with open(mdPath, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines) + "\n")
    updated = sum(1 for line in newLines if "result updated" in line)
    print(f"[ {os.path.basename(mdPath)}: {len(new)} rows added ({updated} marked as updated), {len(rows) - len(new)} already there ]")
    return len(new)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--dir", default=DEFAULT_DIR, help="folder holding the <case>/swv.json files (default: analysis/)")
    parser.add_argument("--md", default=None, help="markdown file to append to (default: <dir>/SWV_RESULTS.md)")
    args = parser.parse_args()
    if not glob.glob(os.path.join(args.dir, "*", "swv.json")):
        print(f"No swv.json files under {args.dir}. Run analyzeSWV.py first.")
        sys.exit(1)
    update(args.dir, args.md)
