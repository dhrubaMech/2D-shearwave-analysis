"""
Puts the kymographs of all analysed cases side by side in one image, each headed "{params} | {date}".

    python scripts/postprocessing/kymographGrid.py                      every case in analysis/
    python scripts/postprocessing/kymographGrid.py --freq 1 --pf 0.1 0.2
    python scripts/postprocessing/kymographGrid.py --cols 2 --per-page 6 --out analysis/grid.png

It uses analysis/<case>/kymograph.png (written by analyzeSWV.py) and, when there, swv.json for the parameters and
the analysis date. Without swv.json (analyzeSWV.py --kymograph-only) the heading is the case folder name and the
date is when kymograph.png was written. Cases are ordered by frequency, pf and date. With more cases than
--per-page the grid is split into numbered files (kymograph_grid_1.png, kymograph_grid_2.png, ...).
"""
import os
import json
import glob
import math
import argparse
import datetime

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.image as mpimg

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DEFAULT_DIR = os.path.join(ROOT, "analysis")


def isClose(a, wanted, tol=1e-3):
    return a is not None and any(abs(a - w) <= tol*max(abs(w), 1e-12) for w in wanted)


def readCase(folder):
    " heading text, sort key and parameters of one case folder; None if it has no kymograph.png "
    png = os.path.join(folder, "kymograph.png")
    if not os.path.isfile(png):
        return None
    params = None
    when = datetime.datetime.fromtimestamp(os.path.getmtime(png)).strftime("%Y-%m-%d %H:%M")
    jsonPath = os.path.join(folder, "swv.json")
    if os.path.isfile(jsonPath):
        try:
            with open(jsonPath) as f:
                doc = json.load(f)
            params = doc.get("parameters")
            if doc.get("analyzed_at"):
                when = doc["analyzed_at"][:16].replace("T", " ")
        except (OSError, ValueError):
            params = None

    if params:
        parts = [f"f={params['frequency_MHz']:g} MHz" if params.get("frequency_MHz") is not None else None,
                 f"pf={params.get('pf')}", str(params.get("orientation")),
                 f"Lfib={params.get('Lfib')}", f"rho={params.get('rho')}", f"drag={params.get('drag')}"]
        if params.get("kb_factor") is not None:
            parts.append(f"kb={params['kb_factor']:.3g}")
        text = ", ".join(p for p in parts if p)
    else:
        text = os.path.basename(folder)
    return {"png": png, "title": f"{text} | {when}", "when": when, "params": params or {}}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--dir", default=DEFAULT_DIR, help="analysis folder with the case folders (default: analysis/)")
    parser.add_argument("--out", default=None, help="image to write (default: <dir>/kymograph_grid.png)")
    parser.add_argument("--freq", type=float, nargs="+", default=None, help="only these frequencies, MHz")
    parser.add_argument("--pf", type=float, nargs="+", default=None, help="only these crosslink densities")
    parser.add_argument("--contains", default=None, help="only case folders whose name contains this text")
    parser.add_argument("--cols", type=int, default=3, help="images per row (default 3)")
    parser.add_argument("--per-page", type=int, default=12, help="images per file (default 12)")
    parser.add_argument("--dpi", type=int, default=150)
    args = parser.parse_args()

    cases = []
    for folder in sorted(glob.glob(os.path.join(args.dir, "*"))):
        if not os.path.isdir(folder):
            continue
        if args.contains and args.contains not in os.path.basename(folder):
            continue
        case = readCase(folder)
        if case is None:
            continue
        p = case["params"]
        if args.freq and not isClose(p.get("frequency_MHz"), args.freq):
            continue
        if args.pf and not isClose(p.get("pf"), args.pf):
            continue
        cases.append(case)

    if not cases:
        print(f"[ no kymographs found in {args.dir} (run make kymograph or make analyze first) ]")
        return
    cases.sort(key=lambda c: (c["params"].get("frequency_MHz") or 0, str(c["params"].get("pf")), c["when"]))

    out = args.out or os.path.join(args.dir, "kymograph_grid.png")
    stem, ext = os.path.splitext(out)
    pages = [cases[i:i + args.per_page] for i in range(0, len(cases), args.per_page)]
    for n, page in enumerate(pages, 1):
        cols = min(args.cols, len(page))
        rows = math.ceil(len(page)/cols)
        fig, axes = plt.subplots(rows, cols, figsize=(6.5*cols, 4.0*rows), squeeze=False)
        for ax in axes.flat:
            ax.axis("off")
        for ax, case in zip(axes.flat, page):
            ax.imshow(mpimg.imread(case["png"]))
            ax.set_title(case["title"], fontsize=9, wrap=True)
        fig.tight_layout()
        path = out if len(pages) == 1 else f"{stem}_{n}{ext}"
        fig.savefig(path, dpi=args.dpi)
        plt.close(fig)
        print(f"[ {len(page)} kymographs -> {path} ]")


if __name__ == "__main__":
    main()
