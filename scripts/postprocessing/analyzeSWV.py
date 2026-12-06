"""
Everything after the simulations in one script: kymograph, shear wave speed, and a record of both.

    python scripts/postprocessing/analyzeSWV.py                       every case found in resultsDir
    python scripts/postprocessing/analyzeSWV.py --freq 1 --pf 0.2     only the cases that match
    python scripts/postprocessing/analyzeSWV.py --list                show the cases and stop
    python scripts/postprocessing/analyzeSWV.py --config mesh_convergence
    python scripts/postprocessing/analyzeSWV.py --legacy-pkl scripts/postprocessing/pkls/kymograph_*.pkl

A case is one setup (all settings, see simulation/runs.py), crosslink density, orientation, fiber length and Ks.
Its runs at different dr become the panels of one kymograph, and every sample found at a dr is averaged.

For each case a folder <out>/<case>/ is written (default <out> = analysis/):
    swv.json              parameters, samples used, average displacement summary, shear wave speeds
    kymograph.png         x displacement averaged over the strip through the push, against depth and time
    swv_fit.png           the same data with the arrival fits drawn on it
    kymograph_data.npz    the averaged displacement itself (yc, and dr<dr>_xtime, dr<dr>_avgDisp for each dr)
Then updateSWVTable.py appends new results to <out>/SWV_RESULTS.md (skip it with --no-table).
--kymograph-only writes only kymograph.png and kymograph_data.npz (no speed fit, no swv.json, no table).

A case whose swv.json is newer than all its run files and has the same samples is skipped; use --force to redo it.
--legacy-pkl imports a kymograph_*.pkl written by the old plotKymograph.py, so older analyses get a swv.json too.
The speed analysis itself (arrival times, crest tracking, reflection windows) is in calcSWV.py.
"""
from __future__ import annotations

import os, sys, re, json, glob, math, shutil, argparse, importlib, datetime, traceback
import pickle as pkl
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

import calcSWV                                   # the speed analysis; also selects the Agg backend
import matplotlib.pyplot as plt
import updateSWVTable
from simulation import units, runs

plt.rcParams["text.usetex"] = bool(shutil.which("latex"))   # calcSWV asks for LaTeX; use it only if it is installed
tickFontSize = 14
labelSize    = 17

SCHEMA        = 1
DEFAULT_OUT   = os.path.join(ROOT, "analysis")
STRIP_WIDTH   = 0.25            # full width of the averaging strip, centred on the push (code units)
DPI           = 200


# ---------------- kymograph from saved runs ----------------

def firstFile(folder, pattern):
    files = sorted(glob.glob(os.path.join(folder, pattern)))
    return files[0] if files else None

def stripAverage(runList, L, W, binsize, stripWidth):
    """
    x displacement of the nodes in the strip through the push centre, averaged in bins along y and then over the samples.
    Each sample is first averaged inside every bin, so a sample with more nodes does not count more. Bins are half-open,
    the last one includes y = L. Returns (avgDisp[bins, frames], xtime, samples used, SimParams of the first sample).
    """
    nrow  = int(L/binsize)
    edges = np.linspace(0, L, nrow+1)
    lim   = (W/2 - stripWidth/2, W/2 + stripWidth/2)
    total = count = xtime = sp = None
    used = []

    for run in runList:
        folder    = run["dir"]
        nodeFile  = firstFile(folder, "AllTimeNodesData_*.pkl")
        fiberFile = firstFile(folder, "FiberData_*.pkl")
        if nodeFile is None or fiberFile is None:
            print(f"[ incomplete run, skipped: {folder} ]")
            continue
        with open(fiberFile, "rb") as fh:
            fiberData = pkl.load(fh)
        with open(nodeFile, "rb") as fh:
            xt = np.asarray(pkl.load(fh)[0])                      # (nodes, frames)
        x0 = np.asarray(fiberData[0]) ; y0 = np.asarray(fiberData[1])

        inStrip = (lim[0] <= x0) & (x0 <= lim[1]) & (0 <= y0) & (y0 <= L)
        binIdx  = np.clip(np.searchsorted(edges, y0[inStrip], side="right") - 1, 0, nrow-1)
        order   = np.argsort(binIdx, kind="stable")
        counts  = np.bincount(binIdx, minlength=nrow)
        occ     = counts > 0
        if not occ.any():
            print(f"[ no nodes in the strip, skipped: {folder} ]")
            continue

        nt = xt.shape[1]
        if total is None:
            total  = np.zeros((nrow, nt)) ; count = np.zeros((nrow, 1))
            sp     = runs.loadSimParams(folder)
            xtime  = np.arange(nt)*sp["dt"]*sp["saveFreq"]         # code time of each saved frame
        elif nt != total.shape[1]:
            print(f"[ {nt} frames instead of {total.shape[1]}, skipped: {folder} ]")
            continue

        sub    = xt[inStrip]
        dx     = (sub - sub[:, :1])[order]                         # displacement since frame 0, nodes sorted by bin
        starts = (np.cumsum(counts) - counts)[occ]
        total[occ] += np.add.reduceat(dx, starts, axis=0) / counts[occ][:, None]
        count[occ] += 1
        used.append(run["sample"])
        print(f"\tsample {run['sample']} | dr {run['dr']} | ks {run['ks']}")

    if total is None:
        return None
    avg = np.divide(total, count, out=np.zeros_like(total), where=count > 0)
    return avg, xtime, used, sp


# ---------------- cases ----------------

def passes(r, args):
    " does a saved run match the command line filters "
    def close(a, b):
        return a is not None and abs(float(a) - float(b)) <= 1e-6*max(1.0, abs(float(b)))
    if args.freq is not None and not (r["frequency_MHz"] is not None and abs(r["frequency_MHz"] - args.freq) <= 1e-3*args.freq):
        return False
    if args.pf is not None and not close(r["pf"], args.pf):
        return False
    if args.orientation is not None and str(r["orientation"]) != args.orientation:
        return False
    if args.Lfib is not None and r["Lfib"] != args.Lfib:
        return False
    if args.rho is not None and not close(r["rho"], args.rho):
        return False
    if args.drag is not None and not close(r["drag"], args.drag):
        return False
    if args.hash is not None and not (r["hash"] or "legacy").startswith(args.hash):
        return False
    if args.dr is not None and not any(close(r["dr"], d) for d in args.dr):
        return False
    return True

def groupCases(found, args, cfg):
    " saved runs -> cases: {meta, byDr: {dr: [runs]}} "
    groups = {}
    for r in found:
        if r["ks"] is None or r["pf"] is None or r["dr"] is None or not passes(r, args):
            continue
        kbf = None if r["kbFactor"] is None else round(r["kbFactor"], 8)
        key = (r["hash"] or "legacy", str(r["pf"]), str(r["orientation"]), str(r["Lfib"]), round(r["ks"], 4), r["rho"], r["drag"], kbf)
        groups.setdefault(key, []).append(r)

    cases = []
    for key, members in groups.items():
        members.sort(key=lambda r: (r["dr"], r["sample"]))
        first = members[0]
        fromConfig = [k for k in ("L", "W", "drRef") if first[k] is None]
        geometry = {k: (first[k] if first[k] is not None else getattr(cfg, k)) for k in ("L", "W", "drRef")}
        meta = {"frequency_MHz": first["frequency_MHz"], "pf": first["pf"], "orientation": first["orientation"],
                "Lfib": first["Lfib"], "rho": first["rho"], "drag": first["drag"], "kb_factor": first["kbFactor"],
                "kb": first["kb"], "T": first["T"], "ks": first["ks"], "settings_hash": first["hash"],
                "sim_params": first["sim_params"], "settings": first["settings"], **geometry,
                "geometry_from_config": fromConfig}
        byDr = {}
        for r in members:
            byDr.setdefault(r["dr"], []).append(r)
        cases.append({"meta": meta, "byDr": byDr})
    cases.sort(key=lambda c: (c["meta"]["frequency_MHz"] or 0, str(c["meta"]["pf"]), str(c["meta"]["settings_hash"])))
    return cases

def caseName(m):
    kb = "kbNA" if m["kb_factor"] is None else f"kb{m['kb_factor']:.4g}"
    return (f"f{m['frequency_MHz']:g}MHz_pf{m['pf']}_{m['orientation']}_Lfib{m['Lfib']}_rho{m['rho']}_drag{m['drag']}_{kb}"
            f"_strip{m['strip_width']:g}_{m['settings_hash'] or 'legacy'}")

def describeCase(case):
    m = case["meta"]
    drs = ", ".join(f"{dr:g} (N={len(rs)})" for dr, rs in sorted(case["byDr"].items(), reverse=True))
    kb = "n/a" if m["kb_factor"] is None else f"{m['kb_factor']:.4g}"
    return (f"f = {m['frequency_MHz']:g} MHz | pf {m['pf']} | {m['orientation']} | Lfib {m['Lfib']} | rho {m['rho']} | "
            f"drag {m['drag']} | kb {kb} | setup {m['settings_hash'] or 'legacy'} | dr: {drs}")


# ---------------- results ----------------

def clean(v):
    " JSON-safe copy: numpy to Python, NaN and infinity to null "
    v = runs.plain(v)
    if isinstance(v, float) and not math.isfinite(v):
        return None
    if isinstance(v, list):
        return [clean(x) for x in v]
    if isinstance(v, dict):
        return {k: clean(x) for k, x in v.items()}
    return v

def branchSummary(b, ks):
    ms = lambda c: None if c is None else calcSWV.speed_m_per_s(c, ks)
    return {"speed_m_per_s": ms(b["speed"]), "speed_se_m_per_s": ms(b["speed_se"]), "speed_code_units": b["speed"],
            "r_squared": b["r_squared"], "n_depths": b["n_depths"], "min_correlation": b["min_correlation"],
            "slant_m_per_s": ms(b["slant"]), "crest_median_m_per_s": ms(b["crest_median"]),
            "n_crests": len(b["crests"]), "outgoing": b["outgoing"]}

def swvSummary(analysis, ks):
    res = analysis["result"]
    branches = {name: branchSummary(b, ks) for name, b in res["branches"].items()}
    speeds  = [b["speed_m_per_s"] for b in branches.values()]
    ses     = [b["speed_se_m_per_s"] for b in branches.values()]
    crests  = [b["crest_median_m_per_s"] for b in branches.values() if b["crest_median_m_per_s"] is not None]
    return {"focus_row": res["focus_index"], "focus_z": res["focus_z"], "focus_at_edge": res["focus_at_edge"],
            "edge_excluded": analysis["edge"], "notes": analysis["notes"], "branches": branches,
            "n_branches": len(branches),
            "mean_m_per_s": float(np.mean(speeds)) if speeds else None,
            "mean_se_m_per_s": float(0.5*np.sqrt(np.sum(np.square(ses)))) if speeds else None,
            "crest_median_m_per_s": float(np.mean(crests)) if crests else None}

def paramsTitle(meta):
    " the case parameters on two lines, for plot titles (the run name values; settings of legacy runs are unknown) "
    def num(v):
        return f"{v:.3g}" if isinstance(v, (int, float)) else str(v)
    st = meta.get("settings") or {}
    def setting(label, key):
        v = st.get(key, meta.get(key))
        return f"{label} = {num(v)}" if v is not None else None
    first = [setting("$f$", "frequency_MHz") + " MHz" if meta.get("frequency_MHz") is not None else None,
             f"$p_f$ = {meta['pf']}", f"{meta['orientation']} network", f"$L_{{fib}}$ = {meta['Lfib']}",
             f"$\\rho$ = {num(meta['rho'])}", f"drag = {num(meta['drag'])}",
             f"$k_b$ = {num(meta['kb_factor'])}" if meta.get("kb_factor") is not None else None]
    second = [setting("$k_c$", "kcFactor"), setting("push", "f0Factor"), setting("epm", "epm"), setting("$T$", "T"),
              setting("$dt$", "dt"), setting("cycles", "fcycle"), setting("$c_s$", "csRatio"),
              setting("$L$", "L"), setting("$W$", "W")]
    return "\n".join(", ".join(p for p in line if p) for line in (first, second))

def plotKymograph(records, meta, path, vmax=None):
    " one panel per dr: strip-averaged x displacement against time (us) and depth "
    if vmax is None:
        vmax = float(np.percentile(np.abs(np.concatenate([r["avgDisp"].ravel() for r in records])), 99.5))
    vmax = vmax if vmax > 0 else 1.0
    levels = np.linspace(-vmax, vmax, 100)

    fig, ax = plt.subplots(nrows=len(records), ncols=1, figsize=(7, 2*len(records)+1), sharex=True, sharey=True,
                           squeeze=False, gridspec_kw={"hspace": 0.25})
    ax = ax[:, 0]
    for a, rec in zip(ax, records):
        nrow = rec["avgDisp"].shape[0]
        yc   = (np.arange(nrow) + 0.5)*rec["L"]/nrow
        t_us = rec["xtime"]*units.timeScale(rec["ks"])*1e6
        xx, yy = np.meshgrid(t_us, yc)
        cc = a.contourf(xx, yy, np.clip(rec["avgDisp"], -vmax, vmax), cmap="seismic", levels=levels)
        if rec["spongeWidth"]:
            for ys in (rec["spongeWidth"], rec["L"] - rec["spongeWidth"]):
                a.axhline(ys, c="k", lw=0.8, ls="--")                 # edge of the absorbing layers
        a.tick_params(which="both", labelsize=tickFontSize)
        a.text(0.98, 0.9, r"$\Delta\ell=$" + f" {rec['dr']:g}, " + r"$N_{samp}=$" + f" {rec.get('Nsamp', '?')}",
               ha="right", va="center", fontsize=tickFontSize, transform=a.transAxes)
        a.set_ylabel(r"$\tilde{z}$", fontsize=labelSize)

    ax[0].set_title(paramsTitle(meta), fontsize=9)
    ax[-1].set_xlabel(r"$t$ ($\mu$s)", fontsize=labelSize)
    fig.subplots_adjust(right=0.8)
    cax = fig.add_axes([0.85, 0.2, 0.017, 0.55])
    fig.colorbar(cc, cax=cax)
    cax.set_yticks([-vmax, 0, vmax])
    cax.set_yticklabels([f"{-vmax:.2g}", "0", f"{vmax:.2g}"])
    cax.tick_params(which="both", labelsize=tickFontSize)
    cax.text(0.8, 1.1, r"$\langle \tilde{\delta}_x \rangle$", ha="center", fontsize=labelSize, transform=cax.transAxes)
    fig.savefig(path, dpi=DPI, bbox_inches="tight")
    plt.close(fig)
    return vmax

def writeKymographFiles(records, meta, outDir, vmax):
    " kymograph.png and kymograph_data.npz of a case; returns the colour scale limit used "
    usedVmax = plotKymograph(records, meta, os.path.join(outDir, "kymograph.png"), vmax)
    nrow = records[0]["avgDisp"].shape[0]
    arrays = {"yc": (np.arange(nrow) + 0.5)*records[0]["L"]/nrow}
    for rec in records:
        arrays[f"dr{rec['dr']}_xtime"]   = np.asarray(rec["xtime"])
        arrays[f"dr{rec['dr']}_avgDisp"] = np.asarray(rec["avgDisp"])
    np.savez_compressed(os.path.join(outDir, "kymograph_data.npz"), **arrays)
    return usedVmax

def analyzeRecords(records, meta, outRoot, vmax, source, resultsDir=None):
    """
    records: one dict per dr (dr, Nsamp, samples, xtime, avgDisp, ks, T, spongeWidth, L), coarse dr first.
    Writes the case folder and returns the path of its swv.json.
    """
    meta = {**meta, "source": source}
    caseId = caseName(meta)
    outDir = os.path.join(outRoot, caseId)
    os.makedirs(outDir, exist_ok=True)
    print(f"\n=== {caseId} ===")

    panels = [] ; runEntries = []
    for rec in records:
        data = np.nan_to_num(np.asarray(rec["avgDisp"], dtype=float))
        frameDt = float(rec["xtime"][1] - rec["xtime"][0])
        cs = {"dr": rec["dr"], "Nsamp": rec["Nsamp"], "ks": rec["ks"], "T": rec["T"], "spongeWidth": rec["spongeWidth"] or 0.0,
              "data": data, "frameDt": frameDt, "L": rec["L"], "binsize": rec["L"]/data.shape[0]}
        analysis = calcSWV.analyze(cs)
        calcSWV.print_result(cs, analysis)
        print()
        panels.append({"record": cs, "analysis": analysis})
        runEntries.append({
            "dr": rec["dr"], "n_samples": rec["Nsamp"], "samples": rec["samples"],
            "avg_displacement": {"npz_key": f"dr{rec['dr']}_avgDisp", "shape": list(data.shape), "max": float(data.max()),
                                 "min": float(data.min()), "max_abs": float(np.abs(data).max()),
                                 "frame_dt_code": frameDt, "frame_dt_us": frameDt*units.timeScale(rec["ks"])*1e6,
                                 "bin_size": cs["binsize"]},
            "swv": swvSummary(analysis, rec["ks"])})

    usedVmax = writeKymographFiles(records, meta, outDir, vmax)
    calcSWV.plot_results(panels, os.path.join(outDir, "swv_fit.png"), paramsTitle(meta))

    doc = {"schema": SCHEMA, "analyzed_at": runs.now(), "case_id": caseId, "source": source, "results_dir": resultsDir,
           "parameters": meta,
           "kymograph": {"image": "kymograph.png", "fit_image": "swv_fit.png", "data_file": "kymograph_data.npz",
                         "colour_scale_clip": usedVmax, "strip_width": meta["strip_width"]},
           "runs": runEntries}
    jsonPath = os.path.join(outDir, "swv.json")
    with open(jsonPath, "w", encoding="utf-8") as fh:
        json.dump(clean(doc), fh, indent=2)
    for e in runEntries:
        s = e["swv"]
        mean = "no fit" if s["mean_m_per_s"] is None else f"{s['mean_m_per_s']:.4g} m/s"
        print(f"[ dr {e['dr']:g} | N = {e['n_samples']} | mean speed: {mean} ]")
    print(f"[ saved {outDir} ]")
    return jsonPath

def upToDate(outDir, sourceFiles, expected):
    " is swv.json newer than every source file, and made from the same samples "
    jsonPath = os.path.join(outDir, "swv.json")
    if not os.path.exists(jsonPath):
        return False
    stamp = os.path.getmtime(jsonPath)
    if any(os.path.getmtime(f) > stamp for f in sourceFiles):
        return False
    with open(jsonPath, encoding="utf-8") as fh:
        old = json.load(fh)
    return old.get("schema") == SCHEMA and [(r["dr"], r["samples"]) for r in old["runs"]] == expected


# ---------------- the two ways in ----------------

def analyzeFromRuns(case, args, outRoot, resultsDir):
    meta = {**case["meta"], "strip_width": args.strip}
    L, W = meta["L"], meta["W"]
    binsize = 4*meta["drRef"]                                # the same bins for every dr
    samplesByDr = {dr: sorted(r["sample"] for r in rs) for dr, rs in case["byDr"].items()}
    sourceFiles = [f for rs in case["byDr"].values() for r in rs for f in [firstFile(r["dir"], "AllTimeNodesData_*.pkl")] if f]
    expected = [(dr, samplesByDr[dr]) for dr in sorted(samplesByDr, reverse=True)]
    outDir = os.path.join(outRoot, caseName(meta))
    if not args.force and not args.kymograph_only and upToDate(outDir, sourceFiles, expected):
        print(f"[ up to date, skipped: {os.path.basename(outDir)} (use --force to redo) ]")
        return None

    records = []
    for dr in sorted(case["byDr"], reverse=True):
        print(f"\n--- dr {dr:g}: averaging {len(case['byDr'][dr])} samples ---")
        got = stripAverage(case["byDr"][dr], L, W, binsize, args.strip)
        if got is None:
            print(f"[ no usable runs for dr {dr:g}, skipped ]")
            continue
        avg, xtime, used, sp = got
        records.append({"dr": dr, "Nsamp": len(used), "samples": sorted(used), "xtime": xtime, "avgDisp": avg, "ks": meta["ks"],
                        "T": meta["T"], "spongeWidth": sp.get("spongeWidth"), "L": L})
    if not records:
        print("[ nothing to analyze ]")
        return None
    if args.kymograph_only:
        os.makedirs(outDir, exist_ok=True)
        writeKymographFiles(records, {**meta, "source": "runs"}, outDir, args.vmax)
        print(f"[ kymograph saved in {outDir} (no speed fit) ]")
        return None
    return analyzeRecords(records, meta, outRoot, args.vmax, "runs", resultsDir)

def analyzeLegacyPkl(path, args, outRoot):
    " a kymograph_*.pkl from the old plotKymograph.py: the averaging is already done, only the analysis is left "
    name = os.path.basename(path)
    m = re.match(r"kymograph_Nsamples(\d+)_([0-9.]+)MHz_pf([0-9.eE+-]+)_(.+?)(?:_Lfib(\d+))?_rho([0-9.eE+-]+)_drag([0-9.eE+-]+)_strip([0-9.eE+-]+)\.pkl$", name)
    if not m:
        print(f"[ cannot read the settings from the file name, skipped: {name} ]")
        return None
    nsamp, f, pf, angle, lfib, rho, drag, strip = m.groups()
    with open(path, "rb") as fh:
        saved = pkl.load(fh)
    cfg = calcSWV.cfg
    records = [{"dr": r["dr"], "Nsamp": r["Nsamp"], "samples": None, "xtime": np.asarray(r["xtime"]),
                "avgDisp": np.asarray(r["avgDisp"]), "ks": r["ks"], "T": r["T"], "spongeWidth": r.get("spongeWidth"),
                "L": cfg.L} for r in saved]
    records.sort(key=lambda r: -r["dr"])
    meta = {"frequency_MHz": float(f), "pf": float(pf), "orientation": angle, "Lfib": int(lfib) if lfib else None,
            "rho": float(rho), "drag": float(drag), "kb_factor": None, "kb": None, "T": records[0]["T"], "ks": records[0]["ks"],
            "settings_hash": None, "sim_params": None, "settings": None, "L": cfg.L, "W": cfg.W, "drRef": cfg.drRef,
            "geometry_from_config": ["L", "W", "drRef"], "strip_width": float(strip),
            "legacy_file": name}
    outDir = os.path.join(outRoot, caseName(meta))
    expected = [(r["dr"], None) for r in records]
    if not args.force and upToDate(outDir, [path], expected):
        print(f"[ up to date, skipped: {os.path.basename(outDir)} (use --force to redo) ]")
        return None
    return analyzeRecords(records, meta, outRoot, args.vmax, "legacy_pkl", os.path.dirname(os.path.abspath(path)))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--config", default="default", help="config whose resultsDir is searched (default: default)")
    parser.add_argument("--results", default=None, help="folder with saved runs, instead of the config's resultsDir")
    parser.add_argument("--out", default=DEFAULT_OUT, help="where the case folders and SWV_RESULTS.md go (default: analysis/)")
    parser.add_argument("--freq", type=float, default=None, help="push frequency in MHz")
    parser.add_argument("--pf", type=float, default=None, help="crosslink density")
    parser.add_argument("--orientation", default=None, help='"random" or the angle exactly as in the folder name')
    parser.add_argument("--Lfib", type=int, default=None)
    parser.add_argument("--rho", type=float, default=None)
    parser.add_argument("--drag", type=float, default=None)
    parser.add_argument("--hash", default=None, help="settings fingerprint of the run folders (start of it is enough)")
    parser.add_argument("--dr", type=float, nargs="+", default=None, help="only these dr values")
    parser.add_argument("--strip", type=float, default=STRIP_WIDTH, help=f"width of the averaging strip, code units (default {STRIP_WIDTH})")
    parser.add_argument("--vmax", type=float, default=None, help="colour scale limit of the kymograph (default: 99.5th percentile)")
    parser.add_argument("--force", action="store_true", help="redo cases that are already up to date")
    parser.add_argument("--list", action="store_true", help="list the cases found and stop")
    parser.add_argument("--no-table", action="store_true", help="do not update SWV_RESULTS.md afterwards")
    parser.add_argument("--kymograph-only", action="store_true", help="only write kymograph.png and kymograph_data.npz: no speed fit, no swv.json")
    parser.add_argument("--legacy-pkl", nargs="+", default=None, help="import old kymograph_*.pkl files instead of reading runs")
    args = parser.parse_args()

    cfg = importlib.import_module(f"configs.{args.config}")
    jsonPaths = [] ; failed = []

    if args.legacy_pkl:
        files = [p for pattern in args.legacy_pkl for p in sorted(glob.glob(pattern))]
        if not files:
            sys.exit(f"no files match {args.legacy_pkl}")
        for path in files:
            try:
                jp = analyzeLegacyPkl(path, args, args.out)
                if jp: jsonPaths.append(jp)
            except Exception:
                traceback.print_exc() ; failed.append(path)
    else:
        resultsDir = args.results or os.path.join(ROOT, cfg.resultsDir)
        found = runs.findRuns(resultsDir)
        cases = groupCases(found, args, cfg)
        if not cases:
            sys.exit(f"No saved runs{' matching those options' if found else ''} found in {resultsDir}.")
        print(f"{len(found)} saved runs in {resultsDir}, {len(cases)} case(s):")
        for i, case in enumerate(cases):
            print(f"  [{i}] {describeCase(case)}")
            if case["meta"]["geometry_from_config"]:
                print(f"       (no params.json: {', '.join(case['meta']['geometry_from_config'])} taken from configs/{args.config}.py)")
        if args.list:
            return
        for case in cases:
            try:
                jp = analyzeFromRuns(case, args, args.out, resultsDir)
                if jp: jsonPaths.append(jp)
            except Exception:
                traceback.print_exc() ; failed.append(describeCase(case))

    if not args.no_table and not args.kymograph_only and (jsonPaths or glob.glob(os.path.join(args.out, "*", "swv.json"))):
        print()
        updateSWVTable.update(args.out)
    if failed:
        print(f"\n{len(failed)} case(s) failed:")
        for f in failed:
            print("  ", f)
        sys.exit(1)


if __name__ == "__main__":
    main()
