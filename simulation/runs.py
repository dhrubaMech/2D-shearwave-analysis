"""
Where each run is saved, and how saved runs are found again.

A run is one network sample at one frequency. Its folder is

    <resultsDir>/<run name>/sample <n>/

and the run name lists the parameters with their values on one line, e.g.

    f1MHz_pf0.075_orirandom_Lfib100000_dr0.0075_rho10_drag0.05_kb5.333e-07_kc1_push0.01_epm10_T10_dt0.0001_cyc3_cs0.005_L2_W1_640e7eb5

The values shown are the ones in NAME_FIELDS below plus the sweep variables (frequency, pf, orientation, Lfib, dr).
The last token is a hash of every other setting in the config (unit constants, fiber length, sponge and push
widths, ...), so changing any setting still gives a new folder even if it is not listed in the name. Folder names are
limited to 255 characters by the file system, which is why the hash stands in for the rest. A run is therefore never
written over a run that used different settings. Every run folder also holds params.json with all settings and solver
inputs; the post-processing reads it instead of parsing the name.

Runs saved before this layout existed (no params.json; nested pf/dr/rho-drag/sample/ks folders) are still found: their
settings are read from the folder names and the SimParams file, and they are marked legacy.
"""
import os, re, json, glob, hashlib, datetime
import pickle as pkl
import numpy as np

from . import units
from .params import orientationParams

SCHEMA = 1

" config entries left out of the hash: the sweep variables (own token in the run name), the choice of what to run, "
" output options that do not change the results, and where it runs (the CPU and GPU solvers give the same results) "
NOT_HASHED = {"resultsDir", "frequenciesMHz", "crossLinkDensities", "orientations", "Nsamp", "dr",
              "LfibRandom", "LfibAligned", "thwAligned", "imageEvery", "solver"}

" order of the old tuple-style SimParams files written by legacy/main.py "
OLD_SIMPARAMS_ORDER = ["ks", "kb", "epm", "drag", "Nt", "dt", "T", "saveFreq", "f0", "fcycle", "kc", "rho",
                       "spongeWidth", "spongeDragMax", "patchRadius", "arfSigma", "arfWaveform"]


# ---------------- describing a run ----------------

def plain(v):
    " JSON-friendly copy of a value: numpy numbers become Python ones, floats are cut to 12 digits "
    if isinstance(v, (bool, np.bool_)):
        return bool(v)
    if isinstance(v, (int, np.integer)):
        return int(v)
    if isinstance(v, (float, np.floating)):
        return float(f"{float(v):.12g}")
    if isinstance(v, (list, tuple, np.ndarray)):
        return [plain(x) for x in v]
    if isinstance(v, dict):
        return {str(k): plain(x) for k, x in v.items()}
    return v

def settings(cfg, angle):
    " every config value that can change a run, except the sweep variables, plus the unit constants "
    rec = {}
    for name in sorted(vars(cfg)):
        if name.startswith("_") or name in NOT_HASHED:
            continue
        v = getattr(cfg, name)
        simple = (bool, int, float, str, type(None), np.integer, np.floating)
        if isinstance(v, simple) or (isinstance(v, (list, tuple)) and all(isinstance(x, simple) for x in v)):
            rec[name] = plain(v)
    rec["thw"] = plain(orientationParams(cfg, angle)[1])      # spread of fiber angles for this orientation
    rec["units"] = {k: plain(getattr(units, k)) for k in ("Lc", "rhoMaterial", "d", "E")}
    return rec

def settingsHash(rec):
    return hashlib.sha1(json.dumps(rec, sort_keys=True).encode()).hexdigest()[:8]

" settings shown in the run name after the sweep variables, in this order: (label, config name). Add a line to show another one "
NAME_FIELDS = [("rho", "rho"), ("drag", "drag"), ("kb", "kbFactor"), ("kc", "kcFactor"), ("push", "f0Factor"),
               ("epm", "epm"), ("T", "T"), ("dt", "dt"), ("cyc", "fcycle"), ("cs", "csRatio"), ("L", "L"), ("W", "W")]
MAX_NAME_LENGTH = 240

def shortNum(v):
    " 10.0 -> 10, 0.0001 -> 0.0001, 5.3333e-07 -> 5.333e-07 "
    return format(v, ".4g") if isinstance(v, float) else str(v)

def runName(cfg, crossLinkDens, angle, dr, freqMHz):
    " one line with the sweep variables and the main settings with their values, ending in the hash of all settings "
    th0, thw, Lfib = orientationParams(cfg, angle)
    tokens = [f"f{shortNum(float(freqMHz))}MHz", f"pf{crossLinkDens}", f"ori{angle}", f"Lfib{int(Lfib)}", f"dr{dr}"]
    tokens += [f"{label}{shortNum(getattr(cfg, key))}" for label, key in NAME_FIELDS]
    tokens.append(settingsHash(settings(cfg, angle)))
    name = "_".join(tokens)
    if len(name) > MAX_NAME_LENGTH:
        raise ValueError(f"run name is {len(name)} characters, the limit is {MAX_NAME_LENGTH}; remove entries from NAME_FIELDS in simulation/runs.py:\n{name}")
    return name

def runDir(cfg, crossLinkDens, angle, dr, samp, freqMHz):
    " the folder of one run; the only place the layout is defined "
    return os.path.join(cfg.resultsDir, runName(cfg, crossLinkDens, angle, dr, freqMHz), f"sample {samp}")

def now():
    return datetime.datetime.now().isoformat(timespec="seconds")

def describe(cfg, configName, crossLinkDens, angle, dr, samp, ks, freqMHz, simParams, extra=None):
    " everything that defines a run, as the dictionary saved in params.json "
    th0, thw, Lfib = orientationParams(cfg, angle)
    rec = settings(cfg, angle)
    out = {"schema": SCHEMA, "status": "running", "started": now(), "config": configName,
           "run_name": runName(cfg, crossLinkDens, angle, dr, freqMHz), "settings_hash": settingsHash(rec),
           "pf": plain(crossLinkDens), "orientation": plain(angle), "th0": plain(th0), "thw": plain(thw),
           "Lfib": plain(Lfib), "dr": plain(dr), "sample": int(samp), "seed": int(samp),
           "frequency_MHz": plain(freqMHz), "ks": plain(ks), "time_unit_s": plain(units.timeScale(ks)),
           "settings": rec, "sim_params": plain(simParams)}
    out.update(plain(extra or {}))
    return out

def writeParams(folder, rec):
    with open(os.path.join(folder, "params.json"), "w") as fh:
        json.dump(rec, fh, indent=2)

def readParams(folder):
    path = os.path.join(folder, "params.json")
    if not os.path.exists(path):
        return None
    with open(path) as fh:
        return json.load(fh)

def finishRun(folder, minutes):
    " marks the run complete in its params.json "
    rec = readParams(folder)
    rec.update({"status": "complete", "finished": now(), "minutes": round(float(minutes), 3)})
    writeParams(folder, rec)


# ---------------- finding saved runs ----------------

" folder names of the old nested layout: pf<d>-orientation-<a>[-Lfib<n>]/dr<dr>/rho<rho>-drag<drag>/sample <n>/ks <Ks> "
_NUM = r"[0-9.eE+-]+"
_PATH_PARTS = [re.compile(p) for p in (
    rf"^pf(?P<pf>{_NUM}?)-orientation-(?P<orientation>.+?)(?:-Lfib(?P<Lfib>\d+))?$",
    rf"^dr(?P<dr>{_NUM})$",
    rf"^rho(?P<rho>{_NUM}?)-drag(?P<drag>{_NUM}?)$",
    r"^sample (?P<sample>\d+)$",
    rf"^ks (?P<ks>{_NUM})$",
)]

def loadSimParams(folder):
    " the SimParams dictionary of a run folder, or None if there is none "
    files = sorted(glob.glob(os.path.join(folder, "SimParams_*.pkl")))
    if not files:
        return None
    with open(files[0], "rb") as fh:
        sp = pkl.load(fh)
    return sp if isinstance(sp, dict) else dict(zip(OLD_SIMPARAMS_ORDER, sp))

def readRun(folder):
    """
    What is known about one saved run: pf, orientation, Lfib, dr, sample, ks, frequency, T, rho, drag, kb, kbFactor,
    L, W, drRef, sim_params, settings and hash. Values that cannot be found are None.
    """
    info = {"dir": folder, "legacy": True, "hash": None, "pf": None, "orientation": None, "Lfib": None, "dr": None,
            "sample": None, "ks": None, "frequency_MHz": None, "T": None, "rho": None, "drag": None, "kb": None,
            "kbFactor": None, "L": None, "W": None, "drRef": None, "sim_params": None, "settings": None}

    " from the folder names "
    for part in os.path.normpath(folder).split(os.sep):
        for pattern in _PATH_PARTS:
            m = pattern.match(part)
            if m:
                for key, val in m.groupdict().items():
                    if val is None:
                        continue
                    info[key] = val if key in ("orientation", "hash") else int(val) if key in ("sample", "Lfib") else float(val)

    rec = readParams(folder)
    if rec is not None:
        st = rec["settings"] ; sp = rec["sim_params"]
        info.update({"legacy": False, "hash": rec["settings_hash"], "pf": rec["pf"], "orientation": rec["orientation"],
                     "Lfib": rec["Lfib"], "dr": rec["dr"], "sample": rec["sample"], "ks": rec["ks"],
                     "frequency_MHz": rec["frequency_MHz"], "T": sp["T"], "rho": sp["rho"], "drag": sp["drag"],
                     "kb": sp["kb"], "kbFactor": st.get("kbFactor"), "L": st["L"], "W": st["W"],
                     "drRef": st["drRef"], "sim_params": sp, "settings": st})
        return info

    sp = loadSimParams(folder)
    if sp is not None:
        info.update({"sim_params": sp, "ks": sp["ks"], "T": sp["T"], "rho": sp["rho"], "drag": sp["drag"], "kb": sp["kb"],
                     "kbFactor": sp["kb"]/sp["ks"]})
        info["frequency_MHz"] = float(f"{units.frequencyFromKs(sp['ks'], sp['T'])/1e6:.6g}")
    return info

def findRuns(resultsDir):
    " every finished run under resultsDir (a folder holding AllTimeNodesData_*.pkl), as readRun dictionaries "
    found = []
    for root, dirs, files in os.walk(resultsDir):
        dirs[:] = [d for d in dirs if d != "Images"]
        if any(f.startswith("AllTimeNodesData_") and f.endswith(".pkl") for f in files):
            found.append(readRun(root))
    return sorted(found, key=lambda r: r["dir"])
