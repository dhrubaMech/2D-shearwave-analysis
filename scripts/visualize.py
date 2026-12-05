"""
Debug plots for runs that are already saved in resultsDir (from configs/default.py, or --config NAME).
It only reads the saved .pkl files; it doesn't run or change any simulation.

Choose what to show (any combination):
  --network      fibers of the sample, with the clamped boundary nodes
  --arf          where the push acts: patch radius, Gaussian width, 3-sigma cut-off and the pushed nodes
  --force        push force on each node, and force per length against distance from the centre
  --waveform     push strength over time
  --crosslinks   crosslinks on the fibers, crosslinks per fiber, and spacing along fibers
  --sponge       drag on each node from the absorbing edge layers
  --all          all of the above

Choose which run (default: the first one found):
  --list                       list the saved runs and exit
  --pf 0.2 --orientation random --dr 0.005 --sample 0 --ks 0.9615
  --run "<path to a ks folder>"

Other options:
  --config NAME  config whose resultsDir is searched (default: default)
  --zoom         zoom in on the push region
  --save         save PNGs to <run>/Images/debug_<view>.png instead of opening windows

Examples (from the sws2D folder):
  python scripts/visualize.py --list
  python scripts/visualize.py --arf --force --sample 0
  python scripts/visualize.py --all --save
"""
import os, sys, glob, argparse, importlib, shutil
import pickle as pkl
import numpy as np
import matplotlib.pyplot as plt
from matplotlib import rc
from matplotlib.collections import LineCollection

" plot style "
tickFontSize = 14
labelSize    = 17
plt.rcParams["font.family"]      = "serif"
plt.rcParams["font.serif"]       = ["STIXGeneral", "DejaVu Serif"]
plt.rcParams["mathtext.fontset"] = "stix"
plt.rcParams.update({
    "axes.labelsize"   : labelSize,
    "axes.titlesize"   : labelSize,
    "figure.titlesize" : labelSize + 1,
    "xtick.labelsize"  : tickFontSize,
    "ytick.labelsize"  : tickFontSize,
    "legend.fontsize"  : tickFontSize - 2,
    "legend.framealpha": 0.9,
    "xtick.direction"  : "in",
    "ytick.direction"  : "in",
    "axes.linewidth"   : 1.0,
    "savefig.bbox"     : "tight",
})
if shutil.which("latex"):
    rc('text', usetex=True)
else:
    print("[ LaTeX not found: using matplotlib's STIX serif fonts instead of usetex ]")

UM = r"$\mu$m"

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from simulation import units
from simulation import runs as runLayout            # not "runs": the main block uses that name for its list of folders

VIEWS     = ["network", "arf", "force", "waveform", "crosslinks", "sponge"]
SELECTORS = ["pf", "orientation", "dr", "sample", "ks"]   # folder name prefixes, e.g. "dr 0.005"

" order of the old tuple-style SimParams files written by legacy/main.py "
OLD_SIMPARAMS_ORDER = ["ks","kb","epm","drag","Nt","dt","T","saveFreq","f0","fcycle","kc","rho",
                       "spongeWidth","spongeDragMax","patchRadius","arfSigma","arfWaveform"]


# ---------------- finding and loading runs ----------------

def findRuns(resultsDir):
    " every folder that contains a saved network "
    runs = []
    for root, dirs, files in os.walk(resultsDir):
        if any(f.startswith("NetworkDataSample") and f.endswith(".pkl") for f in files):
            runs.append(root)
    return sorted(runs)

def runLabels(runDir):
    " {'pf': '0.2', 'orientation': 'random', 'dr': '0.005', 'sample': '0', 'ks': '0.9615'}, read with simulation/runs.py "
    info = runLayout.readRun(runDir)
    labels = {key: str(info[key]) for key in SELECTORS if info[key] is not None}
    if info["ks"] is not None:
        labels["ks"] = str(round(info["ks"], 4))        # as in the folder name
    return labels

def sameValue(have, want):
    try:
        return abs(float(have) - float(want)) <= 1e-6*max(1.0, abs(float(want)))
    except ValueError:
        return have == want

def matchesSelectors(runDir, args):
    labels = runLabels(runDir)
    for key in SELECTORS:
        want = getattr(args, key)
        if want is not None and not (key in labels and sameValue(labels[key], want)):
            return False
    return True

def loadRun(runDir, cfg):
    netFile = sorted(glob.glob(os.path.join(runDir, "NetworkDataSample*.pkl")))[0]
    (x0, y0, fibers, crossLinkedPairs, crossLinksLengths, nodeLengths, segLengths, boundaryNodes) = pkl.load(open(netFile, "rb"))

    sp = {}
    spFiles = sorted(glob.glob(os.path.join(runDir, "SimParams_*.pkl")))
    if spFiles:
        sp = pkl.load(open(spFiles[0], "rb"))
        if not isinstance(sp, dict):
            sp = dict(zip(OLD_SIMPARAMS_ORDER, sp))

    " values missing from older SimParams files fall back to the config, and are reported "
    ks = sp.get("ks", float(runLabels(runDir).get("ks", "nan")))
    fallback = {"T": cfg.T, "dt": cfg.dt, "fcycle": cfg.fcycle, "arfWaveform": cfg.arfWaveform,
                "patchRadius": cfg.patchRadius, "arfSigma": cfg.arfSigma, "f0": cfg.f0Factor*ks/cfg.drRef,
                "drag": cfg.drag, "spongeWidth": cfg.T*cfg.csRatio*np.sqrt(ks), "spongeDragMax": 14.0/cfg.T}
    missing = [k for k in fallback if k not in sp]
    if missing:
        print(f"[ not in SimParams, taken from the config instead: {', '.join(missing)} ]")
    params = {**fallback, **sp, "ks": ks}

    fibers = [np.asarray(f) for f in fibers]
    return {"dir": runDir, "x0": np.asarray(x0), "y0": np.asarray(y0), "fibers": fibers,
            "pairs": np.asarray(crossLinkedPairs, dtype=int).reshape(-1, 2), "nodeLengths": np.asarray(nodeLengths),
            "segLengths": segLengths, "boundaryNodes": np.asarray(boundaryNodes, dtype=float),
            "W": np.max(x0), "L": np.max(y0), "p": params}


# ---------------- quantities, computed the same way as in simulation/constitutiveModel.py ----------------

def arfNodeForce(run):
    " push amplitude on each node: f0 x Gaussian of distance to the centre x node length, 0 beyond 3 sigma "
    p = run["p"]
    r = np.sqrt((run["x0"] - run["W"]/2)**2 + (run["y0"] - run["L"]/2)**2)
    return r, p["f0"]*np.exp(-0.5*(r/p["arfSigma"])**2)*(r < 3*p["arfSigma"])*run["nodeLengths"]

def arfTimeFactor(ni, p):
    active = ni < p["fcycle"]*p["T"]/p["dt"]
    if p["arfWaveform"] == "sin":
        value = np.sin(2*np.pi*ni*p["dt"]/p["T"])
    else:
        value = 0.5*(1.0 - np.cos(4*np.pi*ni*p["dt"]/p["T"]))
    return value*active

def spongeDrag(run):
    p = run["p"] ; x = run["x0"] ; y = run["y0"] ; W = run["W"] ; L = run["L"]
    edgeDist = np.minimum(np.minimum(x, W - x), np.minimum(y, L - y))
    depth = np.clip(1.0 - edgeDist/p["spongeWidth"], 0.0, 1.0)
    return p["drag"] + p["spongeDragMax"]*depth**2


# ---------------- drawing helpers ----------------

def drawFibers(ax, run, color="0.6", lw=0.3, colors=None):
    segs = [np.column_stack((run["x0"][f], run["y0"][f])) for f in run["fibers"]]
    ax.add_collection(LineCollection(segs, colors=colors if colors is not None else color, linewidths=lw))
    ax.set_xlim(0, run["W"]) ; ax.set_ylim(0, run["L"])
    ax.set_aspect("equal")
    ax.set_xlabel(r"$x$ (units of $L_c$ = 100 " + UM + ")") ; ax.set_ylabel(r"$y$")

def zoomOnPush(ax, run, factor=1.5):
    p = run["p"]
    half = factor*max(p["patchRadius"], 3*p["arfSigma"])
    ax.set_xlim(run["W"]/2 - half, run["W"]/2 + half)
    ax.set_ylim(run["L"]/2 - half, run["L"]/2 + half)

def circle(ax, radius, run, **kw):
    ax.add_patch(plt.Circle((run["W"]/2, run["L"]/2), radius, fill=False, **kw))

def um(length):
    " code length -> micrometres "
    return length*units.Lc*1e6


# ---------------- views ----------------

def viewNetwork(run, args):
    fig, ax = plt.subplots(figsize=(7, 10))
    drawFibers(ax, run, color="k", lw=0.3)
    b = ~np.isnan(run["boundaryNodes"])
    ax.plot(run["x0"][b], run["y0"][b], "o", c="tab:blue", ms=3, label=f"clamped boundary nodes ({b.sum()})")
    ax.legend(loc="upper right")
    ax.set_title(f"{len(run['fibers'])} fibers, {len(run['x0'])} nodes\n"
                 rf"sample {run['W']:.3g} $\times$ {run['L']:.3g} = {um(run['W']):.0f} $\times$ {um(run['L']):.0f} " + UM)
    if args.zoom: zoomOnPush(ax, run)
    return fig

def viewArf(run, args):
    p = run["p"]
    r, force = arfNodeForce(run)
    pushed = force > 0
    fig, ax = plt.subplots(figsize=(7, 10))
    drawFibers(ax, run)
    ax.plot(run["x0"][pushed], run["y0"][pushed], "o", c="tab:red", ms=2, label=f"pushed nodes ({pushed.sum()})")
    circle(ax, p["arfSigma"], run, ls=":", ec="k", lw=1.5, label=rf"$\sigma$ = {p['arfSigma']:.3g} ({um(p['arfSigma']):.1f} " + UM + ")")
    circle(ax, p["patchRadius"], run, ls="--", ec="tab:blue", lw=1.5, label=f"patch radius = {p['patchRadius']:.3g} ({um(p['patchRadius']):.1f} " + UM + ")")
    circle(ax, 3*p["arfSigma"], run, ls="-", ec="tab:red", lw=1.5, label=rf"cut-off $3\sigma$ = {3*p['arfSigma']:.3g} ({um(3*p['arfSigma']):.1f} " + UM + ")")
    ax.legend(loc="upper right")
    ax.set_title("Push (ARF) region")
    if args.zoom: zoomOnPush(ax, run)
    return fig

def viewForce(run, args):
    p = run["p"] ; ks = p["ks"]
    r, force = arfNodeForce(run)
    pushed = force > 0
    Fc = units.forceScale(ks)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15, 6.5))
    drawFibers(ax1, run, lw=0.3)
    sc = ax1.scatter(run["x0"][pushed], run["y0"][pushed], c=force[pushed], s=6, cmap="viridis")
    fig.colorbar(sc, ax=ax1, label="push amplitude on node (code units)")
    zoomOnPush(ax1, run, factor=1.2)
    ax1.set_title(f"Force per node: {pushed.sum()} nodes\n"
                  f"total {force.sum():.4g} = {force.sum()*Fc:.3g} N (peak)")

    perLength = np.where(run["nodeLengths"] > 0, force/np.where(run["nodeLengths"] > 0, run["nodeLengths"], 1), 0)
    rr = np.linspace(0, 3.5*p["arfSigma"], 300)
    ax2.plot(r[pushed], perLength[pushed], ".", ms=3, c="tab:green", label="nodes (force / node length)")
    ax2.plot(rr, p["f0"]*np.exp(-0.5*(rr/p["arfSigma"])**2)*(rr < 3*p["arfSigma"]), "k-", lw=1.5, label="intended profile")
    ax2.axvline(p["patchRadius"], ls="--", c="tab:blue", lw=1.5, label="patch radius")
    ax2.axvline(3*p["arfSigma"], ls="-", c="tab:red", lw=1.5, label=r"cut-off $3\sigma$")
    ax2.set_xlabel("distance from sample centre (code units)")
    ax2.set_ylabel("force per fiber length (code units)")
    ax2.set_title(f"$f_0$ = {p['f0']:.4g} = {p['f0']*Fc/units.Lc:.3g} N/m\n(peak load per fiber length)")
    ax2.legend()
    fig.tight_layout()
    return fig

def viewWaveform(run, args):
    p = run["p"] ; ks = p["ks"]
    Nt = int(round(2*p["fcycle"]*p["T"]/p["dt"]))
    ni = np.linspace(0, Nt, 4000).astype(int)
    t = ni*p["dt"]
    Tc_us = units.timeScale(ks)*1e6

    fig, ax = plt.subplots(figsize=(11, 5))
    ax.plot(t, arfTimeFactor(ni, p), "k-", lw=1.2)
    ax.axvline(p["fcycle"]*p["T"], ls="--", c="tab:red", lw=1.5, label=f"push ends after {p['fcycle']} periods")
    ax.set_xlabel("time (code units)") ; ax.set_ylabel("push multiplier")
    top = ax.secondary_xaxis("top", functions=(lambda x: x*Tc_us, lambda x: x/Tc_us))
    top.set_xlabel(r"time ($\mu$s)")
    top.tick_params(labelsize=tickFontSize)
    f = units.frequencyFromKs(ks, p["T"])
    ax.set_title(f"waveform: {p['arfWaveform']},  $T$ = {p['T']},  {f/1e6:.3g} MHz  ($K_s$ = {ks:.4g})", pad=15)
    ax.legend(loc="upper right")
    fig.tight_layout()
    return fig

def viewCrosslinks(run, args):
    pairs = run["pairs"] ; fibers = run["fibers"]
    fig, axs = plt.subplots(1, 3, figsize=(19, 7), gridspec_kw={"width_ratios": [1.2, 1, 1]})

    colors = plt.cm.tab20(np.arange(len(fibers)) % 20)
    drawFibers(axs[0], run, colors=colors, lw=0.6)
    if len(pairs) > 0:
        axs[0].plot(run["x0"][pairs[:, 0]], run["y0"][pairs[:, 0]], "o", c="k", ms=2, label=f"crosslinks ({len(pairs)})")
        axs[0].legend(loc="upper right")
    axs[0].set_title("Fibers (one colour each)\nand crosslinks")
    if args.zoom: zoomOnPush(axs[0], run)

    if len(pairs) == 0:
        for ax in axs[1:]:
            ax.text(0.5, 0.5, "no crosslinks in this run", ha="center", transform=ax.transAxes)
        return fig

    linked = np.zeros(len(run["x0"]), dtype=bool)
    linked[pairs.ravel()] = True
    perFiber = [] ; spacing = []
    for fib, seg in zip(fibers, run["segLengths"]):
        s = np.concatenate(([0.0], np.cumsum(seg)))
        m = linked[fib]
        perFiber.append(m.sum())
        spacing += np.diff(s[m]).tolist()

    axs[1].hist(perFiber, bins=np.arange(max(perFiber) + 2) - 0.5, color="tab:blue", edgecolor="k", lw=0.5)
    axs[1].set_xlabel("crosslinks on a fiber") ; axs[1].set_ylabel("number of fibers")
    axs[1].set_title(f"mean {np.mean(perFiber):.2f} per fiber")

    if spacing:
        axs[2].hist(spacing, bins=40, color="tab:orange", edgecolor="k", lw=0.5)
        axs[2].axvline(np.mean(spacing), c="k", ls="--", lw=1.5, label=f"mean {np.mean(spacing):.3g} ({um(np.mean(spacing)):.2f} " + UM + ")")
        axs[2].legend()
    axs[2].set_xlabel("spacing along a fiber (code units)")
    axs[2].set_ylabel("count")
    axs[2].set_title("distance between neighbouring\ncrosslinks on a fiber")

    fig.suptitle(f"{len(pairs)} crosslinks on {len(fibers)} fibers")
    fig.tight_layout()
    return fig

def viewSponge(run, args):
    p = run["p"]
    drag = spongeDrag(run)
    fig, ax = plt.subplots(figsize=(7.5, 10))
    drawFibers(ax, run, lw=0.2)
    sc = ax.scatter(run["x0"], run["y0"], c=drag, s=1.5, cmap="magma_r")
    fig.colorbar(sc, ax=ax, label="drag rate on node")
    ax.set_title(f"Absorbing edges: width {p['spongeWidth']:.3g} ({um(p['spongeWidth']):.1f} " + UM + ")\n"
                 f"drag {p['drag']:.3g} inside, up to {p['drag'] + p['spongeDragMax']:.3g} at the edges")
    return fig


VIEW_FUNCTIONS = {"network": viewNetwork, "arf": viewArf, "force": viewForce,
                  "waveform": viewWaveform, "crosslinks": viewCrosslinks, "sponge": viewSponge}


# ---------------- main ----------------

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for v in VIEWS:
        parser.add_argument(f"--{v}", action="store_true", help=argparse.SUPPRESS)
    parser.add_argument("--all", action="store_true", help=argparse.SUPPRESS)
    for key in SELECTORS:
        parser.add_argument(f"--{key}", default=None, help=argparse.SUPPRESS)
    parser.add_argument("--run", default=None, help=argparse.SUPPRESS)
    parser.add_argument("--list", action="store_true", help=argparse.SUPPRESS)
    parser.add_argument("--config", default="default", help=argparse.SUPPRESS)
    parser.add_argument("--zoom", action="store_true", help=argparse.SUPPRESS)
    parser.add_argument("--save", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()

    cfg = importlib.import_module(f"configs.{args.config}")
    resultsDir = os.path.join(ROOT, cfg.resultsDir)

    if args.run:
        runs = [args.run]
    else:
        runs = findRuns(resultsDir)
        if not runs:
            print(f"No saved runs found in {resultsDir}. Run  python run.py  first.")
            sys.exit(1)

    if args.list:
        print(f"Saved runs in {resultsDir}:")
        for r in runs:
            print("  ", os.path.relpath(r, resultsDir))
        sys.exit()

    views = VIEWS if args.all else [v for v in VIEWS if getattr(args, v)]
    if not views:
        parser.print_help()
        sys.exit()

    matching = [r for r in runs if matchesSelectors(r, args)]
    if not matching:
        print("No saved run matches those options. Available runs:")
        for r in runs:
            print("  ", os.path.relpath(r, resultsDir))
        sys.exit(1)
    if len(matching) > 1:
        print(f"{len(matching)} runs match; showing the first. Narrow it down with --pf --orientation --dr --sample --ks.")

    runDir = matching[0]
    print(f"[ run: {runDir} ]")
    run = loadRun(runDir, cfg)
    p = run["p"]
    print(f"[ Ks = {p['ks']:.4g} | f0 = {p['f0']:.4g} | arfSigma = {p['arfSigma']:.4g} | patchRadius = {p['patchRadius']:.4g} | "
          f"waveform = {p['arfWaveform']} | sample {run['W']:.3g} x {run['L']:.3g} ]")

    for v in views:
        fig = VIEW_FUNCTIONS[v](run, args)
        if args.save:
            os.makedirs(os.path.join(runDir, "Images"), exist_ok=True)
            out = os.path.join(runDir, "Images", f"debug_{v}.png")
            fig.savefig(out, dpi=200)
            plt.close(fig)
            print(f"[ saved {out} ]")
    if not args.save:
        plt.show()

