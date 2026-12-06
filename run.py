"""
Runs the shear wave simulations described by a config file.

    python run.py                     uses configs/default.py
    python run.py mesh_convergence    uses configs/mesh_convergence.py
    python run.py --set frequenciesMHz=1,2 --set crossLinkDensities=0.1,0.2 --set drag=0.1
    python run.py --set Nsamp=4 --jobs 4      runs 4 samples at the same time, each in its own process

--set NAME=VALUE replaces a config setting for this run only. A setting that is a list in the config takes a comma
separated list (1,2 or random,45). Any other setting takes one value; given a comma separated list (--set drag=0.05,0.1)
it is swept: run.py runs once for every combination of the swept values. Settings derived from others in the config file
(lmin from drRef, arfSigma from patchRadius) are not recomputed, so set those too if you change their source.
The Makefile ("make run") uses this.

Loops over crosslink density, orientation, sample and frequency. Each run gets its own folder:
    <resultsDir>/<run name>/sample <n>/
The run name lists the parameters with their values on one line (f1MHz_pf0.075_orirandom_Lfib100000_dr0.0075_rho10_drag0.05_kb...)
and ends in a hash of all other settings, so a run with different settings never lands in (and overwrites) the folder
of an earlier one. params.json in each folder records all settings. See simulation/runs.py.
"""
import sys, os, time, importlib, ast, argparse, itertools, subprocess
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
import pickle as pkl

from simulation.dropFibers import generateNetwork
from simulation.geomProps import getFiberSegmentLengths, identifyBoundaryNodes
from simulation.constitutiveModel import runSimulationParallel
from simulation.params import ksList, orientationParams, buildSimParams
from simulation.checks import checkConfig, estimateMaxStableDt, checkTimeStep
from simulation import units, runs


def makeDIR(path):
    if not os.path.exists(path):
        os.makedirs(path)


def parseValue(text, current):
    " '1,2' -> [1, 2] if the config value is a list, '0.5' -> 0.5 otherwise; text that is not a Python literal stays a string "
    def one(token):
        try:
            return ast.literal_eval(token)
        except (ValueError, SyntaxError):
            return token
    if isinstance(current, (list, tuple)):
        return [one(t) for t in text.split(",") if t != ""]
    return one(text)


def loadConfig(configName, sets, verbose=True):
    " the config module with the --set replacements applied, and the settings to sweep "
    cfg = importlib.import_module(f"configs.{configName}")
    sweeps = {}                      # settings that are one value in the config but were given several (a,b,c)
    for item in sets:
        name, sep, text = item.partition("=")
        if not sep or not hasattr(cfg, name):
            sys.exit(f"--set {item}: expected NAME=VALUE with NAME a setting in configs/{configName}.py")
        if not isinstance(getattr(cfg, name), (list, tuple)) and "," in text:
            sweeps[name] = [t for t in text.split(",") if t != ""]
            continue
        setattr(cfg, name, parseValue(text, getattr(cfg, name)))
        if verbose:
            print(f"[ --set {name} = {getattr(cfg, name)!r} ]")
    return cfg, sweeps


def pickSolver(name):
    " the solver function for the config setting solver; the GPU one is imported only when asked for "
    if name == "gpu":
        from simulation.gpuSolver import runSimulationGPU
        return runSimulationGPU
    if name == "cpu":
        return runSimulationParallel
    sys.exit(f"solver = {name!r}: use 'cpu' or 'gpu'")


def runSample(configName, sets, crossLinkDens, angle, samp):
    " one network sample at every frequency; runs in its own process when --jobs > 1 "
    cfg, _ = loadConfig(configName, sets, verbose=False)
    solverName = getattr(cfg, "solver", "cpu")
    runSolver = pickSolver(solverName)
    Ks = ksList(cfg)
    dr = cfg.dr
    th0, thw, Lfib = orientationParams(cfg, angle)
    print(f"\n\t\t [ Sample no {samp} | pf {crossLinkDens} | orientation {angle} ]")

    " Generating network: same seed -> same network and crosslinks for every dr "
    np.random.seed(samp)
    (x0, y0, fibers, crossLinkedPairs, crossLinksLengths) = generateNetwork(
        cfg.Domain, cfg.L, cfg.W, cfg.l0, th0, thw, Lfib, dr, crossLinkDens, cfg.scale, cfg.lmin, fiberGen=cfg.fiberGen)
    print(x0.shape, crossLinkedPairs.shape, len(fibers))

    " Fiber lengths and boundaries "
    (nodeLengths, segLengths) = getFiberSegmentLengths(x0, y0, fibers)
    boundaryNodes = identifyBoundaryNodes(x0, y0, cfg.L, cfg.W)

    for freqMHz, ks in zip(cfg.frequenciesMHz, Ks):
        kdir = runs.runDir(cfg, crossLinkDens, angle, dr, samp, freqMHz)
        makeDIR(os.path.join(kdir, "Images"))
        earlier = runs.readParams(kdir)
        if earlier is not None:
            print(f"\t\t [ {kdir} already holds a run with these settings (status: {earlier['status']}); it will be rewritten ]")
        print(f"\t\t [ Ks : {ks:.4f} | FUSION : {crossLinkDens} | ORIENTATION : {angle} ]")
        print(f"\t\t [ run folder: {kdir} ]")

        simParams = buildSimParams(cfg, ks)
        dtMax = estimateMaxStableDt(fibers, segLengths, nodeLengths, boundaryNodes, crossLinkedPairs, simParams)
        checkTimeStep(dtMax, simParams)

        " saving network data and settings "
        tag = f"Ks{round(ks, 4)}_Fusion{crossLinkDens}_{angle}Orientation"
        fiberData = (x0, y0, fibers, segLengths, crossLinkedPairs, crossLinksLengths, nodeLengths, boundaryNodes)
        pkl.dump((x0, y0, fibers, crossLinkedPairs, crossLinksLengths, nodeLengths, segLengths, boundaryNodes), open(os.path.join(kdir, f"NetworkDataSample{samp}.pkl"), "wb"))
        pkl.dump(fiberData, open(os.path.join(kdir, f"FiberData_{tag}_Sample{samp}.pkl"), "wb"))
        pkl.dump(simParams, open(os.path.join(kdir, f"SimParams_{tag}_Sample{samp}.pkl"), "wb"))
        runs.writeParams(kdir, runs.describe(
            cfg, configName, crossLinkDens, angle, dr, samp, ks, freqMHz, simParams,
            extra={"network": {"nodes": int(len(x0)), "fibers": len(fibers), "crosslinks": int(len(crossLinkedPairs))},
                   "dt_max_estimate": float(dtMax), "solver": solverName}))

        " main simulation "
        ti = time.time()
        vxt, vyt, xst, yst = runSolver(cfg.L, cfg.W, dr, fiberData, simParams, kdir, imageEvery=getattr(cfg, "imageEvery", 1))
        minutes = (time.time()-ti)/60
        print(f"[ Simulation complete for sample {samp} | Time elapsed :", np.round(minutes, 4), "mins ] \n")

        " saving positions and velocities at every saved frame "
        pkl.dump((xst, yst), open(os.path.join(kdir, f"AllTimeNodesData_{tag}_sample{samp}.pkl"), "wb"))
        pkl.dump((vxt, vyt), open(os.path.join(kdir, f"AllTimeVelocityData_{tag}_sample{samp}.pkl"), "wb"))
        runs.finishRun(kdir, minutes)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Runs the shear wave simulations described by a config file.")
    parser.add_argument("config", nargs="?", default="default", help="name of the file in configs/ (default: default)")
    parser.add_argument("--set", action="append", default=[], metavar="NAME=VALUE", help="replace a config setting for this run; can be repeated")
    parser.add_argument("--jobs", type=int, default=1, help="number of samples run at the same time, each in its own process (default: 1)")
    args = parser.parse_args()

    configName = args.config
    print(f"[ config: configs/{configName}.py ]")
    cfg, sweeps = loadConfig(configName, args.set)

    if sweeps:
        " one run.py call for every combination of the swept values, each with one value of each "
        plain = [item for item in args.set if item.partition("=")[0] not in sweeps]
        combos = list(itertools.product(*sweeps.values()))
        for i, combo in enumerate(combos, 1):
            pairs = [f"{n}={v}" for n, v in zip(sweeps, combo)]
            print(f"\n[ sweep {i}/{len(combos)}: {' '.join(pairs)} ]")
            cmd = [sys.executable, os.path.abspath(__file__), configName, "--jobs", str(args.jobs)]
            for item in plain + pairs:
                cmd += ["--set", item]
            subprocess.run(cmd, check=True)
        sys.exit(0)

    checkConfig(cfg)
    pickSolver(getattr(cfg, "solver", "cpu"))
    Ks = ksList(cfg)
    for f, ks in zip(cfg.frequenciesMHz, Ks):
        print(f"[ {f} MHz -> Ks = {ks:.4f}, time unit Tc = {units.timeScale(ks):.3g} s ]")

    tasks = [(crossLinkDens, angle, samp) for crossLinkDens in cfg.crossLinkDensities
             for angle in cfg.orientations for samp in range(cfg.Nsamp)]
    jobs = max(1, min(args.jobs, len(tasks)))
    if jobs == 1:
        for task in tasks:
            runSample(configName, args.set, *task)
    else:
        " the cores are shared out between the processes; each process reads NUMBA_NUM_THREADS when it starts "
        if "NUMBA_NUM_THREADS" not in os.environ:
            os.environ["NUMBA_NUM_THREADS"] = str(max(1, (os.cpu_count() or 1)//jobs))
        print(f"[ {len(tasks)} samples, {jobs} at a time, {os.environ['NUMBA_NUM_THREADS']} threads each ]")
        with ProcessPoolExecutor(max_workers=jobs) as pool:
            futures = {pool.submit(runSample, configName, args.set, *task): task for task in tasks}
            failed = []
            for fut in as_completed(futures):
                try:
                    fut.result()
                except Exception as err:
                    failed.append(futures[fut])
                    print(f"[ sample {futures[fut]} failed: {err!r} ]")
        if failed:
            sys.exit(f"{len(failed)} of {len(tasks)} samples failed: {failed}")
