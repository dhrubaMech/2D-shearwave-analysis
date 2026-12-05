"""
Runs the shear wave simulations described by a config file.

    python run.py                     uses configs/default.py
    python run.py mesh_convergence    uses configs/mesh_convergence.py

Loops over crosslink density, orientation, sample and frequency. Each run gets its own folder:
    <resultsDir>/pf <density>/orientation <angle>/dr <dr>/sample <n>/ks <Ks>/
"""
import sys, os, time, importlib
import numpy as np
import pickle as pkl

from simulation.dropFibers import generateNetwork
from simulation.geomProps import getFiberSegmentLengths, identifyBoundaryNodes
from simulation.constitutiveModel import runSimulationParallel
from simulation.params import ksList, orientationParams, buildSimParams
from simulation.checks import checkConfig, estimateMaxStableDt, checkTimeStep
from simulation import units


def makeDIR(path):
    if not os.path.exists(path):
        os.makedirs(path)


if __name__ == "__main__":
    configName = sys.argv[1] if len(sys.argv) > 1 else "default"
    cfg = importlib.import_module(f"configs.{configName}")
    print(f"[ config: configs/{configName}.py ]")

    checkConfig(cfg)
    Ks = ksList(cfg)
    for f, ks in zip(cfg.frequenciesMHz, Ks):
        print(f"[ {f} MHz -> Ks = {ks:.4f}, time unit Tc = {units.timeScale(ks):.3g} s ]")

    dr = cfg.dr
    for crossLinkDens in cfg.crossLinkDensities:
        for angle in cfg.orientations:
            th0, thw, Lfib = orientationParams(cfg, angle)
            for samp in range(cfg.Nsamp):
                sampdir = cfg.resultsDir + f"pf{crossLinkDens}-orientation-{angle}-Lfib{int(Lfib)}/dr{dr}/rho{cfg.rho}-drag{cfg.drag}/sample {samp}/"
                makeDIR(sampdir)
                print(f"\n\t\t [ Sample no {samp} ]")

                " Generating network: same seed -> same network and crosslinks for every dr "
                np.random.seed(samp)
                (x0, y0, fibers, crossLinkedPairs, crossLinksLengths) = generateNetwork(
                    cfg.Domain, cfg.L, cfg.W, cfg.l0, th0, thw, Lfib, dr, crossLinkDens, cfg.scale, cfg.lmin, fiberGen=cfg.fiberGen)
                print(x0.shape, crossLinkedPairs.shape, len(fibers))

                " Fiber lengths and boundaries "
                (nodeLengths, segLengths) = getFiberSegmentLengths(x0, y0, fibers)
                boundaryNodes = identifyBoundaryNodes(x0, y0, cfg.L, cfg.W)

                for ks in Ks:
                    kdir = sampdir + f"ks {round(ks, 4)}"
                    makeDIR(kdir)
                    makeDIR(kdir + "/Images")
                    print(f"\t\t [ Ks : {ks:.4f} | FUSION : {crossLinkDens} | ORIENTATION : {angle} ]")

                    simParams = buildSimParams(cfg, ks)
                    dtMax = estimateMaxStableDt(fibers, segLengths, nodeLengths, boundaryNodes, crossLinkedPairs, simParams)
                    checkTimeStep(dtMax, simParams)

                    " saving network data and settings "
                    tag = f"Ks{round(ks, 4)}_Fusion{crossLinkDens}_{angle}Orientation"
                    fiberData = (x0, y0, fibers, segLengths, crossLinkedPairs, crossLinksLengths, nodeLengths, boundaryNodes)
                    pkl.dump((x0, y0, fibers, crossLinkedPairs, crossLinksLengths, nodeLengths, segLengths, boundaryNodes), open(kdir + f"/NetworkDataSample{samp}.pkl", "wb"))
                    pkl.dump(fiberData, open(kdir + f"/FiberData_{tag}_Sample{samp}.pkl", "wb"))
                    pkl.dump(simParams, open(kdir + f"/SimParams_{tag}_Sample{samp}.pkl", "wb"))

                    " main simulation "
                    ti = time.time()
                    vxt, vyt, xst, yst = runSimulationParallel(cfg.L, cfg.W, dr, fiberData, simParams, kdir)
                    print(f"[ Simulation complete for sample {samp} | Time elapsed :", np.round((time.time()-ti)/60, 4), "mins ] \n")

                    " saving positions and velocities at every saved frame "
                    pkl.dump((xst, yst), open(kdir + f"/AllTimeNodesData_{tag}_sample{samp}.pkl", "wb"))
                    pkl.dump((vxt, vyt), open(kdir + f"/AllTimeVelocityData_{tag}_sample{samp}.pkl", "wb"))
