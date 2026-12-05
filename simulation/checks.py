"""Sanity checks, so a bad setting stops the run at the start instead of hours later."""
import numpy as np
from .params import ksList, spongeWidth


def checkConfig(cfg):
    " checks that need only the config; raises ValueError listing every problem found "
    problems = []

    stepsPerPeriod = cfg.T/cfg.dt
    if abs(stepsPerPeriod - round(stepsPerPeriod)) > 1e-6:
        problems.append(f"T/dt = {stepsPerPeriod} must be a whole number")
    elif round(stepsPerPeriod) % cfg.framesPerPeriod != 0:
        problems.append(f"T/dt = {round(stepsPerPeriod)} is not divisible by framesPerPeriod = {cfg.framesPerPeriod}")

    if cfg.dr > cfg.lmin/4:
        problems.append(f"dr = {cfg.dr} is too coarse for lmin = {cfg.lmin}: need dr <= lmin/4")
    if cfg.fiberGen not in ("isotropic", "square"):
        problems.append(f"fiberGen = '{cfg.fiberGen}': use 'isotropic' or 'square'")
    if cfg.arfWaveform not in ("sin", "arf"):
        problems.append(f"arfWaveform = '{cfg.arfWaveform}': use 'sin' or 'arf'")
    for angle in cfg.orientations:
        if angle != "random" and not isinstance(angle, (int, float)):
            problems.append(f"orientation {angle!r}: use 'random' or an angle in degrees")
    for c in cfg.crossLinkDensities:
        if not 0 <= c <= 1:
            problems.append(f"crossLinkDensity {c} must be between 0 and 1")

    for f, ks in zip(cfg.frequenciesMHz, ksList(cfg)):
        sw = spongeWidth(cfg, ks)
        if 2*sw >= min(cfg.W, cfg.L):
            problems.append(f"at {f} MHz the sponge layers (2 x {sw:.3g}) don't fit in the sample (W = {cfg.W}, L = {cfg.L})")

    if problems:
        raise ValueError("Problems in the config:\n  - " + "\n  - ".join(problems))


def estimateMaxStableDt(fibers, segLengths, nodeLengths, boundaryNodes, crossLinkedPairs, simParams):
    """
    Rough upper limit on dt for this network. Each free node's highest vibration frequency is
    estimated from its stretching, bending and crosslink stiffness and its mass, using its
    shortest neighbouring segment. Nodes inserted at fiber crossings can be much closer
    together than dr, which is why this looks at the actual network.
    """
    ks = simParams["ks"] ; kb = simParams["kb"] ; kc = simParams["kc"] ; rho = simParams["rho"]
    Nnodes = len(nodeLengths)

    lshort = np.full(Nnodes, np.inf)
    for fib, seg in zip(fibers, segLengths):
        fib = np.asarray(fib) ; seg = np.asarray(seg)
        lshort[fib[:-1]] = np.minimum(lshort[fib[:-1]], seg)
        lshort[fib[1:]]  = np.minimum(lshort[fib[1:]],  seg)

    nLinks = np.zeros(Nnodes)
    if len(crossLinkedPairs) > 0:
        nLinks = np.bincount(np.asarray(crossLinkedPairs).ravel(), minlength=Nnodes)

    free = np.isnan(boundaryNodes) & np.isfinite(lshort) & (nodeLengths > 0)
    m = rho*nodeLengths[free] ; l = lshort[free]
    omega2 = 4*ks/(m*l) + 16*kb/(m*l**3) + 2*kc*nLinks[free]/m
    return 2.0/np.sqrt(omega2.max())


def checkTimeStep(dtMax, simParams):
    " stops if dt is above the estimated limit, warns if it is within a factor 2 of it "
    dt = simParams["dt"]
    if dt > dtMax:
        raise ValueError(f"dt = {dt:.3g} is above the estimated stability limit {dtMax:.3g} for Ks = {simParams['ks']:.4g}. "
                         f"Use dt <= {dtMax/2:.2g} in the config.")
    if dt > 0.5*dtMax:
        print(f"\t\t [ WARNING: dt = {dt:.3g} is close to the estimated stability limit {dtMax:.3g}; "
              f"check the results for blow-up or use dt <= {dtMax/2:.2g} ]")
    else:
        print(f"\t\t [ time step OK: dt = {dt:.3g}, estimated limit {dtMax:.3g} ]")
