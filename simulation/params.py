"""Turns the settings in a config file into the values the network generator and solver use."""
import numpy as np
from . import units


def ksList(cfg):
    " Ks for each frequency in cfg.frequenciesMHz, at push period cfg.T "
    return [units.ksFromFrequency(f*1e6, cfg.T) for f in cfg.frequenciesMHz]

def orientationParams(cfg, angle):
    " (mean angle th0, spread thw, total fiber length Lfib) for one entry of cfg.orientations "
    if angle == "random":
        return 45*np.pi/180, 10*np.pi, cfg.LfibRandom
    return angle*np.pi/180, cfg.thwAligned, cfg.LfibAligned

def spongeWidth(cfg, ks):
    " sponge thickness = one shear wavelength, from the assumed wave speed ratio csRatio "
    return cfg.T*cfg.csRatio*np.sqrt(ks)

def buildSimParams(cfg, ks):
    " all solver inputs for one Ks, by name "
    stepsPerPeriod = int(round(cfg.T/cfg.dt))
    return {
        "ks"           : ks,
        "kb"           : cfg.kbFactor*ks,                   # bending rigidity EI (per-hinge constant is kb/hinge length)
        "epm"          : cfg.epm,
        "drag"         : cfg.drag,
        "Nt"           : int(round(2*cfg.fcycle*cfg.T/cfg.dt)),   # total number of steps
        "dt"           : cfg.dt,
        "T"            : cfg.T,
        "saveFreq"     : stepsPerPeriod//cfg.framesPerPeriod,    # frame k is at time k*saveFreq*dt
        "f0"           : cfg.f0Factor*ks/cfg.drRef,           # peak push force per unit fiber length
        "fcycle"       : cfg.fcycle,
        "kc"           : cfg.kcFactor*ks/cfg.drRef,           # crosslink spring stiffness
        "rho"          : cfg.rho,
        "spongeWidth"  : spongeWidth(cfg, ks),
        "spongeDragMax": 14.0/cfg.T,                          # ~99% amplitude loss over a round trip through the sponge
        "patchRadius"  : cfg.patchRadius,
        "arfSigma"     : cfg.arfSigma,
        "arfWaveform"  : cfg.arfWaveform,
    }
