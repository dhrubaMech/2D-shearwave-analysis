"""Characteristic values and conversions between code (dimensionless) and physical units.

See docs/NON_DIMENSIONALIZATION.md for the reasoning behind each formula.
"""
import numpy as np

" characteristic values chosen for this study "
Lc          = 100e-6                    # reference length: length of a collagen fibril [m]
rhoMaterial = 1300.0                    # fibril density [kg/m^3]
d           = 0.4e-6                    # fibril diameter [m]
E           = 5e9                       # Young's modulus [Pa]

" derived values "
A    = np.pi*(d/2)**2                   # cross-section area [m^2]
mc   = rhoMaterial*A*Lc                 # reference mass: mass of one Lc of fibril [kg]
cBar = np.sqrt(E/rhoMaterial)           # bar wave speed [m/s]
T0   = Lc/cBar                          # time unit at Ks = 1 [s]


def bendingRatio():
    " I/(A*Lc^2) = d^2/(16*Lc^2); the code's bending rigidity is kb = bendingRatio()*Ks "
    #return d**2/(16*Lc**2)
    return d**2/(30*Lc**2)

def ksFromFrequency(f, T):
    " Ks that makes a push of period T (code units) correspond to frequency f [Hz] "
    return (1.0/(f*T*T0))**2

def frequencyFromKs(ks, T):
    " physical frequency [Hz] of a push of period T (code units) "
    return 1.0/(T*timeScale(ks))

def timeScale(ks):
    " Tc [s]: multiply a code time by this to get seconds "
    return np.sqrt(ks)*T0

def velocityScale(ks):
    " Lc/Tc [m/s]: multiply a code velocity by this to get m/s "
    return Lc/timeScale(ks)

def forceScale(ks):
    " Fc = mc*Lc/Tc^2 [N]: multiply a code force by this to get newtons "
    return mc*Lc/timeScale(ks)**2
