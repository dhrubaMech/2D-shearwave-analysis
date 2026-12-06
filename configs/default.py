"""
Default settings for a sws2D run.  Start it with:   python run.py

This is the only file you normally need to edit. All values are dimensionless:
lengths are in units of Lc = 100 um, and the time unit depends on Ks.
docs/NON_DIMENSIONALIZATION.md explains how each value maps to a physical one.

To make a variant (e.g. a mesh study), don't copy this whole file: see configs/mesh_convergence.py.
"""
import numpy as np
from simulation import units


# ---------------- What to simulate ----------------
frequenciesMHz     = [1.0]              # push (ARF) frequencies in MHz; the study uses 0.5, 0.75, 1 and 2
crossLinkDensities = [0.075]              # fraction of fiber crossings that are crosslinked (0 to 1)
orientations       = ["random"]         # "random", or a mean fiber angle in degrees, e.g. [0, 45, 90]
Nsamp              = 1                 # number of random networks; sample i always uses random seed i
resultsDir         = "results/"   # where output folders are created


# ---------------- Mesh ----------------
dr    = 0.0075                           # node spacing along fibers; used so far: 0.0075, 0.005, 0.0025, 0.001, 0.0005
drRef = 0.0075                          # reference spacing that sets kc, f0 and lmin. Keep fixed when you change dr
lmin  = 4*drRef                         # fibers shorter than this are dropped, so the network is the same for every dr


# ---------------- Sample and fibers ----------------
scale    = 1
Domain   = 20*scale                     # size of the region fibers are deposited in
L        = 2.0*scale                    # sample length (y)
W        = 1.0*scale                    # sample width (x)
l0       = 10*scale                    # fiber length before cutting
fiberGen = "isotropic"                  # "isotropic" (fibers centred in a disk, no orientation bias) or "square" (original)

LfibRandom  = 100000                    # total deposited fiber length for "random" orientation; sets network density
LfibAligned = 100000                    # same, for an aligned orientation (a number in `orientations`)
thwAligned  = np.pi/20                  # spread of fiber angles for an aligned orientation


# ---------------- Fiber material ----------------
epm      = 10.0                         # FENE strain limit: springs stiffen sharply near this strain
kcFactor = 1.0                          # crosslink stiffness kc = kcFactor*Ks/drRef
kbFactor = units.bendingRatio()         # bending rigidity kb = kbFactor*Ks (EI). Default from the fibril geometry, see simulation/units.py;
                                        # to change kb, set a number here. It appears in the run folder name, so runs never overwrite each other
rho      = 10.0                          # fiber mass per length; 1 by the choice of units, don't change
drag     = 0.05                         # damping rate; 0 = dry network (no surrounding fluid)


# ---------------- Push (ARF) ----------------
f0Factor    = 0.01                    # peak push force per unit fiber length f0 = f0Factor*Ks/drRef
patchRadius = 0.05                     # radius of the pushed region at the sample centre
arfSigma    = patchRadius/2             # Gaussian width of the push; force is cut off beyond 3*arfSigma
arfWaveform = "sin"                     # "sin": push and pull at the push frequency
                                        # "arf": push only, (1 - cos)/2, which oscillates at twice the frequency
fcycle      = 3                         # number of push cycles; the run lasts 2*fcycle periods


# ---------------- Time stepping ----------------
T               = 10                    # push period in code units (with frequenciesMHz this sets Ks)
dt              = 1e-4                  # time step; finer dr needs smaller dt (run.py checks this for you)
framesPerPeriod = 50                    # saved frames per push period; T/dt must be divisible by it
imageEvery      = 1                     # PNG of the network every imageEvery-th saved frame (0 = no images); data are saved at every frame
solver          = "cpu"                 # "cpu" (numba, all cores) or "gpu" (CUDA, needs an NVIDIA GPU and requirements-gpu.txt)


# ---------------- Absorbing edges ----------------
csRatio = 0.005                         # ASSUMED shear wave speed / bar wave speed (~10 m/s), used to size the
                                        # sponge layers. Replace it with your measured value
