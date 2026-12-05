"""
Example variant: a finer mesh.  Start it with:   python run.py mesh_convergence

Everything is taken from default.py; only the lines below change.
Copy this file to make your own variant, and override only what you need.
Some defaults are computed from others (lmin from drRef, arfSigma from patchRadius):
if you override the first, override the second too.
"""
from configs.default import *

dr = 0.001                              # finer node spacing
dt = 1e-5                               # a finer mesh needs a smaller time step
resultsDir = "results/MeshConvergence/"
