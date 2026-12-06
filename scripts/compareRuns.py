"""
Compares the saved positions and velocities of two runs, e.g. the same case run on main and on a faster branch,
or with solver = "cpu" and solver = "gpu".

    python scripts/compareRuns.py "<run folder A>/sample 0" "<run folder B>/sample 0"

Prints for each array whether the two runs are bit-identical, and the largest difference relative to the largest
value. Exit code 0 if all arrays are bit-identical, 1 otherwise.
"""
import sys, os, glob
import pickle as pkl
import numpy as np

def load(folder):
    def one(prefix):
        files = glob.glob(os.path.join(folder, f"{prefix}_*.pkl"))
        if len(files) != 1:
            sys.exit(f"{folder}: expected one {prefix}_*.pkl, found {len(files)}")
        with open(files[0], "rb") as fh:
            return pkl.load(fh)
    xst, yst = one("AllTimeNodesData")
    vxt, vyt = one("AllTimeVelocityData")
    return {"x": xst, "y": yst, "vx": vxt, "vy": vyt}

if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    a, b = load(sys.argv[1]), load(sys.argv[2])
    allSame = True
    for k in a:
        A, B = np.asarray(a[k]), np.asarray(b[k])
        if A.shape != B.shape:
            print(f"{k:>2}: shapes differ, {A.shape} vs {B.shape}")
            allSame = False
            continue
        same = np.array_equal(A, B)
        allSame &= same
        scale = np.max(np.abs(A)) or 1.0
        print(f"{k:>2}: bit-identical = {same}, max |A-B| / max |A| = {np.max(np.abs(A - B))/scale:.3e}")
    sys.exit(0 if allSame else 1)
