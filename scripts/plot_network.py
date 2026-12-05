"""
Plots a saved network: fibers in black, crosslinks in red.

    python scripts/plot_network.py "results/MeshConvergence/pf 0.2/orientation random/dr 0.005/sample 0/ks 0.9615/NetworkDataSample0.pkl"
"""
import sys
import pickle as pkl
import matplotlib.pyplot as plt

if __name__ == "__main__":
    if len(sys.argv) < 2:
        print(__doc__)
        sys.exit()

    (x0, y0, fibers, crossLinkedPairs, crossLinksLengths, nodeLengths, segLengths, boundaryNodes) = pkl.load(open(sys.argv[1], "rb"))

    for fib in fibers:
        plt.plot(x0[fib], y0[fib], c="k", lw=0.5)
    for pair in crossLinkedPairs:
        plt.plot(x0[pair], y0[pair], "o", c="r", ms=1)
    plt.axis("equal")
    plt.title(f"{len(fibers)} fibers, {len(x0)} nodes, {len(crossLinkedPairs)} crosslinks")
    plt.show()
