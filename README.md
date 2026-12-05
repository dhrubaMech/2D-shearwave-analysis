# sws2D: Shear Wave Simulation in 2D Fiber Networks

This code simulates a shear wave travelling through a 2D network of collagen-like fibers. A random fiber network is generated, cut to a rectangular sample and turned into a mass-spring model. A push at the sample's centre, standing in for the acoustic radiation force (ARF) of a HIFU transducer, launches the wave. Node positions and velocities are saved over time, so the wave speed can be measured afterwards.

All values in the code are dimensionless. [docs/NON_DIMENSIONALIZATION.md](docs/NON_DIMENSIONALIZATION.md) explains the units, lists the characteristic values used (`Lc = 100 µm`, `ρ = 1300 kg/m³`, `d = 0.4 µm`, `E = 5 GPa`), and shows how to convert any result to physical units.

---

## Quick start

1. Install Python 3, then the packages:
   ```
   pip install -r requirements.txt
   ```
2. Open `configs/default.py` and set what you want to simulate. Every setting has a comment explaining it.
3. From the `sws2D` folder, run:
   ```
   python run.py
   ```

Before the slow part starts, `run.py` checks the settings and stops with a clear message if something is wrong. It also estimates whether the time step is small enough for the generated network.

---

## Project layout

```
sws2D/
├── run.py              <- start here: runs the simulations
├── configs/            <- settings: the only place you normally edit
│   ├── default.py
│   └── mesh_convergence.py
├── simulation/         <- the simulation code itself
├── scripts/            <- tools for saved results, e.g. visualize.py for debug plots
├── docs/               <- background documents
├── legacy/             <- the old main.py, kept for reference
└── results/            <- output (created on the first run)
```

As a new user you only need `run.py` and `configs/`. The `simulation/` folder contains:

| File | What it does |
|---|---|
| `dropFibers.py` | Generates the network: drops fibers, cuts the sample, cleans and discretizes it. Two generators: `"isotropic"` (default) and `"square"` (original) |
| `splitSample.py` | Cuts the deposited network down to the `W × L` sample |
| `fiberDiscretize.py` | Splits fibers into nodes about `dr` apart and places crosslinks where fibers cross |
| `geomProps.py` | Geometry helpers: segment lengths, boundary nodes, fiber crossings |
| `constitutiveModel.py` | The solver: stretching, bending and crosslink forces, drag, absorbing edges and the push |
| `params.py` | Turns config settings into solver inputs (e.g. `kb`, `kc` and `f0` from `Ks`) |
| `units.py` | Characteristic values and conversions: frequency ↔ `Ks`, code units ↔ physical units |
| `checks.py` | Setting checks and the time step estimate |

---

## Configs

A config is a plain Python file of settings. `python run.py` uses `configs/default.py`. To run a variant, give its name:

```
python run.py mesh_convergence
```

To make your own variant, copy `configs/mesh_convergence.py` and change the lines you need. It loads everything from `default.py` and overrides only what it lists, so variants stay short and the defaults live in one place.

The settings you'll change most often:

| Setting | Meaning |
|---|---|
| `frequenciesMHz` | Push frequencies. The study uses 0.5, 0.75, 1 and 2 MHz; `Ks` is computed from these |
| `crossLinkDensities` | Fraction of fiber crossings that are crosslinked |
| `orientations` | `"random"`, or a mean fiber angle in degrees |
| `Nsamp` | Number of random networks. Sample `i` always uses random seed `i`, so it is repeatable |
| `dr`, `dt` | Node spacing and time step. A finer `dr` needs a smaller `dt` |
| `drag` | Damping. 0 means a dry network |
| `arfWaveform` | `"sin"` (push and pull) or `"arf"` (push only, oscillating at twice the frequency) |
| `csRatio` | **Assumed** shear wave speed ratio, used to size the absorbing edges. Replace it with your measured value |

---

## Model in brief

- **Fibers:** chains of nodes joined by stretching springs, which stiffen near the strain `epm`, with bending hinges at each node. The bending stiffness doesn't depend on `dr`.
- **Mass:** each node carries the mass of the fiber length it represents.
- **Crosslinks:** placed where two fibers actually cross, with probability `crossLinkDensity`, as stiff springs.
- **Push:** a Gaussian patch at the sample centre, applied for `fcycle` periods.
- **Edges:** absorbing layers on all four sides, so waves don't reflect back into the sample.
- **Damping:** a uniform drag rate, `drag`.

---

## Output

Each run writes to its own folder:

```
results/<study>/pf <density>/orientation <angle>/dr <dr>/sample <n>/ks <Ks>/
```

| File | Contents |
|---|---|
| `NetworkDataSample<n>.pkl` | The starting network: node coordinates, fibers, crosslinks, node and segment lengths, boundary nodes |
| `FiberData_….pkl` | The network data passed to the solver |
| `SimParams_….pkl` | Every solver setting used, as a dictionary (e.g. `simParams["dt"]`) |
| `AllTimeNodesData_….pkl` | Node positions `(xst, yst)`, one column per saved frame |
| `AllTimeVelocityData_….pkl` | Node velocities `(vxt, vyt)`, one column per saved frame |
| `Images/T<k>.png` | Picture of frame `k` |

Frame `k` is at code time `k · T / framesPerPeriod`, and frame 0 is the starting state.

---

## Checking your settings visually

`scripts/visualize.py` makes debug plots from runs already saved in `resultsDir`. It only reads files, so you can use it while a simulation is running or long after. Pick views with flags:

| Flag | Shows |
|---|---|
| `--network` | The sample's fibers and the clamped boundary nodes |
| `--arf` | Where the push acts: `arfSigma`, `patchRadius`, the 3-sigma cut-off and the pushed nodes |
| `--force` | The push force on each node, and force per length against distance, compared with the intended Gaussian |
| `--waveform` | Push strength over time, in code units and µs |
| `--crosslinks` | Crosslinks on the fibers, crosslinks per fiber, and spacing between crosslinks along fibers |
| `--sponge` | Drag on each node from the absorbing edge layers |
| `--all` | All of the above |

```
python scripts/visualize.py --list                       # list saved runs
python scripts/visualize.py --arf --force --sample 0     # pick a run with --pf --orientation --dr --sample --ks
python scripts/visualize.py --all --save                 # write PNGs to <run>/Images/debug_<view>.png
```

Add `--zoom` to zoom in on the push region, and `--config NAME` to search another config's `resultsDir`. Run `python scripts/visualize.py` with no flags for the full list. For a quick look at a single network file, `scripts/plot_network.py "<path to NetworkDataSample0.pkl>"` still works.

To convert positions, times, velocities and forces to physical units, see [docs/NON_DIMENSIONALIZATION.md](docs/NON_DIMENSIONALIZATION.md). `simulation/units.py` does the same conversions in code, e.g. `units.velocityScale(ks)` gives the m/s for one code velocity unit.

