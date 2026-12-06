# sws2D: Shear Wave Simulation in 2D Fiber Networks

This code simulates a shear wave travelling through a 2D network of collagen-like fibers. A random fiber network is generated, cut to a rectangular sample and turned into a mass-spring model. A push at the sample's centre, standing in for the acoustic radiation force (ARF) of a HIFU transducer, launches the wave. Node positions and velocities are saved over time, so the wave speed can be measured afterwards.

All values in the code are dimensionless. [docs/NON_DIMENSIONALIZATION.md](docs/NON_DIMENSIONALIZATION.md) explains the units, lists the characteristic values used (`Lc = 100 µm`, `ρ = 1300 kg/m³`, `d = 0.4 µm`, `E = 5 GPa`), and shows how to convert any result to physical units.

---

## Quick start

1. Install GNU make (see [Makefile](#makefile-linux-and-windows)) and any Python 3. Then create the virtual environment. `make setup-venv` installs uv if it is missing, gets Python 3.12 through uv, and installs the packages:
   ```
   make setup-venv
   ```
   (Without make: `python -m venv .venv`, then `.venv/bin/pip install -r requirements.txt`, or `.venv\Scripts\pip` on Windows.)
2. Open `configs/default.py` and set what you want to simulate. Every setting has a comment explaining it.
3. From the `sws2D` folder, run:
   ```
   make run
   ```
   or, without make, `python run.py` inside the virtual environment.
4. Sweep over values (every combination is run):
   ```
   make run PF="0.1 0.2 0.3"
   make run FREQ="0.5 1 2" PF="0.1 0.2"
   ```
5. Post-process the saved runs (kymograph, wave speed, table in `analysis/SWV_RESULTS.md`, grid of all kymographs in `analysis/kymograph_grid.png`):
   ```
   make analyze
   ```
   Only some runs: `make analyze FREQ=1 PF=0.2`. Only the kymograph: `make kymograph`. Only the table: `make update-swv-table`.

Before the slow part starts, `run.py` checks the settings and stops with a clear message if something is wrong. It also estimates whether the time step is small enough for the generated network.

---

## Project layout

```
sws2D/
├── run.py              <- start here: runs the simulations
├── Makefile            <- make setup-venv / run / kymograph / calc-swv / update-swv-table ...
├── configs/            <- settings: the only place you normally edit
│   ├── default.py
│   └── mesh_convergence.py
├── simulation/         <- the simulation code itself
├── scripts/            <- tools for saved results: visualize.py (debug plots), postprocessing/ (wave speed)
├── docs/               <- background documents
├── legacy/             <- the old main.py, kept for reference
├── results/            <- simulation output (created on the first run)
└── analysis/           <- post-processing output: one folder per case, and SWV_RESULTS.md (created by analyzeSWV.py)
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
| `runs.py` | Where each run is saved (the folder layout), the `params.json` of a run, and finding saved runs again |
| `units.py` | Characteristic values and conversions: frequency ↔ `Ks`, code units ↔ physical units |
| `checks.py` | Setting checks and the time step estimate |

---

## Running simulations with make

`make run` runs `run.py` with the values below. Each has a default at the top of the `Makefile`; give a value on the command line to change it:

```
make run FREQ=1                        one push frequency
make run PF="0.1 0.2 0.3"              sweep over crosslink density
make run FREQ="0.5 1 2" PF="0.1 0.2"   sweep over both: all 6 combinations run in one call
make run ORI="random 45 90"            random networks and fibers at 45 and 90 degrees
make run DRAG=0.1 NSAMP=3              one value each for the other settings
make run SET="lmin=0.02 patchRadius=0.05"   any other setting in configs/<CONFIG>.py
```

A sweep is a list in quotes, separated by spaces. Any of these takes one:

| Variable | Default | Setting | Meaning |
|---|---|---|---|
| `FREQ` | `1.0` | `frequenciesMHz` | push frequency in MHz (list) |
| `PF` | `0.075` | `crossLinkDensities` | fraction of fiber crossings that are crosslinked (list) |
| `ORI` | `random` | `orientations` | `random` or a mean fiber angle in degrees (list) |
| `NSAMP` | `1` | `Nsamp` | number of random networks |
| `DR` | `0.0075` | `dr` | node spacing along fibers |
| `DT` | `1e-4` | `dt` | time step |
| `T` | `10` | `T` | push period in code units |
| `RHO` | `10` | `rho` | fiber mass per length |
| `DRAG` | `0.05` | `drag` | damping rate |
| `KB` | config's `kbFactor` | `kbFactor` | bending rigidity factor, `kb = kbFactor*Ks` |
| `CONFIG` | `default` | | file in `configs/` to start from |
| `SET` | empty | any | `NAME=VALUE` pairs, space separated, for any other setting |

The other variables sweep too: `make run KB="5e-8 1e-7 5e-7 1e-6"` runs once per value. `FREQ`, `PF` and `ORI` run inside one `run.py` call; the others start one `run.py` call per combination, one after another. Each run writes its values into its folder name and `params.json` (see [Output](#output)), so runs with different values never overwrite each other.

To see the sweep values and the run folders that were produced, look in `results/` (or `make list` for the analysed cases).

### Running several samples at once

`python run.py --jobs N` (with make: `ARGS="--jobs N"`) runs that many samples at the same time, each in its own process, and shares the cores between them. Each sample gives exactly the same result as when it runs alone.

```
make run NSAMP=4 ARGS="--jobs 4"
```

A single run does not use all cores well, so several samples at once finish sooner in total than one after another. Set `imageEvery` in the config to save a network PNG only every few frames (0 = none); the data are saved at every frame either way.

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
| `kbFactor` | Bending rigidity `kb = kbFactor · Ks`. Defaults to `units.bendingRatio()`; set a number here to change it. It is part of the run folder name |
| `arfWaveform` | `"sin"` (push and pull) or `"arf"` (push only, oscillating at twice the frequency) |
| `csRatio` | **Assumed** shear wave speed ratio, used to size the absorbing edges. Replace it with your measured value |

### Running on a GPU

Set `solver = "gpu"` in the config (or `--set solver=gpu`) to run the time stepping on an NVIDIA GPU with `simulation/gpuSolver.py`. It solves the same equations with the same time step in float64, and on a test network its results are bit-identical to the CPU solver. Install the GPU packages first:

```
pip install -r requirements-gpu.txt
```

Use a GPU with good float64 speed (A100, H100, V100); GeForce/RTX cards run float64 at 1/32 to 1/64 of their float32 speed. To check a GPU run against a CPU run of the same case (use a different `resultsDir` for one of them, since both land in the same run folder):

```
python scripts/compareRuns.py "<CPU run folder>/sample 0" "<GPU run folder>/sample 0"
```

---

## Model in brief

- **Fibers:** chains of nodes joined by stretching springs, which stiffen near the strain `epm`, with bending hinges at each node. The bending stiffness doesn't depend on `dr`.
- **Mass:** each node carries the mass of the fiber length it represents.
- **Crosslinks:** placed where two fibers actually cross, with probability `crossLinkDensity`, as stiff springs.
- **Push:** a Gaussian patch at the sample centre, applied for `fcycle` periods.
- **Edges:** absorbing layers on all four sides, so waves don't reflect back into the sample.
- **Damping:** a uniform drag rate, `drag`.
- **Solver:** symplectic Euler, compiled with numba. The nodes of all fibers are stored one after another (no padding), and the steps between two saved frames run in one compiled call. Each force is summed in a fixed order, so a run is bit-identical to the earlier padded version (check with `scripts/compareRuns.py`).

---

## Output

Each run (one network sample at one frequency) writes to its own folder:

```
<resultsDir>/<run name>/sample <n>/
```

The run name lists the parameters with their values on one line, for example:

```
f1MHz_pf0.075_orirandom_Lfib100000_dr0.0075_rho10_drag0.05_kb5.333e-07_kc1_push0.01_epm10_T10_dt0.0001_cyc3_cs0.005_L2_W1_640e7eb5
```

It starts with the sweep variables (frequency, crosslink density `pf`, orientation, `Lfib`, `dr`), then `rho`, `drag`, `kb`, `kc`, push strength, `epm`, `T`, `dt`, push cycles, `csRatio`, `L` and `W`. The last token is an 8-character hash of **every other setting** in the config (unit constants, fiber length, sponge and push widths, ...). A file system limits a folder name to 255 characters, so listing all ~30 settings is not possible; the hash covers the ones that are not in the name, and `params.json` lists all of them. Change any setting and the run goes to a new folder; an earlier run is never overwritten by a run with different settings. Running the same settings again rewrites that folder (the run is repeatable: sample `i` always uses seed `i`). The name is built in one place, `simulation/runs.py`; to show another setting in it, add a line to `NAME_FIELDS` there.

| File | Contents |
|---|---|
| `params.json` | Everything that defines the run: all config settings, the solver inputs (`kb`, `kc`, `f0`, `dt`, ...), the network size, status (`running` or `complete`) and run time |
| `NetworkDataSample<n>.pkl` | The starting network: node coordinates, fibers, crosslinks, node and segment lengths, boundary nodes |
| `FiberData_….pkl` | The network data passed to the solver |
| `SimParams_….pkl` | Every solver setting used, as a dictionary (e.g. `simParams["dt"]`) |
| `AllTimeNodesData_….pkl` | Node positions `(xst, yst)`, one column per saved frame |
| `AllTimeVelocityData_….pkl` | Node velocities `(vxt, vyt)`, one column per saved frame |
| `Images/T<k>.png` | Picture of frame `k` |

Frame `k` is at code time `k · T / framesPerPeriod`, and frame 0 is the starting state.

Runs saved by older versions (no `params.json`; nested `pf…/dr…/rho…-drag…/sample …/ks …` folders) are still found by the post-processing, which reads their settings from the folder names and the `SimParams` file and marks them `legacy`. Because those folders never recorded `kb`, runs with different `kb` may have overwritten each other there: nothing can be done about that now.

---

## Wave speed and keeping track of results

One script does the post-processing, and a second keeps a running table:

```
python scripts/postprocessing/analyzeSWV.py                  every case found in resultsDir
python scripts/postprocessing/analyzeSWV.py --freq 1 --pf 0.2 --drag 0.05      only matching cases
python scripts/postprocessing/analyzeSWV.py --list           show the cases and stop
python scripts/postprocessing/analyzeSWV.py --config mesh_convergence          another config's resultsDir
python scripts/postprocessing/updateSWVTable.py              append new results to the table (analyzeSWV.py already does this)
```

`analyzeSWV.py` groups the saved runs into **cases**: one setup (all settings, i.e. the hash), crosslink density, orientation, fiber length and `Ks`. The runs of a case at different `dr` become the panels of one kymograph, and all samples found at a `dr` are averaged. For each case it writes `analysis/<case>/`:

| File | Contents |
|---|---|
| `swv.json` | Parameters (and the full `settings` and `sim_params` of the runs), the samples used per `dr`, a summary of the averaged displacement, and the shear wave speeds in m/s: down and up branch (cross-correlation, with standard error and R²), slant-stack and crest-tracking values, and their mean |
| `kymograph.png` | Strip-averaged x displacement against depth and time, one panel per `dr` |
| `swv_fit.png` | The same with the arrival fits, the excluded edge rows and the first-reflection cut drawn on it |
| `kymograph_data.npz` | The averaged displacement itself: `yc`, and `dr<dr>_xtime`, `dr<dr>_avgDisp` for each `dr` |

The case folder name carries frequency, `pf`, orientation, `Lfib`, `rho`, `drag`, `kb`, strip width and the hash, so different setups never share a folder. A case whose `swv.json` is newer than all its run files, with the same samples, is skipped (`--force` redoes it). The speed analysis itself is `scripts/postprocessing/calcSWV.py`.

`analysis/SWV_RESULTS.md` has one table row per case and `dr`. Each row ends with a hidden tag made from the case's parameters and its results, which is how the script knows what is already in the table:

- a row already in the table is skipped,
- a new case is appended,
- a case already in the table that now gives different numbers (more samples, a re-run, a changed analysis) is appended again and marked "result updated"; the older row stays.

Rows are never edited or removed by the script, and text you add above or below the table is kept. To bring older analyses in, run `analyzeSWV.py --legacy-pkl scripts/postprocessing/pkls/kymograph_*.pkl`. `plotKymograph.py` is the old, hand-edited version of this step and only understands the old folder layout.

---

## Makefile (Linux and Windows)

The `Makefile` needs GNU make (Linux/macOS: preinstalled or `apt install make`; Windows: e.g. `winget install ezwinports.make` or `choco install make`, or use Git Bash) and a system Python 3 only to start `make setup-venv`, which installs uv (if missing), Python 3.12 through uv, and the packages from `requirements.txt`. All other targets use `.venv` only, never the system `pip`/`python`. If the venv is missing they stop and tell you to run `make setup-venv`. If the project is on a removable drive (Linux: under `/media` or `/run/media`) the venv is `~/.venvs/sws2D`, on the local disk. Otherwise it is `.venv` in the project folder. To use another folder, pass `VENV=<folder>` to every make call.

If an old `.venv` from a failed setup is left in the project folder, delete it: `rm -rf .venv`.

make cannot take `-sweep pf 0.1 0.2` or `freq 1`, so settings are given as `NAME=value`, and a list is written in quotes:

```
make setup-venv                        create .venv and install requirements.txt (make clean-venv deletes it)
make run FREQ=1                        one push frequency, everything else as the defaults at the top of the Makefile
make run PF="0.1 0.2 0.3"              sweep over the crosslink density
make run FREQ="0.5 1 2" PF="0.1 0.2"   every combination
make run DRAG=0.1 NSAMP=3 KB=1e-6      other settings; SET="name=value ..." sets any config setting
make kymograph                         kymograph.png and kymograph_data.npz only
make calc-swv                          kymograph, wave speed and swv.json (not the table)
make update-swv-table                  append new results to analysis/SWV_RESULTS.md
make kymograph-grid                    all kymographs in one image, each headed "params | date": analysis/kymograph_grid.png
                                       (FREQ, PF select cases; GRID_ARGS="--cols 2 --per-page 6"; scripts/postprocessing/kymographGrid.py)
make analyze                           calc-swv, update-swv-table and kymograph-grid in one go
make list                              list the cases found
make visualize ARGS="--list"           scripts/visualize.py
make help                              list of targets
```

Defaults of `make run` (change them in the Makefile or on the command line): `CONFIG=default FREQ=1.0 PF=0.075 ORI=random NSAMP=1 DR=0.0075 DT=1e-4 T=10 RHO=10 DRAG=0.05`; `KB` empty means the config's `kbFactor`. They reach `run.py` as `--set NAME=VALUE` (`python run.py --set frequenciesMHz=1 --set crossLinkDensities=0.1,0.2`), which replaces a config setting for that run only. The settings go into the run folder name and `params.json` as usual, so runs with different values never overwrite each other.

`kymograph`, `calc-swv`, `analyze` and `list` use every run found unless you select some: `FREQ`, `PF`, `ORI`, `DRAG`, `RHO`, `DR`, `HASH` (only when given on the command line, e.g. `make calc-swv FREQ=1 PF="0.1 0.2"`), plus `RESULTS=<folder>`, `OUT=<folder>` and `CONFIG`. `ARGS="..."` passes anything else to the script (`ARGS="--force"`).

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
