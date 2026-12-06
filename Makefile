# Works with GNU make on Linux, macOS and Windows (cmd.exe, PowerShell or Git Bash).
# Every target uses the virtual environment in .venv only, never the system pip/python.
#
#   make setup-venv                      create .venv and install requirements.txt
#   make run FREQ=1                      one push frequency, everything else as in the defaults below
#   make run PF="0.1 0.2 0.3"            sweep over crosslink density pf
#   make run FREQ="0.5 1 2" PF="0.1 0.2" sweep over both (every combination)
#   make kymograph | calc-swv | update-swv-table | analyze | list | visualize | help
#
# make cannot take "-sweep pf 0.1 0.2" or "freq 1", so a setting is given as NAME=value (lists in quotes).

# ---------------------------------------------------------------- defaults for "make run"
# Override any of them on the command line, e.g. make run DRAG=0.1 NSAMP=3
CONFIG  ?= default        # file in configs/
FREQ    ?= 1.0            # push frequency, MHz (list = sweep)
PF      ?= 0.075          # crosslink density (list = sweep)
ORI     ?= random         # "random" or fiber angle in degrees (list = sweep)
NSAMP   ?= 1              # random networks per case
DR      ?= 0.0075         # node spacing along fibers
DT      ?= 1e-4           # time step
T       ?= 10             # push period in code units
RHO     ?= 10             # fiber mass per length
DRAG    ?= 0.05           # damping rate
KB      ?=                # bending factor kbFactor; empty = value of the config (units.bendingRatio())
SET     ?=                # any other setting, e.g. SET="lmin=0.02 patchRadius=0.05" (name=value, space separated)
JOBS    ?= 1              # samples run at the same time, each in its own process (NSAMP=4 JOBS=4)

# ---------------------------------------------------------------- analysis options
# FREQ, PF, ORI, DRAG, RHO, DR and HASH select which runs the analysis targets use, but only when given
# on the command line (make calc-swv FREQ=1 PF="0.1 0.2"). Without them all runs found are analysed.
RESULTS ?=                # folder with the runs; empty = resultsDir of the config
OUT     ?= analysis       # where the analysis folders and SWV_RESULTS.md go
HASH    ?=                # settings fingerprint of the runs
ARGS    ?=                # extra arguments for the script, e.g. ARGS="--force --strip 0.5"

# ---------------------------------------------------------------- platform
EMPTY :=
SPACE := $(EMPTY) $(EMPTY)
COMMA := ,
define NL


endef

# Where the virtual environment lives. Override on the command line with VENV=<folder>.
# Project on a removable drive (Linux: under /media or /run/media): ~/.venvs/sws2D, because external drives
#   often cannot hold the symlinks a venv needs.
# Otherwise: .venv in the project folder.
ifeq ($(OS),Windows_NT)
  VENV ?= .venv
else
  REMOVABLE := $(shell echo "$(CURDIR)" | grep -Eq '^/media/|^/run/media/' && echo yes)
  ifeq ($(REMOVABLE),yes)
    VENV ?= $(HOME)/.venvs/sws2D
  else
    VENV ?= .venv
  endif
endif
ifeq ($(OS),Windows_NT)
  PYTHON ?= python
  ifneq (,$(filter sh sh.exe bash bash.exe,$(notdir $(SHELL))))
    VENV_PY := $(VENV)/Scripts/python.exe
  else
    VENV_PY := $(VENV)\Scripts\python.exe
  endif
else
  PYTHON ?= python3
  VENV_PY := $(VENV)/bin/python
endif
VENV_READY := $(VENV)/.ready
PY := $(VENV_PY)

# ---------------------------------------------------------------- helpers
csv = $(subst $(SPACE),$(COMMA),$(strip $(1)))
setting = $(if $(strip $(2)),--set $(1)=$(call csv,$(2)))
RUN_ARGS := $(call setting,frequenciesMHz,$(FREQ)) $(call setting,crossLinkDensities,$(PF)) \
            $(call setting,orientations,$(ORI)) $(call setting,Nsamp,$(NSAMP)) $(call setting,dr,$(DR)) \
            $(call setting,dt,$(DT)) $(call setting,T,$(T)) $(call setting,rho,$(RHO)) \
            $(call setting,drag,$(DRAG)) $(call setting,kbFactor,$(KB)) \
            $(foreach s,$(SET),--set $(s))

given = $(filter command line,$(origin $(1)))
ANA_PF   := $(if $(call given,PF),$(PF),ALL)
ANA_FREQ := $(if $(call given,FREQ),$(FREQ),ALL)
ANA_OTHER := $(if $(call given,ORI),--orientation $(ORI)) $(if $(call given,DRAG),--drag $(DRAG)) \
             $(if $(call given,RHO),--rho $(RHO)) $(if $(call given,DR),--dr $(DR)) \
             $(if $(strip $(HASH)),--hash $(HASH)) $(if $(strip $(RESULTS)),--results $(RESULTS)) \
             --config $(CONFIG) --out $(OUT) $(ARGS)
flt = $(if $(filter ALL,$(2)),,$(1) $(2))
# one script call per pf and frequency given (the analysis script takes one value of each)
analysis = $(foreach p,$(ANA_PF),$(foreach f,$(ANA_FREQ),$(PY) $(1) $(call flt,--pf,$(p)) $(call flt,--freq,$(f)) $(ANA_OTHER)$(NL)))

ANALYZE := scripts/postprocessing/analyzeSWV.py
# FREQ and PF select the cases of the grid when given on the command line; GRID_ARGS="--cols 2 --per-page 6" for more
GRID_ARGS ?=
GRID = $(PY) scripts/postprocessing/kymographGrid.py --dir $(OUT) $(if $(call given,FREQ),--freq $(FREQ)) $(if $(call given,PF),--pf $(PF)) $(GRID_ARGS)

# ---------------------------------------------------------------- targets
.PHONY: help setup-venv clean-venv run kymograph kymograph-grid calc-swv update-swv-table analyze list visualize

help:
	@echo make setup-venv          install uv if missing, create the venv with Python 3.12, install requirements.txt
	@echo make clean-venv          delete .venv
	@echo make run                 run the simulations: FREQ=1 PF="0.1 0.2 0.3" ORI=random NSAMP=1 DR=0.0075
	@echo                          also DT T RHO DRAG KB CONFIG and SET=name=value, see the top of the Makefile
	@echo                          JOBS=4 runs 4 samples at the same time, e.g. make run NSAMP=4 JOBS=4
	@echo make kymograph           kymograph.png and kymograph_data.npz only, no speed fit
	@echo make calc-swv            kymograph + wave speed + swv.json for every run found, not yet in the table
	@echo make update-swv-table    append new results to $(OUT)/SWV_RESULTS.md
	@echo make kymograph-grid      all kymographs in one image, headed params and date: $(OUT)/kymograph_grid.png
	@echo make analyze             calc-swv, update-swv-table and kymograph-grid in one go
	@echo make list                list the cases found in the results folder
	@echo make visualize           scripts/visualize.py, e.g. make visualize ARGS="--list"
	@echo Select runs for the analysis targets with FREQ PF ORI DRAG RHO DR HASH RESULTS, and pass more with ARGS.

# the virtual environment is created here and nowhere else
setup-venv:
	$(PYTHON) scripts/setup_venv.py $(VENV)

$(VENV_READY):
	@echo The virtual environment is missing. Run: make setup-venv
	@exit 1

clean-venv:
	$(PYTHON) -c "import shutil; shutil.rmtree('$(VENV)', ignore_errors=True)"

run: $(VENV_READY)
	$(PY) run.py $(CONFIG) $(RUN_ARGS) --jobs $(strip $(JOBS)) $(ARGS)

kymograph: $(VENV_READY)
	$(call analysis,$(ANALYZE) --kymograph-only)

calc-swv: $(VENV_READY)
	$(call analysis,$(ANALYZE) --no-table)

update-swv-table: $(VENV_READY)
	$(PY) scripts/postprocessing/updateSWVTable.py --dir $(OUT)

kymograph-grid: $(VENV_READY)
	$(GRID)

analyze: $(VENV_READY)
	$(call analysis,$(ANALYZE))
	$(GRID)

list: $(VENV_READY)
	$(call analysis,$(ANALYZE) --list)

visualize: $(VENV_READY)
	$(PY) scripts/visualize.py $(ARGS)
