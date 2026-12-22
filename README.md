# calvados-go-pei

Breakable **inter-chain Go contacts** for [CALVADOS](https://github.com/KULL-Centre/CALVADOS)
(CALVADOS 3 force field, OpenMM), and a first application to the PEI1C / PEI2C
BTB–BACK constructs, transferred from the Snake Oil multichain Martini Go model.

```
patches/calvados_go_interfaces.patch   adds calvados/go_interfaces.py + config keys + tests
setup.sh                               clone CALVADOS, apply patch, pipenv install, run tests
Pipfile                                pipenv environment (Python 3.11-3.13)
PEI_domains/                           the PEI example (inputs, prepare, scan, analysis)
```

## What the patch adds

`calvados/go_interfaces.py` builds one OpenMM `CustomNonbondedForce` from a YAML
file of contacts `[i, j, s_nm]` (optionally `[i, j, s_nm, eps]`) per interface:

- acts between **all copies** of the two components (breakable, partners can swap)
- **ε per interface** (e.g. AA ≠ BB), optional ε per contact
- `between_chains_only: true` → never acts inside one chain (protomers of a
  multi-chain component count as separate chains)
- Gaussian well `-ε·exp(-(r-s)²/2w²)` (default, w = 0.30 nm) or CALVADOS' 12-10 Go form
- stops on inconsistent input (conflicting duplicate contacts, residues that do
  not exist, s ≥ cutoff)

Switched on in `config.yaml` with `go_interfaces: true` and
`fgo_interfaces: go_interfaces.yaml` (relative to the run directory). Everything
else in CALVADOS — including its own intra-chain Go restraints — is unchanged.
Patch base: KULL-Centre/CALVADOS `main` b17e255 (1 Dec 2026, v0.9.1).

## Install on the workstation (pipenv)

Needs: git, an NVIDIA driver for CUDA 12 (check `nvidia-smi`, see below),
Python **3.11–3.13** (CALVADOS does not support 3.10 or 3.14; 3.11.2 from
Debian 12 is fine), and pipenv.

```bash
# 1. pipenv, if not installed
python3 -m pip install --user pipenv
# 2. check the Python version: python3 --version  (3.11, 3.12 or 3.13 needed)
#    if it is older: sudo apt install python3.12 python3.12-venv, or pyenv install 3.12
# 3. get this repository
git clone <your-github-url>/calvados-go-pei.git
cd calvados-go-pei
# 4. clone + patch CALVADOS, create the environment, run the tests
./setup.sh                    # uses python3
PYTHON=3.11 ./setup.sh        # or a specific version / path
```

`setup.sh` ends with the Go-interface tests (20 should pass) and a list of the
OpenMM platforms — `CUDA` must be in it for GPU runs. The install pulls the
CUDA 12 OpenMM wheels (several GB). Everything is used through pipenv:

```bash
pipenv shell                 # enter the environment
exit                         # leave it
pipenv run python ...        # or run single commands without entering
pipenv --rm                  # delete the environment again
```

To also run CALVADOS' own test suite: `pipenv run python -m pytest -q CALVADOS/tests`.

### CUDA version

CALVADOS installs OpenMM with the CUDA 12 runtime (`openmm[cuda12]`); the
toolkit comes with the pip wheels, only the **NVIDIA driver** must be new enough.
`nvidia-smi` shows the newest CUDA version the driver supports (top right,
"CUDA Version"):

- **12.x** — fine, `CUDA` appears in the platform list after `setup.sh`.
- **11.x** (e.g. 11.2, driver series 460) — too old for the CUDA 12 wheels; `CUDA`
  will be missing or fail at the first run. Best fix: update the driver (needs
  admin rights; any driver ≥ 525 supports CUDA 12). Until then, runs work on
  `PLATFORM=CPU` (slower; CALVADOS' config only offers CPU and CUDA).

## Plan: first test — does the interface hold the dimer?

One PEI1C dimer and one PEI2C dimer, each started in the AlphaFold dimer pose,
with no inter-chain Go (control) and ε = 0.5, 0.9, 1.5 kJ/mol per contact,
100 ns each.

```bash
pipenv shell
cd PEI_domains

# 1. one system by hand, check the forces before running anything
python prepare.py --dimer PEI1C --eps 0.9 --ns 1
python dry_run.py --path runs/PEI1C_dimer_eps0.9_r0
#   expect: the CustomNonbondedForce of the Go interface clearly negative
#   (~ -0.9 x 51 = -46 kJ/mol at the start), Go restraints (CustomBondForce) ~ -k_go x pairs

# 2. 1 ns smoke test: does it run, how fast?
python runs/PEI1C_dimer_eps0.9_r0/run.py --path runs/PEI1C_dimer_eps0.9_r0
#   the log reports ns/day; 100 ns should take minutes to an hour on a GPU

# 3. the scan (8 runs, one after the other), then the analysis
./run_scan.sh                          # PLATFORM=CPU THREADS=8 ./run_scan.sh without a GPU
python analyse_dimer.py runs/*_dimer_*  # (run_scan.sh does this at the end)
```

`prepare.py` rewrites the run directory each time; delete `runs/<name>` to
start a run from scratch (`run_scan.sh` skips runs that have a `done` file).

### What to look at

`dimer_scan.png`, one column per dimer, one line per ε:

- **Q** — fraction of the native inter-chain contacts formed (r < s + 0.15 nm).
  Control (grey) should fall apart; the useful ε keeps Q high without freezing it.
- **protomer distance** — jumps by several nm when the dimer dissociates.
- **protomer RMSD** — the folded constructs must stay folded (CALVADOS 3 Go restraints).

The printed summary gives mean/min Q, the share of frames with Q < 0.2,
and the mean protomer distance and RMSD per run. Per-frame values are in
`runs/<name>/dimer_timeseries.parquet`.

### Next steps (after the first test)

1. Compare Q, per-contact occupancy and protomer distance with the atomistic dimer
   runs and the Martini dimers, on the same contact list — choose ε from that.
2. Replicas for the chosen ε (`--replica 1, 2, ...`) and longer runs.
3. Mixed box: `python prepare.py --n1 50 --n2 50 --box 60 --eps <chosen>`.
4. Full-length PEI1f / PEI2f with the IDRs.

## Notes

- `PEI_domains/input/` is generated by `make_inputs.py` from local source files
  (AlphaFold models, Snake Oil topology, PAE); the generated files are committed
  so the workstation does not need the sources. Provenance (paths, md5) is in
  the header of `input/go_interfaces.yaml`.
- The repository contains unpublished AlphaFold models — keep the GitHub
  repository **private**.
- License: GPL-3.0, as CALVADOS (the patch is a modification of it).
