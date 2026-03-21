# Repository Guidelines

## Document Roles

- `AGENTS.md`
  - long-lived repository control note for future agents
  - keep workflow rules, file ownership, active tooling, and the current blocker here
- `readme.md`
  - external-facing document
  - explain the algorithm, the program structure, and parameter meanings clearly
- `PRODUCTION-RAMP.md`
  - persistent current action list
  - after context loss, a new agent should read this first to know the next move
- `HMC-REFERENCE.md`
  - detailed HPC handoff note
  - keep reusable tuning lessons, validated geometries, and failure modes here
- `data/triangular_hmc_production/overview/report.md`
  - the only routine progress report for the user
  - keep it current and remove stale frontier noise instead of creating parallel reports

## Environment And Workflow

- Work from Windows Terminal, but compile, debug, and run inside WSL.
- Keep cluster-style runs, SLURM scripts, and long production data workflows under `test/` and `data/`.
- Documentation and code comments stay in English; user interaction can be Chinese.
- Commit `src/` edits immediately after they stabilize, with concise messages.
- Do not commit large generated outputs unless the user explicitly asks for that.

## Repository Layout

- `src/`
  - Fortran sources, Makefiles, and the active HMC implementation
- `test/`
  - active production/HPC tooling
  - see `test/README.md` for the cleaned layout
- `data/`
  - archived benchmark data and active production campaign outputs
- `app/`
  - archived/deployed binaries if needed
- `auto.sh`
  - build -> copy -> submit helper

## Build And Run

- Standard build:
  - `cd src && make`
- Clean:
  - `cd src && make clean`
- Debug build:
  - `cd src && make FFLAGS='-O0 -g -traceback -check all -fpe0 -c -I/home/yyk/Lib_90_new/Modules'`
- Local run:
  - `cd test && mpirun -np 1 ./BPQMC.out`
- SLURM submission:
  - `cd test && sbatch dqmc`
- Production helper:
  - `test/production_hmc.py`

## Build System Notes

- Two-layer build:
  - `src/Makefile` selects compilers and dependencies
  - `src/Compile` builds and links
- Output executable:
  - `src/BPQMC.out`
- The build auto-detects available MPI Fortran wrappers and links against modules in `/home/*/Lib_90_new/`.

## Coding Rules

- Fortran 90/95, 4-space indent, aim for <= 100 columns.
- Use `implicit none`.
- Use explicit `intent(in|out|inout)`.
- Prefer descriptive snake_case names.
- Keep comments short and in English.

## Active Test And Production Workflow

- The small triangular local-vs-HMC correctness benchmark is closed and archived.
- The active workflow is production-grade triangular HMC thermalization and tuning.
- The main driver is:
  - `test/production_hmc.py`
- Main subcommands:
  - `tune`
  - `collect-tune`
  - `stage`
  - `collect`
  - `report`
- The unified human-facing report is:
  - `data/triangular_hmc_production/overview/report.md`
- The merged overview should stay concise:
  - current representative stage per case
  - best live candidate per case
  - active partial stage candidates
  - active tune candidates
  - active running stage jobs
  - live progress
- If a `live_progress/` directory no longer reflects an actually active frontier branch, delete it and rerender the merged overview instead of preserving stale noise.

## Production HMC Knobs In Active Use

`test/production_hmc.py` currently supports and actively uses:

- `--seed-base-values`
  - explicit seed families such as `50001,51001,52001`
- `--ini-type-values`, `--ini-ampl-values`
  - multi-initial-state expansion when needed
- `--hmc-mass`
  - residual-mode mass
- `--hmc-mass-spatial-uniform`
  - exact spatial-uniform mode mass
- `--hmc-mass-spatial-shell1`
  - first triangular nonzero shell mass
- `--hmc-mass-spatial-shell2`
  - second triangular nonzero shell mass
- `--hmc-mass-spatial-lowk`, `--hmc-mass-spatial-lowk-shells`
  - grouped low-|k| block
- `--hmc-mass-spatial-midk`, `--hmc-mass-spatial-midk-shells`
  - grouped follow-up band
- `--hmc-mass-spatial-shell-map`
  - explicit per-shell mass profile; this overrides grouped lowk/midk shortcuts
- `--hmc-hybrid-local-sweeps`
  - local Metropolis sweeps inserted between HMC proposals
- `--run-timeout-sec`
  - useful when `mpirun` hangs after observables and `info.txt` are already complete

## Current Production Snapshot

The active lattice is `triangular`.

Validated workstation ladder:

- baseline projector ladder:
  - `L=6`, `Nbos=1e3`, `U2=1`
  - representative `squareOcc` / `IPR` change across `beta=32 -> 192`, `dtau=0.01 -> 0.002`
    is only about `7.6e-4 / 7.7e-4`
  - workstation priority has therefore shifted to larger `U2` and `Nbos`

Representative stage-healthy rungs:

- `L=6`, `Nbos=1e4`, `U2=1`
- `L=6`, `Nbos=1e4`, `U2=10`
- `L=6`, `Nbos=1e4`, `U2=30`
- `L=6`, `Nbos=1e4`, `U2=100`
- `L=6`, `Nbos=1e4`, `U2=1000`
  - representative geometry:
    - `mass=16`
    - `uniform_mass=0.25`
    - `shell_map=0.125,0.125,0.25,0.25,0.5,0.5`
    - `jitter=8`
    - `hmc_hybrid_local_sweeps=2`
    - `nfrog=24`
    - `dt=3.5e-05`
  - representative retained-window stage:
    - `2048 / 1024 / 1024`
    - seed families `50001,51001,52001`
    - formal `3/3 stable_window`

Current blocker:

- `L=6`, `Nbos=1e5`, `U2=1000`
- imported control:
  - `hyb2`, `nfrog=24`, `dt=3.5e-05`, `1024/512/512`
  - stable but slow
- current active lead:
  - `hyb2`, `nfrog=16`, `dt=5e-05`
  - same `uniform_mass=0.25 + shell_map A + jitter=8`
  - currently under deeper multi-seed retained-window validation
- current active bracket:
  - same geometry, `dt=4.5e-05` and `dt=5.5e-05`
  - used to test whether the `dt=5e-05` seed sensitivity can be reduced

Read the authoritative live status only from:

- `data/triangular_hmc_production/overview/report.md`

## Architecture Overview

- `main.f90`
  - MPI driver, warm-up, sweeps, measurement scheduling
- `model.f90`
  - lattice/model operators and auxiliary-field setup
- `initial_state.f90`
  - trial-state construction
- `lattice.f90`
  - runtime-selectable `kagome` and `triangular` geometry
- `fields.f90`
  - auxiliary-field storage and updates
- `process_matrix.f90`
  - propagated vectors, overlap, wrap bookkeeping
- `localU.f90`
  - local Metropolis update kernel
- `local_sweep.f90`
  - local sweep orchestration
- `multiply.f90`
  - rank-1 propagation routines
- `obser_equal.f90`, `obser_tau.f90`
  - observables reconstructed from rank-1 data
- `stabilization.f90`
  - normalization and stabilization
- `global_update.f90`
  - active HMC implementation
- `globalK.f90`
  - obsolete placeholder, not in the active HMC path

## Current Design Notes

- The code stores only left/right rank-1 propagated vectors and their overlap.
- No full `N x N` Green's matrix is stored in the Monte Carlo loop.
- Equal-time and tau observables are reconstructed on demand.
- HMC uses the same propagation order as the local sweeps.
- HMC keeps cumulative log norms for stable action evaluation.
- The triangular path uses `Norb=1`, `Nbond=3`; the kagome path keeps `Norb=3`, `Nbond=2`.

## Testing Rules

- Compile after every source-module change.
- After each HMC algorithm change:
  - run a smoke test
  - run a short `tune`
  - then run a deeper `stage`
- Do not stop after a mismatch or drift warning.
  First distinguish:
  - observable/report bug
  - insufficient thermalization
  - poor proposal geometry
  - stabilization / force inconsistency
- Do not trust short traces by themselves.
  Always read:
  - `bins`
  - `thermal_cut`
  - `warm`
  - `samples/post`
  - worst retained repeat
  - retained `repeat span`
- For current production work, the primary gate is:
  - `squareOcc`
  - `IPR`

## Commit Practice

- Keep commits small and reviewable.
- Prefer separate commits for:
  - HMC algorithm changes
  - test tooling changes
  - report/renderer changes
  - documentation changes
- Avoid mixing generated data with source commits.
