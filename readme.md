# Bosonic Projector QMC

This repository implements a rank-1 bosonic projector QMC solver with two update modes:

- local Metropolis updates
- HMC global updates

The same executable now supports both `kagome` and `triangular` lattices at runtime.

## Who This README Is For

This file is the external-facing entry point for:

- users who want to build and run the code
- readers who want to know what the input parameters mean
- readers who want a compact description of the HMC algorithm used in this branch

For the current internal production tuning plan, see `PRODUCTION-RAMP.md`.
For the detailed HPC handoff note, see `HMC-REFERENCE.md`.
For the current progress report, see `data/triangular_hmc_production/overview/report.md`.

## Quick Start

Build in WSL:

```bash
cd /mnt/c/Users/Newton/Documents/LigroupIOP/2408_bosonSignProblem/code_BPQMC
make -C src
```

Run the default runtime directory:

```bash
cd /mnt/c/Users/Newton/Documents/LigroupIOP/2408_bosonSignProblem/code_BPQMC/test
cp ../src/BPQMC.out .
mpirun -np 1 ./BPQMC.out
```

For the cleaned runtime layout, see `test/README.md`.

## Algorithm Summary

The production code path uses a rank-1 projector formulation:

- the Monte Carlo state stores only left/right propagated trial vectors and their overlap
- local update ratios are evaluated from those rank-1 objects
- equal-time and tau observables are reconstructed on demand
- no full equal-time Green's matrix is stored during the main Monte Carlo loop

The HMC branch samples the auxiliary field with a fictitious Hamiltonian:

- kinetic energy from a Gaussian momentum field
- potential energy from the PQMC action of the current auxiliary-field configuration

The active HMC implementation keeps the same imaginary-time propagation order as the local sweeps and tracks cumulative log norms for numerical stability.

## Local Update vs HMC

- `is_global = .false.`
  - local Metropolis updates
- `is_global = .true.`
  - HMC updates

In the current production branch, HMC is the primary path.
The old small-parameter local-vs-HMC correctness benchmark is archived and no longer the main workflow.

## Runtime Input File

`paramC_sets.txt` may now start with an explicit lattice header:

```text
lattice_type
RT          RU1         RU2         Nbos
Nlx         Nly         Ltrot       Beta
NlxTherm    NlyTherm    LtrotTherm
Nwrap       Nbin        Nsweep      shiftLoc
is_tau      Nthermal
is_warm     Nwarm       shiftWarm1  shiftWarm2
is_global   Nfrog       hmc_dt      NfrogJitter hmc_mass hmc_block_tau hmc_block_sites
iniType     iniAmpl     iniBias1    iniBias2
iniHam      iniTwist    imbalance
```

Supported `lattice_type` values:

- `kagome`
- `triangular`

Backward compatibility:

- if the first line is numeric, the old format is assumed and the lattice defaults to `kagome`
- shorter HMC lines are still accepted

### Main Physical Parameters

- `RT`
  - hopping amplitude scale
- `RU1`
  - density-like interaction coefficient
- `RU2`
  - pairing-channel interaction coefficient
- `Nbos`
  - boson number used in the rank-1 projector weight
- `Nlx`, `Nly`
  - lattice size
- `Ltrot`, `Beta`
  - Trotter length and projector depth
- `Dtau = Beta / Ltrot`
  - imaginary-time step

### Monte Carlo Control Parameters

- `Nwrap`
  - stabilization interval
- `Nbin`
  - number of measured bins
- `Nsweep`
  - number of update sweeps between measurements
- `Nthermal`
  - number of thermalization bins used in the legacy local-update flow
- `is_warm`, `Nwarm`
  - optional warm-up stage before measurement

### HMC Line

Accepted formats:

```text
is_global Nfrog hmc_dt
is_global Nfrog hmc_dt NfrogJitter
is_global Nfrog hmc_dt NfrogJitter hmc_mass
is_global Nfrog hmc_dt NfrogJitter hmc_mass hmc_block_tau
is_global Nfrog hmc_dt NfrogJitter hmc_mass hmc_block_tau hmc_block_sites
```

Meaning:

- `Nfrog`
  - nominal leapfrog step count
- `hmc_dt`
  - leapfrog step size
- `NfrogJitter`
  - random trajectory-length jitter
- `hmc_mass`
  - residual-mode mass
- `hmc_block_tau`, `hmc_block_sites`
  - optional block-HMC controls; `0` means full-field HMC

## Triangular-Lattice HMC Preconditioning

The production scripts expose several HMC preconditioning knobs through environment variables.
These are usually set by `test/production_hmc.py`, not by hand-editing `paramC_sets.txt`.

The mapping between the Python driver flags and the runtime concepts is:

- `--hmc-mass`
  - base residual-mode mass, corresponding to `hmc_mass`
- `--hmc-jitter`
  - trajectory-length jitter, corresponding to `NfrogJitter`
- `--hmc-mass-spatial-uniform`
  - separate mass for the exactly uniform spatial mode
- `--hmc-mass-spatial-shell-map`
  - explicit per-shell masses for the first few nonzero triangular momentum shells
- `--hmc-hybrid-local-sweeps`
  - number of local sweeps inserted between HMC proposals

In other words, `paramC_sets.txt` still describes the basic HMC integrator,
while `test/production_hmc.py` is the practical front end used to generate and compare the preconditioned production geometries.

### `uniform_mass`

`uniform_mass` splits out the strictly spatially uniform mode on each imaginary-time slice and assigns it a different fictitious mass from the residual modes.

Example:

- `hmc_mass = 16`
- `uniform_mass = 0.25`

means:

- the exact uniform spatial mode uses mass `0.25`
- residual modes still use mass `16`

Because leapfrog updates scale like `1 / mass`, lighter modes move more easily.

### `shell_map`

`shell_map` is a per-shell Fourier-space mass profile for the first few nonzero triangular momentum shells.

Example:

```text
shell_map = 0.125,0.125,0.25,0.25,0.5,0.5
```

means:

- shell 1 mass = `0.125`
- shell 2 mass = `0.125`
- shell 3 mass = `0.25`
- shell 4 mass = `0.25`
- shell 5 mass = `0.5`
- shell 6 mass = `0.5`
- all remaining higher-momentum residual modes still use `hmc_mass`

This is effectively a low-dimensional Fourier-space mass preconditioner.
The implementation uses prebuilt cosine/sine shell bases on the triangular lattice, so different spatial modes can be moved with different fictitious masses.

### `jitter`

`jitter` randomizes the trajectory length around `Nfrog`.
It helps reduce resonances when the same molecular-dynamics length is reused at every proposal.

### `hybrid_local_sweeps`

`hybrid_local_sweeps` inserts a small number of local Metropolis sweeps between HMC proposals.
This does not change the target distribution; it changes the proposal mix.
It is currently used as a practical fallback when pure HMC still shows strong retained-window drift.

## Why These HMC Knobs Exist

For difficult production points, a single scalar HMC mass is often not enough:

- high-momentum hard modes limit the usable step size
- low-momentum collective modes, which strongly affect `squareOcc` and `IPR`, then move too slowly

The current branch therefore uses:

- mode-dependent masses
- trajectory-length jitter
- optional hybrid local sweeps

to improve thermalization without changing the sampled distribution.

## Lattice Support

`kagome`

- `Norb = 3`
- `Nbond = 2`

`triangular`

- `Norb = 1`
- `Nbond = 3`

The triangular path supports `iniHam = 4` and `iniHam = 5`.

For triangular runs used in this production branch, the common settings are:

- `U1 = 0`
- `iniHam = 5`
- `iniTwist = 1e-4`

## Build Notes

The build uses a two-layer Makefile setup:

- `src/Makefile`
  - compiler and dependency selection
- `src/Compile`
  - actual Fortran build and link

Useful commands:

```bash
cd src && make
cd src && make clean
cd src && make FFLAGS='-O0 -g -traceback -check all -fpe0 -c -I/home/yyk/Lib_90_new/Modules'
```

## Production Workflow

The active production driver is `test/production_hmc.py`.

Main subcommands:

- `tune`
  - short scans for candidate HMC geometries
- `collect-tune`
  - rebuild tune summaries from finished or partially finished runs
- `stage`
  - long HMC-only thermalization runs
- `collect`
  - rebuild stage summaries from finished or partially finished runs
- `report`
  - render Markdown + PNG summaries

### Example: Short Tune

```bash
cd /mnt/c/Users/Newton/Documents/LigroupIOP/2408_bosonSignProblem/code_BPQMC
/home/yyk/conda/envs/notebook/bin/python test/production_hmc.py tune \
  --lattice-type triangular \
  --l-values 6 \
  --nbos-values 100000 \
  --u2-values 1000 \
  --beta 32 \
  --dtau 0.01 \
  --bins 64 \
  --thermal-cut 32 \
  --warm 32 \
  --repeats 3 \
  --seed-base-values 50001,51001,52001 \
  --hmc-mass 16 \
  --hmc-mass-spatial-uniform 0.25 \
  --hmc-mass-spatial-shell-map 0.125,0.125,0.25,0.25,0.5,0.5 \
  --hmc-jitter 8 \
  --hmc-hybrid-local-sweeps 2 \
  --grid 16:5e-05,20:4.5e-05,24:3.5e-05
```

### Example: Long Stage

```bash
cd /mnt/c/Users/Newton/Documents/LigroupIOP/2408_bosonSignProblem/code_BPQMC
/home/yyk/conda/envs/notebook/bin/python test/production_hmc.py stage \
  --work-root data/triangular_hmc_production/example_stage \
  --lattice-type triangular \
  --l-values 6 \
  --nbos-values 100000 \
  --u2-values 1000 \
  --beta 32 \
  --dtau 0.01 \
  --bins 2048 \
  --thermal-cut 1024 \
  --warm 1024 \
  --repeats 3 \
  --seed-base-values 50001,51001,52001 \
  --hmc-nfrog 16 \
  --hmc-dt 5e-05 \
  --hmc-jitter 8 \
  --hmc-mass 16 \
  --hmc-mass-spatial-uniform 0.25 \
  --hmc-mass-spatial-shell-map 0.125,0.125,0.25,0.25,0.5,0.5 \
  --hmc-hybrid-local-sweeps 2
```

### Example: Unified Overview

```bash
cd /mnt/c/Users/Newton/Documents/LigroupIOP/2408_bosonSignProblem/code_BPQMC
/home/yyk/conda/envs/notebook/bin/python test/render_hmc_production_overview.py \
  --root data/triangular_hmc_production \
  --output-dir data/triangular_hmc_production/overview
```

The resulting user-facing progress report is:

- `data/triangular_hmc_production/overview/report.md`

## How To Read The Production Report

The overview intentionally separates short-tune efficiency from long-stage thermalization.
The most useful fields are:

- `acceptance`
  - mean HMC acceptance rate
- `tau_int(doubleOcc)`
  - integrated autocorrelation time from the short tune or stage repeat summary
- `ESS/sec`
  - effective sample rate, useful for comparing candidate geometries at similar physics points
- `DeltaH_abs_max`
  - largest observed absolute energy violation in the tune scan; large values are not automatically fatal, but they often warn that the integrator is becoming marginal
- `max drift`
  - worst retained-window drift ratio among the gated observables `squareOcc` and `IPR`
- `repeat span`
  - mismatch between independent seeds after the retained cut

Practical reading order:

1. in `Current Representative Stage Per Case`, identify the current best retained-window stage for each physics point
2. in `Final Useful L=6 Conclusions`, read the condensed workstation lessons that are worth reusing
3. in `Physics Trends Across Nbos And U2`, look at how the observables move across the physical ladder
4. in `Active Tune Candidates` and `Active Running Stage Jobs`, inspect what is still being tested

For hard points, do not trust short traces by themselves.
The real gate is whether `squareOcc` and `IPR` stay stable after the retained cut and agree across seed families.

## Current Production Interpretation

On the present workstation campaign:

- the easy baseline ladder already shows very weak dependence on deeper `beta` / smaller `dtau`
- the hard production question is now high-`U2`, high-`Nbos` thermalization
- the exact active blocker changes over time as the size ladder is promoted

The authoritative status of that campaign is intentionally kept out of this README and maintained instead in:

- `PRODUCTION-RAMP.md`
- `HMC-REFERENCE.md`
- `data/triangular_hmc_production/overview/report.md`
