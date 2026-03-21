# HMC Reference Notes

This document is the detailed handoff note for future production and HPC tuning.
Keep concrete tuning lessons, validated geometries, and failure modes here.

For the short live checklist, see `PRODUCTION-RAMP.md`.
For the user-facing progress report, see `data/triangular_hmc_production/overview/report.md`.

## Scope

The small-parameter local-vs-HMC correctness campaign is closed.
This document only covers the production-grade triangular HMC ramp.

The current production objective is:

- lattice: `triangular`
- target physics line: `L>=21`, `Nbos=1e5`, `U2=1e3`, `U1=0`
- projector target: `beta=256`, `dtau=0.001`
- primary thermalization diagnostics: `squareOcc`, `IPR`

## Canonical Toolchain

Main driver:

- `test/production_hmc.py`

Main subcommands:

- `tune`
- `collect-tune`
- `stage`
- `collect`
- `report`

Main unified progress page:

- `data/triangular_hmc_production/overview/report.md`

Main merged renderer:

- `test/render_hmc_production_overview.py`

Live renderer for unfinished stages:

- `test/render_hmc_live_progress.py`

Recommended interpreter for Python post-processing:

- `/home/yyk/conda/envs/notebook/bin/python`

## Key Design Lesson

The production HMC difficulty is not mainly acceptance.
It is the mismatch between:

- high-momentum hard modes, which limit `dt`
- low-momentum collective modes, which control `squareOcc` and `IPR`

The production fixes therefore target proposal geometry, not the sampled distribution:

- mode-dependent masses
- trajectory-length jitter
- hybrid local sweeps between HMC proposals

## Meaning Of The Current Preconditioner

Representative current geometry:

- `hmc_mass = 16`
- `uniform_mass = 0.25`
- `shell_map = 0.125,0.125,0.25,0.25,0.5,0.5`
- `jitter = 8`
- `hmc_hybrid_local_sweeps = 2`

Interpretation:

- `hmc_mass=16`
  - residual high-momentum modes
- `uniform_mass=0.25`
  - exact spatially uniform mode on each tau slice
- `shell_map=0.125,0.125,0.25,0.25,0.5,0.5`
  - first six nonzero triangular momentum shells use those masses
  - higher shells fall back to `hmc_mass`
- `jitter=8`
  - randomizes trajectory length around `Nfrog`
- `hybrid_local_sweeps=2`
  - inserts two local sweeps between HMC proposals

Implementation note:

- this is effectively a low-dimensional Fourier-space mass preconditioner
- the code uses prebuilt cosine/sine shell bases rather than an external FFT library call in the hot loop

## Baseline Projector Lesson

The easy baseline ladder:

- `L=6`, `Nbos=1e3`, `U2=1`

already shows very weak projector dependence across:

- `beta=32 -> 192`
- `dtau=0.01 -> 0.002`

Representative relative movement is only about:

- `squareOcc ~ 7.6e-4`
- `IPR ~ 7.7e-4`

Practical consequence:

- on the workstation campaign, pushing `beta` deeper is no longer the main priority
- higher `U2` and `Nbos` promotion is the real blocker

## Validated Workstation Ladder

Stage-healthy reference rungs:

- `L=6`, `Nbos=1e4`, `U2=1`
  - `mass=16`, `uniform_mass=1`, `nfrog=20`, `dt=0.008`
- `L=6`, `Nbos=1e4`, `U2=10`
  - `mass=4`, `nfrog=16`, `dt=0.006`
- `L=6`, `Nbos=1e4`, `U2=30`
  - `mass=16`, `uniform_mass=1`, `nfrog=12`, `dt=0.006`
- `L=6`, `Nbos=1e4`, `U2=100`
  - `mass=16`, `uniform_mass=1`, `nfrog=20`, `dt=0.001`

Representative hard-coupling reference:

- `L=6`, `Nbos=1e4`, `U2=1000`
- geometry:
  - `mass=16`
  - `uniform_mass=0.25`
  - `shell_map=0.125,0.125,0.25,0.25,0.5,0.5`
  - `jitter=8`
  - `hybrid_local_sweeps=2`
  - `nfrog=24`
  - `dt=3.5e-05`
- retained-window stage:
  - `2048 / 1024 / 1024`
  - seed families `50001,51001,52001`
  - formal `3/3 stable_window`
  - `max drift≈0.023`
  - `repeat span≈0.209`
  - `acceptance≈0.988`
  - `ESS/sec≈0.581`

This is the first hard point where the current preconditioned hybrid geometry is clearly reusable.

## Closed And Weakened Lines

These routes were useful during bring-up but should not be reopened casually:

- scalar-mass only HMC on `U2=1000`
- uniform-only split on `U2=1000`
- shell1-only and shell2-only paths
- grouped `lowk` and grouped `midk` families without the final shell-map-plus-hybrid mix
- non-hybrid shell-map branches that still showed strong retained-window drift

Use them only as historical controls if a future change needs regression context.

## Current Blocker: `L=6, Nbos=1e5, U2=1000`

Imported conservative control:

- same `uniform_mass=0.25 + shell_map A + jitter=8 + hyb2`
- `nfrog=24`, `dt=3.5e-05`
- `1024 / 512 / 512`
- single seed `50001`
- formal `1/1 stable_window`
- but slow:
  - `tau_int(doubleOcc)≈27.8`
  - `ESS/sec≈0.012`

Current faster live lead:

- `hyb2`
- `nfrog=16`
- `dt=5e-05`
- same `uniform_mass=0.25 + shell_map A + jitter=8`
- active deeper branch:
  - `4096 / 2048 / 2048`
  - seed families `50001,51001,52001`

Observed seed-family lesson:

- `seed52001` can already be healthy on `dt=5e-05`
- `seed51001` can still fall into a bad basin on the same geometry
- current `dt` bracket:
  - `4.5e-05`
  - `5e-05`
  - `5.5e-05`
- current interpretation:
  - `5e-05` is the strongest deeper multi-seed branch so far
  - `4.5e-05` is the current multi-seed rescue candidate
  - `5.5e-05` is no longer excluded:
    - it is healthy on the completed `2048 / 1024 / 1024` single-seed probes
    - but it still needs multi-seed retained-window confirmation

This means the open question is no longer:

- “can `Nbos=1e5, U2=1000` move at all?”

It is now:

- “can the same geometry remain stable across seed families without falling back to the very slow imported control?”

## Current Active Queue

The active queue has two layers:

### 1. Settle the `L=6, Nbos=1e5, U2=1000` frontier

- multi-seed deeper branches:
  - `hyb2, 16 x 5e-05, 4096 / 2048 / 2048`
  - `hyb2, 24 x 3.5e-05, 4096 / 2048 / 2048`
  - `hyb2, 16 x 4.5e-05, 2048 / 1024 / 1024`
  - `hyb2, 16 x 5.5e-05, 2048 / 1024 / 1024`
  - `hyb3, 16 x 5e-05, 4096 / 2048 / 2048`
- deep single-seed controls:
  - `hyb2, 16 x 4.5e-05, 4096 / 2048 / 2048, seed51001`
  - `hyb2, 16 x 5.5e-05, 4096 / 2048 / 2048, seed51001`
  - `hyb2, 16 x 5.5e-05, 4096 / 2048 / 2048, seed52001`

### 2. Start the size promotion immediately instead of waiting idle

Imported `L=8, Nbos=1e5, U2=1000` tune:

- inherited geometry:
  - `mass=16`
  - `uniform_mass=0.25`
  - `shell_map=0.125,0.125,0.25,0.25,0.5,0.5`
  - `jitter=8`
  - `hmc_hybrid_local_sweeps=2`
- active grid:
  - `16 x 4.5e-05`
  - `16 x 5e-05`
  - `16 x 5.5e-05`
  - `24 x 3.5e-05`
- current early signal:
  - `16 x 4.5e-05` already completed `rep0`
  - `Accept_HMC = 1.0`
  - `Tot CPU time ≈ 121.6 s`
  - still provisional until the other grid points and seeds finish

## How To Read The Unified Overview

Always read these sections in `data/triangular_hmc_production/overview/report.md`:

1. `Current Representative Stage Per Case`
2. `Best Live Candidate Per Case`
3. `Active Partial Stage Candidates`
4. `Active Running Stage Jobs`
5. `Live Progress`

Important interpretation rules:

- the dashed line in trace plots is only the configured `thermal_cut`
- overlaid lines are independent stage runs, not one continued chain
- short traces can look flat before a later slow-mode drift appears
- judge the worst retained repeat, not only the mean drift
- also read `repeat span`; different seeds can settle on different plateaus even when each trace looks locally flat

## Practical Tuning Lessons

### 1. Deeper retained windows matter

Many branches that looked acceptable on:

- `512 / 256 / 32`

were still drifting when pushed to:

- `1024 / 512 / 512`
- `2048 / 1024 / 1024`

Do not trust short windows on hard points.

### 2. Acceptance is secondary

For strong-coupling points, it was often better to shrink `dt` and improve retained-window stability than to chase the old `70%–85%` acceptance target mechanically.

### 3. Hybrid local sweeps were decisive

Static Fourier-mass tuning alone was not enough on the hardest `U2=1000` workstation points.
The first clearly reusable geometry required:

- shell-map preconditioning
- jitter
- hybrid local sweeps

### 4. Seed-family sensitivity is real

At `Nbos=1e5, U2=1000`, one seed family can look healthy while another still drifts strongly on the same geometry.
This is why explicit `--seed-base-values 50001,51001,52001` is now standard.

## HPC-Oriented Advice

- Keep all stage roots resumable.
- Use `collect` and `collect-tune` instead of rerunning completed work.
- Keep the user-facing progress in the merged overview only.
- Before pushing to larger `L`, confirm retained-window stability across seed families on the current rung.
- On HPC, do not blindly inherit the last workstation `dt`; rerun a short tune after every substantial physics promotion.

## Next Promotion Order

Unless the current blocker fails decisively, keep the order:

1. finish settling `L=6, Nbos=1e5, U2=1000`
2. in parallel, finish the imported `L=8` tune and promote it as soon as a retained-window stage is justified
3. promote to `L=10`
4. promote to `L=12`
5. only then revisit whether deeper `beta/dtau` scans are still necessary
6. after a healthy `L=12` target rung exists, start the `L>=21` / HPC preparation phase
