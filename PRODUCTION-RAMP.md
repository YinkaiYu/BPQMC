# Production Ramp Plan

This file is the persistent execution checklist for the current triangular-lattice HMC production ramp.
It should stay short, current, and actionable.

For the detailed tuning lessons and HPC-oriented handoff, see `HMC-REFERENCE.md`.
For the user-facing progress report, see `data/triangular_hmc_production/overview/report.md`.

## Final Target

- lattice: `triangular`
- physics target: `Nbos = 1e5`, `U2 = 1e3`, `U1 = 0`
- size target: `L >= 21`
- projector target: `beta = 256`, `dtau = 0.001`
- primary observables: `squareOcc`, `IPR`

## Promotion Rules

- Do not promote a rung until the retained-window behavior of `squareOcc` and `IPR` is believable.
- Judge the worst retained repeat first, then the cross-repeat mismatch (`repeat span`).
- Prefer deeper `U2` / `Nbos` promotion over deeper `beta/dtau` promotion once the baseline projector ladder is already weakly changing.
- Treat short `tune` scans as provisional only.
- If static Fourier-mass tuning plateaus, allow a small number of hybrid local sweeps before attempting more invasive integrator work.

## Validated Base

- baseline projector ladder:
  - `L=6`, `Nbos=1e3`, `U2=1`
  - healthy through `beta=160`, `dtau=0.004`
  - representative projector dependence is already weak
- higher-`U2` stage-healthy rungs:
  - `L=6`, `Nbos=1e4`, `U2=1`
  - `L=6`, `Nbos=1e4`, `U2=10`
  - `L=6`, `Nbos=1e4`, `U2=30`
  - `L=6`, `Nbos=1e4`, `U2=100`
- representative `U2=1000` workstation rung:
  - `L=6`, `Nbos=1e4`
  - `mass=16`
  - `uniform_mass=0.25`
  - `shell_map=0.125,0.125,0.25,0.25,0.5,0.5`
  - `jitter=8`
  - `hmc_hybrid_local_sweeps=2`
  - `nfrog=24`
  - `dt=3.5e-05`
  - `2048 / 1024 / 1024`
  - formal `3/3 stable_window`

## Current Blocker

- case:
  - `L=6`, `Nbos=1e5`, `U2=1000`, `beta=32`, `dtau=0.01`
- imported control:
  - `hyb2`
  - `nfrog=24`
  - `dt=3.5e-05`
  - `1024 / 512 / 512`
  - numerically stable but too slow
- current active geometry:
  - `mass=16`
  - `uniform_mass=0.25`
  - `shell_map=0.125,0.125,0.25,0.25,0.5,0.5`
  - `jitter=8`
  - `hmc_hybrid_local_sweeps=2`

## Current Leading Branches

Current primary live branch:

- `hyb2`
- `nfrog=16`
- `dt=5e-05`
- `4096 / 2048 / 2048`
- seed families `50001,51001,52001`
- current question:
  - can the third seed family preserve the current `2/3 stable_window` result?

Current conservative deep control:

- `hyb2`
- `nfrog=24`
- `dt=3.5e-05`
- `4096 / 2048 / 2048`
- seed families `50001,51001,52001`

Current `dt` bracket for seed sensitivity:

- `hyb2`, `nfrog=16`, `dt=4.5e-05`
  - multi-seed `2048 / 1024 / 1024`
  - deep `seed51001` single-seed `4096 / 2048 / 2048`
- `hyb2`, `nfrog=16`, `dt=5.5e-05`
  - multi-seed `2048 / 1024 / 1024`
  - deep single-seed probes on `51001` and `52001`

Current imported next rung:

- `L=8`, `Nbos=1e5`, `U2=1000`
- inherited geometry:
  - `mass=16`
  - `uniform_mass=0.25`
  - `shell_map=0.125,0.125,0.25,0.25,0.5,0.5`
  - `jitter=8`
  - `hmc_hybrid_local_sweeps=2`
- active tune grid:
  - `16 x 4.5e-05`
  - `16 x 5e-05`
  - `16 x 5.5e-05`
  - `24 x 3.5e-05`
- current early signal:
  - `16 x 4.5e-05` has already completed `rep0`
  - `Accept_HMC = 1.0`
  - `Tot CPU time ≈ 121.6 s`
  - still provisional until more grid points and seed families finish

Current interpretation:

- `dt=5e-05` is now the strongest deeper multi-seed branch at `L=6`
- `dt=4.5e-05` is the current multi-seed rescue branch and remains competitive
- `dt=5.5e-05` is no longer ruled out:
  - it is healthy on both completed `2048 / 1024 / 1024` single-seed probes
  - but it still needs multi-seed retained-window confirmation

## Immediate Next Steps

1. Keep collecting the active `L=6, Nbos=1e5, U2=1000` branches until one of these becomes decisive:
   - `hyb2, 16 x 5e-05, 4096/2048/2048`
   - `hyb2, 16 x 4.5e-05, 2048/1024/1024`
   - `hyb2, 16 x 5.5e-05, 2048/1024/1024`
   - deep `4096 / 2048 / 2048` single-seed probes at `4.5e-05` and `5.5e-05`
2. In parallel, finish the imported `L=8, N=1e5, U2=1000` tune grid and decide whether the `L=6` leading geometry ports cleanly in size.
3. If `L=6` and the imported `L=8` tune both remain healthy, promote the best `L=8` candidate to a retained-window stage immediately instead of reopening new `L=6` geometry scans.
4. Only after `L=8` looks retained-window stable across seed families should the branch promote to:
   - `L=10`
   - then `L=12`
5. Do not revisit deeper `beta/dtau` ramps before the `N=1e5` size promotion is under control.

## Active Jobs Snapshot

At the moment this file was updated, the active frontier queue was:

- `L=6, N=1e5, U2=1000`
  - `hyb2, 16 x 5e-05, 4096/2048/2048, seedfamily3`
  - `hyb2, 24 x 3.5e-05, 4096/2048/2048, seedfamily3`
  - `hyb2, 16 x 4.5e-05, 2048/1024/1024, seedfamily3`
  - `hyb3, 16 x 5e-05, 4096/2048/2048, seedfamily3`
  - `hyb2, 16 x 5.5e-05, 2048/1024/1024, seedfamily3`
  - `hyb2, 16 x 4.5e-05, 4096/2048/2048, seed51001`
  - `hyb2, 16 x 5.5e-05, 4096/2048/2048, seed51001`
  - `hyb2, 16 x 5.5e-05, 4096/2048/2048, seed52001`
- `L=8, N=1e5, U2=1000`
  - imported tune grid:
    - `16 x 4.5e-05`
    - `16 x 5e-05`
    - `16 x 5.5e-05`
    - `24 x 3.5e-05`

## Resume Checklist

When context is lost:

1. Open `data/triangular_hmc_production/overview/report.md`
2. Check `Current Representative Stage Per Case`
3. Check `Best Live Candidate Per Case`
4. Check `Active Running Stage Jobs`
5. Continue the current blocker only; do not reopen old low-level tuning branches unless the current live lead clearly fails
