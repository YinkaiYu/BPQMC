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
  - does the good `diag2048` behavior survive a deeper retained window?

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
  - single-seed probes on `51001` and `52001`

Current interpretation:

- `dt=5e-05` is promising but seed-family sensitive
- `dt=5.5e-05` is too aggressive for `51001`
- `dt=4.5e-05` is the main rescue candidate for the bad seed family

## Immediate Next Steps

1. Keep collecting the active `Nbos=1e5, U2=1000` branches until one of these becomes decisive:
   - `hyb2, 16 x 5e-05, 4096/2048/2048`
   - `hyb2, 16 x 4.5e-05, 2048/1024/1024`
   - `hyb2, 16 x 4.5e-05, 4096/2048/2048` on `seed51001`
2. If `dt=4.5e-05` stabilizes `51001` while keeping `52001` healthy, promote it to the main `N=1e5` multi-seed branch.
3. If `dt=4.5e-05` still fails on the deep `51001` probe, keep `dt=5e-05` as the fast lead and widen the hybrid/local or mass-geometry search only after the current long stages finish.
4. Only after `L=6, Nbos=1e5, U2=1000` looks retained-window stable across seed families should the branch promote to:
   - `L=8`
   - then `L=10`
   - then `L=12`
5. Do not revisit deeper `beta/dtau` ramps before the `N=1e5` promotion is under control.

## Resume Checklist

When context is lost:

1. Open `data/triangular_hmc_production/overview/report.md`
2. Check `Current Representative Stage Per Case`
3. Check `Best Live Candidate Per Case`
4. Check `Active Running Stage Jobs`
5. Continue the current blocker only; do not reopen old low-level tuning branches unless the current live lead clearly fails
