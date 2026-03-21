# Production Ramp Plan

This note is the persistent execution plan for the triangular-lattice production HMC ramp.
It is intentionally shorter and more action-oriented than `HMC-REFERENCE.md`.
`HMC-REFERENCE.md` remains the main narrative handoff note; this file is the live checklist.

## Final Target

- lattice: `triangular`
- physics target: `Nbos = 1e5`, `U2 = 1e3`, `U1 = 0`
- size target: `L >= 21`
- projector target: `beta = 256`, `dtau = 0.001`
- key observables: `squareOcc`, `IPR`

## Decision Rules

- Do not promote to a harder rung until `squareOcc` and `IPR` look stable across retained windows.
- Prefer deeper `U2` / `Nbos` ramps over deeper `beta/dtau` ramps when the representative baseline
  ladder already changes only weakly with projector settings.
- Treat short `tune` scans at large `U2` as provisional only.
  Any candidate that looks good on `64 / 32 / 32` must still be checked by a long `stage`.
- If every tune candidate is stuck, do not create a usable recommendation.
  Shrink `dt`, increase `nfrog`, or deepen the tune before launching a long stage.
- When static Fourier-mass tuning stops helping, allow a small number of hybrid local sweeps
  between HMC proposals before escalating to a more invasive integrator rewrite.

## Current Baseline Conclusion

- Representative baseline: `L = 6`, `Nbos = 1e3`, `U2 = 1`
- Healthy ladder through:
  - `beta = 32`, `dtau = 0.01`
  - `beta = 64`, `dtau = 0.01`
  - `beta = 96`, `dtau = 0.008`
  - `beta = 128`, `dtau = 0.005`
  - `beta = 160`, `dtau = 0.004`
- The representative overview now shows only about `7.6e-4` relative movement in `squareOcc`
  and `7.7e-4` in `IPR` across `beta = 32 -> 192`, `dtau = 0.01 -> 0.002`.
- Therefore the active workstation priority is the higher-`U2` ladder, not deeper projector scans.

## Current Healthy Rungs

- `L = 6`, `Nbos = 1e4`, `U2 = 1`
  - preconditioned stage winner:
    - `mass = 16`
    - `uniform_mass = 1`
    - `shell1_mass = 0`
    - `nfrog = 20`
    - `dt = 0.008`
- `L = 6`, `Nbos = 1e4`, `U2 = 10`
  - scalar-mass stage winner:
    - `mass = 4`
    - `nfrog = 16`
    - `dt = 0.006`
- `L = 6`, `Nbos = 1e4`, `U2 = 30`
  - preconditioned stage winner:
    - `mass = 16`
    - `uniform_mass = 1`
    - `shell1_mass = 0`
    - `nfrog = 12`
    - `dt = 0.006`
- `L = 6`, `Nbos = 1e4`, `U2 = 100`
  - conservative preconditioned stage winner:
    - `mass = 16`
    - `uniform_mass = 1`
    - `shell1_mass = 0`
    - `nfrog = 20`
    - `dt = 0.001`
- `L = 6`, `Nbos = 1e4`, `U2 = 1000`
  - current representative hybrid shell-map winner:
    - `mass = 16`
    - `uniform_mass = 0.25`
    - `shell_map = 0.125,0.125,0.25,0.25,0.5,0.5`
    - `jitter = 8`
    - `hybrid_local_sweeps = 2`
    - `nfrog = 24`
    - `dt = 0.000035`
    - `2048 / 1024 / 1024`
    - formal `3/3 stable_window`

## Active Rungs

- `L = 6`, `Nbos = 1e4`, `U2 = 300`
  - first tune grid had no viable candidate
  - current conservative long stage:
    - `mass = 16`
    - `uniform_mass = 1`
    - `shell1_mass = 0`
    - `nfrog = 28`
    - `dt = 0.0005`
  - current expectation:
    - the old `1024 / 512 / 512` stage is no longer the one to trust
    - the deeper `2048 / 1024 / 1024` rerun has already produced a much healthier formal
      `1/2` retained-window `stable_window` summary
    - the missing repeat still needs to be completed before `U2 = 300` can be treated as a fully
      settled representative rung
    - this rung is no longer the main blocker; `U2 = 1e3` already has a healthier representative branch
- `L = 6`, `Nbos = 1e4`, `U2 = 1e3`
  - the historical scalar/uniform-only, shell-by-shell, grouped low-|k|, grouped-`midk`,
    and non-hybrid shell-map ladders are now closed as references only
  - the current representative geometry is:
    - `mass = 16`
    - `uniform_mass = 0.25`
    - `shell_map = 0.125,0.125,0.25,0.25,0.5,0.5`
    - `jitter = 8`
    - `hybrid_local_sweeps = 2`
    - `nfrog = 24`
    - `dt = 0.000035`
    - `2048 / 1024 / 1024`
    - formal `3/3 stable_window`
    - `squareOcc/IPR drift/span max ≈ 0.023`
    - retained `repeat span ≈ 0.209`
    - `acceptance ≈ 0.988`
    - `ESS/sec ≈ 0.581`
  - the faster alternatives
    - `hyb2, 16 x 0.00005, 1024/512/512`
    - `hyb4, 12 x 0.00006, 1024/512/512`
    remain useful controls but both end as drifting comparisons rather than final representatives
- `L = 6`, `Nbos = 1e5`, `U2 = 1e3`
  - imported retained-window control:
    - reuse the same `shell-map A + jitter=8 + hyb2` geometry
    - `nfrog = 24`
    - `dt = 0.000035`
    - `1024 / 512 / 512`
    - current result: formal `1/1 stable_window`
    - `squareOcc/IPR drift/span max ≈ 0.039`
    - `acceptance ≈ 0.904`
    - `tau_int(doubleOcc) ≈ 27.838`
    - `ESS/sec ≈ 0.012`
  - current in-flight lead:
    - same shell-map geometry, `hyb2`
    - `nfrog = 16`
    - `dt = 0.00005`
    - active retained-window validation:
      - `2048 / 1024 / 1024`
      - explicit seed families `50001,51001,52001`
      - current live `rep0` already crossed the cut with
        `squareOcc/IPR drift/span ≈ 0.006`
    - deeper confirmation branch:
      - `4096 / 2048 / 2048`
      - explicit seed families `50001,51001,52001`
  - active control branches:
    - `hyb3`, `nfrog = 16`, `dt = 0.00005`, `2048 / 1024 / 1024`
    - older aggressive `hyb2`, `nfrog = 16`, `dt = 0.000065`, `1024 / 512 / 512`
  - active decision rule:
    - first check whether `hyb2, 16 x 0.00005` stays stable across the three seed families
      at `2048 / 1024 / 1024`
    - then require the same geometry to survive the deeper `4096 / 2048 / 2048` rerun
    - keep the slower `nf24 x 3.5e-05` control and `hyb3` comparison alive only as cross-checks

## Immediate Next Steps

1. Finish the active `Nbos = 1e5`, `U2 = 1000` retained-window comparison:
   - `hyb2, nf16, dt = 5e-05, 2048 / 1024 / 1024`
   - `hyb2, nf16, dt = 5e-05, 4096 / 2048 / 2048`
   - `hyb3, nf16, dt = 5e-05, 2048 / 1024 / 1024`
   - all on explicit seed families `50001,51001,52001`
2. Promote `hyb2, 16 x 0.00005` only if the deeper `4096 / 2048 / 2048` rerun stays retained-window stable.
3. Keep `U2 = 300` in the background only as a cross-check reference; it is no longer the
   pacing item for the whole ramp.
4. If `Nbos = 1e5`, `U2 = 1000` remains stage-stable at `L = 6`, decide whether the next
   promotion is `L = 8` or `L = 12` before deepening `beta/dtau`.
5. Treat the old `hyb4` and drifting fast `N = 1e4` branches as control geometries only.
   Do not let them replace the `hyb2, 24 x 0.000035, 2048 / 1024 / 1024` `N = 1e4`
   representative branch
   unless they also survive full retained-window collection.
6. Keep the broader Fourier mass-map direction in reserve, but do not reopen the older
   shell-only or grouped-band families unless the imported `Nbos = 1e5` promotion clearly fails.

## Current Early-Trace Reading

- `U2 = 1e3`, current retained-window lesson:
  - the first clearly reusable geometry is not a static Fourier-mass profile alone
  - the surviving branch is the hybrid shell-map route
  - deeper retained windows mattered more than shallow `512 / 256 / 32` scans:
    the same geometry only looked truly healthy once it was pushed to `2048 / 1024 / 1024`
  - `mk1 = 4`, `mk2 = 2`
  - grid:
    - `12 x 0.0003`
    - `16 x 0.00025`
    - `20 x 0.0002`
    - `24 x 0.00015`
  - all candidates still kept `acceptance = 1` with huge positive `DeltaH`
- `U2 = 1e3`, current combined low-|k| probe:
  - first family `m_lowk = 4`
  - `12 x 0.0003` already dies with `acceptance = 0`
  - `16 x 0.00025` and `20 x 0.0002` both later end as `strong_drift`
  - second family `m_lowk = 2`
  - `12 x 0.00025` dies with `acceptance = 0`
  - `16 x 0.0002` is the closed moving-family reference
  - completed moving-family stages still remain `strong_drift`
  - third family `m_lowk = 1`
  - tune winner: `20 x 0.00012`
  - completed moving-family stages at `51001` / `52001` still remain `strong_drift`
  - partial three-family `256 / 128 / 32` stage also remains `strong_drift`
  - widened combined low-|k| `m_lowk = 0.5`, `lowk_shells = 4`
    - tune winner: `28 x 0.00005`
    - completed retained-window stage: still `strong_drift`
  - widened combined low-|k| `m_lowk = 0.25`, `lowk_shells = 4`
    - tune winner: `28 x 0.000035`
    - completed retained-window stage: still `strong_drift`
  - low-|k| plus lighter uniform mode:
    - `mu = 0.5`, `m_lowk = 0.25`, `lowk_shells = 4`
    - tune winner: `24 x 0.00004`
    - completed retained-window stage is still `strong_drift`
  - widened grouped low-|k| follow-up:
    - `mu = 0.5`, `m_lowk = 0.25`, `lowk_shells = 6`
    - best completed tune point remains `20 x 0.00004`
    - the wider grouped block is slower and more conservative, not healthier
  - current grouped-`midk` probe:
    - `mu = 0.5`, `m_lowk = 0.25`, `lowk_shells = 4`
    - `m_midk = 1`, `midk_shells = 2`
    - completed short-tune winner: `20 x 0.00004`
    - completed short-tune summary across `50001,51001,52001`:
      - `acceptance ≈ 1.000`
      - `tau_int(doubleOcc) ≈ 8.66`
      - `ESS/sec ≈ 0.390`
    - active retained-window follow-up:
      - `20 x 0.00004`, `512 / 256 / 32`
      - explicit seed families `50001,51001,52001`
- Working interpretation:
  - shell1-only preconditioning helped the very early trace shape but did not solve the retained-window drift
  - the first shell2 family also failed on completed stages
  - the lighter shell2 follow-up also failed to produce a genuinely selective tune window
  - the broader combined low-|k| family is the first path that produces both
    unstable points and nearby sane-`DeltaH` points
  - however, `m_lowk = 4`, `2`, and the first completed `m_lowk = 1` stages are all still too drifty
    on retained windows
  - the main question has therefore shifted from mere movement to whether a lighter broad low-|k|
    mass can reduce worst-repeat retained drift without falling back into frozen or zero-accept basins

## Medium-Term Ladder

Use this order unless a rung clearly blocks:

1. `L = 6`, `Nbos = 1e4`, `U2 = 1e2`
2. `L = 6`, `Nbos = 1e4`, `U2 = 3e2`
3. `L = 6`, `Nbos = 1e4`, `U2 = 1e3`
4. `L = 6`, `Nbos = 1e5`, `U2 = 1e3`
5. `L = 8`, easier anchor + main target line
6. `L = 10`, easier anchor + main target line
7. `L = 12`, easier anchor + main target line
8. only then revisit whether deeper `beta/dtau` scans are still needed on the target line

## HPC Handoff Notes

- Every stage should remain resumable with `collect` / `report`.
- Keep using the unified production entry point:
  - `data/triangular_hmc_production/overview/report.md`
- For future HPC work, do not assume the last tuned workstation parameters are final.
  Re-run at least a short `tune` on the new rung before committing a long batch campaign.
