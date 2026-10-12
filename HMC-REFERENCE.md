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

Stage monitor:

- `test/monitor_hmc_stage_roots.py`

Tune monitor:

- `test/monitor_hmc_tune_roots.py`

Legacy live renderer for unfinished stages:

- `test/render_hmc_live_progress.py`

Recommended interpreter for Python post-processing:

- `/home/yyk/conda/envs/notebook/bin/python`

## Long-Run Automation Notes

The workstation campaign is now set up so long tune/stage queues can survive context loss.

Key persistence files:

- `stage` writes `stage_config.json`
- `tune` writes `tune_config.json`

Practical consequence:

- `collect --work-root ROOT` can rebuild a stage summary without retyping the launch grid
- `collect-tune --work-root ROOT` can rebuild a tune summary without retyping the tune grid
- the tune/stage monitors can auto-collect partial repeats and rerender the merged overview while jobs are still running

Current live monitor logs:

- `data/triangular_hmc_production/overview/monitor_l8_nf16_hyb78_stage.log`
- `data/triangular_hmc_production/overview/monitor_l8_nf16_hyb78_tunes.log`
- `data/triangular_hmc_production/overview/monitor_l8_nf16_hyb910_tunes.log`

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

## Resolved Hard Reference: `L=6, Nbos=1e5, U2=1000`

Final workstation winner:

- geometry:
  - `mass=16`
  - `uniform_mass=0.25`
  - `shell_map=0.125,0.125,0.25,0.25,0.5,0.5`
  - `jitter=8`
  - `hybrid_local_sweeps=2`
  - `nfrog=16`
  - `dt=5e-05`
- retained-window stage:
  - `4096 / 2048 / 2048`
  - seed families `50001,51001,52001`
  - formal `3/3 stable_window`
  - `max drift≈0.008`
  - `repeat span≈0.002`
  - `acceptance≈0.902`
  - `ESS/sec≈0.558`

Conservative deep control:

- same geometry family with:
  - `nfrog=24`
  - `dt=3.5e-05`
  - `4096 / 2048 / 2048`
  - formal `3/3 stable_window`
  - `max drift≈0.031`
  - `repeat span≈0.003`
  - `ESS/sec≈0.479`

Bracket conclusion:

- `4.5e-05` is usable but weaker:
  - multi-seed `2048 / 1024 / 1024`
  - `max drift≈0.058`
  - `repeat span≈0.043`
- `5.5e-05` is too fragile as the main promotion path:
  - single-seed deep probes can look healthy
  - multi-seed retained-window branch still drifted strongly

Reusable lesson:

- once this `uniform_mass=0.25 + shell_map A + jitter=8 + hyb2` geometry is active,
  the main decision is the `dt` bracket rather than inventing a new preconditioner family
- on this hardest `L=6` point, the best tradeoff was:
  - keep `hyb2`
  - shorten to `nfrog=16`
  - push `dt` to `5e-05`
  - validate on deep retained windows and explicit seed families

## Current Blocker: `L=8, Nbos=1e5, U2=1000`

Latest status update:

- prefer this update block over the older chronological narrative below
- retained-window families now closed as failed:
  - imported `hyb2` quartet
  - higher-hybrid controls `hyb3/hyb4`
  - reopened `hyb5/hyb6` quartet
  - terminal `nf12_wave2` pair:
    - `hyb6, 12 x 6.5e-05, diag2048`: `strong_drift`, `mean≈0.456`, `worst≈0.492`, `cross≈8.457`
    - `hyb5, 12 x 6.5e-05, diag2048`: `strong_drift`, `mean≈0.734`, `worst≈0.799`, `cross≈5.123`
  - proactive fallback `hyb7/hyb8` pair:
    - `hyb7, 12 x 6.5e-05, diag2048`: `strong_drift`, `mean≈0.568`, `worst≈0.598`, `cross≈0.630`
    - `hyb8, 12 x 6.5e-05, diag2048`: `strong_drift`, `mean≈0.707`, `worst≈0.789`, `cross≈0.687`
- latest fully collected retune wave:
  - `hyb9-12`
  - `nfrog=12`
  - `dt in {6e-05, 6.5e-05, 7e-05}`
  - same imported mass geometry
  - current `3/3` short-tune snapshot:
    - in-wave leader:
      - `hyb9, 12 x 6.5e-05`
      - `acceptance≈0.927`
      - `tau_int(doubleOcc)≈11.94`
      - `ESS/sec≈0.0129`
      - `DeltaH_abs_max≈8.65`
    - strongest calm alternate:
      - `hyb12, 12 x 6e-05`
      - `acceptance≈0.948`
      - `tau_int(doubleOcc)≈10.94`
      - `ESS/sec≈0.0126`
      - `DeltaH_abs_max≈6.53`
    - immediate same-family fallback:
      - `hyb9, 12 x 6e-05`
      - `acceptance≈0.948`
      - `tau_int(doubleOcc)≈12.77`
      - `ESS/sec≈0.0123`
- resolved partial retry from that wave:
  - retained-window queue:
    - `hyb9, 12 x 6.5e-05, diag2048`, seedfamily3
    - `hyb9, 12 x 6e-05, diag2048`, seedfamily3
    - `hyb12, 12 x 6e-05, diag2048`, seedfamily3
    - `hyb10, 12 x 6.5e-05, diag2048`, seedfamily3
  - all four timed out at `run-timeout-sec=8000`
  - despite not reaching full `2048` bins, they still produced useful post-cut failure evidence:
    - measured bins landed around `1358-1717`
    - partial worst drift already sat at about `0.54-0.64`
  - practical interpretation:
    - the whole `nf12` retune wave still failed at retained-window scale
    - do not reopen it before exhausting the remaining `nf16` bracket
- resolved `nf16` lower control:
  - `hyb5, 16 x 5e-05, diag2048`
    - all three seeds: `strong_drift`
    - family worst drift≈`0.818`
  - `hyb6, 16 x 5e-05, diag2048`
    - one `slow_drift`, two `strong_drift`
    - family worst drift≈`0.652`
- resolved upper-side `nf16` failures:
  - `hyb5, 16 x 5.5e-05, diag2048`
    - family `strong_drift`
    - `mean drift≈0.606`
    - `worst drift≈0.683`
    - `cross-seed span≈2.156`
  - `hyb5, 16 x 6e-05, diag2048`
    - family `strong_drift`
    - `mean drift≈0.666`
    - `worst drift≈0.717`
    - `cross-seed span≈2.234`
  - `hyb6, 16 x 5.5e-05, diag2048`
    - family `strong_drift`
    - `mean drift≈0.325`
    - `worst drift≈0.597`
    - `cross-seed span≈11.330`
  - `hyb6, 16 x 6e-05, diag2048`
    - family `strong_drift`
    - `mean drift≈0.546`
    - `worst drift≈0.632`
    - `cross-seed span≈1.717`
- newly settled `hyb7/hyb8` retained-window failures:
  - `hyb8, 16 x 5.75e-05, diag2048`
    - family `strong_drift`
    - `mean drift≈0.510`
    - `worst drift≈0.614`
    - `cross-seed span≈14.320`
  - `hyb8, 16 x 5.5e-05, diag2048`
    - family `strong_drift`
    - `mean drift≈0.500`
    - `worst drift≈0.739`
    - `cross-seed span≈1.726`
  - `hyb7, 16 x 6e-05, diag2048`
    - family `strong_drift`
    - `mean drift≈0.388`
    - `worst drift≈0.664`
    - `cross-seed span≈24.505`
  - `hyb7, 16 x 5.25e-05, diag2048`
    - family `strong_drift`
    - `mean drift≈0.653`
    - `worst drift≈0.804`
    - `cross-seed span≈0.891`
- newly settled lower-`dt` `hyb7/hyb8` retained-window failures:
  - `hyb8, 16 x 5e-05, diag2048`
    - family `strong_drift`
    - `mean drift≈0.592`
    - `worst drift≈0.824`
    - `cross-seed span≈8.991`
  - `hyb8, 16 x 5.25e-05, diag2048`
    - family `strong_drift`
    - `mean drift≈0.379`
    - `worst drift≈0.641`
    - `cross-seed span≈1.560`
  - `hyb7, 16 x 5e-05, diag2048`
    - family `strong_drift`
    - `mean drift≈0.768`
    - `worst drift≈0.872`
    - `cross-seed span≈1.019`
  - `hyb7, 16 x 5.5e-05, diag2048`
    - family `strong_drift`
    - `mean drift≈0.484`
    - `worst drift≈0.588`
    - `cross-seed span≈16.972`
- current active retained-window quartet:
  - none
  - the full `hyb7/hyb8, nf16` reopen is now settled and failed
- current live readout as of `2026-03-25`:
  - the first `hyb7/hyb8, nf16` retained-window reopen is fully collected and failed `4/4`
  - the second lower-`dt` quartet is also fully collected and failed `4/4`
  - the final remaining quartet is now also fully collected and failed `4/4`:
    - `hyb7, 16 x 5.75e-05, diag2048`: `strong_drift`, `mean≈0.329`, `worst≈0.690`, `cross≈2.406`
    - `hyb7, 16 x 6.25e-05, diag2048`: `strong_drift`, `mean≈0.518`, `worst≈0.685`, `cross≈0.405`
    - `hyb8, 16 x 6e-05, diag2048`: `strong_drift`, `mean≈0.544`, `worst≈0.649`, `cross≈1.685`
    - `hyb8, 16 x 6.25e-05, diag2048`: `strong_drift`, `mean≈0.576`, `worst≈0.661`, `cross≈2.017`
  - across all three quartets, the entire `hyb7/hyb8, nf16` 12-point wave is exhausted with no family-level survivor
  - the real open question is now which point in the next same-geometry `nf16` retune bracket is worth promoting back to `diag2048`
- current same-geometry reopen after that failure:
  - collected next bracket launched on `2026-03-25 01:25`:
    - `hyb9`, `dt in {5e-05, 5.25e-05, 5.5e-05, 5.75e-05, 6e-05, 6.25e-05}`
    - `hyb10`, `dt in {5e-05, 5.25e-05, 5.5e-05, 5.75e-05, 6e-05, 6.25e-05}`
  - fixed controls:
    - keep `nfrog=16`
    - keep `mass=16 + uniform_mass=0.25 + shell_map A + jitter=8`
    - seed family `50001,51001,52001`
  - rationale:
    - stay inside the next `nf16` bracket without reopening geometry
    - keep workstation occupancy at `12/12`
    - the older `nf12` short-tune wave already degraded beyond `hyb10`, so `hyb11/hyb12` are lower-priority follow-ons, not the first reopen
- current promoted retained-window batch as of `2026-03-25 05:47:55`:
  - `hyb10, 16 x 6e-05, diag2048`
  - `hyb10, 16 x 6.25e-05, diag2048`
  - `hyb9, 16 x 5e-05, diag2048`
  - `hyb9, 16 x 5.5e-05, diag2048`
- reusable batch-selection rule for the `hyb9/hyb10 -> hyb11/hyb12` frontier:
  - batch 1 = top two short-tune leads inside each `hyb`, ranked by viable-first then `ESS/sec`, `tau`, and `DeltaH_abs_max`
  - batch 2 = if batch 1 fails `4/4`, promote the remaining lower-`dt` pair inside each `hyb`
  - batch 3 = only if batch 2 also fails `4/4`, exhaust the remaining four untested points
  - if any `diag2048` family survives, deepen only the best family to `4096 / 2048 / 2048`
  - if the whole `hyb9/hyb10` wave fails, reopen only `hyb11/hyb12, nf16` at the same geometry
- current report/automation note:
  - `Frontier Focus` now also shows the frontier IPR sample-index trajectory for the newest useful frontier branches
  - stage launcher log:
    - `data/triangular_hmc_production/overview/launch_l8_nf16_hyb78_stage.log`
  - stage monitor log:
    - `data/triangular_hmc_production/overview/monitor_l8_nf16_hyb78_stage.log`
  - previous tune monitor log:
    - `data/triangular_hmc_production/overview/monitor_l8_nf16_hyb78_tunes.log`
  - current tune launch log:
    - `data/triangular_hmc_production/overview/launch_l8_nf16_hyb910_tune.log`
  - current tune monitor log:
    - `data/triangular_hmc_production/overview/monitor_l8_nf16_hyb910_tunes.log`
  - current retained-window launcher log:
    - `data/triangular_hmc_production/overview/launch_l8_nf16_hyb910_stage.log`
  - current auto-advance supervisor log:
    - `data/triangular_hmc_production/overview/auto_advance_l8_nf16_hyb910_wave.log`
  - supervisor script:
    - `test/auto_advance_l8_nf16_hyb910_wave.py`
- very important workstation lesson:
  - on `L=8, diag2048`, `run-timeout-sec=8000` is too short
  - use at least `12000` if you expect a full retained window on this workstation

Imported `L=6` geometry port:

- `mass=16`
- `uniform_mass=0.25`
- `shell_map=0.125,0.125,0.25,0.25,0.5,0.5`
- `jitter=8`
- `hybrid_local_sweeps=2`

Fully collected `L=8` tune bracket:

- imported control:
  - `16 x 4.5e-05`
  - `acceptance=1.0`
  - `tau_int(doubleOcc)≈12.77`
  - `ESS/sec≈0.0205`
  - `DeltaH_abs_max≈10.31`
- preferred alternate:
  - `16 x 5e-05`
  - `acceptance≈0.995`
  - `tau_int(doubleOcc)≈12.50`
  - `ESS/sec≈0.0273`
  - `DeltaH_abs_max≈9.48`
- viable backup:
  - `16 x 5.5e-05`
  - `acceptance=1.0`
  - `tau_int(doubleOcc)≈12.74`
  - `ESS/sec≈0.0267`
  - `DeltaH_abs_max≈11.02`
- calmer slower control:
  - `24 x 3.5e-05`
  - `acceptance=1.0`
  - `tau_int(doubleOcc)≈11.01`
  - `ESS/sec≈0.0246`
  - `DeltaH_abs_max≈4.93`

Current interpretation:

- short-tune ranking was misleading at this size point:
  - all four hyb2 retained-window branches failed at `2048 / 1024 / 1024`
  - representative verdicts:
    - `16 x 4.5e-05`: `3/3 strong_drift`, `max drift≈0.834`, `repeat span≈4.31`
    - `16 x 5e-05`: `3/3 strong_drift`, `max drift≈0.779`, `repeat span≈4.21`
    - `16 x 5.5e-05`: `3/3 strong_drift`, `max drift≈0.731`, `repeat span≈10.51`
    - `24 x 3.5e-05`: `3/3 strong_drift`, `max drift≈0.800`, `repeat span≈4.58`
- practical lesson:
  - at hard size promotions, a tune lead can still fail immediately once the retained window is made long enough
  - keep multiple retained-window branches alive if workstation cores are available
  - if the whole hyb2 family fails, the next lever is more hybrid local sweeps rather than another tiny `dt` bracket inside hyb2

Current `nf16` interpretation:

- already collected lower-`dt` control:
  - `hyb5, 16 x 5e-05, diag2048`, seedfamily3 single-seed aggregate
    - all three seeds: `strong_drift`
    - family worst drift≈`0.818`
  - `hyb6, 16 x 5e-05, diag2048`, seedfamily3 single-seed aggregate
    - one `slow_drift`, two `strong_drift`
    - family worst drift≈`0.652`
- newly collected upper-side failures:
  - `hyb5, 16 x 5.5e-05, diag2048`
    - family `strong_drift`
    - `mean drift≈0.606`
    - `worst drift≈0.683`
    - `cross-seed span≈2.156`
  - `hyb5, 16 x 6e-05, diag2048`
    - family `strong_drift`
    - `mean drift≈0.666`
    - `worst drift≈0.717`
    - `cross-seed span≈2.234`
- live partial reading as of `2026-03-24`:
  - the full `hyb5/hyb6, nf16, dt=5.5e-05/6e-05` retained-window upper bracket is now settled and failed
  - final `hyb6` verdicts:
    - `hyb6, 16 x 5.5e-05, diag2048`
      - family `strong_drift`
      - `mean drift≈0.325`
      - `worst drift≈0.597`
      - `cross-seed span≈11.330`
    - `hyb6, 16 x 6e-05, diag2048`
      - family `strong_drift`
      - `mean drift≈0.546`
      - `worst drift≈0.632`
      - `cross-seed span≈1.717`
  - practical lesson:
    - `hyb6, 16 x 5.5e-05` was the least-bad branch because two seeds looked calm
    - but late seed bifurcation can still dominate the family verdict, so always read the family aggregate and the per-seed table together
    - once the cross-seed split is this large, do not deepen the retained window; reopen tune instead
- next retained-window reopen from the `hyb7/hyb8` tune wave:
  - first promoted quartet:
    - `hyb8, 16 x 5.75e-05, diag2048`
      - family `strong_drift`
      - `mean drift≈0.510`
      - `worst drift≈0.614`
      - `cross-seed span≈14.320`
    - `hyb8, 16 x 5.5e-05, diag2048`
      - family `strong_drift`
      - `mean drift≈0.500`
      - `worst drift≈0.739`
      - `cross-seed span≈1.726`
    - `hyb7, 16 x 6e-05, diag2048`
      - family `strong_drift`
      - `mean drift≈0.388`
      - `worst drift≈0.664`
      - `cross-seed span≈24.505`
    - `hyb7, 16 x 5.25e-05, diag2048`
      - family `strong_drift`
      - `mean drift≈0.653`
      - `worst drift≈0.804`
      - `cross-seed span≈0.891`
  - practical lesson:
    - stronger hybrid-local mixing alone was not enough if the branch stayed on the same upper-`dt` side
    - the next reopen should stay at the same geometry and move downward in `dt`, not reopen the already failed quartet
- second retained-window reopen from the same tune wave:
  - lower-`dt` quartet:
    - `hyb8, 16 x 5e-05, diag2048`
      - family `strong_drift`
      - `mean drift≈0.592`
      - `worst drift≈0.824`
      - `cross-seed span≈8.991`
    - `hyb8, 16 x 5.25e-05, diag2048`
      - family `strong_drift`
      - `mean drift≈0.379`
      - `worst drift≈0.641`
      - `cross-seed span≈1.560`
    - `hyb7, 16 x 5e-05, diag2048`
      - family `strong_drift`
      - `mean drift≈0.768`
      - `worst drift≈0.872`
      - `cross-seed span≈1.019`
    - `hyb7, 16 x 5.5e-05, diag2048`
      - family `strong_drift`
      - `mean drift≈0.484`
      - `worst drift≈0.588`
      - `cross-seed span≈16.972`
  - practical lesson:
    - moving downward in `dt` inside the same `hyb7/hyb8, nf16` wave still did not remove the family-level failure
    - after two failed quartets from the same tune wave, the only remaining same-wave decision is to exhaust the final four untested points before reopening tune

Current follow-up after the failed upper bracket:

- the `hyb7/hyb8, nf16` tune wave launched on `2026-03-24` is now fully exhausted:
  - `hyb7`, `dt in {5e-05, 5.25e-05, 5.5e-05, 5.75e-05, 6e-05, 6.25e-05}`
  - `hyb8`, `dt in {5e-05, 5.25e-05, 5.5e-05, 5.75e-05, 6e-05, 6.25e-05}`
- operational lesson:
  - after a near-miss branch fails mainly by seed bifurcation, the next useful lever is stronger hybrid-local mixing at the same `nfrog`, not deeper stage on the failed family
  - after two failed quartets from the same wave, exhausting the final four untested points was still the right move before reopening tune
  - all three quartets are now fully collected and failed `12/12` at family level, so the same-wave decision is closed
- current reopen after exhausting that wave:
  - keep the same mass geometry and `nfrog=16`
  - inferred next bracket launched on `2026-03-25 01:25`:
    - `hyb9`, `dt in {5e-05, 5.25e-05, 5.5e-05, 5.75e-05, 6e-05, 6.25e-05}`
    - `hyb10`, `dt in {5e-05, 5.25e-05, 5.5e-05, 5.75e-05, 6e-05, 6.25e-05}`
  - rationale:
    - still only increase `hybrid_local_sweeps`
    - keep workstation occupancy at `12/12`
    - the older `nf12` short-tune wave already lost throughput beyond `hyb10`, so `hyb11/hyb12` are follow-on candidates, not the first reopen

- the earlier `hyb3/hyb4` retained-window queue is now closed:
  - `hyb3, 16 x 5e-05, 4096 / 2048 / 2048`
    - all three seeds: `strong_drift`
    - representative `max drift≈0.596-0.774`
    - representative `tau_int(doubleOcc)≈320-432`
  - `hyb4, 12 x 5.5e-05, 4096 / 2048 / 2048`
    - one `slow_drift`, two `strong_drift`
    - representative `max drift≈0.382-0.564`
    - representative `tau_int(doubleOcc)≈247-342`
  - `hyb3, 16 x 5.5e-05, 2048 / 1024 / 1024`
    - all three seeds: `strong_drift`
  - `hyb4, 12 x 6e-05, 2048 / 1024 / 1024`
    - one `slow_drift`, two `strong_drift`
- interpretation:
  - higher `hybrid_local_sweeps` clearly helped relative to the failing hyb2 import
  - but the tested `hyb3/hyb4` bracket still does not produce a believable `L=8` survivor
  - the least-bad completed branch is `hyb4, 12 x 5.5e-05, diag4096`, but it is still not promotable
- reopened higher-hybrid tune space is now fully collected:
  - keep the same mass geometry
  - increase only `hybrid_local_sweeps`
  - fast leads:
    - `hyb5, 12 x 5e-05`
      - `acceptance=1.0`
      - `tau_int(doubleOcc)≈11.20`
      - `ESS/sec≈0.0173`
      - `DeltaH_abs_max≈7.40`
    - `hyb6, 12 x 5.5e-05`
      - `acceptance≈0.964`
      - `tau_int(doubleOcc)≈11.01`
      - `ESS/sec≈0.0173`
      - `DeltaH_abs_max≈7.58`
  - useful alternates:
    - `hyb5, 12 x 6e-05`
      - `ESS/sec≈0.0157`
    - `hyb5, 12 x 6.5e-05`
      - `ESS/sec≈0.0156`
  - calmer controls:
    - the whole `nfrog=16` retune subset is slower in short tune than the `nfrog=12` leaders
    - the calmest point is `hyb6, 16 x 5e-05` with `DeltaH_abs_max≈4.65`
- reopened retained-window quartet is now fully collected:
  - `hyb5, 12 x 5e-05, 2048/1024/1024`
    - family `strong_drift`
    - `mean drift≈0.547`
    - `worst drift≈0.665`
    - `cross-seed span≈0.338`
  - `hyb5, 16 x 5e-05, 2048/1024/1024`
    - family `strong_drift`
    - `mean drift≈0.771`
    - `worst drift≈0.818`
    - `cross-seed span≈0.464`
  - `hyb6, 12 x 5.5e-05, 2048/1024/1024`
    - family `strong_drift`
    - `mean drift≈0.371`
    - `worst drift≈0.578`
    - `cross-seed span≈7.710`
  - `hyb6, 16 x 5e-05, 2048/1024/1024`
    - family `strong_drift`
    - `mean drift≈0.569`
    - `worst drift≈0.652`
    - `cross-seed span≈8.970`
- reusable tuning lesson from that quartet:
  - the calmer `nfrog=16` controls were not automatically healthier at retained-window scale
  - lower short-tune `DeltaH_abs_max` was not enough to assume the slow collective mode had been fixed
  - the right promotion object at this rung is the seed-family verdict, not the best-looking individual seed
- `nf12_wave1` is now fully collected:
  - `hyb6, 12 x 5e-05`
    - family `strong_drift`
    - `mean drift≈0.541`
    - `worst drift≈0.749`
    - `cross-seed span≈6.831`
  - `hyb5, 12 x 5.5e-05`
    - family `strong_drift`
    - `mean drift≈0.546`
    - `worst drift≈0.833`
    - `cross-seed span≈0.415`
  - `hyb5, 12 x 6e-05`
    - family `strong_drift`
    - `mean drift≈0.716`
    - `worst drift≈0.759`
    - `cross-seed span≈1.914`
  - `hyb6, 12 x 6e-05`
    - family `strong_drift`
    - `mean drift≈0.585`
    - `worst drift≈0.640`
    - `cross-seed span≈0.331`
- active retained-window queue after that failure:
  - terminal `nf12_wave2` check:
    - `hyb6, 12 x 6.5e-05, 2048/1024/1024`, seeds `50001,51001,52001`
    - `hyb5, 12 x 6.5e-05, 2048/1024/1024`, seeds `50001,51001,52001`
- current live readout from `nf12_wave2`:
  - the six seed roots were auto-launched at `2026-03-23 04:55:04`
  - they are now actively writing observable traces
  - latest manual rerender already shows both families are post-cut and still drifting:
    - `hyb6, 12 x 6.5e-05`: `measured bins≈1290-1298`, `drift/span≈0.715`
    - `hyb5, 12 x 6.5e-05`: `measured bins≈1414-1429`, `drift/span≈0.798`
- spare-core sidecar retune was run in parallel while `nf12_wave2` stayed on the critical path:
  - launched locally on `2026-03-23` to use the idle `6/12` workstation cores rather than waiting
  - keep the same mass geometry and `nfrog=12`
  - scan:
    - `hyb7, dt=6.5e-05`
    - `hyb7, dt=7e-05`
    - `hyb7, dt=7.5e-05`
    - `hyb8, dt=6.5e-05`
    - `hyb8, dt=7e-05`
    - `hyb8, dt=7.5e-05`
  - all six roots are now fully collected
  - current sidecar ranking:
    - best fallback by ESS/sec:
      - `hyb7, 12 x 6.5e-05`
      - `acceptance≈0.943`
      - `tau_int(doubleOcc)≈12.21`
      - `ESS/sec≈0.014`
      - `DeltaH_abs_max≈9.63`
    - calmest stronger-hybrid backup:
      - `hyb8, 12 x 6.5e-05`
      - `acceptance≈0.932`
      - `tau_int(doubleOcc)≈12.31`
      - `ESS/sec≈0.013`
      - `DeltaH_abs_max≈7.96`
    - the `7e-05` and `7.5e-05` points are currently lower fallback priority
- once the sidecar tunes were fully collected, the spare cores were reused immediately for the next retained-window decision:
  - proactive fallback batch now running:
    - `hyb7, 12 x 6.5e-05, 2048/1024/1024`, seeds `50001,51001,52001`
    - `hyb8, 12 x 6.5e-05, 2048/1024/1024`, seeds `50001,51001,52001`
  - rationale:
    - the live `wave2` readout had already crossed `thermal_cut`
    - both active families still had large drift/span ratios
    - leaving the other `6/12` cores idle would only delay the next decision if `wave2` fully failed
  - current status at last check:
    - all six fallback roots had entered `production_hmc.py stage` and `BPQMC.out`
    - none had started writing `squareOcc`/`IPR` yet
  - interaction with automation:
    - `test/auto_advance_l8_wave2_hyb78.py` is safe to leave running
    - if `wave2` fails and the prelaunched fallback roots already exist, it skips duplicate launch cleanly
- workstation runtime note:
  - recent `L=8` `diag2048` seed-level stage probes consumed about `3.3e3-5.0e3` seconds CPU on the earlier `hyb3/hyb4` families
  - that older timing should not override the current frontier rule
  - for the active `nf16` retained-window rung, use `--run-timeout-sec >= 12000`
  - if a seed root is accidentally relaunched on the same `work_root` before the earlier process is killed, a surviving `BPQMC.out` can keep running in a `(deleted)` cwd
  - diagnose that case with `readlink /proc/<pid>/cwd`; if it ends in `(deleted)`, kill only that root's old process group, remove the uncollected `hmc_rep*` directory, and relaunch the root cleanly
- background automation in active use:
  - `python3 test/monitor_hmc_stage_roots.py`
  - now watching the full current `L=8` frontier family:
    - `l8_n1e5_u1e3 ... hyb*_nf*_diag*_seed*_probe_v1`
  - auto-runs `collect`, and rerenders the merged overview
  - completion detection must normalize `info.txt` keys by whitespace:
    - completed runs may write `Tot CPU time` instead of `Tot_CPU_time`
    - the monitor now rewrites internal keys with underscores before checking for `Accept_HMC` and `Tot_CPU_time`
    - without this normalization, finished roots can sit uncollected indefinitely
    - active tune-job scanning now also normalizes `Tot_CPU_time` to `Tot CPU time` before counting completed repeats
  - when launching it from the Codex exec shell, use `setsid -f` instead of plain `nohup`, or the parent shell may reap the long-lived Python monitor
  - the current launcher also uses `--rerender-active-sec 900`, so `report.md` refreshes while raw traces grow rather than only after `collect`
  - current log file: `data/triangular_hmc_production/overview/monitor_l8_frontier.log`
  - `python3 test/auto_advance_l8_hyb56_wave.py`
  - the script now accepts `--source-wave` and `--next-wave`, so the same tool advances:
    - `reopened_quartet -> nf12_wave1`
    - `nf12_wave1 -> nf12_wave2`
  - the earlier `reopened_quartet -> nf12_wave1` transition is already done
  - the `nf12_wave1 -> nf12_wave2` transition completed successfully at `2026-03-23 04:55:04`
  - current log file: `data/triangular_hmc_production/overview/auto_advance_hyb56_wave2.log`
  - `python3 test/auto_advance_l8_wave2_hyb78.py`
  - now running in the background for the current workstation queue
  - it waits for `nf12_wave2` to settle
  - if a family-level survivor exists, it auto-launches the `4096/2048/2048` deepening wave
  - if `nf12_wave2` fully fails, it waits for the six `hyb7/hyb8` sidecar tunes, ranks the collected tune points, and auto-launches the next `2048/1024/1024` seed-family stage
  - current log file: `data/triangular_hmc_production/overview/auto_advance_wave2_hyb78.log`
  - `test/render_hmc_production_overview.py`
  - for unresolved frontier cases, `Frontier Focus` should show both:
    - collected tune leads
    - active running tune jobs
  - this keeps sidecar retune waves visible from the top of `report.md` instead of burying them far below the frontier stage tables

Promotion rule from here:

- the whole hyb2 retained-window family is now a failed control set at `L=8`
- the tested `hyb3/hyb4` retained-window bracket is now also a failed control family
- the reopened quartet is now closed as a failed control family
- `nf12_wave1` and `nf12_wave2` are now also closed as failed control families
- the current critical path is the `nf16` retained-window quartet:
  - `hyb8, 16 x 5.75e-05`
  - `hyb8, 16 x 5.5e-05`
  - `hyb7, 16 x 5.25e-05`
  - `hyb7, 16 x 6e-05`
- deepen only a decisive family-level survivor from this quartet to `4096/2048/2048`
- if the whole quartet fails, reopen only the next `nf16` tune bracket at the same geometry
- do not reopen shell-map or mass-profile tuning unless the remaining `nf16` bracket also fails

### 3. Use seed-level parallelism when a stage command is serial

For retained-window checks on workstation:

- if `production_hmc.py stage` would otherwise march through seeds serially, spawn separate one-seed roots for the same geometry
- this keeps the seed-family decision on the critical path while using available cores efficiently
- keep the root names explicit about the seed so later collection does not confuse them with a merged seed-family stage

### 4. Use a collector loop during long workstation runs

For long retained-window probe sweeps:

- run `python3 test/monitor_hmc_stage_roots.py`
- point it at the active probe-root glob
- let it trigger `collect` only after `Accept_HMC` and `Tot_CPU_time` appear in `info.txt`
- let it rerender `data/triangular_hmc_production/overview/report.md` after successful collections
- for long live probe campaigns, also give it `--rerender-active-sec 900` so the overview stays current before collection
- the overview renderer now reads live run files directly, so `Active Running Stage Jobs` shows current `measured bins` even before collection
- the same renderer now filters resolved stale cases out of the active queue, so old partial roots do not hide the real blocker

### 5. Use spare cores for sidecar retuning while a seed-family stage wave is running

When the critical path is a fixed six-root seed-family retained-window check on a 12-core workstation:

- do not leave the other six cores idle
- launch a bounded sidecar tune wave in the next nearby `hybrid_local` bracket
- keep the mass geometry fixed so the sidecar result cleanly answers only the next decision you would make if the live stage wave fails
- rerender the unified overview immediately so both the critical-path stage wave and the sidecar tune wave appear in `Frontier Focus`
- once that sidecar tune wave is fully collected and the live critical-path batch still looks unhealthy, reuse the same spare cores to prelaunch the single best retained-window fallback family instead of waiting for the first batch to finish formally

## How To Read The Unified Overview

Always read these sections in `data/triangular_hmc_production/overview/report.md`:

1. `Current Representative Stage Per Case`
2. `Final Useful L=6 Conclusions`
3. `Physics Trends Across Nbos And U2`
4. `Active Partial Stage Candidates`
5. `Active Tune Candidates`
6. `Active Running Stage Jobs`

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

1. let the current `L=8, Nbos=1e5, U2=1000` `hyb9/hyb10, nf16` retained-window batch settle first
2. if that batch fails `4/4`, promote only the remaining lower-`dt` quartet from the same tune wave
3. if that second quartet also fails `4/4`, exhaust the final four untested `hyb9/hyb10` points
4. if one family survives at `2048/1024/1024`, deepen only that survivor to `4096/2048/2048`
5. if the full `hyb9/hyb10` wave fails, reopen only `hyb11/hyb12, nf16` at the same geometry
6. only if the remaining `nf16` bracket also fails should geometry-level retuning reopen
7. once a healthy `L=8` target rung exists, promote to `L=10`, then `L=12`
8. after the `L=10 -> L=12` size path is credible, keep pushing the same hard-coupling line upward toward `L>=21`
9. only then revisit whether deeper `beta/dtau` scans are still necessary
10. after a healthy large-`L` target rung exists, start the `L>=21` / HPC preparation phase and projector refinement phase
