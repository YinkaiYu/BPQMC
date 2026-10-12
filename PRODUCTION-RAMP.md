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
  - `L=8`, `Nbos=1e5`, `U2=1000`, `beta=32`, `dtau=0.01`
- inherited geometry:
  - `mass=16`
  - `uniform_mass=0.25`
  - `shell_map=0.125,0.125,0.25,0.25,0.5,0.5`
  - `jitter=8`
  - `hmc_hybrid_local_sweeps=2` as the imported base
- closed failure history:
  - imported `hyb2` retained-window quartet
  - higher-hybrid controls `hyb3/hyb4`
  - reopened `hyb5/hyb6` retained-window quartet
  - terminal `nf12_wave2` retained-window pair at `hyb5/hyb6, 12 x 6.5e-05`
  - proactive fallback retained-window pair at `hyb7/hyb8, 12 x 6.5e-05`
- resolved `nf16` lesson before the current reopen:
  - `hyb5, 16 x 5e-05, diag2048`, seedfamily3 single-seed aggregate
    - all three seeds: `strong_drift`
    - family worst drift≈`0.818`
  - `hyb6, 16 x 5e-05, diag2048`, seedfamily3 single-seed aggregate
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
- final `hyb6` upper-side verdicts:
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
- current active retained-window queue:
  - none
  - the full `hyb7/hyb8, nf16, diag2048` reopen is now fully collected and closed as failed
- current live snapshot as of `2026-03-25 22:45`:
  - the whole `hyb5/hyb6, nf16, dt=5.5e-05/6e-05` retained-window bracket is settled and failed
  - the entire `hyb7/hyb8, nf16` 12-point wave is settled and failed at family level
  - the full `hyb9/hyb10, nf16` tune wave is collected and its retained-window follow-up is now exhausted `12/12` with no family-level survivor
  - the same-geometry reopen to `hyb11/hyb12, nf16` is now also exhausted at family level
  - resolved `hyb11/hyb12` batch 1 failures:
    - `hyb12, 16 x 5.5e-05, diag2048`: `strong_drift`, `mean≈0.298`, `worst≈0.529`, `cross≈44.139`
    - `hyb12, 16 x 5.75e-05, diag2048`: `strong_drift`, `mean≈0.484`, `worst≈0.557`, `cross≈12.713`
    - `hyb11, 16 x 5.5e-05, diag2048`: `strong_drift`, `mean≈0.400`, `worst≈0.533`, `cross≈26.903`
    - `hyb11, 16 x 6e-05, diag2048`: `strong_drift`, `mean≈0.484`, `worst≈0.671`, `cross≈2.480`
  - resolved `hyb11/hyb12` batch 2 failures:
    - `hyb12, 16 x 5e-05, diag2048`: `strong_drift`, `mean≈0.388`, `worst≈0.684`, `cross≈11.396`
    - `hyb12, 16 x 5.25e-05, diag2048`: `strong_drift`, `mean≈0.590`, `worst≈0.626`, `cross≈11.154`
    - `hyb11, 16 x 5e-05, diag2048`: `strong_drift`, `mean≈0.592`, `worst≈0.660`, `cross≈5.990`
    - `hyb11, 16 x 5.25e-05, diag2048`: `strong_drift`, `mean≈0.347`, `worst≈0.483`, `cross≈13.837`
  - resolved `hyb11/hyb12` batch 3 failures:
    - `hyb12, 16 x 6e-05, diag2048`: `strong_drift`, `mean≈0.453`, `worst≈0.598`, `cross≈10.004`
    - `hyb12, 16 x 6.25e-05, diag2048`: `strong_drift`, `mean≈0.545`, `worst≈0.626`, `cross≈0.042`
    - `hyb11, 16 x 5.75e-05, diag2048`: `strong_drift`, `mean≈0.436`, `worst≈0.539`, `cross≈0.424`
    - `hyb11, 16 x 6.25e-05, diag2048`: `strong_drift`, `mean≈0.278`, `worst≈0.459`, `cross≈0.517`
  - automation recovery note:
    - the inherited supervisor session stopped advancing after `2026-03-25 22:33:07` while batch 3 was still running
    - rerunning `test/auto_advance_l8_nf16_hyb910_wave.py` on `2026-03-26 16:13` resumed cleanly from disk state and is regenerating the canonical log/report
  - practical interpretation:
    - seed bifurcation is still the main blocker
    - the imported `m16 + mu0.25 + shell_map A + j8` geometry has now failed through `hyb12`
    - do not reopen more same-geometry hybrid-local points before a geometry-level retune
- report focus:
  - the top of `data/triangular_hmc_production/overview/report.md` now includes the frontier IPR sample-index trajectory
  - it keeps only the most recent useful frontier branches, so stale resolved traces stay out of the main decision panel
- timeout lesson now confirmed:
  - for `L=8, diag2048`, `run-timeout-sec=8000` is too short
  - use at least `12000` for retained-window stage jobs on this workstation
- active logs:
  - stage launcher log:
    - `data/triangular_hmc_production/overview/launch_l8_nf16_hyb78_stage.log`
  - stage monitor log:
    - `data/triangular_hmc_production/overview/monitor_l8_nf16_hyb78_stage.log`
  - previous tune launch log:
    - `data/triangular_hmc_production/overview/launch_l8_nf16_hyb78_tune.log`
  - previous tune monitor log:
    - `data/triangular_hmc_production/overview/monitor_l8_nf16_hyb78_tunes.log`
  - current tune launch log:
    - `data/triangular_hmc_production/overview/launch_l8_nf16_hyb910_tune.log`
  - current tune monitor log:
    - `data/triangular_hmc_production/overview/monitor_l8_nf16_hyb910_tunes.log`
- session hygiene:
  - reuse existing long-lived unified exec sessions when possible
  - avoid opening redundant monitor sessions unless no suitable session already exists

## Current Leading Branches

Resolved `L=6` decisive reference:

- `hyb2`
- `nfrog=16`
- `dt=5e-05`
- `4096 / 2048 / 2048`
- seed families `50001,51001,52001`
- formal `3/3 stable_window`
- representative metrics:
  - `max drift ≈ 0.008`
  - `repeat span ≈ 0.002`
  - `ESS/sec ≈ 0.558`

Resolved conservative deep control:

- `hyb2`
- `nfrog=24`
- `dt=3.5e-05`
- `4096 / 2048 / 2048`
- seed families `50001,51001,52001`
- formal `3/3 stable_window`
- representative metrics:
  - `max drift ≈ 0.031`
  - `repeat span ≈ 0.003`
  - `ESS/sec ≈ 0.479`

Residual `L=6` bracket interpretation:

- `hyb2`, `nfrog=16`, `dt=4.5e-05`
  - multi-seed `2048 / 1024 / 1024`
  - formal `3/3 stable_window`
  - but weaker than the `dt=5e-05` deeper lead:
    - `max drift ≈ 0.058`
    - `repeat span ≈ 0.043`
- `hyb2`, `nfrog=16`, `dt=5.5e-05`
  - multi-seed `2048 / 1024 / 1024`
  - currently `2/3 strong_drift`
  - do not promote further unless the current `L=8` port clearly fails

Active `L=8` same-geometry frontier:

- final resolved retained-window quartet from the exhausted `hyb7/hyb8` wave:
  - `hyb7, 16 x 5.75e-05`
    - family `strong_drift`, `mean≈0.329`, `worst≈0.690`, `cross≈2.406`
  - `hyb7, 16 x 6.25e-05`
    - family `strong_drift`, `mean≈0.518`, `worst≈0.685`, `cross≈0.405`
  - `hyb8, 16 x 6e-05`
    - family `strong_drift`, `mean≈0.544`, `worst≈0.649`, `cross≈1.685`
  - `hyb8, 16 x 6.25e-05`
    - family `strong_drift`, `mean≈0.576`, `worst≈0.661`, `cross≈2.017`
- newly collected same-geometry `nf16` tune bracket:
  - `hyb9`, `dt in {5e-05, 5.25e-05, 5.5e-05, 5.75e-05, 6e-05, 6.25e-05}`
  - `hyb10`, `dt in {5e-05, 5.25e-05, 5.5e-05, 5.75e-05, 6e-05, 6.25e-05}`
  - same `mass=16 + uniform_mass=0.25 + shell_map A + jitter=8`, seedfamily3
- resolved same-geometry `nf16` tune bracket used as ranking input:
  - `hyb9`, `dt in {5e-05, 5.25e-05, 5.5e-05, 5.75e-05, 6e-05, 6.25e-05}`
  - `hyb10`, `dt in {5e-05, 5.25e-05, 5.5e-05, 5.75e-05, 6e-05, 6.25e-05}`
  - same `mass=16 + uniform_mass=0.25 + shell_map A + jitter=8`, seedfamily3
- current same-geometry retained-window status:
  - none active
  - all `hyb9-12, nf16, diag2048` families are now collected and failed
- current batch-selection rule:
  - batch 1 = top two short-tune points inside each `hyb` by viable-first, `ESS/sec`, `tau`, `DeltaH_abs_max`
  - batch 2 = if batch 1 fails `4/4`, promote the remaining lower-`dt` pair inside each `hyb`
  - batch 3 = only if batch 2 also fails `4/4`, exhaust the remaining four untested points
- current verdict:
  - the whole `hyb7/hyb8, nf16` wave is exhausted with no family-level survivor
  - the full `hyb9/hyb10, nf16` 12-point tune wave is now collected
  - the full `hyb9/hyb10, nf16` retained-window wave is also exhausted with no family-level survivor
  - the full `hyb11/hyb12, nf16` retained-window reopen is also exhausted with no family-level survivor
  - `test/auto_advance_l8_nf16_hyb910_wave.py` now owns the exhausted same-geometry chain and writes the final blocker into the canonical overview

## Immediate Next Steps

1. Treat the whole same-geometry `hyb11/hyb12` reopen as exhausted; do not launch more `shell_map A + hyb*` retained-window families first.
2. The first bounded geometry-level retune has now fully collected across three short-tune roots:
   - `m16_mu0p5_lowk0p25_s4_midk1_s2`
   - `m16_mu1_lowk0p25_s4`
   - control reopen: `m16_mu0p5_shellmap_a_j8_hyb2`
3. Final short-tune outcome of that trio:
   - `m16_mu1_lowk0p25_s4`
     - promoted point: `nf24`, `dt=3.5e-05`
     - `acceptance≈1.000`, `tau_int(doubleOcc)≈10.095`, `ESS/sec≈0.036`, `DeltaH_abs_max≈4.460`
   - `m16_mu0p5_shellmap_a_j8_hyb2`
     - strongest control point: `nf24`, `dt=3.5e-05`
     - `acceptance≈1.000`, `tau_int(doubleOcc)≈9.624`, `ESS/sec≈0.036`, `DeltaH_abs_max≈6.221`
   - `m16_mu0p5_lowk0p25_s4_midk1_s2`
     - strongest point: `nf16`, `dt=4.5e-05`
     - `acceptance≈1.000`, `tau_int(doubleOcc)≈12.628`, `ESS/sec≈0.030`, `DeltaH_abs_max≈6.286`
4. Use the short-tune result conservatively:
   - the `shell_map A` control ties the top `ESS/sec`, but `m16_mu1_lowk0p25_s4` is calmer at the winning point and does not keep the frontier inside the already exhausted shell-map family
   - the first retained-window promotion should therefore go to `m16_mu1_lowk0p25_s4`, `hyb2`, `nf24`, `dt=3.5e-05`
5. The first promoted retained-window root is already active:
   - `l8_n1e5_u1e3_beta32_dtau1em2_stage_m16_mu1_lowk0p25_s4_hyb2_nf24_dt3p500000000em05_diag2048_seedfamily3_v1`
   - target retained window: `2048 / 1024 / 1024`
   - current status: first repeat is already collected; use `report.md` for the live partial verdict
6. Keep the first geometry retune conservative:
   - `nfrog` around `16-24`
   - `dt` inside `3.5e-05 -> 5e-05`
   - explicit seed family `50001,51001,52001`
7. If the promoted `mu1_lowk` family survives `diag2048`, deepen only that family to `4096 / 2048 / 2048`.
8. If the promoted `mu1_lowk` family fails at family level, fall back to the collected geometry-retune ranking:
   - first control fallback = `m16_mu0p5_shellmap_a_j8_hyb2`, `nf24`, `dt=3.5e-05`
   - second fallback = `m16_mu0p5_lowk0p25_s4_midk1_s2`, strongest current short-tune point
9. Keep the workstation at `12/12` cores or below and let `report.md` remain the single human-facing state.

## Long-Horizon Ramp

1. First lock one believable `L=8, Nbos=1e5, U2=1000` representative at `4096 / 2048 / 2048`.
2. Then port only the winning family, with minimal local retune, to `L=10` and then `L=12`.
3. After the `L=10 -> L=12` size path is credible, keep pushing size upward toward the final `L>=21` line before reopening a deeper projector campaign.
4. Only after the hard-coupling size ladder is believable should the campaign return to projector refinement toward `beta=256`, `dtau=0.001`.

## Active Jobs Snapshot

At the moment this file was updated, the active frontier queue was:

- `L=8, N=1e5, U2=1000`
  - settled failed branch history:
    - `hyb2`, `hyb3/hyb4`, `hyb5/hyb6`, terminal `nf12_wave2`, fallback `hyb7/hyb8`
  - newly settled failed retained-window bracket:
    - `hyb5, 16 x 5.5e-05, diag2048`, seedfamily3
    - `hyb5, 16 x 6e-05, diag2048`, seedfamily3
    - `hyb6, 16 x 5.5e-05, diag2048`, seedfamily3
    - `hyb6, 16 x 6e-05, diag2048`, seedfamily3
  - newly settled failed retained-window quartet:
    - `hyb8, nf16, dt=5.75e-05, diag2048`, seedfamily3
    - `hyb8, nf16, dt=5.5e-05, diag2048`, seedfamily3
    - `hyb7, nf16, dt=5.25e-05, diag2048`, seedfamily3
    - `hyb7, nf16, dt=6e-05, diag2048`, seedfamily3
  - newly settled failed retained-window quartet:
    - `hyb7, nf16, dt=5e-05, diag2048`, seedfamily3
    - `hyb7, nf16, dt=5.5e-05, diag2048`, seedfamily3
    - `hyb8, nf16, dt=5e-05, diag2048`, seedfamily3
    - `hyb8, nf16, dt=5.25e-05, diag2048`, seedfamily3
  - newly settled failed retained-window quartet:
    - `hyb7, nf16, dt=5.75e-05, diag2048`, seedfamily3
    - `hyb7, nf16, dt=6.25e-05, diag2048`, seedfamily3
    - `hyb8, nf16, dt=6e-05, diag2048`, seedfamily3
    - `hyb8, nf16, dt=6.25e-05, diag2048`, seedfamily3
  - collected tune wave:
    - `hyb9, nf16, dt=5e-05`, seedfamily3
    - `hyb9, nf16, dt=5.25e-05`, seedfamily3
    - `hyb9, nf16, dt=5.5e-05`, seedfamily3
    - `hyb9, nf16, dt=5.75e-05`, seedfamily3
    - `hyb9, nf16, dt=6e-05`, seedfamily3
    - `hyb9, nf16, dt=6.25e-05`, seedfamily3
    - `hyb10, nf16, dt=5e-05`, seedfamily3
    - `hyb10, nf16, dt=5.25e-05`, seedfamily3
    - `hyb10, nf16, dt=5.5e-05`, seedfamily3
    - `hyb10, nf16, dt=5.75e-05`, seedfamily3
    - `hyb10, nf16, dt=6e-05`, seedfamily3
    - `hyb10, nf16, dt=6.25e-05`, seedfamily3
  - live status:
    - the full `hyb7/hyb8, nf16` 12-point wave is now exhausted and failed at family level
    - the full `hyb9/hyb10, nf16` tune wave has now collected
    - the full `hyb9/hyb10, nf16` retained-window follow-up is now exhausted with no family-level survivor
    - the full `hyb11/hyb12, nf16` retained-window reopen is now also exhausted with no family-level survivor
    - the first geometry-retune short-tune trio opened on `2026-03-26 17:35 CST` has now fully collected:
      - `l8_n1e5_u1e3_beta32_dtau1em2_tune_m16_mu0p5_lowk0p25_s4_midk1_s2_hyb2_geomretune_seedfamily3_v1`
      - `l8_n1e5_u1e3_beta32_dtau1em2_tune_m16_mu1_lowk0p25_s4_hyb2_geomretune_seedfamily3_v1`
      - `l8_n1e5_u1e3_beta32_dtau1em2_tune_m16_mu0p5_shellmap_a_j8_hyb2_geomretune_seedfamily3_v1`
    - all three were collected on the same conservative grid:
      - `nf16:4.5e-05`, `nf20:4e-05`, `nf24:3.5e-05`
      - seed family `50001,51001,52001`
      - `run-timeout-sec=12000`
    - retained-window promotion decision from that retune:
      - winner = `m16_mu1_lowk0p25_s4`, `hyb2`, `nf24`, `dt=3.5e-05`
      - active promoted root = `l8_n1e5_u1e3_beta32_dtau1em2_stage_m16_mu1_lowk0p25_s4_hyb2_nf24_dt3p500000000em05_diag2048_seedfamily3_v1`
    - the immediate blocker is no longer "open a geometry retune"; it is now "see whether the promoted retuned family survives `diag2048`"
    - logs:
      - `data/triangular_hmc_production/overview/launch_l8_nf16_hyb78_stage.log`
      - `data/triangular_hmc_production/overview/monitor_l8_nf16_hyb78_stage.log`
      - `data/triangular_hmc_production/overview/launch_l8_nf16_hyb910_tune.log`
      - `data/triangular_hmc_production/overview/monitor_l8_nf16_hyb910_tunes.log`
      - `data/triangular_hmc_production/overview/launch_l8_nf16_hyb1112_tune.log`
      - `data/triangular_hmc_production/overview/launch_l8_nf16_hyb1112_stage.log`
      - `data/triangular_hmc_production/overview/auto_advance_l8_nf16_hyb910_wave.log`
      - `data/triangular_hmc_production/overview/monitor_l8_nf16_geomretune_tunes.log`
      - `data/triangular_hmc_production/overview/monitor_l8_nf24_mu1_lowk_stage.log`
    - report focus:
      - `Frontier Focus` now includes the frontier IPR sample-index trajectory for the newest useful frontier branches
  - workstation usage:
    - the geometry-retune short-tune trio is collected
    - the current live occupancy is the promoted `mu1_lowk` `diag2048` retained-window root
    - do not oversubscribe beyond `12/12` cores
  - session hygiene:
    - reuse existing long-lived unified exec sessions before opening new ones

## Resume Checklist

When context is lost:

1. Open `data/triangular_hmc_production/overview/report.md`
2. Read `Frontier Focus` and the frontier IPR sample-index trajectory first
3. Check `data/triangular_hmc_production/overview/auto_advance_l8_nf16_hyb910_wave.log` and `launch_l8_nf16_hyb1112_stage.log` to see which batch is currently active
4. Use `Current tune leads`, `Active tune candidates`, and `Active Running Stage Jobs` together before touching the supervisor
5. Compare any newly collected `hyb11/hyb12` stage families against `Collected Seed-Family Verdicts` before promoting anything deeper
6. After a substantive new verdict, sync `PRODUCTION-RAMP.md`, `HMC-REFERENCE.md`, and `AGENTS.md`
7. Keep the workstation at or below `12/12` occupied cores and reuse existing monitor sessions where possible
