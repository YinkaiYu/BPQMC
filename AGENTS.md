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

- `L=8`, `Nbos=1e5`, `U2=1000`
- inherited geometry:
  - `mass=16`
  - `uniform_mass=0.25`
  - `shell_map=0.125,0.125,0.25,0.25,0.5,0.5`
  - `jitter=8`
  - `hmc_hybrid_local_sweeps=2` as the imported base
- resolved `L=6` reference:
  - `hyb2`, `nfrog=16`, `dt=5e-05`, `4096/2048/2048`
  - formal `3/3 stable_window`
  - current decisive workstation promotion path
- closed failure history that should not be revisited first:
  - imported `hyb2` retained-window quartet
  - higher-hybrid controls `hyb3/hyb4`
  - reopened `hyb5/hyb6` retained-window quartet
  - terminal `nf12_wave2` retained-window pair:
    - `hyb6, 12 x 6.5e-05, diag2048`: `strong_drift`, `mean≈0.456`, `worst≈0.492`, `cross≈8.457`
    - `hyb5, 12 x 6.5e-05, diag2048`: `strong_drift`, `mean≈0.734`, `worst≈0.799`, `cross≈5.123`
  - proactive fallback retained-window pair:
    - `hyb7, 12 x 6.5e-05, diag2048`: `strong_drift`, `mean≈0.568`, `worst≈0.598`, `cross≈0.630`
    - `hyb8, 12 x 6.5e-05, diag2048`: `strong_drift`, `mean≈0.707`, `worst≈0.789`, `cross≈0.687`
- latest fully collected retune wave:
  - `hyb9-12`
  - `nfrog=12`
  - `dt in {6e-05, 6.5e-05, 7e-05}`
  - same `mass=16 + uniform_mass=0.25 + shell_map A + jitter=8` geometry
  - current best in-wave short-tune point:
    - `hyb9, 12 x 6.5e-05`
    - `3/3` collected
    - `acceptance≈0.922`
    - `tau_int(doubleOcc)≈11.94`
    - `ESS/sec≈0.0129`
    - `DeltaH_abs_max≈8.65`
  - strongest calm alternate:
    - `hyb12, 12 x 6e-05`
    - `3/3` collected
    - `acceptance≈0.948`
    - `tau_int(doubleOcc)≈10.94`
    - `ESS/sec≈0.0126`
    - `DeltaH_abs_max≈6.53`
  - immediate same-family fallback:
    - `hyb9, 12 x 6e-05`
    - `3/3` collected
    - `acceptance≈0.948`
    - `tau_int(doubleOcc)≈12.77`
    - `ESS/sec≈0.0123`
  - tuning lesson:
    - pushing `hybrid_local_sweeps` above `9` has not improved short-tune throughput so far
    - `hyb10-12` currently sit around `ESS/sec≈0.0098-0.0110`
- resolved partial retry from that wave:
  - `hyb9, 12 x 6.5e-05, diag2048`, `hyb9, 12 x 6e-05`, `hyb12, 12 x 6e-05`, `hyb10, 12 x 6.5e-05`
  - all four timed out at `run-timeout-sec=8000` before full `2048` bins
  - useful partial verdict:
    - they still reached `1358-1717` bins and already showed post-cut drift around `0.54-0.64`
    - treat this as failed partial evidence, not as promotable survivors
- previously collected `nf16` lower control:
  - `hyb5, 16 x 5e-05, diag2048`, seedfamily3 single-seed aggregate
    - all three seeds: `strong_drift`
    - family worst drift≈`0.818`
  - `hyb6, 16 x 5e-05, diag2048`, seedfamily3 single-seed aggregate
    - one `slow_drift`, two `strong_drift`
    - family worst drift≈`0.652`
- newly resolved upper-`dt` failures:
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
- live snapshot as of `2026-03-26 16:20`:
  - the whole `nf16` upper-side retained-window bracket is now resolved as failed
  - the entire `hyb7/hyb8, nf16` 12-point wave is exhausted with no family-level survivor
  - the full `hyb9/hyb10, nf16` tune wave is collected and its retained-window follow-up is also exhausted with no family-level survivor
  - the full `hyb11/hyb12, nf16` same-geometry reopen is also exhausted with no family-level survivor
    - final batch 3 verdicts:
      - `hyb12, 16 x 6e-05, diag2048`: `strong_drift`, `mean≈0.453`, `worst≈0.598`, `cross≈10.004`
      - `hyb12, 16 x 6.25e-05, diag2048`: `strong_drift`, `mean≈0.545`, `worst≈0.626`, `cross≈0.042`
      - `hyb11, 16 x 5.75e-05, diag2048`: `strong_drift`, `mean≈0.436`, `worst≈0.539`, `cross≈0.424`
      - `hyb11, 16 x 6.25e-05, diag2048`: `strong_drift`, `mean≈0.278`, `worst≈0.459`, `cross≈0.517`
  - practical interpretation:
    - seed bifurcation is still the main blocker
    - the imported `m16 + mu0.25 + shell_map A + j8` geometry is exhausted through `hyb12`
    - the current blocker is geometry-level retuning, not more same-geometry hybrid-local scanning
  - geometry-retune shortlist:
    - revive grouped lowk/midk geometries, but this time restore hybrid-local mixing instead of retesting them at `hyb=0`:
      - `m16_mu0p5_lowk0p25_s4_midk1_s2`
      - `m16_mu1_lowk0p25_s4`
    - keep `shell_map B` second-line because its aggressive short tune already showed catastrophic `DeltaH_abs_max`
  - live geometry-retune snapshot as of `2026-03-26 17:48 CST`:
    - three short-tune roots were opened and are now fully collected:
      - `l8_n1e5_u1e3_beta32_dtau1em2_tune_m16_mu0p5_lowk0p25_s4_midk1_s2_hyb2_geomretune_seedfamily3_v1`
      - `l8_n1e5_u1e3_beta32_dtau1em2_tune_m16_mu1_lowk0p25_s4_hyb2_geomretune_seedfamily3_v1`
      - `l8_n1e5_u1e3_beta32_dtau1em2_tune_m16_mu0p5_shellmap_a_j8_hyb2_geomretune_seedfamily3_v1`
    - shared conservative grid:
      - `nf16:4.5e-05`, `nf20:4e-05`, `nf24:3.5e-05`
      - seed family `50001,51001,52001`
      - `run-timeout-sec=12000`
    - collected short-tune outcome:
      - `m16_mu1_lowk0p25_s4`
        - promoted point: `nf24`, `dt=3.5e-05`
        - `acceptance≈1.000`, `tau_int(doubleOcc)≈10.095`, `ESS/sec≈0.036`, `DeltaH_abs_max≈4.460`
      - `m16_mu0p5_shellmap_a_j8_hyb2`
        - strongest control point: `nf24`, `dt=3.5e-05`
        - `acceptance≈1.000`, `tau_int(doubleOcc)≈9.624`, `ESS/sec≈0.036`, `DeltaH_abs_max≈6.221`
      - `m16_mu0p5_lowk0p25_s4_midk1_s2`
        - strongest point: `nf16`, `dt=4.5e-05`
        - `acceptance≈1.000`, `tau_int(doubleOcc)≈12.628`, `ESS/sec≈0.030`, `DeltaH_abs_max≈6.286`
    - promotion decision:
      - keep the `shell_map A` control as the first fallback
      - promote `m16_mu1_lowk0p25_s4`, `hyb2`, `nf24`, `dt=3.5e-05` first because it ties the best `ESS/sec` with calmer `DeltaH_abs_max`
    - active promoted retained-window root:
      - `l8_n1e5_u1e3_beta32_dtau1em2_stage_m16_mu1_lowk0p25_s4_hyb2_nf24_dt3p500000000em05_diag2048_seedfamily3_v1`
      - target retained window: `2048 / 1024 / 1024`
      - live status at launch handoff: already `1/3` repeats collected, currently partial `slow_drift`
  - automation recovery note:
    - the inherited supervisor log stopped advancing after `2026-03-25 22:33:07` even though batch 3 later finished on disk
    - rerunning `test/auto_advance_l8_nf16_hyb910_wave.py` on `2026-03-26 16:13` resumed cleanly from saved roots and regenerated the canonical overview
- report focus:
  - `data/triangular_hmc_production/overview/report.md`
  - `Frontier Focus` now includes the frontier IPR sample-index trajectory for the newest useful frontier branches
- current timeout rule for this rung:
  - `L=8, diag2048` should use `run-timeout-sec >= 12000`
  - `8000` is too short and leaves truncated post-cut roots behind
- automation:
  - `python3 test/monitor_hmc_stage_roots.py`
    - stage log:
      - `data/triangular_hmc_production/overview/monitor_l8_nf16_hyb78_stage.log`
  - `python3 test/monitor_hmc_tune_roots.py`
    - previous tune log:
      - `data/triangular_hmc_production/overview/monitor_l8_nf16_hyb78_tunes.log`
    - current tune log:
      - `data/triangular_hmc_production/overview/monitor_l8_nf16_hyb910_tunes.log`
    - current tune launch log:
      - `data/triangular_hmc_production/overview/launch_l8_nf16_hyb910_tune.log`
    - reopened same-geometry tune launch log:
      - `data/triangular_hmc_production/overview/launch_l8_nf16_hyb1112_tune.log`
    - geometry-retune tune log:
      - `data/triangular_hmc_production/overview/monitor_l8_nf16_geomretune_tunes.log`
  - `python3 test/monitor_hmc_stage_roots.py`
    - geometry-retune promoted stage log:
      - `data/triangular_hmc_production/overview/monitor_l8_nf24_mu1_lowk_stage.log`
  - `tune` roots now persist `tune_config.json`, so `collect-tune --work-root ROOT` can recover without retyping the grid
  - when launching long-lived monitors from Codex tooling, keep them in a persistent exec session
    - one-shot background `nohup` launches may be reaped by the tool wrapper and leave an empty log
- workstation occupancy:
  - there is no same-geometry retained-window batch left to run
  - the current active retained-window occupancy is the promoted `mu1_lowk` `diag2048` root
  - keep the workstation at `12/12` cores or below
- next promotion rule:
  - the `hyb9/hyb10, nf16` reopen is already exhausted; use it only as historical ranking input
  - `hyb11/hyb12` has now also failed `4/4`
  - geometry-level retuning is no longer only queued; it has already produced one promoted retained-window family
  - if the promoted `mu1_lowk` family survives `diag2048`, deepen only that family to `4096 / 2048 / 2048`
  - if it fails at family level, fall back first to the collected `mu0p5_shellmap_a_j8_hyb2` control, then to `mu0p5_lowk0p25_s4_midk1_s2`
- active automation:
  - supervisor script:
    - `test/auto_advance_l8_nf16_hyb910_wave.py`
  - supervisor log:
    - `data/triangular_hmc_production/overview/auto_advance_l8_nf16_hyb910_wave.log`
  - current retained-window launch log:
    - `data/triangular_hmc_production/overview/launch_l8_nf16_hyb1112_stage.log`
- long-horizon ladder:
  - first lock one believable `L=8, Nbos=1e5, U2=1000` representative at `4096 / 2048 / 2048`
  - then port only the winning family to `L=10`, then `L=12`
  - after the `L=10 -> L=12` path is credible, keep pushing size upward toward `L>=21`
  - only after the hard-coupling size ladder is believable should projector refinement resume toward `beta=256`, `dtau=0.001`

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
