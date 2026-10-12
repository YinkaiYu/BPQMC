# Test Directory Layout

This directory is the active production/HPC runtime area.
It is no longer the place for the closed small-parameter correctness campaign.

For document roles:

- `../AGENTS.md`
  - long-term repository control
- `../readme.md`
  - external-facing explanation
- `../PRODUCTION-RAMP.md`
  - current execution checklist
- `../HMC-REFERENCE.md`
  - detailed handoff and tuning lessons
- `../data/triangular_hmc_production/overview/report.md`
  - user-facing progress report

## Active Top-Level Files

- `BPQMC.out`
  - runtime binary copied from `src/`
- `auto.sh`
  - local build-copy helper
- `dqmc`
  - default SLURM script
- `dqmc_production`
  - production/HPC SLURM entry point
- `confin.txt`, `paramC_sets.txt`, `seeds.txt`
  - canonical runtime inputs
- `hmc_tools.py`
  - shared Python helpers
- `production_hmc.py`
  - main production tuning / stage / collect / report driver
- `render_hmc_report.py`
  - per-root summary renderer
- `render_hmc_live_progress.py`
  - live renderer for unfinished stage roots
- `render_hmc_production_overview.py`
  - merged renderer for the whole production tree
- `production_convergence_scan.py`
  - convenience wrapper for fixed-`beta` / fixed-`dtau` scans
- `hmc_report_template.ipynb`
  - notebook entry point for interactive post-processing

## Main Workflow

Short tune:

```bash
/home/yyk/conda/envs/notebook/bin/python test/production_hmc.py tune ...
```

Collect a partial or finished tune:

```bash
/home/yyk/conda/envs/notebook/bin/python test/production_hmc.py collect-tune --work-root <root>
```

Long stage:

```bash
/home/yyk/conda/envs/notebook/bin/python test/production_hmc.py stage ...
```

Collect a partial or finished stage:

```bash
/home/yyk/conda/envs/notebook/bin/python test/production_hmc.py collect --work-root <root>
```

Render the merged overview:

```bash
/home/yyk/conda/envs/notebook/bin/python test/render_hmc_production_overview.py \
  --root data/triangular_hmc_production \
  --output-dir data/triangular_hmc_production/overview
```

Render a live report for an unfinished stage root:

```bash
MPLBACKEND=Agg /home/yyk/conda/envs/notebook/bin/python test/render_hmc_live_progress.py \
  --work-root <stage-root>
```

Monitor active stage roots and auto-collect completed repeats:

```bash
/home/yyk/conda/envs/notebook/bin/python test/monitor_hmc_stage_roots.py \
  --repo-root . \
  --root-glob 'data/triangular_hmc_production/<stage-root-pattern>' \
  --interval-sec 180
```

## Important Defaults

- `production_hmc.py tune`
  - short scans, commonly `64 / 32 / 32`
- `production_hmc.py stage`
  - default deeper thermalization checks use `1024 / 512 / 512`
- `production_convergence_scan.py`
  - also defaults to `1024 / 512 / 512`
- `dqmc_production`
  - dispatches by `PROD_COMMAND`

## Production HMC Controls In Active Use

- `--seed-base-values`
- `--ini-type-values`, `--ini-ampl-values`
- `--hmc-mass`
- `--hmc-mass-spatial-uniform`
- `--hmc-mass-spatial-shell1`
- `--hmc-mass-spatial-shell2`
- `--hmc-mass-spatial-lowk`, `--hmc-mass-spatial-lowk-shells`
- `--hmc-mass-spatial-midk`, `--hmc-mass-spatial-midk-shells`
- `--hmc-mass-spatial-shell-map`
- `--hmc-hybrid-local-sweeps`
- `--run-timeout-sec`

## Archived Subdirectories

- `archive_small_benchmark/`
  - closed triangular local-vs-HMC correctness campaign
- `archive_manual_checks/`
  - older Fortran-side force/ratio/check helpers
- `runtime_outputs/root_run_20260319/`
  - old top-level manual runtime dump

These archives are references only and are not the active workflow.
