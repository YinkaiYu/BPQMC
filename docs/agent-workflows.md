# Agent Workflows

This repository includes task-specific instructions under `.agents/skills/`:

- `bpqmc-reproduce` — environment check, smoke run, and full ED benchmark reproduction.
- `bpqmc-new-model` — adding a lattice, interaction, or trial wave function.
- `bpqmc-new-calculation` — launching parameter scans in isolated run directories.
- `bpqmc-add-observable` — adding and verifying new equal-time estimators.

## Key Guardrails for Autonomous Sessions

1. Always run live simulations in dedicated empty directories (`runs/<name>/`),
   because `bpqmc.out` appends to fixed filenames (`energy`, `kinetic`, etc.).
2. Never run parallel `make build` commands in the same `BUILD_DIR`.
3. Never use legacy `paramC_sets.txt` directly; convert with
   `scripts/convert_legacy_input.py`.
4. After any documentation edit, update the corresponding `docs/zh/` page and
   run `make docs-check`.
