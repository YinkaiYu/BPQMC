# Contributing to BPQMC

Thank you for contributing to BPQMC.

## Development Workflow

1. Run `python3 scripts/doctor.py --python-ed /path/to/quspin/python` to verify
   your MPI Fortran compiler, BLAS/LAPACK or MKL setup, and Python packages.
2. Build the solver and numerical tests with `make build`.
3. Run the unit and schema test suite with `make check`.
4. For changes touching physics kernels, estimators, lattice geometry, or HMC
   dynamics, also run `make physics`, `make docs-check`, and
   `python3 reproduce.py --mode smoke`.

## Conventions

- Keep LF (`\n`) line endings in all Fortran, Python, Makefile, and Markdown files.
- Use the canonical notation everywhere: `U1 >= 0` for
  $(\hat n_{a,i} - \hat n_{b,i})^2$ and `U2 <= 0` for
  $(\hat n_{a,i} + \hat n_{b,i})^2$.
- Keep documentation bilingual (`docs/` and `docs/zh/`) and verify links with
  `make docs-check`.
- Contributions are licensed under the MIT License in `LICENSE`.
