# BPQMC

[中文文档](README_zh-CN.md) · [Documentation Index](docs/index.md) · [Agent Guide](AGENTS.md)

**BPQMC** is a sign-problem-free **Bosonic Projector Quantum Monte Carlo**
solver in MPI Fortran 90 with a Python/QuSpin Exact Diagonalization benchmark
suite. Using rank-1 and conjugate rank-2 bosonic coherent/Fock-projected trial
states, BPQMC computes ground-state properties at fixed particle number $N_b$
with $O(N_\tau N^2)$ per-sweep complexity and supports large-scale frustrated
lattices.

## Key Capabilities

- **Unified Lattices (`lattice_type`):** `1d_chain` (`Norb=1, Nbond=1`),
  `triangular` (`Norb=1, Nbond=3`), and `kagome` (`Norb=3, Nbond=2` with
  optional sublattice chemical-potential `imbalance`).
- **Canonical Sign-Free Two-Flavor & Single-Flavor Hamiltonians:**
  ```math
  \hat H = t \sum_{\langle ij\rangle} \left(\hat a_i^\dagger \hat a_j + \hat b_i^\dagger \hat b_j + \mathrm{h.c.}\right) + U_1 \sum_i \left(\hat n_{a,i} - \hat n_{b,i}\right)^2 + U_2 \sum_i \left(\hat n_{a,i} + \hat n_{b,i}\right)^2
  ```
  with frustrated hopping $t = +1$, repulsive relative interaction $U_1 \ge 0$,
  and attractive total-density interaction $U_2 \le 0$.
- **Trial Wave Functions (`trial_type`):** `rank2_product` (two-flavor
  conjugate pair $|\Phi_T\rangle \propto (\hat a^\dagger P)^{N_b}(\hat b^\dagger P^*)^{N_b}|0\rangle$,
  weight $|P^\dagger B P|^{2N_b} \ge 0$) and `rank1` (single-flavor
  $|\Phi_T\rangle \propto (\hat a^\dagger P)^{N_b}|0\rangle$, sign-free for
  $\Theta^2 = +I$, $U_1 = 0$, $U_2 \le 0$, and even $N_b$).
- **Samplers (`updater`):** `local` (primary production rank-1 Metropolis
  updater used for all production runs) and `hmc` (optional experimental
  leapfrog Hybrid Monte Carlo with Fourier spatial-shell mass preconditioning
  and hybrid local sweeps for future large-$N_b$ exploration).
- **Portable Numerical Core & Keyed Schema:** Self-contained `src/common/`
  supporting both GNU `mpifort` (`-llapack -lblas`) and Intel oneAPI `mpiifx`
  (`-qmkl`), keyed namelist input `bpqmc.nml` (`schema = 'bpqmc_v1'`),
  sign-free validation, and explicit legacy migration via
  `scripts/convert_legacy_input.py`.

## Quick Start

```bash
# 1. Verify toolchain (source Intel oneAPI setvars.sh first if using Intel compilers)
python3 scripts/doctor.py --python-ed /path/to/quspin/python

# 2. Build numerical tests and unified solver
make build

# 3. Run unit, schema, legacy-converter, and documentation tests
make check

# 4. Run physics & QuSpin Exact Diagonalization tests
make physics PYTHON_ED=/path/to/quspin/python

# 5. Run end-to-end smoke check
python3 reproduce.py --mode smoke --python-ed /path/to/quspin/python
```

For Windows users running via WSL, use `powershell -File scripts/reproduce.ps1 --mode smoke`.

## Documentation

- [Getting Started](docs/getting-started.md) — installation, compilers, and running examples
- [Algorithm](docs/algorithm.md) — projector formalism, TRS sign-free criteria, symmetric Trotter, rank-1 & rank-2
- [Observables](docs/observables.md) — estimators, normalizations, output files, and `is_tau` status
- [Notation Migration](docs/notation-migration.md) — explicit `RU1 -> U2`, `RU2 -> U1` mapping from legacy code
- [HMC Guide](docs/hmc-guide.md) — leapfrog sampling, spatial-shell mass preconditioning, hybrid local sweeps
- [Model Development](docs/model-development.md) — adding lattices, trial states, and HS channels
- [Agent Workflows](docs/agent-workflows.md) — multi-agent coordination and task recipes
- [Testing](docs/testing.md) — unit, fixed-field, ED, and HMC consistency suites

## License

MIT License — see [LICENSE](LICENSE).
