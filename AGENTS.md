# Working in BPQMC

This is the public computational repository for bosonic projector auxiliary-field
quantum Monte Carlo (`BPQMC`). Use this file and the linked guides in `docs/`
to run simulations, reproduce benchmarks, and extend lattices, trial states, or
observables.

## Agent Skills

Task-specific instructions live in `.agents/skills/`:

| Task | Skill |
| --- | --- |
| Reproduce benchmarks and ED comparisons | [bpqmc-reproduce](.agents/skills/bpqmc-reproduce/SKILL.md) |
| Implement a new lattice or Hamiltonian | [bpqmc-new-model](.agents/skills/bpqmc-new-model/SKILL.md) |
| Prepare and run a new research campaign | [bpqmc-new-calculation](.agents/skills/bpqmc-new-calculation/SKILL.md) |
| Add and verify a physical observable | [bpqmc-add-observable](.agents/skills/bpqmc-add-observable/SKILL.md) |

`CLAUDE.md` and `.github/copilot-instructions.md` point to this file.

## Multi-Agent & Multi-Session Coordination

- Every live simulation appends to fixed output filenames (`energy`, `kinetic`,
  `SF_Gamma`, etc.) in its working directory. Concurrent runs or parallel
  sessions **must** execute in separate, uniquely named run directories (for
  example `runs/<task>-<timestamp>/` or a temporary directory).
- Never run concurrent `make build` or `make clean` commands against the same
  `src/bpqmc/build/` directory. Build once or pass distinct `BUILD_DIR=...`.
- Keep all generated binaries, raw chains, and outputs out of Git (`build/`,
  `runs/`, `benchmarks/output/` are gitignored).
- Keep this repository completely self-contained with zero hard-coded relative
  paths (`../`) to external manuscript or machine-local directories.

## Platform and Environment

Linux is the supported execution environment; Windows users run through WSL
using `scripts/reproduce.ps1` or `wsl`.

- **Compiler & Libraries:** `src/common/compiler.mk` supports GNU `mpifort`
  (`-llapack -lblas`) and Intel oneAPI (`mpiifx` / `mpiifort` with `-qmkl`
  after sourcing `/opt/intel/oneapi/setvars.sh`). Zero external
  archive dependency is required.
- **Python:** Analysis uses `numpy` and `matplotlib`; Exact Diagonalization
  (`benchmarks/ed/ed_bpqmc.py`) uses `quspin`, `numpy`, and `scipy`. Pass
  `--python-ed /path/to/quspin/python` when QuSpin lives in a separate
  environment.
- Always set `OMP_NUM_THREADS=1`, `MKL_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`
  for baseline runs (`reproduce.py` and `scripts/run_example.py` do this
  automatically).

## Repository Map

| Location | Responsibility |
| --- | --- |
| `src/common/` | Portable `MyMats`, `ranf`, `compiler.mk`, `test_numerics` |
| `src/bpqmc/src/` | Unified MPI Fortran solver (`1d_chain`, `triangular`, `kagome`, `rank1`/`rank2_product`, `local`/`hmc`) |
| `scripts/convert_legacy_input.py` | Explicit converter from legacy `paramC_sets.txt` (`RU1`/`RU2`) to `bpqmc.nml` |
| `scripts/doctor.py` | Toolchain and Python dependency check |
| `scripts/check_docs.py` | Bilingual documentation link and sanitization checker |
| `scripts/run_example.py` | Curated example runner |
| `benchmarks/ed/ed_bpqmc.py` | QuSpin ground-state and thermal ED reference |
| `benchmarks/analysis.py` | Blocking statistics and ED comparison |
| `reproduce.py` | Benchmark reproduction and smoke runner |
| `examples/` | Curated runnable examples across lattices, trial states, and updaters |
| `tests/` | `unit/`, `physics/`, and `reproduction/` test suites |
| `docs/` and `docs/zh/` | Bilingual technical documentation |

## Physical Contracts

Read [docs/algorithm.md](docs/algorithm.md), [docs/observables.md](docs/observables.md),
and [docs/notation-migration.md](docs/notation-migration.md) before modifying
kernels or estimators.

1. **Canonical Hamiltonian:**
   ```math
   \hat H = t \sum_{\langle ij\rangle} \left(\hat a_i^\dagger \hat a_j + \hat b_i^\dagger \hat b_j + \mathrm{h.c.}\right) + U_1 \sum_i \left(\hat n_{a,i} - \hat n_{b,i}\right)^2 + U_2 \sum_i \left(\hat n_{a,i} + \hat n_{b,i}\right)^2
   ```
   - `t_hop = +1.0` is frustrated hopping (`RT = +1.0`).
   - `U1 >= 0` couples to $(\hat n_{a,i} - \hat n_{b,i})^2$ with HS factor $\alpha_1 = i\sqrt{2\Delta\tau U_1}$ (`nf = 1`).
   - `U2 <= 0` couples to $(\hat n_{a,i} + \hat n_{b,i})^2$ with HS factor $\alpha_2 = \sqrt{-2\Delta\tau U_2}$ (`nf = 2`).
   - Legacy `code_BPQMC` used swapped notation (`RU1 <= 0` for total density, `RU2 >= 0` for relative density). Legacy `paramC_sets.txt` files are rejected directly and must be converted with `scripts/convert_legacy_input.py`.
2. **Trial Wave Functions (`trial_type`):**
   - `rank2_product` (default): two-flavor conjugate pair $|\Phi_T\rangle \propto (\hat a^\dagger P)^{N_b}(\hat b^\dagger P^*)^{N_b}|0\rangle$ with nonnegative weight $|P^\dagger B P|^{2N_b} \ge 0$ for all $N_b \ge 1$ when $U_1 \ge 0, U_2 \le 0$.
   - `rank1`: single-flavor $|\Phi_T\rangle \propto (\hat a^\dagger P)^{N_b}|0\rangle$ with $U_1 = 0$ and $U_2 \le 0$; requires even $N_b$ and real TRS ($\Theta^2 = +I$) for nonnegative weight $[P^\dagger B P]^{N_b} \ge 0$ unless `allow_sign_problem = .true.` is explicitly set.
3. **Updaters, Symmetric Trotter & Imaginary-Time Status:**
   - `updater = 'local'` (rank-1 vector Metropolis) is the primary production updater; `updater = 'hmc'` is an optional experimental sampler for future large-$N_b$ exploration.
   - Both `local` and `hmc` updaters use symmetric second-order Trotter splitting $e^{-\Delta\tau T/2} e^{-\Delta\tau U} e^{-\Delta\tau T/2}$.
   - `obser_tau.f90` and `dynamics.f90` are clean interface stubs; `is_tau = .true.` prints an explicit notice and measures equal-time observables only.

## Standard Verification Commands

```bash
python3 scripts/doctor.py --python-ed /path/to/quspin/python
make build
make check
make physics PYTHON_ED=/path/to/quspin/python
make docs-check
python3 reproduce.py --mode smoke --python-ed /path/to/quspin/python
```

For documentation changes, update both `docs/` and `docs/zh/` and run `make docs-check`.
