# Development and verification

Read [AGENTS.md](../AGENTS.md) and [the algorithm guide](algorithm.md) before
changing physical kernels, trial states, or estimators. Commands below run from
the repository root in Linux or WSL.

## Locate the change

| Task | Starting points |
| --- | --- |
| Add or modify a lattice geometry | `src/bpqmc/src/lattice.f90`, `src/bpqmc/src/non_interact.f90`, `benchmarks/ed/ed_bpqmc.py` |
| Change trial wave functions (`rank1`, `rank2_product`) | `src/bpqmc/src/trial_state.f90`, `src/bpqmc/src/calc_basic.f90` |
| Change HS decoupling or primary local Metropolis updates | `src/bpqmc/src/operator_Hubbard.f90`, `src/bpqmc/src/local_sweep.f90`, `src/bpqmc/src/localU.f90` |
| Tune experimental HMC sampling | `src/bpqmc/src/hmc.f90`, `docs/hmc-guide.md` |
| Add an equal-time observable | `src/bpqmc/src/obser_equal.f90`, `src/bpqmc/src/fourier_trans.f90`, `benchmarks/ed/ed_bpqmc.py`, `benchmarks/analysis.py` |
| Change keyed namelist schema or legacy migration | `src/bpqmc/src/read_write.f90`, `scripts/convert_legacy_input.py` |
| Change linear algebra or RNG | `src/common/MyMats.f90`, `src/common/ranf.f90`, `src/common/test_numerics.f90` |

## Checks proportionate to the change

For documentation updates, verify links, bilingual parity, and sanitization:

```bash
make docs-check
git diff --check
```

For Python tooling, schema parsers, or orchestration changes:

```bash
make check
```

For Fortran kernels, HS channels, estimators, or lattice changes, run the full
exact-diagonalization physics suite and live smoke pipeline:

```bash
make build
make physics PYTHON_ED=/path/to/quspin/python
python3 reproduce.py --mode smoke --python-ed /path/to/quspin/python
```

Always keep `OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`, and
`MKL_NUM_THREADS=1` during baseline verification and execute concurrent runs in
separate working directories so fixed output filenames (`energy`, `kinetic`,
`SF_Gamma`, etc.) never collide.

## Physical conventions and verification discipline

- Enforce canonical `U1 >= 0` for $(\hat n_{a,i} - \hat n_{b,i})^2$, `U2 <= 0`
  for $(\hat n_{a,i} + \hat n_{b,i})^2$, and `t_hop = +1.0` across every new
  input, test, and document.
- Every new equal-time observable must carry an explicit operator definition,
  rank-1 Green-function estimator derivation, matching QuSpin ED reference, and
  automated physics regression test in `tests/physics/`.
- Keep all generated binaries, raw chains, and scratch runs in gitignored
  directories (`build/`, `runs/`, `benchmarks/output/`).

## Bilingual documentation website

English documentation builds from `README.md`, `docs/`, `benchmarks/`, and
`AGENTS.md`; Chinese documentation builds from `README_zh-CN.md` and
`docs/zh/`. Build both sites locally with strict link checking:

```bash
python3 -m pip install -r docs/requirements.txt
python3 scripts/build_docs.py
```

The generated English site lands in `.build/site/index.html` and the Chinese
site in `.build/site/zh/index.html`.
