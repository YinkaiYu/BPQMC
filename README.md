<div align="center">

# BPQMC

### Fixed-particle-number projection meets global symmetry

**Bosonic projector quantum Monte Carlo**

**English** · [简体中文](README_zh-CN.md)

[![Benchmarks](https://github.com/YinkaiYu/BPQMC/actions/workflows/reproduce-benchmarks.yml/badge.svg)](https://github.com/YinkaiYu/BPQMC/actions/workflows/reproduce-benchmarks.yml)
[![Docs](https://github.com/YinkaiYu/BPQMC/actions/workflows/docs.yml/badge.svg)](https://github.com/YinkaiYu/BPQMC/actions/workflows/docs.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-417A69.svg)](LICENSE)
[![Agent ready](https://img.shields.io/badge/Agent-ready-927043.svg)](AGENTS.md)

[Documentation](https://www.yykspace.com/BPQMC/) · [Get started](docs/getting-started.md) · [Algorithm](docs/algorithm.md) · [Benchmarks](benchmarks/README.md) · [Guide for agents](AGENTS.md)

</div>

Conventional path-integral and stochastic-series-expansion bosonic QMC rely on
local matrix-element positivity and fail under geometric hopping frustration.
**BPQMC establishes non-negative bosonic weights in the canonical fixed-$`N_b`$
ground-state projector formalism through global time-reversal symmetry
($`\Theta^2 = +I`$) after Hubbard–Stratonovich decoupling.** Because rank-1
bosonic condensate trial vectors stay closed under Gaussian imaginary-time
propagation, the permanent overlap collapses to a scalar polynomial
$`[P^\dagger B(\tau, 0) P]^{N_b}`$, lowering per-sweep complexity to
$`O(N_\tau N^2)`$ with no chemical-potential trace-convergence bound and no
$`N \times N`$ matrix inversions.

<p align="center">
  <img src="docs/assets/territory.svg" alt="Sign-problem-free territory for bosonic projector quantum Monte Carlo: BPQMC accesses frustrated lattices (t > 0) satisfying time-reversal symmetry (Theta^2 = +I) at fixed particle number Nb with rank-1 and rank-2 vector propagation in O(N_tau N^2) time, while WLQMC/SSE cover unfrustrated regimes." width="760">
</p>

This repository provides the unified MPI Fortran 90 production solver across
1D chain, triangular, and kagome lattices, QuSpin Exact Diagonalization (ED)
references, keyed `bpqmc.nml` input validation, and an automated workflow to
reproduce every small-system benchmark. **Run new calculations. Extend the
lattice or observables. Build on the code.** Everything here is open under
[MIT](LICENSE).

## What can I simulate?

The unified solver evaluates zero-temperature ground-state properties at fixed
particle number $`N_b`$ for the canonical Bose–Hubbard Hamiltonian:

```math
\hat H = t \sum_{\langle ij\rangle}
\left(\hat a_i^\dagger \hat a_j + \hat b_i^\dagger \hat b_j + \mathrm{h.c.}\right)
+ U_1 \sum_i \left(\hat n_{a,i} - \hat n_{b,i}\right)^2
+ U_2 \sum_i \left(\hat n_{a,i} + \hat n_{b,i}\right)^2.
```

Here $`t > 0`$ (`t_hop = 1.0`) gives **frustrated hopping** on non-bipartite
lattices, $`U_1 \ge 0`$ drives the repulsive relative-density channel, and
$`U_2 \le 0`$ drives the attractive total-density channel. Under symmetric
second-order Trotter splitting $`e^{-\Delta\tau \hat T/2} e^{-\Delta\tau \hat U} e^{-\Delta\tau \hat T/2}`$
and continuous Gaussian Hubbard–Stratonovich fields, BPQMC supports:

- **Unified Lattices (`lattice_type`):**
  - `1d_chain` (`Norb = 1, Nbond = 1`) with primitive vector $`\mathbf a_1 = (1, 0)`$.
  - `triangular` (`Norb = 1, Nbond = 3`) with $`\mathbf a_1 = (1, 0)`$, $`\mathbf a_2 = (1/2, \sqrt{3}/2)`$.
  - `kagome` (`Norb = 3, Nbond = 2`) with optional sublattice chemical-potential `imbalance` ($`\pm \text{imbalance}`$ on orbitals 1 and 3).
- **Trial Wave Functions (`trial_type`):**
  - `rank2_product` *(default)*: two-flavor conjugate pair
    $`|\Phi_T^{(2)}(P)\rangle \propto (\hat a^\dagger P)^{N_b}(\hat b^\dagger P^*)^{N_b}|0\rangle`$
    with strictly non-negative weight $`|P^\dagger B_a(2\theta, 0) P|^{2N_b} \ge 0`$
    for any $`N_b \ge 1`$, $`U_1 \ge 0`$, and $`U_2 \le 0`$.
  - `rank1`: single-flavor condensate
    $`|\Phi_T^{(1)}(P)\rangle \propto (\hat a^\dagger P)^{N_b}|0\rangle`$
    with $`U_1 = 0`$ and $`U_2 \le 0`$, sign-free for real TRS
    ($`\Theta = \mathcal{K}`$, $`\Theta^2 = +I`$) and even $`N_b`$.
- **Samplers (`updater`):**
  - `local` *(primary production updater)*: $`O(1)`$ rank-1 vector Metropolis
    ratio $`r_b = 1 + (\Delta_i / N_b)\bar G_{ii}`$ with periodic $`L_2`$
    stabilization, used for all production runs.
  - `hmc` *(optional experimental)*: leapfrog Hybrid Monte Carlo with Fourier
    spatial-shell mass preconditioning and hybrid local sweeps for future
    large-$`N_b`$ exploration.

See [Algorithm and conventions](docs/algorithm.md) and
[Observables and output files](docs/observables.md) for HS factors, rank-1
Green-function reconstruction, and equal-time estimators.

**Want to study another model?** Follow the [Model-development guide](docs/model-development.md)
and `bpqmc-new-model` skill to add new lattices, hopping terms, or interaction
channels with matching QuSpin ED tests.

## Work with your agent

Copy one of these task prompts to your coding agent. The [Agent guide](AGENTS.md)
and [Research workflows](docs/agent-workflows.md) provide the repository map,
physical contracts, and verification commands:

```text
Get https://github.com/YinkaiYu/BPQMC, read AGENTS.md, run scripts/doctor.py
with my QuSpin Python environment, build the solver with make build, and run
make check, make physics, and reproduce.py --mode smoke. Report the toolchain
details and every check result.
```

```text
Reproduce the full BPQMC vs QuSpin ED benchmark suite using
python3 reproduce.py --mode full --python-ed /path/to/quspin/python. Keep large
outputs inside a dedicated runs/ or benchmarks/output/ directory outside Git,
and summarize the comparison table and summary figure.
```

```text
Prepare a separate BPQMC parameter scan on the triangular lattice at
L = 12, Nbos = 24, U1 = 4.0, U2 = 0.0 using bpqmc.nml (schema = 'bpqmc_v1') and
updater = 'local'. Validate a small test point against QuSpin ED and estimate
the runtime and memory budget before launching production sweeps.
```

```text
Migrate my legacy paramC_sets.txt inputs to bpqmc.nml using
scripts/convert_legacy_input.py, verify the RU1/RU2 to U2/U1 sign and channel
mapping, and run a short check in a dedicated run directory.
```

```text
Extend BPQMC to a honeycomb lattice with frustrated hopping t = +1.0,
rank2_product trial state, and U1 >= 0, U2 <= 0. Read the bpqmc-new-model
skill, verify TRS protection, implement the lattice and QuSpin ED reference,
and pass make physics before running any scan.
```

```text
Add a new equal-time observable to ObserEqual_mod and FourierTrans_mod, derive
its rank-1 Green-function estimator using Grupc and Grdoc, implement the QuSpin
ED reference, and verify agreement on a small cluster.
```

## Reproduce benchmarks

After [environment setup](docs/getting-started.md), inspect or run the 6-case
QuSpin Exact Diagonalization benchmark suite (`1d_chain`, `triangular`,
`kagome` with sublattice `imbalance`, `rank1`, `rank2_product`, `local`
production updater, and experimental `hmc`):

```bash
python3 reproduce.py --plan                                     # Show scope and parameters
python3 reproduce.py --mode smoke --python-ed /path/to/quspin   # Fast end-to-end installation check
python3 reproduce.py --mode check                               # Verify archived ED comparison tables
python3 reproduce.py --mode plot                                # Regenerate benchmark comparison figure
python3 reproduce.py --mode full --python-ed /path/to/quspin    # Rerun all 6 BPQMC + ED benchmarks
```

By default, `reproduce.py` runs sequentially with 1 MPI rank and 1 BLAS/MKL
thread (`OMP_NUM_THREADS=1`, `MKL_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`).
On a modern Linux or WSL2 desktop CPU, `--mode smoke` finishes in under 1
minute and `--mode full` completes all 6 small-system cases in a few minutes
using under 2 GiB RAM and under 100 MiB disk.

## Explore

- [Get started](docs/getting-started.md) — compilers, building, examples, and `bpqmc.nml` schema
- [Algorithm and conventions](docs/algorithm.md) — projector formalism, TRS criteria, symmetric Trotter, rank-1 & rank-2
- [Observables and output files](docs/observables.md) — operator definitions, $\overline{\mathrm{IPR}}$, normalizations, and `is_tau` status
- [Notation migration](docs/notation-migration.md) — explicit `RU1 -> U2`, `RU2 -> U1` mapping from legacy code
- [HMC sampling guide](docs/hmc-guide.md) — experimental leapfrog HMC and spatial-shell preconditioning
- [Model development](docs/model-development.md) — extending lattices, trial states, and HS channels
- [Agent workflows](docs/agent-workflows.md) — multi-session safety and research task recipes
- [Testing](docs/testing.md) — unit, fixed-field, QuSpin ED, and HMC consistency suites
- [Development](docs/development.md) — contributor workflow and bilingual site build
- [Benchmarks](benchmarks/README.md) — curated manifests, ED reference runner, and analysis scripts
- [Contributing](CONTRIBUTING.md) — conventions and pull-request checklist

## Paper

Yin-Kai Yu, Zhong-Chao Wei, and Zi-Xiang Li,
*Sign-Problem-Free Bosonic Projector Quantum Monte Carlo* (2026),
manuscript and Supplemental Material at [YinkaiYu/BPQMC-paper](https://github.com/YinkaiYu/BPQMC-paper).

Related grand-canonical formulation: Yin-Kai Yu, Zhong-Chao Wei, and Zi-Xiang Li,
[Sign-problem-free Bosonic Auxiliary Field Quantum Monte Carlo](https://arxiv.org/abs/2610.31541),
arXiv:2610.31541 (2026).

If you use BPQMC in your research, please cite:

```bibtex
@software{yu2026bpqmc,
  title   = {BPQMC: Sign-Problem-Free Bosonic Projector Quantum Monte Carlo},
  author  = {Yin-Kai Yu and Zhong-Chao Wei and Zi-Xiang Li},
  year    = {2026},
  url     = {https://github.com/YinkaiYu/BPQMC}
}
```
