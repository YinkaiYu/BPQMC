# Getting Started

## Prerequisites

- **Linux or WSL2** with `make` and an MPI Fortran 90 compiler:
  - **GNU:** `mpifort` with `-llapack -lblas`
  - **Intel oneAPI:** `mpiifx` (or `mpiifort -fc=ifx`) with `-qmkl` after
    `source /opt/intel/oneapi/setvars.sh`
- **Python >= 3.11** with `numpy` and `matplotlib` for analysis and plotting.
- **QuSpin** (`quspin`, `numpy`, `scipy`) in the analysis environment or a
  separate environment passed via `--python-ed`.

Check your installation:

```bash
python3 scripts/doctor.py --python-ed /path/to/quspin/python
```

## Building and Running an Example

See the [curated examples index](../examples/README.md) for all nine runnable
configurations across lattices, phases, trial states, and updaters.

```bash
make build
python3 scripts/run_example.py 1d_chain
python3 scripts/run_example.py triangular_u1
python3 scripts/run_example.py triangular_sf
python3 scripts/run_example.py triangular_droplet
python3 scripts/run_example.py triangular_hmc
python3 scripts/run_example.py kagome_u1_u2
python3 scripts/run_example.py kagome_psf
python3 scripts/run_example.py kagome_hex_collapse
python3 scripts/run_example.py rank1_attractive
```

## Keyed Input Schema (`bpqmc.nml`)

`bpqmc.out` reads a Fortran namelist file `bpqmc.nml` (or the path in
`BPQMC_CONFIG`) requiring `schema = 'bpqmc_v1'` inside `&bpqmc_meta`:

```fortran
&bpqmc_meta
    schema = 'bpqmc_v1'
/
&model
    lattice_type = 'triangular'      ! '1d_chain', 'triangular', 'kagome'
    trial_type = 'rank2_product'     ! 'rank2_product', 'rank1'
    updater = 'local'                ! 'local' (primary production), 'hmc' (experimental)
    t_hop = 1.0d0
    U1 = 2.0d0                       ! >= 0 for (n_a - n_b)^2
    U2 = 0.0d0                       ! <= 0 for (n_a + n_b)^2
    Nbos = 6
    imbalance = 0.0d0                ! kagome sublattice bias only
    allow_sign_problem = .false.
/
&sampling
    Nwrap = 5
    Nbin = 40
    Nsweep = 25
    shiftLoc = 1.5d0
    auto_shift = .false.             ! optional warmup/Nthermal-only step-size adaptation (local updater)
    target_accept = 0.50d0           ! target acceptance in (0, 1) when auto_shift = .true.
    shift_min = 1.0d-4               ! lower bound (> 0) for adapted step sizes
    shift_max = 10.0d0               ! upper bound (>= shift_min) for adapted step sizes
    pair_move_prob = 0.0d0           ! probability in [0, 1] of correlated two-site auxiliary-field moves
/
```

When `auto_shift = .false.` and `pair_move_prob = 0.0d0` (defaults), all existing
inputs reproduce bit-for-bit identical Markov chains. Setting `auto_shift = .true.`
adapts separate step sizes for the `U1` and `U2` channels exclusively during
warmup (`is_warm`) and any `Nthermal` thermalization bins, then strictly freezes
them before production measurement bins begin. Setting `pair_move_prob > 0`
mixes exact $O(1)$ correlated two-site updates (antisymmetric shifts, exact
site swaps, and symmetric shifts on nearest-neighbor and random site pairs) to
reduce metastable multi-site trapping at strong coupling.

Legacy `paramC_sets.txt` files are intentionally rejected at runtime so legacy
`RU1`/`RU2` values cannot be misread; convert them explicitly with
`scripts/convert_legacy_input.py`. See [Notation Migration](notation-migration.md).
