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

```bash
make build
python3 scripts/run_example.py 1d_chain
python3 scripts/run_example.py triangular_u1
python3 scripts/run_example.py triangular_hmc
python3 scripts/run_example.py kagome_u1_u2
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
```

Legacy `paramC_sets.txt` files are intentionally rejected at runtime so legacy
`RU1`/`RU2` values cannot be misread; convert them explicitly with
`scripts/convert_legacy_input.py`. See [Notation Migration](notation-migration.md).
