# Unified BPQMC Solver (`src/bpqmc/`)

`src/bpqmc/` consolidates the 1D chain, triangular lattice, kagome lattice,
rank-1 and rank-2 trial wave functions, and local + HMC sampling into a single
MPI Fortran executable `src/bpqmc/build/bpqmc.out`.

## Build

```bash
make -C src/bpqmc build
```

Inspect compiler detection with:

```bash
make -C src/bpqmc print-config
```

## Input

The executable reads a keyed Fortran namelist `bpqmc.nml` (`schema = 'bpqmc_v1'`)
alongside `confin.txt` and `seeds.txt`. Legacy positional `paramC_sets.txt` files
are rejected to prevent silent `RU1`/`RU2` swaps; convert them explicitly with
`python3 scripts/convert_legacy_input.py`.
