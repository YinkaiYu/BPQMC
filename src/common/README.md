# Shared Numerical Kernel (`src/common/`)

`src/common/` provides a self-contained BLAS/LAPACK matrix module (`MyMats`), a
64-bit-overflow-safe Lehmer uniform random number generator (`ranf`), and a
portable compiler configuration (`compiler.mk`).

No external `/home/*/Lib_90_new/` archive is required.

## Supported Toolchains

- **GNU MPI + BLAS/LAPACK:** `mpifort` with `-llapack -lblas`.
- **Intel oneAPI + MKL:** `mpiifx` (or `mpiifort -fc=ifx`, or `ifx`) with
  `-qmkl` after sourcing `/opt/intel/oneapi/setvars.sh`.

## Verification

```bash
make -C src/common check
```

This compiles and executes `test_numerics`, verifying Hermitian
eigendecomposition, complex matrix inversion and determinant evaluation, QR/UDV
factorization, and 10,002 draws of the `ranf` recurrence.
