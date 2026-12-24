---
name: bpqmc-reproduce
description: Reproduce BPQMC benchmarks against QuSpin Exact Diagonalization and verify installation.
---

# Reproducing BPQMC Benchmarks

1. Verify environment:
   ```bash
   python3 scripts/doctor.py --python-ed /path/to/quspin/python
   ```
2. Build solver and check numerical kernel:
   ```bash
   make build
   ```
3. Run fast smoke check:
   ```bash
   python3 reproduce.py --mode smoke --python-ed /path/to/quspin/python
   ```
4. Run full benchmark comparison against QuSpin ED:
   ```bash
   python3 reproduce.py --mode full --python-ed /path/to/quspin/python
   ```
5. Inspect generated `benchmark_table.md` and `figures/bpqmc_ed_benchmarks.pdf`.
