# BPQMC Benchmarks

This directory holds the QuSpin Exact Diagonalization (ED) reference solver
(`benchmarks/ed/ed_bpqmc.py`), curated small-system benchmark manifests
(`benchmarks/data/index.json`), statistical blocking and comparison utilities
(`benchmarks/analysis.py`), plotting (`benchmarks/plot_benchmarks.py`), and the
fast smoke harness (`benchmarks/smoke.py`).

## Running ED Directly

```bash
python3 benchmarks/ed/ed_bpqmc.py --lattice triangular --nlx 3 --nly 2 --u1 1.5 --u2 0.0 --nbos 3
```
