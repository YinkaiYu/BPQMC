---
name: bpqmc-new-calculation
description: Prepare and execute a new BPQMC parameter scan or HMC production run using bpqmc.nml.
---

# Preparing a New BPQMC Calculation

1. Start from a template in `examples/` or convert legacy `paramC_sets.txt` with:
   ```bash
   python3 scripts/convert_legacy_input.py paramC_sets.txt -o bpqmc.nml
   ```
2. Verify canonical couplings (`U1 >= 0` for $(\hat n_a - \hat n_b)^2$, `U2 <= 0` for $(\hat n_a + \hat n_b)^2$).
3. Run each chain in a unique working directory under `runs/` with independent `seeds.txt` and `OMP_NUM_THREADS=1 MKL_NUM_THREADS=1`.
4. For large $N_b$ or strong coupling on triangular lattices, consult [docs/hmc-guide.md](../../../docs/hmc-guide.md) to tune `updater = 'hmc'`, spatial shell masses, and `hmc_hybrid_local_sweeps`.
5. Analyze bin files with `benchmarks/analysis.py` (`blocking_stats`).
