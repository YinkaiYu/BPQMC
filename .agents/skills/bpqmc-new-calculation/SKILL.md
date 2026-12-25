---
name: bpqmc-new-calculation
description: Prepare and execute a new BPQMC parameter scan or production campaign using canonical bpqmc.nml inputs.
---

# Preparing a New BPQMC Calculation

1. **Canonical namelist & coupling check (`bpqmc_v1`):**
   Start from `examples/` or convert legacy `paramC_sets.txt` with:
   ```bash
   python3 scripts/convert_legacy_input.py paramC_sets.txt -o bpqmc.nml
   ```
   Verify canonical couplings: `t_hop = 1.0d0` (frustrated hopping), `U1 >= 0` for $(\hat n_a - \hat n_b)^2$, and `U2 <= 0` for $(\hat n_a + \hat n_b)^2$. Format scientific-notation reals with a single Fortran `d` exponent (e.g. `-5d-05`, never `-5e-05d0`).
2. **Directory isolation, odd RNG seeds, & single-thread BLAS:**
   Because `bpqmc.out` appends to fixed output filenames (`energy`, `IPR`, `squareOcc`, `SF_structure`, `PF_structure`, etc.), run every chain/replica in its own empty directory under `runs/<campaign>/<point>/rep_<r>/` with `OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1`. Always supply **positive odd integers** (`0 < seed < 2**31`, `seed % 2 == 1`) in `seeds.txt` so the modulo-$2^{31}$ Lehmer generator `ranf` achieves its full period.
3. **Metropolis step tuning & streaming warmup on large lattices:**
   - Tune `shiftLoc` (and `shiftWarm`) so `Accept_U1_shift` / `Accept_U2_shift` in `info.txt` stay in `0.30..0.90`. At very high boson numbers ($N_b \ge 10^5$), scale `shiftLoc` down ($\propto (N_b U_1)^{-1/2}$, e.g. `0.03..0.15`) to prevent zero-acceptance freezing; near first-order or multi-minimum boundaries, use 4 independent replicas spanning staggered `shiftLoc` values and compare converged ground-state energies.
   - Because `Nwarm` sweeps write zero bin files to disk, keep `Nwarm` modest (`10..50`) on large lattices ($L \ge 36$) so every subsequent sweep streams bins to disk immediately, and discard the initial thermalization fraction (`20%..30%`) during blocking analysis.
4. **Slurm backfill hygiene & solver provenance:**
   Always declare an explicit finite walltime (`#SBATCH -t HH:MM:SS`) so `sched/backfill` can pack single-core replica jobs onto partially allocated nodes, and record the exact `git rev-parse --short HEAD` of `BPQMC` in the campaign's `manifest.json`. When rebuilding `bpqmc.out` while jobs are running, move the old binary (`mv bpqmc.out bpqmc.out.prev`) before linking so active processes retain their open inode cleanly.
5. **Blocking & post-processing:**
   Analyze scalar bin series with `benchmarks/analysis.py` (`blocking_stats`) and verify multi-replica consistency (`inter-replica SEM` vs `intra-replica blocked SEM`).
