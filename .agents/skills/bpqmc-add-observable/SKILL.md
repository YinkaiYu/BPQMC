---
name: bpqmc-add-observable
description: Implement a new equal-time observable in ObserEqual_mod and FourierTrans_mod and verify against ED.
---

# Adding a New Observable to BPQMC

1. Derive the Wick / permanent expectation value for a rank-1 single-particle density matrix $\bar G = (N_b / \langle \Phi_L | \Phi_R \rangle) U_R U_L$ for both `rank2_product` and `rank1` trial states.
2. Add accumulator fields in `src/bpqmc/src/obser_equal.f90` (`make`, `reset`, `ave`, `calc`).
3. Add MPI reduction and output file writing in `src/bpqmc/src/fourier_trans.f90`.
4. Add the matching observable in `benchmarks/ed/ed_bpqmc.py` and verify via `tests/physics/test_fixed_field_propagator.py` and `tests/physics/test_ed_agreement.py`.
5. Document the exact definition and normalization in `docs/observables.md` and `docs/zh/observables.md`.
