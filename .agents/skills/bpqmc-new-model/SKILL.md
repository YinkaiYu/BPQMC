---
name: bpqmc-new-model
description: Add a new lattice geometry, hopping term, or Hubbard interaction channel to BPQMC and verify against ED.
---

# Adding a New Model to BPQMC

Follow [docs/model-development.md](../../../docs/model-development.md):

1. Derive the squared Hermitian HS decomposition and verify sign-freeness under TRS ($\Theta^2 = +I$ for `rank1` even $N_b$, or conjugate pair for `rank2_product`).
2. Update `calc_basic.f90` (`set_lattice_layout`, input validation), `lattice.f90` (`L_bonds`, lattice vectors), and `non_interact.f90` (`def_hamT`).
3. Update `benchmarks/ed/ed_bpqmc.py` with the matching geometry and Hamiltonian.
4. Add unit tests in `tests/unit/` and a fixed-field + ED test in `tests/physics/`.
5. Run `make build && make check && make physics`.
