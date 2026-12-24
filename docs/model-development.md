# Model Development Guide

To add a new lattice, hopping pattern, or interaction channel:

1. **Derive the Sign-Free HS Decomposition:**
   Express the interaction as $\sum_\gamma g_\gamma \hat O_\gamma^2$, verify
   sign-freeness via TRS ($\Theta^2 = +I$ at even $N_b$ for `rank1`, or
   conjugate pair $B_b = B_a^*$ for `rank2_product`), and confirm the exact
   gradient $\partial_\phi \ln |P^\dagger B P|^2$ if supporting HMC.
2. **Update Lattice & Input Modules:**
   - `src/bpqmc/src/calc_basic.f90`: register the lattice in
     `normalize_lattice_name`, `set_lattice_layout`, and `Params_set`.
   - `src/bpqmc/src/lattice.f90`: define primitive/reciprocal vectors in
     `set_lattice_vectors` and directed nearest-neighbor bonds in `Lattice_make`.
   - `src/bpqmc/src/non_interact.f90`: update `def_hamT` if the hopping or
     on-site terms depend on bond/orbital indices.
3. **Update Exact Diagonalization:**
   Add the matching geometry and Hamiltonian terms to `benchmarks/ed/ed_bpqmc.py`.
4. **Verify:**
   Add unit tests in `tests/unit/`, a deterministic fixed-field matrix-product
   test in `tests/physics/test_fixed_field_propagator.py`, and an ED comparison
   in `tests/physics/test_ed_agreement.py`. Run `make build && make check && make physics`.
