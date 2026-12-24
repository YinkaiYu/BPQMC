# Testing and Verification

BPQMC organizes verification into four tiers:

1. **Numerical Kernel (`make numerics`):**
   Compiles and runs `src/common/test_numerics.f90` (`MyMats` eigensolver,
   complex inverse/determinant, QR/UDV factorization, and 10,002 `ranf` draws).
2. **Unit, Schema, and Documentation Suite (`make check`):**
   - `tests/unit/test_input_schema.py`: rejects legacy `paramC_sets.txt`,
     invalid `schema`, invalid `1d_chain` `Nly`.
   - `tests/unit/test_legacy_converter.py`: verifies `RU1 -> U2`, `RU2 -> U1`,
     and `confin.txt` channel swaps across all 4 legacy branch formats.
   - `tests/unit/test_sign_validation.py`: enforces `U1 >= 0`, `U2 <= 0`, even
     `Nbos` and real TRS for `rank1`, and `allow_sign_problem` override behavior.
   - `tests/unit/test_analysis.py` & `tests/reproduction/test_reproduce.py`:
     verifies blocking statistics, `--plan`, `--mode check`, and `--mode plot`.
   - `scripts/check_docs.py`: verifies bilingual doc parity, relative links,
     and absence of private cluster references.
3. **Physics & ED Suite (`make physics PYTHON_ED=...`):**
   - `tests/physics/test_ed_geometry.py`: checks QuSpin ED against independent
     dense Fock matrices.
   - `tests/physics/test_fixed_field_propagator.py`: deterministic $10^{-10}$
     check of `rank2_product` (`U1 > 0, U2 < 0`) and `rank1` (`U2 < 0`) across
     `Nwrap = 1, 2, 6` against dense matrix products.
   - `tests/physics/test_ed_agreement.py`: statistical agreement with QuSpin ED
     across `1d_chain`, `triangular`, `kagome` (with `imbalance`), and `rank1`.
   - `tests/physics/test_local_vs_hmc.py`: statistical consistency between
     `local` and `hmc` updaters.
4. **End-to-End Smoke Run (`make smoke`):**
   Runs `reproduce.py --mode smoke` to verify build, live MPI execution, QuSpin
   ED, statistical analysis, and summary plotting.
