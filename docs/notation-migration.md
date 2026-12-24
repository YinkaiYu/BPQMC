# Notation Migration: Legacy `RU1`/`RU2` to Canonical `U1`/`U2`

Early branches of `code_BPQMC` and preliminary notes used swapped names for
the two interaction couplings. To align the codebase with the paper and avoid
silent errors, **BPQMC** adopts the canonical naming everywhere and rejects
legacy positional `paramC_sets.txt` files directly.

## Mapping Table

| Physical Term | Legacy `code_BPQMC` (`RU1`, `RU2`) | Canonical `BPQMC` (`U1`, `U2`) | HS Factor $\alpha$ | Auxiliary Index `nf` |
| --- | --- | --- | --- | --- |
| $(\hat n_{a,i} - \hat n_{b,i})^2$ ($U_1 \ge 0$) | `RU2` ($U_2^{\text{old}} \ge 0$) | **`U1`** ($\ge 0$) | $i\sqrt{2\Delta\tau U_1}$ | `nf = 1` (was `2`) |
| $(\hat n_{a,i} + \hat n_{b,i})^2$ ($U_2 \le 0$) | `RU1` ($U_1^{\text{old}} \le 0$) | **`U2`** ($\le 0$) | $\sqrt{-2\Delta\tau U_2}$ | `nf = 2` (was `1`) |

## Converting Legacy Inputs

Use `scripts/convert_legacy_input.py`:

```bash
python3 scripts/convert_legacy_input.py path/to/paramC_sets.txt -o bpqmc.nml \
    --confin path/to/confin.txt --confin-out confin.txt
```

The converter automatically:
1. Detects all 4 legacy branch formats (`main` kagome, `feature/1d-chain`, `feature/triangular-lattice`, `feature/hmc-sampling`).
2. Swaps `RU2 -> U1`, `RU1 -> U2`, `shiftWarm(1) <-> shiftWarm(2)`, and `iniBias(1) <-> iniBias(2)`.
3. Swaps `nf=1` and `nf=2` auxiliary-field slices in explicit `confin.txt` files (`iseed /= 0`).
4. Enforces sign-free constraints (`U1 >= 0`, `U2 <= 0`) unless `--allow-sign-problem` is passed.
