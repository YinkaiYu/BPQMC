# Triangular Lattice Frustrated Superfluid (`triangular_sf`)

Uniform $\pm\boldsymbol{K}$ superfluid on a `6x6` triangular lattice at filling
$n = 2N_b / L^2 = 2$ (`Nbos = 36`, `U1 = 0.05`, `U2 = 0.0`, `Beta = 16.0`,
`Ltrot = 160`, `auto_shift = .true.`).

Typical single-core output (~1-2 s): sharp Bragg condensation at the zone
corners (`SF_K ~ 1.0`, `SF_Gamma ~ 0.0`, correlation-length ratio
`R_SF(K) ~ 1.0`) with a delocalized density profile (`IPR ~ 0.04`).

```bash
python3 scripts/run_example.py triangular_sf
```
