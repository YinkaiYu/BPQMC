# Triangular Lattice Self-Bound Superfluid Droplet (`triangular_droplet`)

Strong-repulsion two-flavor bosons on a `12x12` triangular lattice at filling
$n = 2N_b / L^2 = 4$ (`Nbos = 288`, `U1 = 10.0`, `U2 = 0.0`, `Beta = 12.0`,
`Ltrot = 240`, `auto_shift = .true.`, `pair_move_prob = 0.1`).

Typical single-core output (~2-3 s): self-bound localization well above the
uniform limit `1/L^2 = 0.0069` (`IPR ~ 0.09`, extent $\xi \approx 3.3 \ll L$)
accompanied by suppressed global coherence (`R_SF(K) ~ 0.42`).

```bash
python3 scripts/run_example.py triangular_droplet
```
