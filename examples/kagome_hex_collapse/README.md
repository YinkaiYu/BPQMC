# Kagome Lattice Flat-Band Hexagonal Collapse (`kagome_hex_collapse`)

Strongly repulsive two-flavor bosons on a `6x6x3` kagome lattice (108 sites) at
filling $n = 2N_b / (3L^2) = 2$ (`Nbos = 216`, `U1 = 10.0`, `U2 = 0.0`,
`Beta = 16.0`, `Ltrot = 160`, `auto_shift = .true.`, `pair_move_prob = 0.2`).

Typical single-core output (~2 s): bosons localize into a compact six-site
flat-band hexagon eigenstate with `IPR ~ 0.165` and normalized nearest-neighbor
correlation `C_NN ~ 0.166`, matching the exact geometric value `1/6 = 0.1667`.

```bash
python3 scripts/run_example.py kagome_hex_collapse
```
