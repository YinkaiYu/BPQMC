# Kagome Lattice Flat-Band Pair Superfluid (`kagome_psf`)

Weakly repulsive two-flavor bosons on a `6x6x3` kagome lattice (108 sites) at
filling $n = 2N_b / (3L^2) = 2$ (`Nbos = 108`, `U1 = 0.002`, `U2 = 0.0`,
`Beta = 32.0`, `Ltrot = 320`, `auto_shift = .true.`).

Typical single-core output (~2-3 s): uniform density (`IPR ~ 0.03`) with
dominant $\boldsymbol{\Gamma}$-point pair condensation (`PF_Gamma ~ 1.03`,
`R_PSF(Gamma) ~ 0.92`) and suppressed single-particle peaks (`SF_K ~ 0.07`).

```bash
python3 scripts/run_example.py kagome_psf
```
