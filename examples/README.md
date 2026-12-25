# Curated BPQMC Examples

Each subdirectory contains a self-contained `bpqmc.nml` input
(`schema = 'bpqmc_v1'`), `confin.txt`, and `seeds.txt`. Run any example in a
fresh isolated directory using `scripts/run_example.py` (after `make build`):

```bash
python3 scripts/run_example.py <example_name>
```

| Example | Lattice | Size / Filling | $(U_1, U_2)$ | Sampler | Physical Showcase |
| --- | --- | --- | --- | --- | --- |
| [`1d_chain`](1d_chain/README.md) | `1d_chain` | $L=4$, $N_b=4$ | $(1.0, 0.0)$ | `local` | Minimal one-dimensional two-flavor benchmark |
| [`triangular_u1`](triangular_u1/README.md) | `triangular` | $3\times 3$, $N_b=6$ | $(2.0, 0.0)$ | `local` | Small frustrated triangular cluster (ED-comparable) |
| [`triangular_hmc`](triangular_hmc/README.md) | `triangular` | $3\times 3$, $N_b=6$ | $(2.0, 0.0)$ | `hmc` | Experimental Hybrid Monte Carlo with mass preconditioning |
| [`rank1_attractive`](rank1_attractive/README.md) | `triangular` | $3\times 3$, $N_b=4$ | $(0.0, -0.5)$ | `local` | Single-flavor `rank1` condensate ($\Theta = \mathcal{K}$, even $N_b$) |
| [`triangular_sf`](triangular_sf/README.md) | `triangular` | $6\times 6$, $N_b=36$ ($n=2$) | $(0.05, 0.0)$ | `local` | Frustrated uniform $\pm\boldsymbol{K}$ superfluid ($R_{\mathrm{SF}}(\boldsymbol{K}) \approx 1$) |
| [`triangular_droplet`](triangular_droplet/README.md) | `triangular` | $12\times 12$, $N_b=288$ ($n=4$) | $(10.0, 0.0)$ | `local` | Self-bound compressible superfluid droplet ($\overline{\mathrm{IPR}} \gg L^{-2}$) |
| [`kagome_u1_u2`](kagome_u1_u2/README.md) | `kagome` | $3\times 3\times 3$, $N_b=6$ | $(2.0, -0.2)$ | `local` | Combined repulsive $U_1$ and attractive $U_2$ channels |
| [`kagome_psf`](kagome_psf/README.md) | `kagome` | $6\times 6\times 3$, $N_b=108$ ($n=2$) | $(0.002, 0.0)$ | `local` | Flat-band pair superfluidity ($R_{\mathrm{PSF}}(\boldsymbol{\Gamma}) \approx 0.92$) |
| [`kagome_hex_collapse`](kagome_hex_collapse/README.md) | `kagome` | $6\times 6\times 3$, $N_b=216$ ($n=2$) | $(10.0, 0.0)$ | `local` | Flat-band hexagonal collapse ($\overline{\mathrm{IPR}} \approx C_{\mathrm{NN}} \approx 1/6$) |

## Notes

- Canonical Hamiltonian everywhere: $t > 0$ (frustrated hopping),
  $U_1 \ge 0$ for $(\hat n_{a,i} - \hat n_{b,i})^2$, and
  $U_2 \le 0$ for $(\hat n_{a,i} + \hat n_{b,i})^2$.
- All nine examples complete in a few seconds on a single CPU core with
  `OMP_NUM_THREADS=1`, `MKL_NUM_THREADS=1`, and `OPENBLAS_NUM_THREADS=1`.
- The `triangular_sf`, `triangular_droplet`, `kagome_psf`, and
  `kagome_hex_collapse` examples enable `auto_shift = .true.` so step sizes
  adapt during warmup and freeze before production measurement bins.
- For larger production runs or custom parameter scans, copy an example into a
  dedicated empty directory under `runs/` (outside Git) and adjust `Nlx`, `Nly`,
  `Beta`, `Ltrot`, `Nbin`, and `Nsweep`.
