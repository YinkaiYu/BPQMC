# Hybrid Monte Carlo (HMC) Sampling Guide (Optional / Experimental)

> **Status:** `local` (`updater = 'local'`) is the **primary production updater**
> used for all production BPQMC calculations. `hmc` (`updater = 'hmc'`) is an
> optional, experimental sampler intended for future large-$N_b$ exploration
> and is not required for production runs.

When $N_b$ or $U_1$ is very large, single-site local Metropolis moves can
exhibit slow collective autocorrelation. Set `updater = 'hmc'` in `&model` and
tune parameters in `&hmc` if exploring HMC trajectories.

## Molecular Dynamics Parameters

- `Nfrog`, `NfrogJitter`: number of leapfrog steps per trajectory, drawn
  uniformly from $[\max(1, N_{\text{frog}} - J),\, N_{\text{frog}} + J]$.
- `hmc_dt`: leapfrog step size. Monitor `HMC DeltaH mean` and `Accept_HMC` in
  `info.txt`.
- `hmc_mass`: baseline isotropic kinetic mass.
- `hmc_hybrid_local_sweeps`: number of local Metropolis sweeps interleaved after
  each HMC step to mix fast high-frequency modes alongside global HMC motion.
- `hmc_block_tau`, `hmc_block_sites`: optional partial-trajectory blocking in
  imaginary time or lattice sites (`0` updates the entire space-time lattice).

## Spatial-Shell Fourier Preconditioning (Triangular Lattice)

On `triangular` lattices, low-momentum droplet modes evolve on a slower
timescale than zone-boundary fluctuations. You can assign custom kinetic masses
to the uniform ($k=0$) mode and low-$k$ Fourier shells:

- `hmc_mass_spatial_uniform` ($k = 0$)
- `hmc_mass_spatial_lowk`, `hmc_mass_spatial_lowk_shells`
- `hmc_mass_spatial_midk`, `hmc_mass_spatial_midk_shells`
- `hmc_mass_spatial_shell1`, `hmc_mass_spatial_shell2`
- `hmc_mass_spatial_shell_map_count`, `hmc_mass_spatial_shell_map(1:16)`

The same overrides can also be set via `BPQMC_HMC_*` environment variables, and
diagnostic trajectories can be logged with `BPQMC_HMC_MONITOR=1` or
`BPQMC_HMC_TRACE=1`.
