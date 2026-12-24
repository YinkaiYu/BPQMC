# Observables and Output Files

All measurements are evaluated at the midpoint imaginary time $\tau = \beta/2$
during left and right sweeps and averaged over `Nsweep` sweeps per bin (and MPI
ranks). Each bin appends one entry to the files in the working directory.

## Rank-1 Green Function Reconstruction

Given $U_R = B(\tau, 0)P$, $U_L = P^\dagger B(2\theta, \tau)$, and scalar
overlap $\langle U_L | U_R \rangle = \sum_i U_L(i) U_R(i)$:

```math
\bar G_{ji} = \frac{N_b}{\langle U_L | U_R \rangle} U_R(j) U_L(i), \qquad G_{c,ij}^{(a)} = \langle \hat a_i^\dagger \hat a_j \rangle = \bar G_{ji}.
```

For `rank2_product`, $G_{c,ij}^{(b)} = (G_{c,ij}^{(a)})^*$; for `rank1`, flavor
$b$ is absent and all $b$-channel accumulators are zero.

## Scalar Observables (per unit cell `Lq = Nlx * Nly` unless noted)

| Output File | Definition | Notes |
| --- | --- | --- |
| `energy` | Total Hamiltonian energy $\langle \hat H \rangle / L_q$ | Exact sum of `kinetic`, `imbalance_energy`, and `U1`/`U2` terms |
| `kinetic` | Hopping energy $\langle \hat T \rangle / L_q$ | Excludes `imbalance` |
| `imbalance_energy` | Sublattice bias energy $/ L_q$ | Nonzero on kagome when `imbalance /= 0` |
| `density`, `density_up`, `density_do` | Total and per-flavor particle number $/ L_q$ | `density = 2*Nbos/Lq` (`rank2_product`) or `Nbos/Lq` (`rank1`) |
| `doubleOcc` | $\frac{1}{L_q}\sum_i \langle \hat n_{a,i} \hat n_{b,i} \rangle$ | Zero in `rank1` |
| `squareOcc` | $\frac{1}{L_q}\sum_i \langle \hat n_{a,i}^2 + \hat n_{b,i}^2 \rangle$ | Uses exact bosonic factor $(N_b-1)/N_b$ |
| `nearestOcc` | Bond-summed density-density expectation $/ L_q$ | Nearest-neighbor correlation diagnostic |
| `IPR` | $\overline{\mathrm{IPR}} = \frac{1}{N_b^2}\sum_i \operatorname{Re}\overline{\langle \hat n_{a,i}\rangle_\phi^2}$ | Configuration-wise squared density ($\operatorname{Re}(\bar G_{ii}^2)/N_b^2$, excluding the onsite shot-noise term) |
| `num_up`, `num_do`, `numsquare_up`, `numsquare_do` | Total flavor number and squared number | Conserved check: `num_up = Nbos` |
| `sign_phase` | `(Re, Im)` average phase of `(overlap / |overlap|)^Nbos` | `(1, 0)` in all sign-free runs |
| `C3breaking`, `C3breaking_up` | Summed kagome $C_3$ nematicity indicator | Written only when `Norb >= 3` |

## Correlation Functions and Structure Factors

- **Superfluid (`SF_*`):** $\frac{1}{N_{\text{orb}} L_q}\sum_{i,j,\alpha} \langle \hat a_{i,\alpha}^\dagger \hat a_{j,\alpha} + \hat b_{i,\alpha}^\dagger \hat b_{j,\alpha}\rangle$, written in real space (`SF_corr*`), reciprocal space (`SF_structure*`), and high-symmetry points (`SF_Gamma`, `SF_K` when $3 \mid N_{lx}, N_{ly}$ on 2D lattices, `SF_M` when $2 \mid N_{lx}$).
- **Pair Superfluid (`PF_*`):** $\frac{1}{N_{\text{orb}} L_q}\sum_{i,j,\alpha} \langle \hat a_{i,\alpha}^\dagger \hat b_{i,\alpha}^\dagger \hat a_{j,\alpha} \hat b_{j,\alpha}\rangle$ (zero in `rank1`).
- **Density Correlations (`den_*`, `dentot_*`, `denden_*`):** Equal-time density-density correlations and structure factors.
- **Imaginary-Time Status (`is_tau`):** `obser_tau.f90` and `dynamics.f90` preserve clean interfaces for future imaginary-time extensions; in the current release `is_tau = .true.` emits a diagnostic notice and only equal-time observables are active.
