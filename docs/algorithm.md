# Algorithm and Sign-Free Formulation

## Canonical Hamiltonian and Hubbard-Stratonovich Decoupling

The canonical two-flavor Bose-Hubbard Hamiltonian is:

```math
\hat H = t \sum_{\langle ij\rangle} \left(\hat a_i^\dagger \hat a_j + \hat b_i^\dagger \hat b_j + \mathrm{h.c.}\right) + U_1 \sum_i \left(\hat n_{a,i} - \hat n_{b,i}\right)^2 + U_2 \sum_i \left(\hat n_{a,i} + \hat n_{b,i}\right)^2.
```

Using symmetric second-order Trotter splitting $e^{-\Delta\tau \hat H} \approx e^{-\Delta\tau \hat T/2} e^{-\Delta\tau \hat U} e^{-\Delta\tau \hat T/2}$ and continuous Gaussian Hubbard-Stratonovich (HS) fields $\phi_{1,i,\tau}$ and $\phi_{2,i,\tau}$:

- For $U_1 \ge 0$ (`nf = 1`):
  $e^{-\Delta\tau U_1 (\hat n_{a,i} - \hat n_{b,i})^2} = \int \frac{d\phi_1}{\sqrt{2\pi}} e^{-\phi_1^2/2} e^{\alpha_1 \phi_1 (\hat n_{a,i} - \hat n_{b,i})}$, with $\alpha_1 = i\sqrt{2\Delta\tau U_1}$.
- For $U_2 \le 0$ (`nf = 2`):
  $e^{-\Delta\tau U_2 (\hat n_{a,i} + \hat n_{b,i})^2} = \int \frac{d\phi_2}{\sqrt{2\pi}} e^{-\phi_2^2/2} e^{\alpha_2 \phi_2 (\hat n_{a,i} + \hat n_{b,i})}$, with $\alpha_2 = \sqrt{-2\Delta\tau U_2}$.

## Trial Wave Functions and Sign-Free Criteria

1. **`rank2_product` (default):**
   Take $|\Phi_T\rangle = \frac{1}{N_b!}(\hat a^\dagger P)^{N_b} (\hat b^\dagger P^*)^{N_b}|0\rangle$ with $P^\dagger P = 1$. Since $\alpha_1$ is purely imaginary (opposite sign on $\hat a, \hat b$) and $\alpha_2$ is real (same sign on $\hat a, \hat b$), the single-particle propagator satisfies $B_b(2\theta, 0) = B_a^*(2\theta, 0)$ for every auxiliary configuration. The projection overlap factors into a strictly nonnegative real weight:
   ```math
   W[\phi] \propto e^{-\frac{1}{2}\sum \phi^2} \left|P^\dagger B_a(2\theta, 0) P\right|^{2N_b} \ge 0.
   ```
2. **`rank1` (single-flavor):**
   Take $|\Phi_T\rangle = \frac{1}{\sqrt{N_b!}}(\hat a^\dagger P)^{N_b}|0\rangle$ with $U_1 = 0$ and $U_2 \le 0$. Under real time-reversal symmetry $\Theta = K$ ($\Theta^2 = +I$), both $P$ and $B_a$ are real, so $P^\dagger B_a(2\theta, 0) P \in \mathbb{R}$. When $N_b$ is even,
   ```math
   W[\phi] \propto e^{-\frac{1}{2}\sum \phi^2} \left[P^\dagger B_a(2\theta, 0) P\right]^{N_b} \ge 0.
   ```

## Rank-1 Vector Propagation & Stabilization

Because Gaussian propagators map rank-1 condensed states to rank-1 states, BPQMC evolves only an $N_{\text{dim}}$-component right vector $U_R(\tau) \propto B(\tau, 0)P$ and left row vector $U_L(\tau) \propto P^\dagger B(2\theta, \tau)$, rescaled every `Nwrap` slices via `DZNRM2`/`ZDSCAL` while accumulating `log_norm_ur` and `log_norm_ul`. This reduces sweep complexity to $O(N_\tau N_{\text{dim}}^2)$ and single-site Metropolis updates to $O(1)$ after evaluating $\Delta_{\text{term}} = \Delta_i U_R(i) U_L(i) / (U_L \cdot U_R)$.

## Optional Adaptive Step-Size Control & Correlated Two-Site Updates

For high-boson-number ($N_b \gg 1$) and strong-coupling campaigns, `&sampling` provides two backward-compatible local-updater controls (both disabled by default):

1. **Warmup/thermalization-only step-size controller (`auto_shift = .true.`):**
   Maintains separate active step sizes `shiftLoc_ch(1)` (`U1`) and `shiftLoc_ch(2)` (`U2`), bounded within `[shift_min, shift_max]` (defaults `1.0d-4` and `10.0d0`) and driven in log-space toward `target_accept` (default `0.50d0`) with damped proportional updates and fast rescue branches when acceptance drops near `0` or saturates near `1`. Adaptation runs only during `is_warm` warmup sweeps and any `Nthermal` thermalization bins, then freezes before production measurement bins start so Markov stationarity and detailed balance remain exact during measurement. Final frozen values are logged in `info.txt`. This control applies to `updater = 'local'`; HMC hybrid-local sweeps stay frozen.

2. **Correlated two-site auxiliary-field moves (`pair_move_prob > 0`):**
   Because the auxiliary-field matrix $V_\tau(\phi)$ is diagonal, modifying two distinct sites $i \neq j$ simultaneously at slice $\tau$ produces no determinant cross-term in the rank-1 bosonic overlap ratio:
   ```math
   r_b^{(ij)} = \frac{P_L^\dagger (I_N + \Delta_i E_{ii} + \Delta_j E_{jj}) P_R}{P_L^\dagger P_R} = 1 + \frac{\Delta_i U_L(i) U_R(i) + \Delta_j U_L(j) U_R(j)}{U_L \cdot U_R} = 1 + \frac{\Delta_i}{N_b}\overline{G}_{ii} + \frac{\Delta_j}{N_b}\overline{G}_{jj}.
   ```
   Each pair update stays $O(1)$ using numerically accurate `expm1` and `clog1p` evaluation and difference-of-squares Gaussian log-ratios $-\frac{1}{2}[(\phi_i' - \phi_i)(\phi_i' + \phi_i) + (\phi_j' - \phi_j)(\phi_j' + \phi_j)]$. At each site slot $i$, a state-independent partner $j \neq i$ is drawn with equal probability from nearest-neighbor bonds or uniformly across all distinct sites, followed by a symmetric move kernel that mixes antisymmetric shifts $(\phi_i + \delta, \phi_j - \delta)$ (probability `0.50`), scale-free exact site swaps $(\phi_j, \phi_i)$ (probability `0.35`, with Gaussian ratio $1$), and symmetric shifts $(\phi_i + \delta, \phi_j + \delta)$ (probability `0.15`, ensuring irreducibility even at `pair_move_prob = 1.0`).

## Trial-State Perturbation Modes (`iniHam`)

- `-1`: trial vector localized on sublattice/orbital 1
- `0`: ground state of the unperturbed kinetic Hamiltonian `def_hamT`
- `1`: random on-site chemical potential perturbation of amplitude `iniTwist`
- `2`: random bond hopping perturbation of amplitude `iniTwist`
- `3`: kagome sublattice chemical potential bias $\pm \text{iniTwist}$ on orbitals 1 and 3
- `5`: directional Peierls phase $e^{i 2\pi\,\text{iniTwist}}$ on bond 1 (disallowed in sign-free `rank1` mode because it breaks $\Theta = K$)
