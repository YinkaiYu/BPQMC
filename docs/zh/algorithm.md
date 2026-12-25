# 算法原理与无符号判据

## 标准哈密顿量与 Hubbard-Stratonovich 退耦

标准双味玻色-哈伯德哈密顿量为：

```math
\hat H = t \sum_{\langle ij\rangle} \left(\hat a_i^\dagger \hat a_j + \hat b_i^\dagger \hat b_j + \mathrm{h.c.}\right) + U_1 \sum_i \left(\hat n_{a,i} - \hat n_{b,i}\right)^2 + U_2 \sum_i \left(\hat n_{a,i} + \hat n_{b,i}\right)^2.
```

采用二阶对称 Trotter 分解 $e^{-\Delta\tau \hat H} \approx e^{-\Delta\tau \hat T/2} e^{-\Delta\tau \hat U} e^{-\Delta\tau \hat T/2}$ 与连续高斯辅助场 $\phi_{1,i,\tau}, \phi_{2,i,\tau}$：

- 对 $U_1 \ge 0$（`nf = 1`）：
  $e^{-\Delta\tau U_1 (\hat n_{a,i} - \hat n_{b,i})^2} = \int \frac{d\phi_1}{\sqrt{2\pi}} e^{-\phi_1^2/2} e^{\alpha_1 \phi_1 (\hat n_{a,i} - \hat n_{b,i})}$，其中 $\alpha_1 = i\sqrt{2\Delta\tau U_1}$。
- 对 $U_2 \le 0$（`nf = 2`）：
  $e^{-\Delta\tau U_2 (\hat n_{a,i} + \hat n_{b,i})^2} = \int \frac{d\phi_2}{\sqrt{2\pi}} e^{-\phi_2^2/2} e^{\alpha_2 \phi_2 (\hat n_{a,i} + \hat n_{b,i})}$，其中 $\alpha_2 = \sqrt{-2\Delta\tau U_2}$。

## 试探波函数与无符号条件

1. **`rank2_product`（默认）：**
   取双味共轭试探态 $|\Phi_T\rangle = \frac{1}{N_b!}(\hat a^\dagger P)^{N_b} (\hat b^\dagger P^*)^{N_b}|0\rangle$（$P^\dagger P = 1$）。由于 $\alpha_1$ 为纯虚数（对 $\hat a, \hat b$ 符号相反）且 $\alpha_2$ 为实数（对 $\hat a, \hat b$ 符号相同），单粒子传播矩阵满足 $B_b(2\theta, 0) = B_a^*(2\theta, 0)$，投影权重恒为非负实数：
   ```math
   W[\phi] \propto e^{-\frac{1}{2}\sum \phi^2} \left|P^\dagger B_a(2\theta, 0) P\right|^{2N_b} \ge 0.
   ```
2. **`rank1`（单味）：**
   取单味试探态 $|\Phi_T\rangle = \frac{1}{\sqrt{N_b!}}(\hat a^\dagger P)^{N_b}|0\rangle$（$U_1 = 0$，$U_2 \le 0$）。在实时间反演对称性 $\Theta = K$（$\Theta^2 = +I$）下，$P$ 与 $B_a$ 均为实数矩阵，从而 $P^\dagger B_a(2\theta, 0) P \in \mathbb{R}$。当粒子数 $N_b$ 为偶数时，权重恒非负：
   ```math
   W[\phi] \propto e^{-\frac{1}{2}\sum \phi^2} \left[P^\dagger B_a(2\theta, 0) P\right]^{N_b} \ge 0.
   ```

## Rank-1 矢量传播与数值稳定

高斯传播子将 rank-1 凝聚态映射为 rank-1 态，因此只需演化长度为 $N_{\text{dim}}$ 的右矢 $U_R(\tau) \propto B(\tau, 0)P$ 与左矢 $U_L(\tau) \propto P^\dagger B(2\theta, \tau)$，每隔 `Nwrap` 步调用 `DZNRM2`/`ZDSCAL` 归一化并累积 `log_norm_ur` 与 `log_norm_ul`。计算 $\Delta_{\text{term}} = \Delta_i U_R(i) U_L(i) / (U_L \cdot U_R)$ 后，单格点 Metropolis 更新保持 $O(1)$ 代价。

### 自动 $O(N_\tau N)$ 稀疏 CSR 动能传播器

`non_interact.f90` 直接从组装后的跃迁矩阵 `HamT` 提取压缩稀疏行（CSR）结构（自动适用于 `1d_chain`、`triangular`、`kagome`、子格 `imbalance` 以及未来任意稀疏晶格，无需硬编码邻接表）。当 $N_{\text{dim}} \ge 64$、矩阵满足稀疏条件（`4 * nnz < Ndim**2`）且缩放 1-范数满足
```math
\eta = \frac{1}{2}|\Delta\tau| \max_i \sum_j |T_{ij}| \le 1.0
```
时，程序自动选取满足 $\frac{\eta^{K+1}}{(K+1)! [1 - \eta/(K+2)]} < 10^{-16}$ 的最小泰勒阶数 $K \in [12, 28]$（例如笼目晶格 $\Delta\tau = 0.10$ 时 $\eta = 0.20$，取 $K = 12$，截断误差 $< 1.5\times 10^{-19}$），并利用双缓冲数组在 L1/L2 缓存内以 Horner 递推计算 $e^{\mp \Delta\tau T / 2} v$，完全免除稠密 $N_{\text{dim}} \times N_{\text{dim}}$ 矩阵分配。对实对称 $T$，实部与虚部共享同一次 CSR 遍历；对复厄米 $T$ 亦提供精确的转置累加分支。小晶格（$N_{\text{dim}} < 64$）或较大时间步长（$\eta > 1.0$）则透明回退至稠密本征分解路径（`DGEMM`/`mmult`）。

单线程实测基准（`OMP_NUM_THREADS=1`、`MKL_NUM_THREADS=1`，笼目晶格 $\Delta\tau = 0.10$，$K = 12$，相对 $L_2$ 误差 $< 5\times 10^{-15}$）：

| 晶格尺寸 | $N_{\text{dim}}$ | `nnz` | 稠密矩阵 | CSR 内存 | 稠密 `DGEMM` | CSR 泰勒 | 加速比 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| $L = 12$ | 432 | 1,728 | 1.4 MB | 0.02 MB | 27.4 µs | 14.7 µs | **1.9×** |
| $L = 24$ | 1,728 | 6,912 | 22.8 MB | 0.09 MB | 685.8 µs | 58.6 µs | **11.7×** |
| $L = 36$ | 3,888 | 15,552 | 115.3 MB | 0.19 MB | 3,984.8 µs | 116.6 µs | **34.2×** |
| $L = 48$ | 6,912 | 27,648 | 364.5 MB | 0.34 MB | 13,753.1 µs | 247.7 µs | **55.5×** |

## 可选自适应步长控制与关联双格点更新

针对高粒子数（$N_b \gg 1$）与强耦合相图扫描，`&sampling` 提供两个默认关闭、完全向后兼容的局域采样增强选项：

1. **仅限预热/热化阶段的自适应步长控制器（`auto_shift = .true.`）：**
   为 `U1` 与 `U2` 两个交互通道分别维护独立步长 `shiftLoc_ch(1)`、`shiftLoc_ch(2)`，约束在 `[shift_min, shift_max]`（默认 `1.0d-4` 与 `10.0d0`）内，并在对数空间向 `target_accept`（默认 `0.50d0`）做阻尼比例更新（当接受率接近 `0` 或 `1` 时启用快速脱困步长）。步长调整严格限定在 `is_warm` 预热扫描及前 `Nthermal` 个热化分箱内，进入正式测量分箱前即完全冻结并写入 `info.txt`，从而保证测量阶段细致平衡与平稳分布严格成立。该选项仅作用于 `updater = 'local'`，HMC 混合局域扫描保持冻结。

2. **关联双格点辅助场更新（`pair_move_prob > 0`）：**
   由于辅助场传播矩阵 $V_\tau(\phi)$ 为对角矩阵，在时间片 $\tau$ 同时更新两个不同格点 $i \neq j$ 时，rank-1 玻色交叠比不存在任何行列式交叉项：
   ```math
   r_b^{(ij)} = \frac{P_L^\dagger (I_N + \Delta_i E_{ii} + \Delta_j E_{jj}) P_R}{P_L^\dagger P_R} = 1 + \frac{\Delta_i U_L(i) U_R(i) + \Delta_j U_L(j) U_R(j)}{U_L \cdot U_R} = 1 + \frac{\Delta_i}{N_b}\overline{G}_{ii} + \frac{\Delta_j}{N_b}\overline{G}_{jj}.
   ```
   每次双格点更新仍为 $O(1)$ 代价，并采用高精度的 `expm1`、`clog1p` 与平方差形式的高斯对数比 $-\frac{1}{2}[(\phi_i' - \phi_i)(\phi_i' + \phi_i) + (\phi_j' - \phi_j)(\phi_j' + \phi_j)]$。在每个格点槽位 $i$ 上，程序以与场无关的方式等概率从近邻键或全晶格其余格点中选取配对格点 $j \neq i$，再采用满足严格细致平衡的对称提议核：反对称平移 $(\phi_i + \delta, \phi_j - \delta)$（概率 `0.50`）、无标度精确格点交换 $(\phi_j, \phi_i)$（概率 `0.35`，高斯权重比为 $1$）以及对称平移 $(\phi_i + \delta, \phi_j + \delta)$（概率 `0.15`，确保即便 `pair_move_prob = 1.0` 仍具备遍历性）。

## 试探态微扰模式（`iniHam`）

- `-1`：局域于子格/轨道 1
- `0`：未微扰动能哈密顿量 `def_hamT` 的基态
- `1`：振幅为 `iniTwist` 的随机在位化学势微扰
- `2`：振幅为 `iniTwist` 的随机键跃迁微扰
- `3`：Kagome 子格化学势偏置（轨道 1/3 分别为 $\mp\text{iniTwist}$）
- `5`：键 1 上的方向 Peierls 相位 $e^{i 2\pi\,\text{iniTwist}}$（会破坏 $\Theta = K$，因此在无符号 `rank1` 下默认禁止）
