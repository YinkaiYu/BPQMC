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

高斯传播子将 rank-1 凝聚态映射为 rank-1 态，因此只需演化长度为 $N_{\text{dim}}$ 的右矢 $U_R(\tau) \propto B(\tau, 0)P$ 与左矢 $U_L(\tau) \propto P^\dagger B(2\theta, \tau)$，每隔 `Nwrap` 步调用 `DZNRM2`/`ZDSCAL` 归一化并累积 `log_norm_ur` 与 `log_norm_ul`，使单次扫描复杂度降至 $O(N_\tau N_{\text{dim}}^2)$。

## 试探态微扰模式（`iniHam`）

- `-1`：局域于子格/轨道 1
- `0`：未微扰动能哈密顿量 `def_hamT` 的基态
- `1`：振幅为 `iniTwist` 的随机在位化学势微扰
- `2`：振幅为 `iniTwist` 的随机键跃迁微扰
- `3`：Kagome 子格化学势偏置（轨道 1/3 分别为 $\mp\text{iniTwist}$）
- `5`：键 1 上的方向 Peierls 相位 $e^{i 2\pi\,\text{iniTwist}}$（会破坏 $\Theta = K$，因此在无符号 `rank1` 下默认禁止）
