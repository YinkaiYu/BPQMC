# 可观测量与输出文件

所有等时观测量在虚时间中点 $\tau = \beta/2$ 处的左右扫描中采样，并在每个 bin 内对 `Nsweep` 次扫描和全部 MPI 进程求平均后追加写入工作目录。

## Rank-1 格林函数重构

由 $U_R = B(\tau, 0)P$、$U_L = P^\dagger B(2\theta, \tau)$ 与标量交叠 $\langle U_L | U_R \rangle = \sum_i U_L(i) U_R(i)$：

```math
\bar G_{ji} = \frac{N_b}{\langle U_L | U_R \rangle} U_R(j) U_L(i), \qquad G_{c,ij}^{(a)} = \langle \hat a_i^\dagger \hat a_j \rangle = \bar G_{ji}.
```

在 `rank2_product` 下 $G_{c,ij}^{(b)} = (G_{c,ij}^{(a)})^*$；在 `rank1` 下仅存在 $a$ 味，$b$ 味相关累加器为零。

## 标量观测量（除特别说明外均按原胞数 `Lq = Nlx * Nly` 归一化）

| 输出文件 | 物理定义 | 说明 |
| --- | --- | --- |
| `energy` | 总能量 $\langle \hat H \rangle / L_q$ | 精确等于 `kinetic`、`imbalance_energy` 与 `U1`/`U2` 相互作用能之和 |
| `kinetic` | 动能 $\langle \hat T \rangle / L_q$ | 不含 `imbalance` 项 |
| `imbalance_energy` | 子格偏置能 $/ L_q$ | 仅 Kagome `imbalance /= 0` 时非零 |
| `density`, `density_up`, `density_do` | 总粒子数及各味粒子数 $/ L_q$ | `rank2_product` 为 `2*Nbos/Lq`，`rank1` 为 `Nbos/Lq` |
| `doubleOcc` | $\frac{1}{L_q}\sum_i \langle \hat n_{a,i} \hat n_{b,i} \rangle$ | `rank1` 下为 0 |
| `squareOcc` | $\frac{1}{L_q}\sum_i \langle \hat n_{a,i}^2 + \hat n_{b,i}^2 \rangle$ | 使用精确玻色因子 $(N_b-1)/N_b$ |
| `nearestOcc` | 最近邻键密度关联和 $/ L_q$ | 局域密度关联诊断量 |
| `IPR` | $\overline{\mathrm{IPR}} = \frac{1}{N_b^2}\sum_i \operatorname{Re}\overline{\langle \hat n_{a,i}\rangle_\phi^2}$ | 逆参与率（按辅助场构型平均平方局域密度 $\operatorname{Re}(\bar G_{ii}^2)/N_b^2$，不含在位散粒噪声项） |
| `num_up`, `num_do`, `numsquare_up`, `numsquare_do` | 总粒子数与总粒子数平方 | 守恒检验：`num_up = Nbos` |
| `sign_phase` | `(overlap / |overlap|)^Nbos` 的实部与虚部均值 | 所有无符号运行中恒为 `(1, 0)` |
| `C3breaking`, `C3breaking_up` | Kagome $C_3$ 对称破缺指标之和 | 仅 `Norb >= 3` 时输出 |

## 关联函数与结构因子

- **超流关联（`SF_*`）：** $\frac{1}{N_{\text{orb}} L_q}\sum_{i,j,\alpha} \langle \hat a_{i,\alpha}^\dagger \hat a_{j,\alpha} + \hat b_{i,\alpha}^\dagger \hat b_{j,\alpha}\rangle$，输出实空间关联 `SF_corr*`、全布里渊区结构因子 `SF_structure*` 及高对称点（`SF_Gamma`，当二维晶格满足 $3 \mid N_{lx}, N_{ly}$ 时输出 `SF_K`，当 $2 \mid N_{lx}$ 时输出 `SF_M`）。
- **配对超流（`PF_*`）：** $\frac{1}{N_{\text{orb}} L_q}\sum_{i,j,\alpha} \langle \hat a_{i,\alpha}^\dagger \hat b_{i,\alpha}^\dagger \hat a_{j,\alpha} \hat b_{j,\alpha}\rangle$（`rank1` 下为零）。
- **虚时间开关 `is_tau` 状态：** `obser_tau.f90` 与 `dynamics.f90` 保留了清晰的虚时间扩展接口；当前版本仅激活等时观测量，开启 `is_tau = .true.` 时会输出明确提示。
