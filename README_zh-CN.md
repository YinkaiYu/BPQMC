<div align="center">

# BPQMC

### 固定粒子数投影遇见全局对称性

**玻色子投影量子蒙特卡洛**

[English](README.md) · **简体中文**

[![Benchmarks](https://github.com/YinkaiYu/BPQMC/actions/workflows/reproduce-benchmarks.yml/badge.svg)](https://github.com/YinkaiYu/BPQMC/actions/workflows/reproduce-benchmarks.yml)
[![Docs](https://github.com/YinkaiYu/BPQMC/actions/workflows/docs.yml/badge.svg)](https://github.com/YinkaiYu/BPQMC/actions/workflows/docs.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-417A69.svg)](LICENSE)
[![Agent ready](https://img.shields.io/badge/Agent-ready-927043.svg)](AGENTS.md)

[在线文档](https://www.yykspace.com/BPQMC/zh/) · [开始使用](docs/zh/getting-started.md) · [算法原理](docs/zh/algorithm.md) · [基准复现](docs/zh/benchmarks-readme.md) · [Agent 指南](docs/zh/agents.md)

</div>

传统世界线与随机级数展开方法依赖局域矩阵元正性构造无符号采样，因而无法直接处理阻挫跃迁玻色体系。
**BPQMC 在固定粒子数 $`N_b`$ 的正则系综基态投影框架下，利用 Hubbard–Stratonovich 解耦后的全局时间反演对称性（$`\Theta^2 = +I`$）严格保证权重非负。**
由于 rank-1 玻色凝聚试探矢量在高斯虚时传播下保持封闭，玻色 Fock 积和式交叠精确塌缩为标量多项式
$`[P^\dagger B(\tau, 0) P]^{N_b}`$。结合自动启用的 IEEE-754 机器精度稀疏 CSR 泰勒动能传播器
（当 $`N \ge 64`$ 且 $`\eta = \frac{1}{2}\Delta\tau \|T\|_1 \le 1.0`$ 时生效），单次扫描复杂度降至
$`O(N_\tau N)`$（小晶格或较大时间步长自动回退至稠密 $`O(N_\tau N^2)`$ 本征分解），既无需受限于化学势求迹收敛上界，
也完全消除了 $`N \times N`$ 矩阵求逆。

本仓库提供统一的多晶格 MPI Fortran 90 生产级求解器（支持一维链、三角晶格与笼目晶格）、QuSpin 精确对角化（ED）对照工具、带版本校验的 `bpqmc.nml` 输入体系，以及全自动的小体系基准复现工作流。
**开展新的计算，扩展晶格或观测量，基于源码持续构建。** 仓库采用 [MIT 协议](LICENSE) 开源。

## 可以模拟什么？

统一求解器在固定粒子数 $`N_b`$ 下计算如下标准玻色–Hubbard 哈密顿量的基态性质：

```math
\hat H = t \sum_{\langle ij\rangle}
\left(\hat a_i^\dagger \hat a_j + \hat b_i^\dagger \hat b_j + \mathrm{h.c.}\right)
+ U_1 \sum_i \left(\hat n_{a,i} - \hat n_{b,i}\right)^2
+ U_2 \sum_i \left(\hat n_{a,i} + \hat n_{b,i}\right)^2.
```

其中正跃迁 $`t > 0`$（`t_hop = 1.0`）在非二分晶格上引入**几何阻挫**，$`U_1 \ge 0`$ 为排斥性相对密度通道，$`U_2 \le 0`$ 为吸引性总密度通道。在对称二阶 Trotter 分解 $`e^{-\Delta\tau \hat T/2} e^{-\Delta\tau \hat U} e^{-\Delta\tau \hat T/2}`$ 与连续高斯 Hubbard–Stratonovich 场下，BPQMC 支持：

- **统一晶格（`lattice_type`）：**
  - `1d_chain`（一维链，`Norb = 1, Nbond = 1`），原胞基矢 $`\mathbf a_1 = (1, 0)`$；
  - `triangular`（三角晶格，`Norb = 1, Nbond = 3`），原胞基矢 $`\mathbf a_1 = (1, 0)`$、$`\mathbf a_2 = (1/2, \sqrt{3}/2)`$；
  - `kagome`（笼目晶格，`Norb = 3, Nbond = 2`），支持可选子格化学势偏置 `imbalance`（在 1 号与 3 号子格施加 $`\pm \text{imbalance}`$）。
- **试探波函数（`trial_type`）：**
  - `rank2_product` *（默认）*：双味共轭试探态
    $`|\Phi_T^{(2)}(P)\rangle \propto (\hat a^\dagger P)^{N_b}(\hat b^\dagger P^*)^{N_b}|0\rangle`$，
    对任意 $`N_b \ge 1`$、$`U_1 \ge 0`$、$`U_2 \le 0`$ 保证权重 $`|P^\dagger B_a(2\theta, 0) P|^{2N_b} \ge 0`$；
  - `rank1`：单味凝聚试探态
    $`|\Phi_T^{(1)}(P)\rangle \propto (\hat a^\dagger P)^{N_b}|0\rangle`$，
    在 $`U_1 = 0`$、$`U_2 \le 0`$、实数时间反演对称性（$`\Theta = \mathcal{K}`$，$`\Theta^2 = +I`$）及偶数 $`N_b`$ 下无符号问题。
- **采样算法与加速器（`updater` 与 `&sampling`）：**
  - `local` *（主力生产更新器）*：基于 $`O(1)`$ 更新比 $`r_b = 1 + (\Delta_i / N_b)\bar G_{ii}`$ 与周期性 $`L_2`$ 数值稳定的 rank-1 矢量局域 Metropolis 采样，用于全部生产计算；
  - **仅限预热/热化阶段的自适应步长（`auto_shift`）：** 按 `U1` 与 `U2` 通道独立调节局域步长（默认 `.false.`，`target_accept = 0.50d0`，`shift_min = 1.0d-4`，`shift_max = 10.0d0`），严格在 `is_warm` / `Nthermal` 阶段自适应并在测量前冻结，保证细致平衡严格成立；
  - **关联双格点更新（`pair_move_prob`）：** 默认 `0.0d0`，开启后混入精确 $`O(1)`$ 双格点提议（近邻与随机格点对上的反对称平移、无标度精确交换与对称平移），无行列式交叉项，用于突破强耦合多格点亚稳态囚禁；
  - **自动 $`O(N_\tau N)`$ 稀疏 CSR 动能传播器：** 当 $`N \ge 64`$ 且 $`\eta = \frac{1}{2}\Delta\tau \|T\|_1 \le 1.0`$ 时自动在 L1/L2 缓存内以动态阶 Horner 泰勒级数计算 $`e^{\mp \Delta\tau T / 2}`$，相对 $`L_2`$ 误差 $`< 5 \times 10^{-15}`$（单线程笼目晶格 $`L = 48`$, $`N = 6912`$ 实测较稠密 `DGEMM` 加速 **55.5×**，单矩阵内存缩小 **1,072×**）；
  - `hmc` *（可选实验性更新器）*：带傅里叶空间壳层质量预处理与混合局域扫描的蛙跳混合蒙特卡洛，适用于未来大 $`N_b`$ 探索。

## 论文四大代表性物理算例

执行 `make build` 后，可通过 `python3 scripts/run_example.py <name>` 在单核数秒内复现全部四个代表性物理态（全部 9 个算例见 [examples/README.md](examples/README.md)）：

| 算例 | 晶格与填充 | $(U_1, U_2)$ | 采样控制 | 标志性观测量 |
| --- | --- | --- | --- | --- |
| [`triangular_sf`](examples/triangular_sf/README.md) | 三角晶格 $`6\times 6`$, $`N_b = 36`$ ($`n = 2`$) | $`(0.05, 0.0)`$ | `auto_shift = .true.` | 阻挫 $`\pm\mathbf K`$ 超流（$`R_{\mathrm{SF}}(\mathbf K) \approx 1`$） |
| [`triangular_droplet`](examples/triangular_droplet/README.md) | 三角晶格 $`12\times 12`$, $`N_b = 288`$ ($`n = 4`$) | $`(10.0, 0.0)`$ | `auto_shift = .true.`, `pair_move_prob = 0.1` | 自束缚液滴（$`\overline{\mathrm{IPR}} \gg L^{-2}`$） |
| [`kagome_psf`](examples/kagome_psf/README.md) | 笼目晶格 $`6\times 6\times 3`$, $`N_b = 108`$ ($`n = 2`$) | $`(0.002, 0.0)`$ | `auto_shift = .true.` | 平带对超流（$`R_{\mathrm{PSF}}(\mathbf\Gamma) \approx 0.92`$） |
| [`kagome_hex_collapse`](examples/kagome_hex_collapse/README.md) | 笼目晶格 $`6\times 6\times 3`$, $`N_b = 216`$ ($`n = 2`$) | $`(10.0, 0.0)`$ | `auto_shift = .true.`, `pair_move_prob = 0.2` | 平带六边形塌缩（$`\overline{\mathrm{IPR}} \approx C_{\mathrm{NN}} \approx 1/6`$） |

有关 HS 因子、rank-1 格林函数重构及等时观测量定义，请参阅 [算法原理](docs/zh/algorithm.md) 与 [可观测量](docs/zh/observables.md)。

**想研究其他模型？** 请按照 [模型开发指南](docs/zh/model-development.md) 与 `bpqmc-new-model` 技能扩展晶格、跃迁或相互作用通道，并配套 QuSpin ED 物理验证。

## 和你的 Agent 一起使用

### 一句话 Agent 复现指令

将下面这段指令直接发给你的 coding agent，即可完成克隆、编译、全套测试与四个论文代表性算例运行：

```text
克隆 https://github.com/YinkaiYu/BPQMC，阅读 AGENTS.md，使用我的 QuSpin Python 环境运行
scripts/doctor.py --python-ed /path/to/quspin/python，执行 make build 编译求解器，依次通过
make check、make physics PYTHON_ED=/path/to/quspin/python 与 make docs-check，随后运行
python3 scripts/run_example.py 跑完 triangular_sf、triangular_droplet、kagome_psf 与
kagome_hex_collapse 四个算例，并汇总检查结果与标志性观测量（R_SF(K)、IPR、R_PSF(Gamma)、C_NN）。
```

### 更多任务指令

[Agent 指南](docs/zh/agents.md) 与 [科研工作流](docs/zh/agent-workflows.md) 提供了完整代码地图、物理约定和校验命令：

```text
获取 https://github.com/YinkaiYu/BPQMC，阅读 AGENTS.md，使用我的 QuSpin Python 环境运行
scripts/doctor.py，执行 make build 编译求解器，并依次运行 make check、make physics 与
reproduce.py --mode smoke。向我汇报工具链详情与每项检查结果。
```

```text
运行 python3 reproduce.py --mode full --python-ed /path/to/quspin/python 完整复现 BPQMC 与
QuSpin ED 基准验证套件。将大型输出保存在 Git 跟踪外的专用 runs/ 或 benchmarks/output/
目录中，并总结最终对比表格与汇总图像。
```

```text
使用 bpqmc.nml（schema = 'bpqmc_v1'）与 updater = 'local'，为三角晶格 L = 12、Nbos = 24、
U1 = 4.0、U2 = 0.0 准备一组独立的参数扫描任务。在启动生产扫描前，先用 QuSpin ED 校验一个
小规模参数点并估算计算耗时与内存需求。
```

```text
使用 scripts/convert_legacy_input.py 将旧版 paramC_sets.txt 输入迁移为 bpqmc.nml，
核对 RU1/RU2 到 U2/U1 的符号与通道映射，并在独立运行目录中执行短时检查。
```

```text
将 BPQMC 扩展到具有阻挫跃迁 t = +1.0、rank2_product 试探态及 U1 >= 0, U2 <= 0 的
蜂窝晶格（honeycomb）。阅读 bpqmc-new-model 技能，验证 TRS 无符号条件，实现晶格与对应
QuSpin ED 参考程序，并在正式扫描前通过 make physics 测试。
```

```text
在 ObserEqual_mod 与 FourierTrans_mod 中新增一个等时物理观测量：基于现有 Grupc 与 Grdoc
约定推导其 rank-1 格林函数估计量，补充 QuSpin ED 对照，并在小尺寸晶格上完成一致性检验。
```

## 复现基准结果

完成 [入门指南](docs/zh/getting-started.md) 中的环境配置后，可运行覆盖 6 组 QuSpin 精确对角化基准（包含一维链、三角晶格、带 `imbalance` 的笼目晶格、`rank1`、`rank2_product`、主力 `local` 更新器以及实验性 `hmc`）的复现指令：

```bash
python3 reproduce.py --plan                                     # 查看基准范围与参数清单
python3 reproduce.py --mode smoke --python-ed /path/to/quspin   # 快速端到端安装检验
python3 reproduce.py --mode check                               # 校验归档的 ED 对比表
python3 reproduce.py --mode plot                                # 重新绘制基准对比汇总图
python3 reproduce.py --mode full --python-ed /path/to/quspin    # 从头重跑全部 6 组 BPQMC + ED 基准
```

默认以 1 个 MPI 进程与 1 个 BLAS/MKL 线程（`OMP_NUM_THREADS=1`、`MKL_NUM_THREADS=1`、`OPENBLAS_NUM_THREADS=1`）顺序执行。在现代 Linux 或 WSL2 桌面 CPU 上，`--mode smoke` 通常在 1 分钟内完成，`--mode full` 在数分钟内完成全部 6 组小体系校验，内存占用低于 2 GiB，磁盘占用低于 100 MiB。

## 进一步探索

- [入门指南](docs/zh/getting-started.md) — 编译、工具链、示例运行与 `bpqmc.nml` 格式说明
- [算法原理](docs/zh/algorithm.md) — 投影形式、TRS 判据、对称 Trotter 分解与 rank-1/rank-2
- [可观测量](docs/zh/observables.md) — 物理算符定义、$`\overline{\mathrm{IPR}}`$、归一化与 `is_tau` 状态
- [记号迁移](docs/zh/notation-migration.md) — 旧版 `RU1`/`RU2` 与新版标准 `U1`/`U2` 明确映射
- [HMC 采样指南](docs/zh/hmc-guide.md) — 实验性蛙跳 HMC 与空间壳层质量预处理
- [模型开发](docs/zh/model-development.md) — 扩展新晶格、试探波函数与 HS 通道
- [Agent 工作流](docs/zh/agent-workflows.md) — 多会话安全规范与科研任务模板
- [测试指南](docs/zh/testing.md) — 单元测试、固定场校验、QuSpin ED 与 HMC 一致性检验
- [开发与验证](docs/zh/development.md) — 开发者定位与双语静态文档站构建
- [基准验证细节](docs/zh/benchmarks-readme.md) — 基准清单、ED 参考程序与统计分析工具
- [参与贡献](docs/zh/contributing.md) — 代码规范与提交前检查清单

## 论文

Yin-Kai Yu, Zhong-Chao Wei, and Zi-Xiang Li,
*Sign-Problem-Free Bosonic Projector Quantum Monte Carlo* (2026),
论文手稿与补充材料见 [YinkaiYu/BPQMC-paper](https://github.com/YinkaiYu/BPQMC-paper)。

相关巨正则系综方法：Yin-Kai Yu, Zhong-Chao Wei, and Zi-Xiang Li,
[Sign-problem-free Bosonic Auxiliary Field Quantum Monte Carlo](https://arxiv.org/abs/2610.31541),
arXiv:2610.31541 (2026)。

如果在研究中使用 BPQMC，请引用：

```bibtex
@software{yu2026bpqmc,
  title   = {BPQMC: Sign-Problem-Free Bosonic Projector Quantum Monte Carlo},
  author  = {Yin-Kai Yu and Zhong-Chao Wei and Zi-Xiang Li},
  year    = {2026},
  url     = {https://github.com/YinkaiYu/BPQMC}
}
```
