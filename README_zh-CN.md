# BPQMC

[English README](README.md) · [文档索引](docs/zh/index.md) · [Agent 协作指南](AGENTS.md)

**BPQMC** 是一个无符号问题的**玻色子投影量子蒙特卡洛**（Bosonic Projector
Quantum Monte Carlo）开源软件，使用 MPI Fortran 90 编写求解器，并配套
Python / QuSpin 精确对角化（ED）基准验证套件。通过 rank-1 与共轭 rank-2 玻色子试探波函数，BPQMC 在固定粒子数 $N_b$ 下以 $O(N_\tau N^2)$ 单步复杂度实现大规模阻挫晶格基态求解。

## 核心特性

- **统一晶格支持（`lattice_type`）：** `1d_chain`（一维链，`Norb=1, Nbond=1`）、`triangular`（三角晶格，`Norb=1, Nbond=3`）与 `kagome`（笼目晶格，`Norb=3, Nbond=2`，支持子格化学势偏置 `imbalance`）。
- **标准无符号哈密顿量：**
  ```math
  \hat H = t \sum_{\langle ij\rangle} \left(\hat a_i^\dagger \hat a_j + \hat b_i^\dagger \hat b_j + \mathrm{h.c.}\right) + U_1 \sum_i \left(\hat n_{a,i} - \hat n_{b,i}\right)^2 + U_2 \sum_i \left(\hat n_{a,i} + \hat n_{b,i}\right)^2
  ```
  其中阻挫跃迁 $t = +1$，相对密度排斥 $U_1 \ge 0$，总密度吸引 $U_2 \le 0$。
- **试探波函数（`trial_type`）：** `rank2_product`（双味共轭试探态 $|\Phi_T\rangle \propto (\hat a^\dagger P)^{N_b}(\hat b^\dagger P^*)^{N_b}|0\rangle$，权重 $|P^\dagger B P|^{2N_b} \ge 0$）与 `rank1`（单味试探态 $|\Phi_T\rangle \propto (\hat a^\dagger P)^{N_b}|0\rangle$，在 $\Theta^2 = +I$、$U_1=0$、$U_2\le 0$ 且偶数 $N_b$ 下无符号问题）。
- **采样算法（`updater`）：** `local`（所有生产算例使用的主力 rank-1 局域 Metropolis 更新）与 `hmc`（可选、实验性的蛙跳混合蒙特卡洛方法，包含傅里叶空间壳层质量预处理与混合局域扫描，适用于后续大 $N_b$ 探索）。
- **可移植数值核心与键控输入：** 自包含 `src/common/`，同时支持 GNU `mpifort`（`-llapack -lblas`）与 Intel oneAPI `mpiifx`（`-qmkl`）；采用带版本号的 `bpqmc.nml`（`schema = 'bpqmc_v1'`）与显式无符号校验，并提供 `scripts/convert_legacy_input.py` 迁移旧版输入。

## 快速开始

```bash
# 1. 环境检查（Intel 工具链需先 source setvars.sh）
python3 scripts/doctor.py --python-ed /path/to/quspin/python

# 2. 编译数值测试与统一求解器
make build

# 3. 运行单元测试、输入校验与文档检查
make check

# 4. 运行固定场校验与 QuSpin 精确对角化物理测试
make physics PYTHON_ED=/path/to/quspin/python

# 5. 运行端到端冒烟测试
python3 reproduce.py --mode smoke --python-ed /path/to/quspin/python
```

## 文档索引

- [入门指南](docs/zh/getting-started.md) — 编译、环境配置与算例运行
- [算法原理](docs/zh/algorithm.md) — 投影形式、TRS 无符号判据、对称 Trotter 分解与 rank-1/rank-2
- [可观测量](docs/zh/observables.md) — 物理量定义、归一化与输出文件说明
- [记号迁移](docs/zh/notation-migration.md) — 旧版 `RU1`/`RU2` 与新版标准 `U1`/`U2` 对照
- [HMC 指南](docs/zh/hmc-guide.md) — 蛙跳积分、空间壳层质量矩阵与混合局域扫描
- [模型开发](docs/zh/model-development.md) — 扩展新晶格、相互作用通道与 ED 验证
- [Agent 工作流](docs/zh/agent-workflows.md) — 多会话协作与标准化任务流程
- [测试指南](docs/zh/testing.md) — 单元测试、固定场校验与 ED 一致性测试

## 开源协议

本项目采用 MIT 协议开源，详见 [LICENSE](LICENSE)。
