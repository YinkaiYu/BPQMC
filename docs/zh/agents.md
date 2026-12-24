# 在 BPQMC 中工作

本仓库是无符号玻色子投影量子蒙特卡洛（`BPQMC`）的公开计算代码库。请结合本指南与 `docs/zh/` 中的技术文档来运行模拟、复现基准结果，以及扩展晶格、试探波函数或物理观测量。

## Agent 技能

针对特定任务的操作指南位于 `.agents/skills/`：

| 任务 | 技能 |
| --- | --- |
| 复现基准与 QuSpin ED 对照 | [bpqmc-reproduce](../../.agents/skills/bpqmc-reproduce/SKILL.md) |
| 实现新的晶格或哈密顿量 | [bpqmc-new-model](../../.agents/skills/bpqmc-new-model/SKILL.md) |
| 准备并运行新的研究扫描 | [bpqmc-new-calculation](../../.agents/skills/bpqmc-new-calculation/SKILL.md) |
| 添加并验证物理观测量 | [bpqmc-add-observable](../../.agents/skills/bpqmc-add-observable/SKILL.md) |

`CLAUDE.md` 与 `.github/copilot-instructions.md` 均指向仓库根目录的 [AGENTS.md](../../AGENTS.md)，本页提供对应的中文说明。

## 多会话与多 Agent 协作规范

- 每次求解器运行都会向工作目录中的固定文件名（`energy`、`kinetic`、`SF_Gamma` 等）追加写入结果。并发算例或并行会话**必须**在各自独立命名的运行目录（例如 `runs/<task>-<timestamp>/` 或临时目录）中执行。
- 切勿针对同一个 `src/bpqmc/build/` 目录并发执行 `make build` 或 `make clean`。请统一编译一次或指定独立的 `BUILD_DIR=...`。
- 将所有编译产物、原始马尔可夫链与临时输出保留在 Git 跟踪之外（`build/`、`runs/`、`benchmarks/output/` 已列入 `.gitignore`）。
- 保持仓库完全自包含，代码中严禁出现指向外部手稿仓库或本机路径的 `../` 硬编码。

## 平台与计算环境

Linux 是受支持的执行环境；Windows 用户通过 WSL 配合 `scripts/reproduce.ps1` 或 `wsl` 运行。

- **编译器与数值库：** `src/common/compiler.mk` 同时支持 GNU `mpifort`（`-llapack -lblas`）与 Intel oneAPI（在加载 `/opt/intel/oneapi/setvars.sh` 后使用 `mpiifx` / `mpiifort` 配合 `-qmkl`），无需外部归档依赖。
- **Python 环境：** 数据分析与绘图使用 `numpy` 和 `matplotlib`；精确对角化（`benchmarks/ed/ed_bpqmc.py`）使用 `quspin`、`numpy` 和 `scipy`。若 QuSpin 位于独立环境中，请通过 `--python-ed /path/to/quspin/python` 指定。
- 基准运行期间始终设置 `OMP_NUM_THREADS=1`、`MKL_NUM_THREADS=1`、`OPENBLAS_NUM_THREADS=1`（`reproduce.py` 与 `scripts/run_example.py` 会自动设置）。

## 仓库目录结构

| 路径 | 职责 |
| --- | --- |
| `src/common/` | 可移植 `MyMats`、`ranf`、`compiler.mk` 与 `test_numerics` |
| `src/bpqmc/src/` | 统一 MPI Fortran 求解器（`1d_chain`、`triangular`、`kagome`、`rank1`/`rank2_product`、`local`/`hmc`） |
| `scripts/convert_legacy_input.py` | 从旧版 `paramC_sets.txt`（`RU1`/`RU2`）显式转换为 `bpqmc.nml` |
| `scripts/doctor.py` | 工具链与 Python 依赖检查 |
| `scripts/check_docs.py` | 双语文档链接与脱敏检查 |
| `scripts/run_example.py` | 精选算例运行器 |
| `benchmarks/ed/ed_bpqmc.py` | QuSpin 基态与有限温 ED 参考程序 |
| `benchmarks/analysis.py` | 分块统计分析与 ED 对照 |
| `reproduce.py` | 基准复现与冒烟测试主入口 |
| `examples/` | 覆盖多种晶格、试探态与更新器的精选可运行示例 |
| `tests/` | `unit/`、`physics/` 与 `reproduction/` 测试套件 |
| `docs/` 与 `docs/zh/` | 中英双语技术文档 |

## 物理约定

修改物理核心或估计量之前，请先阅读[算法原理](algorithm.md)、[可观测量](observables.md)与[记号迁移](notation-migration.md)。

1. **标准哈密顿量：**
   ```math
   \hat H = t \sum_{\langle ij\rangle} \left(\hat a_i^\dagger \hat a_j + \hat b_i^\dagger \hat b_j + \mathrm{h.c.}\right) + U_1 \sum_i \left(\hat n_{a,i} - \hat n_{b,i}\right)^2 + U_2 \sum_i \left(\hat n_{a,i} + \hat n_{b,i}\right)^2
   ```
   - `t_hop = +1.0` 为阻挫跃迁（`RT = +1.0`）。
   - `U1 >= 0` 耦合至 $(\hat n_{a,i} - \hat n_{b,i})^2$，HS 因子为 $\alpha_1 = \mathrm{i}\sqrt{2\Delta\tau U_1}$（`nf = 1`）。
   - `U2 <= 0` 耦合至 $(\hat n_{a,i} + \hat n_{b,i})^2$，HS 因子为 $\alpha_2 = \sqrt{-2\Delta\tau U_2}$（`nf = 2`）。
   - 旧版 `code_BPQMC` 使用互换记号（`RU1 <= 0` 对应总密度，`RU2 >= 0` 对应相对密度）。求解器会直接拒绝未转换的 `paramC_sets.txt`，请使用 `scripts/convert_legacy_input.py` 显式迁移。
2. **试探波函数（`trial_type`）：**
   - `rank2_product`（默认）：双味共轭试探态 $|\Phi_T\rangle \propto (\hat a^\dagger P)^{N_b}(\hat b^\dagger P^*)^{N_b}|0\rangle$，在 $U_1 \ge 0, U_2 \le 0$ 下对任意 $N_b \ge 1$ 保持权重 $|P^\dagger B P|^{2N_b} \ge 0$。
   - `rank1`：单味试探态 $|\Phi_T\rangle \propto (\hat a^\dagger P)^{N_b}|0\rangle$，要求 $U_1 = 0$、$U_2 \le 0$；在实时间反演对称性（$\Theta^2 = +I$）与偶数 $N_b$ 下权重 $[P^\dagger B P]^{N_b} \ge 0$，否则除非显式设置 `allow_sign_problem = .true.` 将被拒绝。
3. **更新器、对称 Trotter 与虚时间状态：**
   - `updater = 'local'`（rank-1 矢量局域 Metropolis）是主力生产更新器；`updater = 'hmc'` 是用于未来大 $N_b$ 探索的可选实验性采样器。
   - `local` 与 `hmc` 均采用对称二阶 Trotter 分解 $e^{-\Delta\tau T/2} e^{-\Delta\tau U} e^{-\Delta\tau T/2}$。
   - `obser_tau.f90` 与 `dynamics.f90` 为预留接口桩模块；开启 `is_tau = .true.` 会打印明确提示并仅测量等时观测量。

## 标准验证命令

```bash
python3 scripts/doctor.py --python-ed /path/to/quspin/python
make build
make check
make physics PYTHON_ED=/path/to/quspin/python
make docs-check
python3 reproduce.py --mode smoke --python-ed /path/to/quspin/python
```

更新文档时请同步维护 `docs/` 与 `docs/zh/`，并运行 `make docs-check`。
