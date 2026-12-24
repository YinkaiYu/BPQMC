# 开发与验证指南

修改物理核心、试探波函数或观测量估计量之前，请先阅读 [AGENTS.md](agents.md)
和 [算法原理](algorithm.md)。以下命令均在 Linux 或 WSL 环境的仓库根目录执行。

## 代码改动定位

| 任务 | 起始文件 |
| --- | --- |
| 新增或修改晶格几何 | `src/bpqmc/src/lattice.f90`、`src/bpqmc/src/non_interact.f90`、`benchmarks/ed/ed_bpqmc.py` |
| 修改试探波函数（`rank1`、`rank2_product`） | `src/bpqmc/src/trial_state.f90`、`src/bpqmc/src/calc_basic.f90` |
| 修改 HS 解耦或主力局域更新 | `src/bpqmc/src/operator_Hubbard.f90`、`src/bpqmc/src/local_sweep.f90`、`src/bpqmc/src/localU.f90` |
| 调整实验性 HMC 采样器 | `src/bpqmc/src/hmc.f90`、[HMC 采样指南](hmc-guide.md) |
| 添加等时可观测量 | `src/bpqmc/src/obser_equal.f90`、`src/bpqmc/src/fourier_trans.f90`、`benchmarks/ed/ed_bpqmc.py`、`benchmarks/analysis.py` |
| 修改输入 schema 或旧版迁移器 | `src/bpqmc/src/read_write.f90`、`scripts/convert_legacy_input.py` |
| 修改线性代数或随机数内核 | `src/common/MyMats.f90`、`src/common/ranf.f90`、`src/common/test_numerics.f90` |

## 按改动范围执行验证

仅更新文档时，检查链接、中英文档同步与脱敏规范：

```bash
make docs-check
git diff --check
```

修改 Python 脚本、输入校验或基准编排时：

```bash
make check
```

修改 Fortran 核心、相互作用通道、观测量或晶格实现时，执行完整的精确对角化物理验证与端到端冒烟测试：

```bash
make build
make physics PYTHON_ED=/path/to/quspin/python
python3 reproduce.py --mode smoke --python-ed /path/to/quspin/python
```

基准验证期间始终固定 `OMP_NUM_THREADS=1`、`OPENBLAS_NUM_THREADS=1` 与
`MKL_NUM_THREADS=1`，并在独立工作目录中启动并发算例，避免固定输出文件名互相覆盖。

## 物理约定与双语文档站构建

- 所有新增算例、测试和文档均须严格遵守规范记号：$U_1 \ge 0$ 对应 $(\hat n_{a,i}-\hat n_{b,i})^2$，$U_2 \le 0$ 对应 $(\hat n_{a,i}+\hat n_{b,i})^2$，$t = +1.0$。
- 本地构建并校验中英双语 Material for MkDocs 静态文档站：

```bash
python3 -m pip install -r docs/requirements.txt
python3 scripts/build_docs.py
```

生成的英文站点位于 `.build/site/index.html`，中文站点位于 `.build/site/zh/index.html`。
