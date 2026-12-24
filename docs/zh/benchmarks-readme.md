# BPQMC 基准与精确对角化

`benchmarks/` 目录包含 QuSpin 精确对角化（ED）参考求解器（`benchmarks/ed/ed_bpqmc.py`）、精选小体系基准清单（`benchmarks/data/index.json`）、分块统计与对照工具（`benchmarks/analysis.py`）、绘图脚本（`benchmarks/plot_benchmarks.py`），以及快速端到端冒烟测试模块（`benchmarks/smoke.py`）。

## 基准清单概览

`benchmarks/data/index.json` 定义了 6 组与 QuSpin ED 严格对照的小体系基准算例，覆盖一维链、三角晶格、带子格偏置 `imbalance` 的笼目晶格、`rank1` 与 `rank2_product` 试探态，以及主力 `local` 更新器与实验性 `hmc` 更新器：

| 算例 ID | 晶格 | 尺寸 | 试探态 | 更新器 | $N_b$ | $(U_1, U_2)$ |
| --- | --- | --- | --- | --- | --- | --- |
| `1d_chain_u1` | `1d_chain` | `4x1` | `rank2_product` | `local` | 4 | $(1.0, 0.0)$ |
| `triangular_u1_local` | `triangular` | `3x2` | `rank2_product` | `local` | 3 | $(1.5, 0.0)$ |
| `triangular_u1_hmc` | `triangular` | `3x2` | `rank2_product` | `hmc` | 3 | $(1.5, 0.0)$ |
| `triangular_u1_u2` | `triangular` | `2x2` | `rank2_product` | `local` | 3 | $(1.5, -0.2)$ |
| `kagome_u1_u2_imbalance` | `kagome` | `2x1` | `rank2_product` | `local` | 2 | $(1.5, -0.1)$ |
| `triangular_rank1_u2` | `triangular` | `2x2` | `rank1` | `local` | 4 | $(0.0, -0.25)$ |

## 复现命令

```bash
python3 reproduce.py --plan
python3 reproduce.py --mode check
python3 reproduce.py --mode plot
python3 reproduce.py --mode smoke --python-ed /path/to/quspin/python
python3 reproduce.py --mode full --python-ed /path/to/quspin/python
```

## 直接运行 QuSpin ED

```bash
python3 benchmarks/ed/ed_bpqmc.py --lattice triangular --nlx 3 --nly 2 --u1 1.5 --u2 0.0 --nbos 3
```
