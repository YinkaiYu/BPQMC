# 入门指南

## 运行环境要求

- **Linux 或 WSL2**，安装 `make` 与 MPI Fortran 90 编译器：
  - **GNU 工具链：** `mpifort`（链接 `-llapack -lblas`）
  - **Intel oneAPI：** 先执行 `source /opt/intel/oneapi/setvars.sh`，使用
    `mpiifx`（或 `mpiifort -fc=ifx`）链接 `-qmkl`
- **Python >= 3.11**，安装 `numpy` 与 `matplotlib`。
- **QuSpin**（`quspin`、`numpy`、`scipy`），可直接安装或通过 `--python-ed`
  指定独立环境。

使用环境自检脚本确认依赖就绪：

```bash
python3 scripts/doctor.py --python-ed /path/to/quspin/python
```

## 编译与运行算例

```bash
make build
python3 scripts/run_example.py 1d_chain
python3 scripts/run_example.py triangular_u1
python3 scripts/run_example.py triangular_hmc
python3 scripts/run_example.py kagome_u1_u2
python3 scripts/run_example.py rank1_attractive
```

## 键控命名列表输入（`bpqmc.nml`）

`bpqmc.out` 读取 `bpqmc.nml`（或环境变量 `BPQMC_CONFIG` 指定的路径），要求
`&bpqmc_meta` 中包含 `schema = 'bpqmc_v1'`：

```fortran
&bpqmc_meta
    schema = 'bpqmc_v1'
/
&model
    lattice_type = 'triangular'      ! '1d_chain', 'triangular', 'kagome'
    trial_type = 'rank2_product'     ! 'rank2_product', 'rank1'
    updater = 'local'                ! 'local'（主力生产采样器）, 'hmc'（可选实验性）
    t_hop = 1.0d0
    U1 = 2.0d0                       ! >= 0，对应 (n_a - n_b)^2
    U2 = 0.0d0                       ! <= 0，对应 (n_a + n_b)^2
    Nbos = 6
    imbalance = 0.0d0                ! 仅用于 kagome 子格化学势偏置
    allow_sign_problem = .false.
/
```

程序会主动拒绝直接读取旧版位置格式 `paramC_sets.txt`，请先用
`scripts/convert_legacy_input.py` 显式转换。详见[记号迁移](notation-migration.md)。
