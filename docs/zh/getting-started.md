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

全部九个可运行算例（覆盖不同晶格、典型物态、试探波函数与更新器）见
[算例索引](../../examples/README.md)。

```bash
make build
python3 scripts/run_example.py 1d_chain
python3 scripts/run_example.py triangular_u1
python3 scripts/run_example.py triangular_sf
python3 scripts/run_example.py triangular_droplet
python3 scripts/run_example.py triangular_hmc
python3 scripts/run_example.py kagome_u1_u2
python3 scripts/run_example.py kagome_psf
python3 scripts/run_example.py kagome_hex_collapse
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
&sampling
    Nwrap = 5
    Nbin = 40
    Nsweep = 25
    shiftLoc = 1.5d0
    auto_shift = .false.             ! 可选：仅在预热/Nthermal 阶段自适应步长（local 更新器）
    target_accept = 0.50d0           ! auto_shift = .true. 时的目标接受率，范围 (0, 1)
    shift_min = 1.0d-4               ! 自适应步长下界（> 0）
    shift_max = 10.0d0               ! 自适应步长上界（>= shift_min）
    pair_move_prob = 0.0d0           ! 关联双格点辅助场更新概率，范围 [0, 1]
/
```

保持默认设置 `auto_shift = .false.` 与 `pair_move_prob = 0.0d0` 时，所有既有输入
将逐比特复现完全相同的马尔可夫链。开启 `auto_shift = .true.` 后，程序仅在预热
（`is_warm`）和前 `Nthermal` 个热化分箱内按 `U1`、`U2` 通道独立自适应调节局域
步长，并在进入正式测量分箱前严格冻结。设置 `pair_move_prob > 0` 可混入精确的
$O(1)$ 关联双格点更新（近邻或随机格点对上的反对称平移、精确格点交换与对称平移），
以缓解强耦合下多格点亚稳态囚禁。

程序会主动拒绝直接读取旧版位置格式 `paramC_sets.txt`，请先用
`scripts/convert_legacy_input.py` 显式转换。详见[记号迁移](notation-migration.md)。
