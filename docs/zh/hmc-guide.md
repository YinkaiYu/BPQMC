# 混合蒙特卡洛（HMC）采样指南（可选 / 实验性功能）

> **定位说明：** `local`（`updater = 'local'`）是全部生产算例使用的**主力采样器**；`hmc`（`updater = 'hmc'`）为可选的实验性全局更新接口，主要用于后续大 $N_b$ 机制探索，常规生产计算无需依赖 HMC 调参。

当粒子数 $N_b$ 或排斥强度 $U_1$ 极高时，单格点局域更新的自关联时间可能显著增长。如需探索 HMC 轨迹更新，可在 `&model` 中设置 `updater = 'hmc'` 并在 `&hmc` 中配置轨迹参数。

## 分子动力学参数

- `Nfrog`、`NfrogJitter`：蛙跳步数从 $[\max(1, N_{\text{frog}} - J),\, N_{\text{frog}} + J]$ 中均匀随机抽取。
- `hmc_dt`：蛙跳时间步长。建议结合 `info.txt` 中的 `HMC DeltaH mean` 与 `Accept_HMC` 调参。
- `hmc_mass`：各向同性基准动能质量。
- `hmc_hybrid_local_sweeps`：每次 HMC 提案后穿插执行的局域 Metropolis 扫描次数，用于混合高频局域模式。
- `hmc_block_tau`、`hmc_block_sites`：可选的虚时间/格点分块更新范围（`0` 表示全时空更新）。

## 傅里叶空间壳层质量预处理（三角晶格）

针对三角晶格液滴相中的长波集体模式，可为 $k=0$ 均匀模及低波矢壳层设置独立质量：

- `hmc_mass_spatial_uniform`（$k = 0$ 模式）
- `hmc_mass_spatial_lowk`、`hmc_mass_spatial_lowk_shells`
- `hmc_mass_spatial_midk`、`hmc_mass_spatial_midk_shells`
- `hmc_mass_spatial_shell1`、`hmc_mass_spatial_shell2`
- `hmc_mass_spatial_shell_map_count`、`hmc_mass_spatial_shell_map(1:16)`

以上参数也可通过 `BPQMC_HMC_*` 环境变量覆盖；设置 `BPQMC_HMC_MONITOR=1` 或 `BPQMC_HMC_TRACE=1` 可输出监控轨迹文件。
