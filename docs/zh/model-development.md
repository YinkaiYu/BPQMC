# 模型开发指南

扩展新晶格、跃迁矩阵或相互作用通道的推荐流程：

1. **推导无符号 HS 分解：**
   将相互作用写作 $\sum_\gamma g_\gamma \hat O_\gamma^2$，依据 TRS 判据验证无符号条件（偶数 $N_b$ 下实对称 `rank1` 或共轭对 `rank2_product`），若需支持 HMC 需同时推导对应力项。
2. **更新晶格与输入模块：**
   - `src/bpqmc/src/calc_basic.f90`：在 `normalize_lattice_name`、`set_lattice_layout` 与 `Params_set` 中注册新几何。
   - `src/bpqmc/src/lattice.f90`：在 `set_lattice_vectors` 与 `Lattice_make` 中定义基矢、倒格矢与有向近邻键表。
   - `src/bpqmc/src/non_interact.f90`：按需更新 `def_hamT`。
3. **同步更新精确对角化：**
   在 `benchmarks/ed/ed_bpqmc.py` 中实现完全一致的晶格几何与哈密顿量。
4. **验证：**
   补充 `tests/unit/` 单元测试、`tests/physics/test_fixed_field_propagator.py` 固定辅助场矩阵乘积检验与 `tests/physics/test_ed_agreement.py` 基准对比，执行 `make build && make check && make physics`。
