# 测试与验证体系

BPQMC 的自动化测试分为四个层级：

1. **数值核心测试（`make numerics`）：**
   编译并运行 `src/common/test_numerics.f90`，验证复厄米矩阵对角化、复矩阵求逆与行列式、QR/UDV 分解以及 10,002 次 `ranf` 递推。
2. **单元、输入校验与文档测试（`make check`）：**
   - `tests/unit/test_input_schema.py`：检验旧版文件拦截、`schema` 校验与一维链 `Nly=1` 约束。
   - `tests/unit/test_legacy_converter.py`：检验四分支旧格式到 `bpqmc.nml` 的转换及 `RU1`/`RU2` 与 `confin.txt` 通道互换。
   - `tests/unit/test_sign_validation.py`：检验无符号边界（`U1 >= 0`、`U2 <= 0`、`rank1` 偶数 $N_b$ 与实 TRS）及诊断覆写开关。
   - `tests/unit/test_analysis.py` 与 `tests/reproduction/test_reproduce.py`：验证分块统计与 `reproduce.py` 各模式。
   - `scripts/check_docs.py`：检查中英文文档配对、相对链接有效性及隐私脱敏。
3. **物理与精确对角化验证（`make physics PYTHON_ED=...`）：**
   - `tests/physics/test_ed_geometry.py`：用独立 Fock 态矩阵验证 QuSpin ED。
   - `tests/physics/test_fixed_field_propagator.py`：对给定非均匀辅助场在 `Nwrap = 1, 2, 6` 下检验 `rank2_product`（`U1>0, U2<0`）与 `rank1`（`U2<0`）与稠密矩阵乘积一致到 $10^{-10}$。
   - `tests/physics/test_ed_agreement.py`：覆盖 `1d_chain`、`triangular`、`kagome`（含 `imbalance`）与 `rank1` 的统计一致性。
   - `tests/physics/test_local_vs_hmc.py`：检验 `local` 与 `hmc` 采样器的统计一致性。
4. **端到端冒烟测试（`make smoke`）：**
   执行 `reproduce.py --mode smoke` 串联编译、MPI 运行、QuSpin ED、误差分析与出图。
