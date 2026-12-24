# 记号迁移：旧版 `RU1`/`RU2` 到新版标准 `U1`/`U2`

早期 `code_BPQMC` 各分支与部分内部笔记中，两项相互作用参数的命名与论文新记号相反。为与文章保持严格一致并防止静默误用，新版 **BPQMC** 全局采用标准 `U1`/`U2` 记号，并拒绝直接读取旧版 `paramC_sets.txt`。

## 对照映射表

| 物理相互作用项 | 旧版代码 (`RU1`, `RU2`) | 标准记号 (`U1`, `U2`) | HS 耦合系数 $\alpha$ | 辅助场下标 `nf` |
| --- | --- | --- | --- | --- |
| $(\hat n_{a,i} - \hat n_{b,i})^2$ ($U_1 \ge 0$) | `RU2` ($U_2^{\text{old}} \ge 0$) | **`U1`** ($\ge 0$) | $i\sqrt{2\Delta\tau U_1}$ | `nf = 1`（原为 `2`） |
| $(\hat n_{a,i} + \hat n_{b,i})^2$ ($U_2 \le 0$) | `RU1` ($U_1^{\text{old}} \le 0$) | **`U2`** ($\le 0$) | $\sqrt{-2\Delta\tau U_2}$ | `nf = 2`（原为 `1`） |

## 转换旧版输入文件

使用 `scripts/convert_legacy_input.py` 显式迁移：

```bash
python3 scripts/convert_legacy_input.py path/to/paramC_sets.txt -o bpqmc.nml \
    --confin path/to/confin.txt --confin-out confin.txt
```

该脚本会自动完成：
1. 识别旧版四个分支的 `paramC_sets.txt` 格式（`main`、`feature/1d-chain`、`feature/triangular-lattice`、`feature/hmc-sampling`）。
2. 自动互换 `RU2 -> U1`、`RU1 -> U2`、`shiftWarm(1) <-> shiftWarm(2)` 与 `iniBias(1) <-> iniBias(2)`。
3. 当提供显式 `confin.txt`（`iseed /= 0`）时，自动互换辅助场通道 `nf=1` 与 `nf=2`。
4. 默认校验无符号条件（`U1 >= 0`, `U2 <= 0`）。
