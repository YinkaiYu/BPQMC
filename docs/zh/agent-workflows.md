# Agent 工作流

本仓库在 `.agents/skills/` 下提供了四项标准化任务技能：

- `bpqmc-reproduce` — 环境检查、冒烟运行与全套 ED 基准复现。
- `bpqmc-new-model` — 添加新晶格、相互作用项或试探波函数。
- `bpqmc-new-calculation` — 在隔离目录中准备并运行参数扫描。
- `bpqmc-add-observable` — 添加并验证新的等时物理观测量。

## 并发与多会话协作规范

1. `bpqmc.out` 会向当前工作目录的固定文件名追加写入结果，因此任何并发计算或不同会话必须在各自独立的目录（如 `runs/<task>/`）中运行。
2. 不要在同一 `BUILD_DIR` 下并发执行 `make build` 或 `make clean`。
3. 严禁直接读取旧版 `paramC_sets.txt`；务必使用 `scripts/convert_legacy_input.py` 转换。
4. 修改文档后需同步更新 `docs/` 与 `docs/zh/` 并运行 `make docs-check`。
