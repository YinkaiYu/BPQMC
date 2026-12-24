# 参与贡献

欢迎为 BPQMC 贡献代码：新的物理观测量、算法改进、模型扩展、计算工作流或文档完善。所有贡献均遵循仓库的 [MIT 协议](../../LICENSE)。

## 开发工作流

1. 运行 `python3 scripts/doctor.py --python-ed /path/to/quspin/python`，确认 MPI Fortran 编译器、BLAS/LAPACK 或 MKL 以及 Python 依赖环境就绪。
2. 使用 `make build` 编译数值测试与统一求解器。
3. 使用 `make check` 运行单元测试与输入校验套件。
4. 若修改涉及物理核心、观测量估计量、晶格几何或 HMC 动力学，请同时运行 `make physics`、`make docs-check` 与 `python3 reproduce.py --mode smoke`。

## 代码与文档规范

- 所有 Fortran、Python、Makefile 与 Markdown 文件统一保持 LF（`\n`）换行符。
- 在所有新代码、输入与文档中严格使用标准记号：`U1 >= 0` 对应 $(\hat n_{a,i} - \hat n_{b,i})^2$，`U2 <= 0` 对应 $(\hat n_{a,i} + \hat n_{b,i})^2$。
- 保持文档中英双语同步（`docs/` 与 `docs/zh/`），并通过 `make docs-check` 与 `python3 scripts/build_docs.py` 验证链接。
- 参见 [Agent 指南](agents.md) 与 [开发与验证指南](development.md) 了解代码地图和检验标准。
