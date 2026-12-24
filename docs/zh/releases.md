# 版本发布指南

每个带版本号的 Git 标签与 GitHub Release 均对应一份自包含、经独立验证的
BPQMC 源码快照，包含完整求解器、精确对角化基准与双语文档。

## 发布前检查清单

打标签之前，在干净的 Linux 或 WSL 环境中完成以下全部验证：

```bash
python3 scripts/doctor.py --python-ed /path/to/quspin/python
make clean && make build
make check
make physics PYTHON_ED=/path/to/quspin/python
python3 reproduce.py --mode smoke --python-ed /path/to/quspin/python
python3 reproduce.py --mode check
git diff --check
```

确认 `main` 分支上的所有 GitHub Actions 工作流（`Reproduce benchmarks`、`Documentation`、`Development environment`）均已通过。

## 推送发布标签

```bash
release_tag=v0.1.0
git tag -a "$release_tag" -m "BPQMC ${release_tag}"
git push origin main
git push origin "$release_tag"
```

推送 `v*` 标签后，`Source release` 工作流会自动重跑全部基准 CI，生成带 `SHA256SUMS` 校验和的源码归档并发布 GitHub Release。
