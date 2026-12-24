# Source releases

Each versioned Git tag and GitHub release captures a self-contained,
verified BPQMC source snapshot together with its benchmark suite, exact
diagonalization references, and bilingual documentation.

## Pre-release checklist

Verify the exact commit in a clean Linux or WSL environment before tagging:

```bash
python3 scripts/doctor.py --python-ed /path/to/quspin/python
make clean && make build
make check
make physics PYTHON_ED=/path/to/quspin/python
python3 reproduce.py --mode smoke --python-ed /path/to/quspin/python
python3 reproduce.py --mode check
git diff --check
```

Confirm all GitHub Actions workflows (`Reproduce benchmarks`, `Documentation`,
and `Development environment`) pass on `main`.

## Publish a release tag

```bash
release_tag=v0.1.0
git tag -a "$release_tag" -m "BPQMC ${release_tag}"
git push origin main
git push origin "$release_tag"
```

The `Source release` workflow automatically reruns the full CI benchmark suite
for that tag, packages a reproducible source tarball with `SHA256SUMS`, and
publishes the GitHub release.
