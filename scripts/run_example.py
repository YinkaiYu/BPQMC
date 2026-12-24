#!/usr/bin/env python3
"""Run a curated BPQMC example in a fresh directory and print summary observables."""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
EXECUTABLE = ROOT / "src/bpqmc/build/bpqmc.out"


def read_scalar(path: Path) -> list[float]:
    vals = []
    for line in path.read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if s:
            vals.append(float(s.split()[0].replace("D", "E").replace("d", "e")))
    return vals


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("example", nargs="?", default="triangular_u1", help="example directory name under examples/ or path")
    parser.add_argument("--output", type=Path, help="run output directory (default: runs/<example>)")
    parser.add_argument("--np", type=int, default=1, help="MPI ranks")
    args = parser.parse_args()

    ex_dir = Path(args.example)
    if not ex_dir.is_dir():
        ex_dir = ROOT / "examples" / args.example
    if not (ex_dir / "bpqmc.nml").is_file():
        raise SystemExit(f"Missing bpqmc.nml in {ex_dir}")
    if not EXECUTABLE.is_file():
        raise SystemExit(f"Missing executable {EXECUTABLE}; run 'make build' first")

    run_dir = (args.output or (ROOT / "runs" / ex_dir.name)).resolve()
    if run_dir.exists():
        shutil.rmtree(run_dir)
    run_dir.mkdir(parents=True)
    for fname in ("bpqmc.nml", "confin.txt", "seeds.txt"):
        src = ex_dir / fname
        if src.is_file():
            shutil.copy2(src, run_dir / fname)

    env = os.environ.copy()
    for name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMBA_NUM_THREADS"):
        env.setdefault(name, "1")
    subprocess.run(["mpirun", "-np", str(args.np), str(EXECUTABLE)], cwd=run_dir, env=env, check=True)

    print(f"Completed example {ex_dir.name} in {run_dir}:")
    for obs in ("energy", "kinetic", "density", "doubleOcc", "squareOcc", "SF_Gamma", "SF_K", "PF_Gamma"):
        p = run_dir / obs
        if p.is_file():
            vals = read_scalar(p)
            mean = sum(vals) / len(vals)
            print(f"  {obs:12s} = {mean:.8f} (over {len(vals)} bins)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
