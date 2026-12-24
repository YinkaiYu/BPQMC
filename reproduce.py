#!/usr/bin/env python3
"""Reproduce BPQMC small-system benchmarks against QuSpin Exact Diagonalization."""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "benchmarks/data"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--mode",
        choices=("archived", "plot", "check", "full", "smoke"),
        default="full",
        help="full (default): rerun BPQMC and ED; archived/plot/check: inspect stored benchmarks; smoke: quick installation check",
    )
    parser.add_argument("--output", type=Path, help="results directory (default: benchmarks/output/<mode>-TIMESTAMP)")
    parser.add_argument("--python-ed", default=sys.executable, help="Python interpreter containing QuSpin")
    parser.add_argument("--np", type=int, default=1, help="MPI ranks per benchmark run (default: 1)")
    parser.add_argument("--threads", type=int, default=1, help="threads per BLAS/MKL process (default: 1)")
    parser.add_argument("--plan", action="store_true", help="print benchmark plan and exit")
    args = parser.parse_args()

    if args.threads < 1 or args.np < 1:
        parser.error("--threads and --np must be positive")

    index = json.loads((DATA / "index.json").read_text(encoding="utf-8"))
    cases = index["cases"]

    default_out = ROOT / "benchmarks/output" / f"{args.mode}-{time.strftime('%Y%m%d-%H%M%S')}"
    output = (args.output or default_out).resolve()
    if output == ROOT or output.is_relative_to(DATA) or output.is_relative_to(ROOT / "src"):
        parser.error("choose a separate generated-output directory")

    if args.plan:
        print(f"BPQMC benchmark suite: {len(cases)} cases (primary production updater: local; triangular_u1_hmc tests optional experimental HMC)")
        for c in cases:
            print(f"  - {c['id']}: {c['lattice_type']} {c['Nlx']}x{c['Nly']}, trial={c['trial_type']}, updater={c['updater']}, Nbos={c['Nbos']}, U1={c['U1']}, U2={c['U2']}")
        print(f"Output directory: {output}")
        return

    output.mkdir(parents=True, exist_ok=True)
    os.environ.setdefault("MPLCONFIGDIR", str(output / ".matplotlib"))
    os.environ.setdefault("XDG_CACHE_HOME", str(output / ".cache"))
    for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
        os.environ[name] = str(args.threads)

    if args.mode == "smoke":
        from benchmarks.smoke import smoke
        smoke(output, args.python_ed, np_ranks=args.np)
        return

    from benchmarks.analysis import save_tables

    if args.mode == "full":
        if platform.system() != "Linux":
            parser.error("fresh simulations require Linux/WSL; use scripts/reproduce.ps1 on Windows")
        exe = ROOT / "src/bpqmc/build/bpqmc.out"
        if not exe.is_file():
            subprocess.run(["make", "-C", str(ROOT / "src/bpqmc"), "build"], check=True)
        from benchmarks.plot_benchmarks import plot_benchmark_summary
        from benchmarks.smoke import run_case
        results = [run_case(c, output / "runs" / c["id"], args.python_ed, np_ranks=args.np) for c in cases]
        save_tables(results, output)
        plot_benchmark_summary(results, output / "figures")
        for res in results:
            if not res["all_ok"]:
                failing = [r for r in res["checks"] if not r["ok"]]
                raise ValueError(f"Benchmark mismatch in {res['id']}: {failing}")
        print(f"Completed full reproduction ({len(results)} cases). Results: {output}")
        return

    archived_path = DATA / "archived_results.json"
    if not archived_path.is_file():
        raise FileNotFoundError(f"Missing archived dataset: {archived_path}")
    archived = json.loads(archived_path.read_text(encoding="utf-8"))["cases"]
    save_tables(archived, output)
    if args.mode != "check":
        from benchmarks.plot_benchmarks import plot_benchmark_summary
        plot_benchmark_summary(archived, output / "figures")
    for res in archived:
        if not res.get("all_ok", False):
            raise ValueError(f"Archived check failed for {res['id']}")
    print(f"Verified {len(archived)} archived benchmark cases ({args.mode}). Results: {output}")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, subprocess.CalledProcessError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        raise SystemExit(1)
