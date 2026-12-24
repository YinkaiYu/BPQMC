"""Statistical analysis, blocking SEM, and ED comparison helpers for BPQMC."""
from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Iterable

import numpy as np


OBSERVABLE_COLUMNS = ("energy", "kinetic", "density", "doubleOcc", "squareOcc", "SF_Gamma")


def read_scalar_series(path: Path) -> np.ndarray:
    values = []
    for line in path.read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if not s:
            continue
        token = s.split()[0].replace("D", "E").replace("d", "e")
        values.append(float(token))
    if not values:
        raise ValueError(f"No scalar measurements in {path}")
    return np.asarray(values, dtype=float)


def blocking_stats(samples: np.ndarray, block_size: int = 1) -> tuple[float, float]:
    arr = np.asarray(samples, dtype=float)
    if arr.ndim != 1 or arr.size == 0:
        raise ValueError("samples must be a non-empty 1D array")
    if block_size > 1 and arr.size >= 2 * block_size:
        n_blocks = arr.size // block_size
        blocks = arr[: n_blocks * block_size].reshape(n_blocks, block_size).mean(axis=1)
    else:
        blocks = arr
    mean = float(np.mean(blocks))
    if blocks.size < 2:
        return mean, 0.0
    sem = float(np.std(blocks, ddof=1) / math.sqrt(blocks.size))
    return mean, sem


def summarize_run_dir(run_dir: Path, observables: Iterable[str] = OBSERVABLE_COLUMNS, discard_bins: int = 0) -> dict:
    summary: dict[str, dict[str, float]] = {}
    for name in observables:
        p = run_dir / name
        if not p.is_file():
            continue
        series = read_scalar_series(p)
        if discard_bins > 0 and series.size > discard_bins:
            series = series[discard_bins:]
        mean, sem = blocking_stats(series)
        summary[name] = {
            "mean": mean,
            "sem": sem,
            "n_bins": int(series.size),
        }
    return summary


def compare_to_ed(qmc_summary: dict, ed_observables: dict, z_limit: float = 4.0, abs_floor: float = 2.5e-2) -> list[dict]:
    rows = []
    for name, stats in qmc_summary.items():
        if name not in ed_observables:
            continue
        ed_val = float(ed_observables[name])
        diff = stats["mean"] - ed_val
        tol = max(abs_floor, z_limit * stats["sem"])
        rows.append(
            {
                "observable": name,
                "bpqmc_mean": stats["mean"],
                "bpqmc_sem": stats["sem"],
                "ed": ed_val,
                "diff": diff,
                "tolerance": tol,
                "ok": abs(diff) <= tol,
            }
        )
    return rows


def load_benchmark_index(data_dir: Path) -> dict:
    return json.loads((data_dir / "index.json").read_text(encoding="utf-8"))


def save_tables(cases: list[dict], output_dir: Path) -> Path:
    output_dir.mkdir(parents=True, exist_ok=True)
    out_json = output_dir / "benchmark_summary.json"
    out_json.write_text(json.dumps({"cases": cases}, indent=2) + "\n", encoding="utf-8", newline="\n")

    lines = [
        "| Case | Lattice | Trial | Updater | E_BPQMC | SEM | E_ED | Diff | Status |",
        "| --- | --- | --- | --- | ---: | ---: | ---: | ---: | --- |",
    ]
    for case in cases:
        e_qmc = case["qmc"]["energy"]["mean"]
        e_sem = case["qmc"]["energy"]["sem"]
        e_ed = case["ed"]["observables"]["energy"]
        diff = e_qmc - e_ed
        status = "PASS" if case.get("all_ok", True) else "CHECK"
        lines.append(
            f"| {case['id']} | {case['lattice_type']} | {case['trial_type']} | {case['updater']} "
            f"| {e_qmc:.6f} | {e_sem:.6f} | {e_ed:.6f} | {diff:+.6f} | {status} |"
        )
    (output_dir / "benchmark_table.md").write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    return out_json
