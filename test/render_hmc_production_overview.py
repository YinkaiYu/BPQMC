#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import json
import os
import re
import time
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


TRACE_OBSERVABLES = ("squareOcc", "IPR", "doubleOcc", "nearestOcc")
TREND_OBSERVABLES = ("squareOcc", "IPR")
GATE_OBSERVABLES = ("squareOcc", "IPR")
STATUS_RANK = {"stable_window": 0, "slow_drift": 1, "strong_drift": 2}
QUARANTINE_STAGE_MARKER = "_premature_from_partial_tune_"


def is_quarantined_stage_root(path: Path) -> bool:
    return QUARANTINE_STAGE_MARKER in path.name


def scan_summaries(root: Path) -> tuple[list[Path], list[Path]]:
    stage_jsons = sorted(
        path for path in root.glob("*/production_stage.json") if not is_quarantined_stage_root(path.parent)
    )
    tune_jsons = sorted(root.glob("*/production_tune.json"))
    return stage_jsons, tune_jsons


def write_csv(path: Path, rows: list[dict[str, object]], fieldnames: list[str]) -> None:
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def safe_tag(value: str) -> str:
    return "".join(ch if ch.isalnum() or ch in ("_", "-") else "_" for ch in value)


def count_nonempty_lines(path: Path) -> int:
    if not path.exists():
        return 0
    count = 0
    with path.open("r", encoding="utf-8", errors="ignore") as stream:
        for line in stream:
            if line.strip():
                count += 1
    return count


def read_trace_values(path: Path) -> list[float]:
    if not path.exists():
        return []
    values: list[float] = []
    with path.open("r", encoding="utf-8", errors="ignore") as stream:
        for line in stream:
            stripped = line.strip()
            if stripped:
                values.append(float(stripped.split()[0]))
    return values


def partial_trace_stats(values: list[float], thermal_cut: int) -> tuple[int, str, float]:
    if not values:
        return 0, "empty", 0.0
    if thermal_cut > 0 and len(values) > thermal_cut:
        tail = values[thermal_cut:]
        mode = "post-cut"
    else:
        tail = values
        mode = "pre-cut"
    if len(tail) <= 1:
        return len(values), mode, 0.0
    window = max(16, len(tail) // 4)
    window = min(window, max(1, len(tail) // 2))
    start = tail[:window]
    end = tail[-window:]
    span = max(tail) - min(tail) if len(tail) > 1 else 0.0
    drift = (sum(end) / len(end)) - (sum(start) / len(start))
    ratio = abs(drift) / span if span > 0.0 else 0.0
    return len(values), mode, ratio


def stage_run_dirs(stage_root: Path) -> list[Path]:
    return sorted((stage_root / "runs").glob("*/*"))


def stage_root_activity_epoch(stage_root: Path) -> float:
    latest = 0.0
    for path in [stage_root / "stage_config.json", stage_root / "production_stage.json"]:
        if path.exists():
            latest = max(latest, path.stat().st_mtime)
    for run_dir in stage_run_dirs(stage_root):
        for name in ("info.txt", "output.log", "squareOcc", "IPR", "doubleOcc"):
            path = run_dir / name
            if path.exists():
                latest = max(latest, path.stat().st_mtime)
    return latest


def stage_root_measurement_progress(stage_root: Path, thermal_cut: int) -> tuple[int, str]:
    longest_trace = 0
    any_run_files = False
    for run_dir in stage_run_dirs(stage_root):
        if (run_dir / "info.txt").exists() or (run_dir / "output.log").exists():
            any_run_files = True
        for name in ("squareOcc", "IPR", "doubleOcc"):
            longest_trace = max(longest_trace, count_nonempty_lines(run_dir / name))
    if thermal_cut > 0 and longest_trace >= thermal_cut:
        return longest_trace, "post-cut"
    if longest_trace > 0:
        return longest_trace, "pre-cut"
    if any_run_files:
        return 0, "warmup"
    return 0, "pending"


def stage_root_live_gate(stage_root: Path, thermal_cut: int) -> tuple[int, str, float, float]:
    longest_trace = 0
    window_modes: set[str] = set()
    square_ratio = 0.0
    ipr_ratio = 0.0
    for run_dir in stage_run_dirs(stage_root):
        run_square = read_trace_values(run_dir / "squareOcc")
        run_ipr = read_trace_values(run_dir / "IPR")
        run_len, run_mode, run_square_ratio = partial_trace_stats(run_square, thermal_cut)
        _, run_ipr_mode, run_ipr_ratio = partial_trace_stats(run_ipr, thermal_cut)
        longest_trace = max(longest_trace, run_len)
        window_modes.add(run_mode)
        window_modes.add(run_ipr_mode)
        square_ratio = max(square_ratio, run_square_ratio)
        ipr_ratio = max(ipr_ratio, run_ipr_ratio)
    if not window_modes:
        window_mode = "empty"
    elif len(window_modes) == 1:
        window_mode = next(iter(window_modes))
    else:
        window_mode = "mixed"
    return longest_trace, window_mode, square_ratio, ipr_ratio


def run_dir_info_keys(run_dir: Path) -> set[str]:
    info_path = run_dir / "info.txt"
    if not info_path.exists():
        return set()
    keys: set[str] = set()
    for line in info_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if ":" not in line:
            continue
        lhs, _ = line.split(":", 1)
        keys.add("_".join(lhs.strip().split()))
    return keys


def run_dir_has_stage_completion_metrics(run_dir: Path) -> bool:
    keys = run_dir_info_keys(run_dir)
    return "Accept_HMC" in keys and "Tot_CPU_time" in keys


def run_dir_has_sigterm_tail(run_dir: Path) -> bool:
    output_path = run_dir / "output.log"
    if not output_path.exists():
        return False
    text = output_path.read_text(encoding="utf-8", errors="ignore")
    return "process killed (SIGTERM)" in text


def stage_root_is_terminated_partial(stage_root: Path, thermal_cut: int) -> bool:
    run_dirs = stage_run_dirs(stage_root)
    if not run_dirs:
        return False
    useful_progress = False
    for run_dir in run_dirs:
        if run_dir_has_stage_completion_metrics(run_dir):
            return False
        measured = max(count_nonempty_lines(run_dir / name) for name in ("squareOcc", "IPR", "doubleOcc"))
        if measured > thermal_cut:
            useful_progress = True
        if not run_dir_has_sigterm_tail(run_dir):
            return False
    return useful_progress


def parse_info_int(info_path: Path, key: str) -> int:
    if not info_path.exists():
        return 0
    for line in info_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if ":" not in line:
            continue
        lhs, rhs = line.split(":", 1)
        if lhs.strip() != key:
            continue
        try:
            return int(float(rhs.strip()))
        except ValueError:
            return 0
    return 0


def parse_info_float(info_path: Path, key: str) -> float:
    if not info_path.exists():
        return 0.0
    for line in info_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if ":" not in line:
            continue
        lhs, rhs = line.split(":", 1)
        if lhs.strip() != key:
            continue
        try:
            return float(rhs.strip())
        except ValueError:
            return 0.0
    return 0.0


def tune_run_dirs(tune_root: Path) -> list[Path]:
    return sorted((tune_root / "runs").glob("*/*/rep*"))


def tune_root_activity_epoch(tune_root: Path) -> float:
    latest = 0.0
    for path in [tune_root / "tune_config.json", tune_root / "production_tune.json"]:
        if path.exists():
            latest = max(latest, path.stat().st_mtime)
    for run_dir in tune_run_dirs(tune_root):
        for name in ("info.txt", "output.log", "squareOcc", "IPR", "doubleOcc"):
            path = run_dir / name
            if path.exists():
                latest = max(latest, path.stat().st_mtime)
    return latest


def parse_tune_case_name(case_name: str) -> tuple[int, float, float]:
    match = re.match(r"triangular_L(\d+)_N(\d+)_U2_([0-9eE+.-]+)", case_name)
    if not match:
        return 0, 0.0, 0.0
    return int(match.group(1)), float(match.group(2)), float(match.group(3))


def count_grid_points(grid_text: str) -> int:
    return len([item.strip() for item in str(grid_text).split(",") if item.strip()])


def infer_tune_case_count_from_config(tune_root: Path, config: dict[str, object]) -> int:
    case_dirs = [path for path in (tune_root / "runs").glob("*") if path.is_dir()]
    if case_dirs:
        return len(case_dirs)
    l_count = len([item.strip() for item in str(config.get("l_values", "")).split(",") if item.strip()]) or 1
    nbos_count = len([item.strip() for item in str(config.get("nbos_values", "")).split(",") if item.strip()]) or 1
    u2_count = len([item.strip() for item in str(config.get("u2_values", "")).split(",") if item.strip()]) or 1
    return l_count * nbos_count * u2_count


def load_tune_requested_and_collected(tune_root: Path) -> tuple[int, int]:
    requested = 0
    collected = 0
    config_path = tune_root / "tune_config.json"
    if config_path.exists():
        config = json.loads(config_path.read_text(encoding="utf-8"))
        repeats = int(config.get("repeats", 0))
        grid_points = count_grid_points(str(config.get("grid", ""))) or 1
        case_count = infer_tune_case_count_from_config(tune_root, config)
        requested = repeats * grid_points * max(case_count, 1)
    summary_path = tune_root / "production_tune.json"
    if summary_path.exists():
        data = json.loads(summary_path.read_text(encoding="utf-8"))
        summary_requested = 0
        summary_collected = 0
        for case in data.get("cases") or []:
            for row in case.get("rows") or []:
                summary_collected += int(row.get("repeats", 0))
                summary_requested += int(row.get("requested_repeats", row.get("repeats", 0)))
        collected = summary_collected
        if requested <= 0:
            requested = summary_requested
    return requested, collected


def case_sort_key(row: dict[str, object]) -> tuple[int, float, float, float, str]:
    return (
        int(row.get("Lx", 0)),
        float(row.get("Nbos", 0)),
        float(row.get("U2", 0)),
        float(row.get("beta", 0)),
        str(row.get("label", "")),
    )


def hmc_signature(row: dict[str, object]) -> tuple[object, ...]:
    return (
        str(row.get("case", "")).strip(),
        int(row.get("nfrog", 0)),
        float(row.get("hmc_dt", 0.0)),
        float(row.get("hmc_mass", 0.0)),
        int(row.get("hmc_jitter", 0)),
        float(row.get("hmc_mass_spatial_uniform", 0.0)),
        float(row.get("hmc_mass_spatial_lowk", 0.0)),
        int(row.get("hmc_mass_spatial_lowk_shells", 3)),
        float(row.get("hmc_mass_spatial_midk", 0.0)),
        int(row.get("hmc_mass_spatial_midk_shells", 0)),
        float(row.get("hmc_mass_spatial_shell1", 0.0)),
        float(row.get("hmc_mass_spatial_shell2", 0.0)),
        str(row.get("hmc_mass_spatial_shell_map", "")),
        int(row.get("hmc_hybrid_local_sweeps", 0)),
    )


def seed_family_label(label: str) -> str:
    return re.sub(r"_seed\d+(_probe_v\d+)?$", "", label)


def seed_value_from_label(label: str) -> int:
    match = re.search(r"_seed(\d+)", label)
    if not match:
        return -1
    return int(match.group(1))


def canonical_label(labels: list[str]) -> str:
    if not labels:
        return ""
    return min(labels, key=lambda item: (len(item), item))


def select_focus_cases(
    representative_stage_cases: list[dict[str, object]],
    convergence_rows: list[dict[str, object]],
) -> list[str]:
    focus_cases: set[str] = set()
    case_meta: dict[str, tuple[int, float, float, str]] = {}
    for row in representative_stage_cases:
        case = str(row.get("case", ""))
        case_meta[case] = (
            int(row.get("Lx", 0)),
            float(row.get("Nbos", 0.0)),
            float(row.get("U2", 0.0)),
            case,
        )
        if float(row.get("Nbos", 0.0)) >= 1.0e4 or float(row.get("U2", 0.0)) >= 1.0e2:
            focus_cases.add(case)
    for row in convergence_rows:
        if int(row.get("n_points", 0)) > 1:
            focus_cases.add(str(row.get("case", "")))
    return sorted(focus_cases, key=lambda case: case_meta.get(case, (0, 0.0, 0.0, case)))


def rel_link(target: Path, base_dir: Path) -> str:
    return os.path.relpath(target.resolve(), base_dir.resolve())


def linked_label(work_root: str, label: str, base_dir: Path) -> str:
    return label


def load_stage_rows(stage_jsons: list[Path]) -> tuple[list[dict[str, object]], list[dict[str, object]], list[dict[str, object]]]:
    case_rows: list[dict[str, object]] = []
    obs_rows: list[dict[str, object]] = []
    sample_rows: list[dict[str, object]] = []
    for path in stage_jsons:
        data = json.loads(path.read_text(encoding="utf-8"))
        work_root = path.parent
        samples_path = work_root / "production_stage_samples.csv"
        config_summary = data.get("config_summary", {})
        case = data["cases"][0]
        cfg = case["config"]
        case_key = case["name"]
        beta = float(cfg["beta"])
        dtau = float(cfg["beta"]) / float(cfg["ltrot"])
        gate_rows = [obs for obs in case["observables"] if obs["observable"] in GATE_OBSERVABLES]
        trace_counts: dict[int, int] = defaultdict(int)
        post_counts: dict[int, int] = defaultdict(int)
        if samples_path.exists():
            with samples_path.open("r", encoding="utf-8", newline="") as stream:
                reader = csv.DictReader(stream)
                for row in reader:
                    if row["observable"] not in TRACE_OBSERVABLES:
                        continue
                    repeat = int(row["repeat"])
                    post_thermal = int(row["post_thermal"])
                    sample_rows.append(
                        {
                            "label": work_root.name,
                            "stage_label": data["stage_label"],
                            "case": row["name"],
                            "repeat": repeat,
                            "observable": row["observable"],
                            "sample_index": int(row["sample_index"]),
                            "post_thermal": post_thermal,
                            "thermal_cut": int(config_summary.get("thermal_cut", 0)),
                            "warm": int(config_summary.get("warm", 0)),
                            "value": float(row["value"]),
                        }
                    )
                    if row["observable"] == "squareOcc":
                        trace_counts[repeat] += 1
                        post_counts[repeat] += post_thermal
        trace_count_values = list(trace_counts.values())
        post_count_values = list(post_counts.values())
        case_rows.append(
            {
                "label": work_root.name,
                "stage_label": data["stage_label"],
                "work_root": str(work_root),
                "case": case_key,
                "Lx": cfg["nlx"],
                "Ly": cfg["nly"],
                "Nbos": cfg["nbos"],
                "U2": cfg["ru2"],
                "beta": beta,
                "dtau": dtau,
                "bins": int(config_summary.get("bins", 0)),
                "thermal_cut": int(config_summary.get("thermal_cut", 0)),
                "warm": int(config_summary.get("warm", 0)),
                "nfrog": case["hmc"]["nfrog"],
                "hmc_dt": case["hmc"]["hmc_dt"],
                "hmc_mass": case["hmc"]["hmc_mass"],
                "hmc_jitter": case["hmc"].get("hmc_jitter", 0),
                "hmc_mass_spatial_uniform": case["hmc"].get("hmc_mass_spatial_uniform", 0.0),
                "hmc_mass_spatial_lowk": case["hmc"].get("hmc_mass_spatial_lowk", 0.0),
                "hmc_mass_spatial_lowk_shells": case["hmc"].get("hmc_mass_spatial_lowk_shells", 3),
                "hmc_mass_spatial_midk": case["hmc"].get("hmc_mass_spatial_midk", 0.0),
                "hmc_mass_spatial_midk_shells": case["hmc"].get("hmc_mass_spatial_midk_shells", 0),
                "hmc_mass_spatial_shell1": case["hmc"].get("hmc_mass_spatial_shell1", 0.0),
                "hmc_mass_spatial_shell2": case["hmc"].get("hmc_mass_spatial_shell2", 0.0),
                "hmc_mass_spatial_shell_map": case["hmc"].get("hmc_mass_spatial_shell_map", ""),
                "hmc_hybrid_local_sweeps": case["hmc"].get("hmc_hybrid_local_sweeps", 0),
                "completed_repeats": len(case["repeat_runs"]),
                "requested_repeats": int(case.get("requested_repeats", len(case["repeat_runs"]))),
                "missing_repeats": int(case.get("missing_repeats", 0)),
                "trace_samples_mean": (sum(trace_count_values) / len(trace_count_values)) if trace_count_values else 0.0,
                "post_thermal_samples_mean": (sum(post_count_values) / len(post_count_values)) if post_count_values else 0.0,
                "trace_samples_max": max(trace_count_values) if trace_count_values else 0,
                "gate_drift_ratio_max": max(float(obs.get("drift_over_span_max", 0.0)) for obs in gate_rows) if gate_rows else 0.0,
                "gate_repeat_span_ratio": max(float(obs.get("repeat_mean_span_over_span", 0.0)) for obs in gate_rows) if gate_rows else 0.0,
                "acceptance_mean": sum(float(item["acceptance"]) for item in case["repeat_runs"]) / len(case["repeat_runs"]),
                "tau_int_doubleOcc_mean": sum(float(item["tau_int_doubleOcc"]) for item in case["repeat_runs"]) / len(case["repeat_runs"]),
                "ess_per_sec_doubleOcc_mean": sum(float(item["ess_per_sec_doubleOcc"]) for item in case["repeat_runs"]) / len(case["repeat_runs"]),
                "status": case["status"],
                "updated_epoch": path.stat().st_mtime,
            }
        )
        for obs in case["observables"]:
            obs_rows.append(
                {
                    "label": work_root.name,
                    "stage_label": data["stage_label"],
                    "case": case_key,
                    "Lx": cfg["nlx"],
                    "Ly": cfg["nly"],
                    "Nbos": cfg["nbos"],
                    "U2": cfg["ru2"],
                    "beta": beta,
                    "dtau": dtau,
                    "observable": obs["observable"],
                    "mean": obs["mean"],
                    "stderr": obs["stderr"],
                    "span_mean": obs.get("span_mean", 0.0),
                    "drift_over_span": obs["drift_over_span_mean"],
                    "drift_over_span_mean": obs.get("drift_over_span_mean", 0.0),
                    "drift_over_span_max": obs.get("drift_over_span_max", obs.get("drift_over_span_mean", 0.0)),
                    "repeat_mean_span_over_span": obs.get("repeat_mean_span_over_span", 0.0),
                    "status": case["status"],
                }
            )
    return case_rows, obs_rows, sample_rows


def load_tune_rows(tune_jsons: list[Path]) -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    candidate_rows: list[dict[str, object]] = []
    recommended_rows: list[dict[str, object]] = []
    for path in tune_jsons:
        data = json.loads(path.read_text(encoding="utf-8"))
        work_root = path.parent
        case = data["cases"][0]
        cfg = case["config"]
        beta = float(cfg["beta"])
        dtau = float(cfg["beta"]) / float(cfg["ltrot"])
        for row in case["rows"]:
            candidate_rows.append(
                {
                    "label": work_root.name,
                    "work_root": str(work_root),
                    "case": case["name"],
                    "beta": beta,
                    "dtau": dtau,
                    "nfrog": row["nfrog"],
                    "hmc_dt": row["hmc_dt"],
                    "hmc_mass": row["hmc_mass"],
                    "hmc_jitter": row.get("hmc_jitter", 0),
                    "hmc_mass_spatial_uniform": row.get("hmc_mass_spatial_uniform", 0.0),
                    "hmc_mass_spatial_lowk": row.get("hmc_mass_spatial_lowk", 0.0),
                    "hmc_mass_spatial_lowk_shells": row.get("hmc_mass_spatial_lowk_shells", 3),
                    "hmc_mass_spatial_midk": row.get("hmc_mass_spatial_midk", 0.0),
                    "hmc_mass_spatial_midk_shells": row.get("hmc_mass_spatial_midk_shells", 0),
                    "hmc_mass_spatial_shell1": row.get("hmc_mass_spatial_shell1", 0.0),
                    "hmc_mass_spatial_shell2": row.get("hmc_mass_spatial_shell2", 0.0),
                    "hmc_mass_spatial_shell_map": row.get("hmc_mass_spatial_shell_map", ""),
                    "hmc_hybrid_local_sweeps": row.get("hmc_hybrid_local_sweeps", 0),
                    "acceptance_mean": row["acceptance_mean"],
                    "tau_int_doubleOcc_mean": row["tau_int_doubleOcc_mean"],
                    "ess_per_sec_doubleOcc_mean": row["ess_per_sec_doubleOcc_mean"],
                    "hmc_deltaH_abs_max": row.get("hmc_deltaH_abs_max", 0.0),
                }
            )
        rec = case["recommended"]
        recommended_rows.append(
            {
                "label": work_root.name,
                "work_root": str(work_root),
                "case": case["name"],
                "beta": beta,
                "dtau": dtau,
                "recommended_viable": int(case.get("recommended_viable", True)),
                "nfrog": rec["nfrog"],
                "hmc_dt": rec["hmc_dt"],
                "hmc_mass": rec["hmc_mass"],
                "hmc_jitter": rec.get("hmc_jitter", 0),
                "hmc_mass_spatial_uniform": rec.get("hmc_mass_spatial_uniform", 0.0),
                "hmc_mass_spatial_lowk": rec.get("hmc_mass_spatial_lowk", 0.0),
                "hmc_mass_spatial_lowk_shells": rec.get("hmc_mass_spatial_lowk_shells", 3),
                "hmc_mass_spatial_midk": rec.get("hmc_mass_spatial_midk", 0.0),
                "hmc_mass_spatial_midk_shells": rec.get("hmc_mass_spatial_midk_shells", 0),
                "hmc_mass_spatial_shell1": rec.get("hmc_mass_spatial_shell1", 0.0),
                "hmc_mass_spatial_shell2": rec.get("hmc_mass_spatial_shell2", 0.0),
                "hmc_mass_spatial_shell_map": rec.get("hmc_mass_spatial_shell_map", ""),
                "hmc_hybrid_local_sweeps": rec.get("hmc_hybrid_local_sweeps", 0),
                "acceptance_mean": rec["acceptance_mean"],
                "tau_int_doubleOcc_mean": rec["tau_int_doubleOcc_mean"],
                "ess_per_sec_doubleOcc_mean": rec["ess_per_sec_doubleOcc_mean"],
                "hmc_deltaH_abs_max": rec.get("hmc_deltaH_abs_max", 0.0),
                "updated_epoch": path.stat().st_mtime,
            }
        )
    return candidate_rows, recommended_rows


def select_recent_tune_rows(
    rows: list[dict[str, object]],
    frontier_cases: set[str] | None = None,
    limit: int = 8,
) -> list[dict[str, object]]:
    if not rows:
        return []
    if frontier_cases is not None:
        rows = [row for row in rows if str(row.get("case", "")) in frontier_cases]
    if not rows:
        return []
    latest_epoch = max(float(row.get("updated_epoch", 0.0)) for row in rows)
    very_recent_rows = [
        row for row in rows
        if latest_epoch - float(row.get("updated_epoch", 0.0)) <= 6.0 * 3600.0
    ]
    if len(very_recent_rows) >= min(4, len(rows)):
        rows = very_recent_rows
    recent_rows = [
        row for row in rows
        if latest_epoch - float(row.get("updated_epoch", 0.0)) <= 72.0 * 3600.0
    ]
    if recent_rows:
        rows = recent_rows
    rows = sorted(
        rows,
        key=lambda row: (
            str(row.get("case", "")),
            -float(row.get("ess_per_sec_doubleOcc_mean", 0.0)),
            float(row.get("tau_int_doubleOcc_mean", 0.0)),
            float(row.get("hmc_deltaH_abs_max", 0.0)),
            -float(row.get("updated_epoch", 0.0)),
            str(row.get("label", "")),
        ),
    )
    return rows[:limit]


def select_recent_partial_stage_rows(
    rows: list[dict[str, object]],
    frontier_cases: set[str],
    limit: int = 6,
) -> list[dict[str, object]]:
    partial_rows = [
        row for row in rows
        if str(row.get("case", "")) in frontier_cases
        and int(row.get("completed_repeats", 0)) >= 1
        and int(row.get("completed_repeats", 0)) < int(row.get("requested_repeats", 0))
    ]
    partial_rows.sort(
        key=lambda row: (
            -float(row.get("updated_epoch", 0.0)),
            str(row.get("case", "")),
            str(row.get("label", "")),
        )
    )
    return partial_rows[:limit]


def select_recent_completed_frontier_rows(
    rows: list[dict[str, object]],
    representative_stage_cases: list[dict[str, object]],
    frontier_cases: set[str],
    limit: int = 16,
) -> list[dict[str, object]]:
    representative_labels = {str(row.get("label", "")) for row in representative_stage_cases}
    completed_rows = [
        row for row in rows
        if str(row.get("case", "")) in frontier_cases
        and int(row.get("completed_repeats", 0)) >= int(row.get("requested_repeats", 0))
        and str(row.get("label", "")) not in representative_labels
    ]
    deduped: dict[tuple[object, ...], dict[str, object]] = {}
    for row in completed_rows:
        key = (
            str(row.get("case", "")),
            int(row.get("bins", 0)),
            int(row.get("thermal_cut", 0)),
            int(row.get("warm", 0)),
            seed_value_from_label(str(row.get("label", ""))),
            hmc_signature(row),
        )
        current = deduped.get(key)
        if current is None:
            deduped[key] = row
            continue
        if canonical_label([str(row.get("label", "")), str(current.get("label", ""))]) == str(row.get("label", "")):
            deduped[key] = row
    completed_rows = list(deduped.values())
    completed_rows.sort(
        key=lambda row: (
            -float(row.get("updated_epoch", 0.0)),
            str(row.get("case", "")),
            str(row.get("label", "")),
        )
    )
    return completed_rows[:limit]


def build_active_branch_rows(
    active_stage_configs: list[dict[str, object]],
    frontier_cases: set[str],
) -> list[dict[str, object]]:
    grouped: dict[tuple[object, ...], list[dict[str, object]]] = defaultdict(list)
    for row in active_stage_configs:
        case = str(row.get("case", ""))
        if case not in frontier_cases:
            continue
        key = (
            case,
            int(row.get("bins", 0)),
            int(row.get("thermal_cut", 0)),
            int(row.get("warm", 0)),
            int(row.get("nfrog", 0)),
            float(row.get("hmc_dt", 0.0)),
            int(row.get("hmc_hybrid_local_sweeps", 0)),
            hmc_signature(row),
        )
        grouped[key].append(row)

    out: list[dict[str, object]] = []
    for key, items in grouped.items():
        measured = [int(row.get("measured_bins", 0)) for row in items]
        phases = {str(row.get("progress_phase", "")) for row in items}
        branch_labels = [seed_family_label(str(row.get("label", ""))) for row in items]
        out.append(
            {
                "case": str(key[0]),
                "label": canonical_label(branch_labels),
                "bins": int(key[1]),
                "thermal_cut": int(key[2]),
                "warm": int(key[3]),
                "nfrog": int(key[4]),
                "hmc_dt": float(key[5]),
                "hmc_hybrid_local_sweeps": int(key[6]),
                "roots": len(items),
                "measured_bins_min": min(measured) if measured else 0,
                "measured_bins_max": max(measured) if measured else 0,
                "progress_phase": next(iter(phases)) if len(phases) == 1 else "mixed",
                "square_ratio_max": max(float(row.get("square_ratio", 0.0)) for row in items),
                "ipr_ratio_max": max(float(row.get("ipr_ratio", 0.0)) for row in items),
                "updated_epoch": max(float(row.get("updated_epoch", 0.0)) for row in items),
            }
        )
    out.sort(
        key=lambda row: (
            parse_tune_case_name(str(row.get("case", ""))),
            -float(row.get("updated_epoch", 0.0)),
            str(row.get("label", "")),
        )
    )
    return out


def build_seed_family_aggregate_rows(
    stage_cases: list[dict[str, object]],
    stage_obs: list[dict[str, object]],
    frontier_cases: set[str] | None = None,
    limit: int | None = 16,
) -> list[dict[str, object]]:
    case_by_label = {str(row.get("label", "")): row for row in stage_cases}
    eligible_labels: set[str] = set()
    group_meta: dict[tuple[object, ...], dict[str, object]] = {}
    for row in stage_cases:
        label = str(row.get("label", ""))
        case = str(row.get("case", ""))
        if frontier_cases is not None and case not in frontier_cases:
            continue
        if int(row.get("completed_repeats", 0)) != 1 or int(row.get("requested_repeats", 0)) != 1:
            continue
        if "_seed" not in label:
            continue
        eligible_labels.add(label)
        key = (
            case,
            int(row.get("bins", 0)),
            int(row.get("thermal_cut", 0)),
            int(row.get("warm", 0)),
            hmc_signature(row),
        )
        current = group_meta.get(key)
        if current is None or float(row.get("updated_epoch", 0.0)) > float(current.get("updated_epoch", 0.0)):
            group_meta[key] = row

    grouped_obs: dict[tuple[object, ...], dict[str, dict[int, dict[str, object]]]] = defaultdict(lambda: defaultdict(dict))
    for row in stage_obs:
        label = str(row.get("label", ""))
        if label not in eligible_labels:
            continue
        case_row = case_by_label[label]
        seed_value = seed_value_from_label(label)
        key = (
            str(case_row.get("case", "")),
            int(case_row.get("bins", 0)),
            int(case_row.get("thermal_cut", 0)),
            int(case_row.get("warm", 0)),
            hmc_signature(case_row),
        )
        observable = str(row.get("observable", ""))
        current = grouped_obs[key][observable].get(seed_value)
        if current is None:
            grouped_obs[key][observable][seed_value] = row
            continue
        if canonical_label([label, str(current.get("label", ""))]) == label:
            grouped_obs[key][observable][seed_value] = row

    out: list[dict[str, object]] = []
    for key, meta in group_meta.items():
        obs_map_raw = grouped_obs.get(key, {})
        obs_map = {
            observable: list(seed_map.values())
            for observable, seed_map in obs_map_raw.items()
        }
        repeats = len(obs_map.get("squareOcc", []))
        if repeats < 2:
            continue
        worst_mean_ratio = 0.0
        worst_repeat_ratio = 0.0
        cross_repeat_ratio = 0.0
        for observable in GATE_OBSERVABLES:
            rows = obs_map.get(observable, [])
            if not rows:
                continue
            means = [float(row.get("mean", 0.0)) for row in rows]
            spans = [float(row.get("span_mean", 0.0)) for row in rows]
            span_scale = max(
                sum(spans) / len(spans),
                1.0e-12 * max(1.0, abs(sum(means) / len(means))),
            )
            mean_ratio = sum(float(row.get("drift_over_span_mean", 0.0)) for row in rows) / len(rows)
            repeat_ratio = max(float(row.get("drift_over_span_max", 0.0)) for row in rows)
            repeat_span = (max(means) - min(means)) / span_scale if span_scale > 0.0 else 0.0
            worst_mean_ratio = max(worst_mean_ratio, mean_ratio)
            worst_repeat_ratio = max(worst_repeat_ratio, repeat_ratio)
            cross_repeat_ratio = max(cross_repeat_ratio, repeat_span)
        if (
            worst_mean_ratio <= 0.25
            and worst_repeat_ratio <= 0.25
            and cross_repeat_ratio <= 0.25
        ):
            status = "stable_window"
        elif (
            worst_mean_ratio <= 0.50
            and worst_repeat_ratio <= 0.50
            and cross_repeat_ratio <= 0.50
        ):
            status = "slow_drift"
        else:
            status = "strong_drift"
        group_cases = [
            row for row in stage_cases
            if str(row.get("case", "")) == str(meta.get("case", ""))
            and int(row.get("bins", 0)) == int(key[1])
            and int(row.get("thermal_cut", 0)) == int(key[2])
            and int(row.get("warm", 0)) == int(key[3])
            and hmc_signature(row) == key[4]
            and int(row.get("completed_repeats", 0)) == 1
            and int(row.get("requested_repeats", 0)) == 1
        ]
        branch_labels = [seed_family_label(str(row.get("label", ""))) for row in group_cases]
        out.append(
            {
                "label": canonical_label(branch_labels),
                "case": str(meta.get("case", "")),
                "repeats": repeats,
                "bins": int(meta.get("bins", 0)),
                "thermal_cut": int(meta.get("thermal_cut", 0)),
                "warm": int(meta.get("warm", 0)),
                "nfrog": int(meta.get("nfrog", 0)),
                "hmc_dt": float(meta.get("hmc_dt", 0.0)),
                "hmc_hybrid_local_sweeps": int(meta.get("hmc_hybrid_local_sweeps", 0)),
                "acceptance_mean": sum(float(row.get("acceptance_mean", 0.0)) for row in group_cases) / len(group_cases),
                "tau_int_doubleOcc_mean": sum(float(row.get("tau_int_doubleOcc_mean", 0.0)) for row in group_cases) / len(group_cases),
                "ess_per_sec_doubleOcc_mean": sum(float(row.get("ess_per_sec_doubleOcc_mean", 0.0)) for row in group_cases) / len(group_cases),
                "gate_drift_ratio_mean": worst_mean_ratio,
                "gate_drift_ratio_max": worst_repeat_ratio,
                "gate_repeat_span_ratio": cross_repeat_ratio,
                "status": status,
                "updated_epoch": max(float(row.get("updated_epoch", 0.0)) for row in group_cases),
            }
        )
    out.sort(
        key=lambda row: (
            -float(row.get("updated_epoch", 0.0)),
            str(row.get("case", "")),
            str(row.get("label", "")),
        )
    )
    if limit is None:
        return out
    return out[:limit]


def build_unpromotable_seed_family_labels(
    stage_cases: list[dict[str, object]],
    stage_obs: list[dict[str, object]],
) -> set[str]:
    blocked: set[str] = set()
    for row in build_seed_family_aggregate_rows(stage_cases, stage_obs, frontier_cases=None, limit=None):
        if str(row.get("status", "")) != "stable_window":
            blocked.add(str(row.get("label", "")))
    return blocked


def render_trend_plot(rows: list[dict[str, object]], observable: str, xkey: str, output_path: Path) -> None:
    obs_rows = [row for row in rows if row["observable"] == observable]
    grouped: dict[str, list[dict[str, object]]] = defaultdict(list)
    for row in obs_rows:
        grouped[str(row["case"])].append(row)
    fig, ax = plt.subplots(figsize=(7.0, 4.5))
    for case, items in sorted(grouped.items()):
        items.sort(key=lambda row: float(row[xkey]))
        ax.errorbar(
            [float(row[xkey]) for row in items],
            [float(row["mean"]) for row in items],
            yerr=[float(row["stderr"]) for row in items],
            marker="o",
            linewidth=1.5,
            capsize=3,
            label=case,
        )
    ax.set_xlabel(xkey)
    ax.set_ylabel(observable)
    ax.set_title(f"{observable} vs {xkey}")
    ax.grid(alpha=0.25)
    if len(grouped) > 1:
        ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(output_path, dpi=180)
    plt.close(fig)


def render_case_trend_plot(
    rows: list[dict[str, object]],
    case: str,
    observable: str,
    xkey: str,
    output_path: Path,
) -> None:
    obs_rows = [row for row in rows if row["observable"] == observable and str(row["case"]) == case]
    if not obs_rows:
        return
    obs_rows.sort(key=lambda row: float(row[xkey]))
    fig, ax = plt.subplots(figsize=(6.8, 4.2))
    ax.errorbar(
        [float(row[xkey]) for row in obs_rows],
        [float(row["mean"]) for row in obs_rows],
        yerr=[float(row["stderr"]) for row in obs_rows],
        marker="o",
        linewidth=1.6,
        capsize=3,
    )
    ax.set_xlabel(xkey)
    ax.set_ylabel(observable)
    ax.set_title(f"{case}: {observable} vs {xkey}")
    ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(output_path, dpi=180)
    plt.close(fig)


def render_case_relative_trend_plot(
    rows: list[dict[str, object]],
    case: str,
    observable: str,
    xkey: str,
    output_path: Path,
) -> None:
    obs_rows = [row for row in rows if row["observable"] == observable and str(row["case"]) == case]
    if not obs_rows:
        return
    obs_rows.sort(key=lambda row: float(row[xkey]))
    baseline = float(obs_rows[0]["mean"])
    if baseline == 0.0:
        return
    fig, ax = plt.subplots(figsize=(6.8, 4.2))
    xvals = [float(row[xkey]) for row in obs_rows]
    yvals = [(float(row["mean"]) - baseline) / baseline for row in obs_rows]
    yerrs = [float(row["stderr"]) / abs(baseline) for row in obs_rows]
    ax.errorbar(
        xvals,
        yvals,
        yerr=yerrs,
        marker="o",
        linewidth=1.6,
        capsize=3,
    )
    ax.axhline(0.0, color="black", linewidth=0.8, alpha=0.5)
    ax.set_xlabel(xkey)
    ax.set_ylabel(f"relative change in {observable}")
    ax.set_title(f"{case}: relative {observable} vs {xkey}")
    ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(output_path, dpi=180)
    plt.close(fig)


def render_grouped_scan_plot(
    rows: list[dict[str, object]],
    observable: str,
    xkey: str,
    group_keys: tuple[str, ...],
    output_path: Path,
) -> None:
    obs_rows = [row for row in rows if row["observable"] == observable]
    grouped: dict[str, list[dict[str, object]]] = defaultdict(list)
    for row in obs_rows:
        label_parts: list[str] = []
        for key in group_keys:
            value = row[key]
            if key == "Lx":
                label_parts.append(f"L={int(value)}")
            elif key == "Nbos":
                label_parts.append(f"Nbos={value:.0e}")
            elif key == "U2":
                label_parts.append(f"U2={value:g}")
            else:
                label_parts.append(f"{key}={value}")
        grouped[", ".join(label_parts)].append(row)
    if not grouped:
        return
    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    for label, items in sorted(grouped.items()):
        items.sort(key=lambda row: float(row[xkey]))
        ax.errorbar(
            [float(row[xkey]) for row in items],
            [float(row["mean"]) for row in items],
            yerr=[float(row["stderr"]) for row in items],
            marker="o",
            linewidth=1.5,
            capsize=3,
            label=label,
        )
    if all(float(row[xkey]) > 0.0 for row in obs_rows):
        ax.set_xscale("log")
    ax.set_xlabel(xkey)
    ax.set_ylabel(observable)
    ax.set_title(f"{observable} vs {xkey}")
    ax.grid(alpha=0.25)
    if len(grouped) > 1:
        ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(output_path, dpi=180)
    plt.close(fig)


def render_trace_plot(
    sample_rows: list[dict[str, object]],
    case: str,
    observable: str,
    output_path: Path,
    allowed_labels: set[str] | None = None,
) -> None:
    def compact_trace_label(raw_label: str) -> str:
        label = raw_label.strip()
        if "_stage_" in label:
            label = label.split("_stage_", 1)[1]
        label = label.replace("seedfamily", "sf")
        label = label.replace("seed", "s")
        label = label.replace("_probe", "")
        return label

    rows = [
        row for row in sample_rows
        if row["case"] == case
        and row["observable"] == observable
        and int(row["repeat"]) == 0
        and (allowed_labels is None or str(row["label"]) in allowed_labels)
    ]
    grouped: dict[str, list[dict[str, object]]] = defaultdict(list)
    for row in rows:
        group_key = str(row["label"]) if str(row["label"]).strip() else str(row["stage_label"])
        grouped[group_key].append(row)
    if not grouped:
        return
    if len(grouped) > 8:
        ranked_labels = sorted(
            grouped,
            key=lambda key: (
                max(int(row["sample_index"]) for row in grouped[key]),
                max(int(row["thermal_cut"]) for row in grouped[key]),
                max(int(row["warm"]) for row in grouped[key]),
            ),
            reverse=True,
        )[:8]
        grouped = {label: grouped[label] for label in ranked_labels}
    fig, ax = plt.subplots(figsize=(9.2, 5.6))
    for stage_label, items in sorted(grouped.items()):
        items.sort(key=lambda row: int(row["sample_index"]))
        first = items[0]
        legend_label = f"{compact_trace_label(stage_label)} [w={int(first['warm'])}, c={int(first['thermal_cut'])}]"
        line = ax.plot(
            [int(row["sample_index"]) for row in items],
            [float(row["value"]) for row in items],
            linewidth=1.2,
            label=legend_label,
        )[0]
        post_rows = [row for row in items if int(row["post_thermal"]) == 1]
        if post_rows:
            cut_index = min(int(row["sample_index"]) for row in post_rows)
            ax.axvline(cut_index, color=line.get_color(), linestyle="--", linewidth=0.9, alpha=0.45)
    ax.set_xlabel("sample index")
    ax.set_ylabel(observable)
    ax.grid(alpha=0.25)
    legend_ncol = 1
    if len(grouped) > 4:
        legend_ncol = 2
    if len(grouped) > 8:
        legend_ncol = 3
    ax.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.16),
        fontsize=6.5,
        borderaxespad=0.0,
        ncol=legend_ncol,
        frameon=False,
        columnspacing=1.0,
        handlelength=2.2,
    )
    fig.tight_layout(rect=(0.0, 0.08, 1.0, 1.0))
    fig.savefig(output_path, dpi=180, bbox_inches="tight")
    plt.close(fig)


def render_recommended_plot(rows: list[dict[str, object]], metric: str, xkey: str, output_path: Path) -> None:
    rows = [row for row in rows if int(row.get("recommended_viable", 1)) == 1]
    if not rows:
        return
    grouped: dict[str, list[dict[str, object]]] = defaultdict(list)
    for row in rows:
        grouped[str(row["case"])].append(row)
    fig, ax = plt.subplots(figsize=(7.0, 4.5))
    for case, items in sorted(grouped.items()):
        items.sort(key=lambda row: float(row[xkey]))
        ax.plot(
            [float(row[xkey]) for row in items],
            [float(row[metric]) for row in items],
            marker="o",
            linewidth=1.5,
            label=case,
        )
    ax.set_xlabel(xkey)
    ax.set_ylabel(metric)
    ax.set_title(f"recommended {metric} vs {xkey}")
    ax.grid(alpha=0.25)
    if len(grouped) > 1:
        ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(output_path, dpi=180)
    plt.close(fig)


def select_representative_stage_rows(
    stage_cases: list[dict[str, object]],
    stage_obs: list[dict[str, object]],
    stable_only: bool = False,
) -> list[dict[str, object]]:
    blocked_seed_families = build_unpromotable_seed_family_labels(stage_cases, stage_obs)
    best_by_key: dict[tuple[str, float, float], dict[str, object]] = {}
    for row in stage_cases:
        if stable_only and str(row.get("status", "")) != "stable_window":
            continue
        completed = int(row.get("completed_repeats", 0))
        requested = int(row.get("requested_repeats", completed))
        if (
            completed == 1
            and requested == 1
            and "_seed" in str(row.get("label", ""))
            and seed_family_label(str(row.get("label", ""))) in blocked_seed_families
        ):
            continue
        key = (str(row["case"]), float(row["beta"]), float(row["dtau"]))
        current = best_by_key.get(key)
        candidate_score = (
            STATUS_RANK.get(str(row["status"]), 99),
            0 if completed >= 2 else 1,
            int(row["missing_repeats"]),
            -completed,
            -requested,
            float(row["gate_drift_ratio_max"]),
            float(row["gate_repeat_span_ratio"]),
            -float(row["post_thermal_samples_mean"]),
            str(row["label"]),
        )
        if current is None:
            best_by_key[key] = row
            continue
        current_completed = int(current.get("completed_repeats", 0))
        current_requested = int(current.get("requested_repeats", current_completed))
        current_score = (
            STATUS_RANK.get(str(current["status"]), 99),
            0 if current_completed >= 2 else 1,
            int(current["missing_repeats"]),
            -current_completed,
            -current_requested,
            float(current["gate_drift_ratio_max"]),
            float(current["gate_repeat_span_ratio"]),
            -float(current["post_thermal_samples_mean"]),
            str(current["label"]),
        )
        if candidate_score < current_score:
            best_by_key[key] = row
    keep_labels = {str(row["label"]) for row in best_by_key.values()}
    return [row for row in stage_obs if str(row["label"]) in keep_labels]


def select_representative_stage_cases(
    stage_cases: list[dict[str, object]],
    stage_obs: list[dict[str, object]],
    stable_only: bool = False,
) -> list[dict[str, object]]:
    blocked_seed_families = build_unpromotable_seed_family_labels(stage_cases, stage_obs)
    best_by_case: dict[str, dict[str, object]] = {}
    for row in stage_cases:
        if stable_only and str(row.get("status", "")) != "stable_window":
            continue
        completed = int(row.get("completed_repeats", 0))
        requested = int(row.get("requested_repeats", completed))
        if (
            completed == 1
            and requested == 1
            and "_seed" in str(row.get("label", ""))
            and seed_family_label(str(row.get("label", ""))) in blocked_seed_families
        ):
            continue
        key = str(row["case"])
        current = best_by_case.get(key)
        candidate_score = (
            STATUS_RANK.get(str(row["status"]), 99),
            0 if completed >= 2 else 1,
            int(row["missing_repeats"]),
            -completed,
            -requested,
            float(row["gate_drift_ratio_max"]),
            float(row["gate_repeat_span_ratio"]),
            -float(row["post_thermal_samples_mean"]),
            -float(row["beta"]),
            float(row["dtau"]),
            str(row["label"]),
        )
        if current is None:
            best_by_case[key] = row
            continue
        current_completed = int(current.get("completed_repeats", 0))
        current_requested = int(current.get("requested_repeats", current_completed))
        current_score = (
            STATUS_RANK.get(str(current["status"]), 99),
            0 if current_completed >= 2 else 1,
            int(current["missing_repeats"]),
            -current_completed,
            -current_requested,
            float(current["gate_drift_ratio_max"]),
            float(current["gate_repeat_span_ratio"]),
            -float(current["post_thermal_samples_mean"]),
            -float(current["beta"]),
            float(current["dtau"]),
            str(current["label"]),
        )
        if candidate_score < current_score:
            best_by_case[key] = row
    return sorted(best_by_case.values(), key=case_sort_key)


def is_formally_resolved_stage(row: dict[str, object]) -> bool:
    completed = int(row.get("completed_repeats", 0))
    requested = int(row.get("requested_repeats", completed))
    return str(row.get("status", "")) == "stable_window" and completed >= requested and completed >= 2


def build_frontier_cases(
    representative_stage_cases: list[dict[str, object]],
    tune_recommended: list[dict[str, object]],
    live_reports: list[dict[str, str]],
) -> set[str]:
    frontier_cases = {
        str(row.get("case", "")).strip()
        for row in live_reports
        if str(row.get("case", "")).strip()
    }
    representative_by_case = {str(row.get("case", "")): row for row in representative_stage_cases}
    for row in representative_stage_cases:
        if not is_formally_resolved_stage(row):
            frontier_cases.add(str(row.get("case", "")).strip())
    for row in tune_recommended:
        case = str(row.get("case", "")).strip()
        if not case:
            continue
        representative = representative_by_case.get(case)
        if representative is None or not is_formally_resolved_stage(representative):
            frontier_cases.add(case)
    frontier_cases.discard("")
    return frontier_cases


def build_case_convergence_rows(
    stage_cases: list[dict[str, object]],
    stage_obs: list[dict[str, object]],
    stable_only: bool = False,
) -> list[dict[str, object]]:
    representative_obs = select_representative_stage_rows(stage_cases, stage_obs, stable_only=stable_only)
    case_meta: dict[str, dict[str, object]] = {}
    for row in stage_cases:
        case = str(row["case"])
        current = case_meta.get(case)
        if current is None:
            case_meta[case] = {
                "Lx": row["Lx"],
                "Ly": row["Ly"],
                "Nbos": row["Nbos"],
                "U2": row["U2"],
                "beta_min": float(row["beta"]),
                "beta_max": float(row["beta"]),
                "dtau_min": float(row["dtau"]),
                "dtau_max": float(row["dtau"]),
            }
            continue
        current["beta_min"] = min(float(current["beta_min"]), float(row["beta"]))
        current["beta_max"] = max(float(current["beta_max"]), float(row["beta"]))
        current["dtau_min"] = min(float(current["dtau_min"]), float(row["dtau"]))
        current["dtau_max"] = max(float(current["dtau_max"]), float(row["dtau"]))
    out: list[dict[str, object]] = []
    for case in sorted({str(row["case"]) for row in representative_obs}):
        case_rows = [row for row in representative_obs if str(row["case"]) == case and row["observable"] in TREND_OBSERVABLES]
        for observable in TREND_OBSERVABLES:
            obs_rows = [row for row in case_rows if row["observable"] == observable]
            if not obs_rows:
                continue
            obs_rows.sort(key=lambda row: (float(row["beta"]), float(row["dtau"]), str(row["label"])))
            first = obs_rows[0]
            last = obs_rows[-1]
            means = [float(row["mean"]) for row in obs_rows]
            rel_spread = 0.0
            if means and means[0] != 0.0:
                rel_spread = (max(means) - min(means)) / abs(means[0])
            rel_last = 0.0
            if float(first["mean"]) != 0.0:
                rel_last = (float(last["mean"]) - float(first["mean"])) / abs(float(first["mean"]))
            meta = case_meta.get(case, {})
            out.append(
                {
                    "case": case,
                    "Lx": meta.get("Lx", ""),
                    "Ly": meta.get("Ly", ""),
                    "Nbos": meta.get("Nbos", ""),
                    "U2": meta.get("U2", ""),
                    "observable": observable,
                    "n_points": len(obs_rows),
                    "beta_min": meta.get("beta_min", float(first["beta"])),
                    "beta_max": meta.get("beta_max", float(last["beta"])),
                    "dtau_min": meta.get("dtau_min", min(float(item["dtau"]) for item in obs_rows)),
                    "dtau_max": meta.get("dtau_max", max(float(item["dtau"]) for item in obs_rows)),
                    "first_label": first["label"],
                    "last_label": last["label"],
                    "first_mean": float(first["mean"]),
                    "last_mean": float(last["mean"]),
                    "max_mean": max(means),
                    "min_mean": min(means),
                    "rel_spread": rel_spread,
                    "rel_last_minus_first": rel_last,
                }
            )
    return out


def build_l6_conclusion_rows(
    representative_stage_cases: list[dict[str, object]],
    convergence_rows: list[dict[str, object]],
) -> list[dict[str, object]]:
    convergence_map = {
        (str(row["case"]), str(row["observable"])): row
        for row in convergence_rows
    }

    def build_note(row: dict[str, object]) -> str:
        case = str(row["case"])
        nbos = float(row["Nbos"])
        u2 = float(row["U2"])
        square_row = convergence_map.get((case, "squareOcc"))
        ipr_row = convergence_map.get((case, "IPR"))
        if nbos == 1.0e3 and u2 == 1.0 and square_row and ipr_row:
            return (
                "Projector dependence is already weak: "
                f"squareOcc rel spread={float(square_row['rel_spread']):.2e}, "
                f"IPR rel spread={float(ipr_row['rel_spread']):.2e}."
            )
        if nbos == 1.0e4 and u2 <= 1.0e2:
            return "Scalar/uniform-only geometry is enough; no shell-map or hybrid local sweeps were needed."
        if nbos == 1.0e4 and u2 == 3.0e2:
            return "Useful bridge rung before U2=1000, but still only partially replicated."
        if nbos == 1.0e4 and u2 == 1.0e3:
            return "First hard point where shell-map preconditioning, jitter, and hybrid local sweeps become necessary."
        if nbos == 1.0e5 and u2 == 1.0e3:
            return "Resolved L=6 production winner; promote this geometry to larger L."
        return "Current useful representative point."

    out: list[dict[str, object]] = []
    for row in representative_stage_cases:
        if int(row.get("Lx", 0)) != 6:
            continue
        shell_map = str(row.get("hmc_mass_spatial_shell_map", "")).strip()
        geometry_parts = [f"m={float(row['hmc_mass']):g}"]
        if float(row.get("hmc_mass_spatial_uniform", 0.0)) != 0.0:
            geometry_parts.append(f"mu={float(row['hmc_mass_spatial_uniform']):g}")
        if shell_map:
            geometry_parts.append("shell_map=A" if shell_map == "0.125,0.125,0.25,0.25,0.5,0.5" else f"shell_map={shell_map}")
        if int(row.get("hmc_jitter", 0)):
            geometry_parts.append(f"j={int(row['hmc_jitter'])}")
        if int(row.get("hmc_hybrid_local_sweeps", 0)):
            geometry_parts.append(f"hyb{int(row['hmc_hybrid_local_sweeps'])}")
        geometry_parts.append(f"nf={int(row['nfrog'])}")
        geometry_parts.append(f"dt={float(row['hmc_dt']):.6g}")
        out.append(
            {
                "case": row["case"],
                "Nbos": row["Nbos"],
                "U2": row["U2"],
                "geometry": ", ".join(geometry_parts),
                "window": f"{int(row['bins'])}/{int(row['thermal_cut'])}/{int(row['warm'])}",
                "repeats": f"{int(row['completed_repeats'])}/{int(row['requested_repeats'])}",
                "gate_drift_ratio_max": row["gate_drift_ratio_max"],
                "gate_repeat_span_ratio": row["gate_repeat_span_ratio"],
                "ess_per_sec_doubleOcc_mean": row["ess_per_sec_doubleOcc_mean"],
                "status": row["status"],
                "note": build_note(row),
            }
        )
    out.sort(key=lambda row: (float(row["Nbos"]), float(row["U2"])))
    return out


def scan_live_reports(root: Path) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for report_path in sorted(root.glob("*/live_progress/report.md")):
        stage_root = report_path.parent.parent
        if is_quarantined_stage_root(stage_root):
            continue
        case_name = stage_root.name
        pngs = sorted(report_path.parent.glob("live_trace_*.png"))
        stage_json = stage_root / "production_stage.json"
        stage_config_json = stage_root / "stage_config.json"
        live_summary_json = report_path.parent / "summary.json"
        thermal_cut = 0
        live_case = ""
        if stage_json.exists():
            data = json.loads(stage_json.read_text(encoding="utf-8"))
            cases = data.get("cases") or []
            if cases:
                requested = int(cases[0].get("requested_repeats", len(cases[0].get("repeat_runs", []))))
                completed = len(cases[0].get("repeat_runs", []))
                if completed >= requested:
                    continue
            thermal_cut = int(data.get("config_summary", {}).get("thermal_cut", 0))
        elif stage_config_json.exists():
            data = json.loads(stage_config_json.read_text(encoding="utf-8"))
            thermal_cut = int(data.get("thermal_cut", 0))
        elif live_summary_json.exists():
            live_data = json.loads(live_summary_json.read_text(encoding="utf-8"))
            thermal_cut = int(live_data.get("thermal_cut", 0))
        if live_summary_json.exists():
            live_data = json.loads(live_summary_json.read_text(encoding="utf-8"))
            case_keys = list((live_data.get("cases") or {}).keys())
            if case_keys:
                live_case = str(case_keys[0])
        longest_trace, window_mode, square_ratio, ipr_ratio = stage_root_live_gate(stage_root, thermal_cut)
        rows.append(
            {
                "stage_root": str(stage_root.resolve()),
                "label": case_name,
                "case": live_case,
                "trace_path": str(pngs[0].resolve()) if pngs else "",
                "longest_trace": str(longest_trace),
                "window_mode": window_mode,
                "square_ratio": f"{square_ratio:.3f}",
                "ipr_ratio": f"{ipr_ratio:.3f}",
                "updated_epoch": report_path.stat().st_mtime,
            }
        )
    return rows


def scan_active_stage_configs(root: Path) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    now = time.time()
    for cfg_path in sorted(root.glob("*/stage_config.json")):
        stage_root = cfg_path.parent
        if is_quarantined_stage_root(stage_root):
            continue
        activity_epoch = stage_root_activity_epoch(stage_root)
        if activity_epoch <= 0.0 or now - activity_epoch > 18.0 * 3600.0:
            continue
        thermal_cut = int(json.loads(cfg_path.read_text(encoding="utf-8")).get("thermal_cut", 0))
        if stage_root_is_terminated_partial(stage_root, thermal_cut):
            continue
        live_summary = stage_root / "live_progress" / "summary.json"
        if live_summary.exists():
            continue
        stage_json = stage_root / "production_stage.json"
        if stage_json.exists():
            data = json.loads(stage_json.read_text(encoding="utf-8"))
            cases = data.get("cases") or []
            if cases:
                requested = int(cases[0].get("requested_repeats", len(cases[0].get("repeat_runs", []))))
                completed = len(cases[0].get("repeat_runs", []))
                if completed >= requested:
                    continue
        config = json.loads(cfg_path.read_text(encoding="utf-8"))
        l_value = int(str(config.get("l_values", "0")).split(",")[0])
        nbos_value = int(str(config.get("nbos_values", "0")).split(",")[0])
        u2_value = float(str(config.get("u2_values", "0")).split(",")[0])
        measured_bins, progress_phase = stage_root_measurement_progress(stage_root, thermal_cut)
        longest_trace, live_window_mode, square_ratio, ipr_ratio = stage_root_live_gate(stage_root, thermal_cut)
        rows.append(
            {
                "label": stage_root.name,
                "case": f"triangular_L{l_value}_N{nbos_value}_U2_{u2_value:g}",
                "bins": int(config.get("bins", 0)),
                "thermal_cut": thermal_cut,
                "warm": int(config.get("warm", 0)),
                "measured_bins": max(measured_bins, longest_trace),
                "progress_phase": live_window_mode if longest_trace > 0 else progress_phase,
                "square_ratio": square_ratio,
                "ipr_ratio": ipr_ratio,
                "nfrog": int(config.get("hmc_nfrog", 0)),
                "hmc_dt": float(config.get("hmc_dt", 0.0)),
                "hmc_hybrid_local_sweeps": int(config.get("hmc_hybrid_local_sweeps", 0)),
                "updated_epoch": activity_epoch,
            }
        )
    rows.sort(
        key=lambda row: (
            -float(row.get("updated_epoch", 0.0)),
            str(row.get("case", "")),
            str(row.get("label", "")),
        )
    )
    return rows[:16]


def scan_terminated_partial_stage_configs(root: Path) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    now = time.time()
    for cfg_path in sorted(root.glob("*/stage_config.json")):
        stage_root = cfg_path.parent
        if is_quarantined_stage_root(stage_root):
            continue
        activity_epoch = stage_root_activity_epoch(stage_root)
        if activity_epoch <= 0.0 or now - activity_epoch > 36.0 * 3600.0:
            continue
        config = json.loads(cfg_path.read_text(encoding="utf-8"))
        thermal_cut = int(config.get("thermal_cut", 0))
        if not stage_root_is_terminated_partial(stage_root, thermal_cut):
            continue
        stage_json = stage_root / "production_stage.json"
        if stage_json.exists():
            continue
        l_value = int(str(config.get("l_values", "0")).split(",")[0])
        nbos_value = int(str(config.get("nbos_values", "0")).split(",")[0])
        u2_value = float(str(config.get("u2_values", "0")).split(",")[0])
        measured_bins, progress_phase = stage_root_measurement_progress(stage_root, thermal_cut)
        longest_trace, live_window_mode, square_ratio, ipr_ratio = stage_root_live_gate(stage_root, thermal_cut)
        rows.append(
            {
                "label": stage_root.name,
                "case": f"triangular_L{l_value}_N{nbos_value}_U2_{u2_value:g}",
                "bins": int(config.get("bins", 0)),
                "thermal_cut": thermal_cut,
                "warm": int(config.get("warm", 0)),
                "measured_bins": max(measured_bins, longest_trace),
                "progress_phase": live_window_mode if longest_trace > 0 else progress_phase,
                "square_ratio": square_ratio,
                "ipr_ratio": ipr_ratio,
                "nfrog": int(config.get("hmc_nfrog", 0)),
                "hmc_dt": float(config.get("hmc_dt", 0.0)),
                "hmc_hybrid_local_sweeps": int(config.get("hmc_hybrid_local_sweeps", 0)),
                "updated_epoch": activity_epoch,
            }
        )
    rows.sort(
        key=lambda row: (
            parse_tune_case_name(str(row.get("case", ""))),
            -float(row.get("updated_epoch", 0.0)),
            str(row.get("label", "")),
        )
    )
    return rows[:16]


def scan_active_tune_jobs(root: Path) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    now = time.time()
    for tune_root in sorted(root.glob("*_tune_*")):
        if not tune_root.is_dir():
            continue
        activity_epoch = tune_root_activity_epoch(tune_root)
        if activity_epoch <= 0.0 or now - activity_epoch > 18.0 * 3600.0:
            continue
        run_dirs = tune_run_dirs(tune_root)
        if not run_dirs:
            continue
        requested_repeats, collected_repeats = load_tune_requested_and_collected(tune_root)
        measured_bins = 0
        completed_repeats = 0
        latest_run = run_dirs[0]
        latest_run_epoch = 0.0
        for run_dir in run_dirs:
            run_epoch = 0.0
            for name in ("info.txt", "output.log", "squareOcc", "IPR", "doubleOcc"):
                path = run_dir / name
                if path.exists():
                    run_epoch = max(run_epoch, path.stat().st_mtime)
            if run_epoch >= latest_run_epoch:
                latest_run_epoch = run_epoch
                latest_run = run_dir
            for name in ("squareOcc", "IPR", "doubleOcc"):
                measured_bins = max(measured_bins, count_nonempty_lines(run_dir / name))
            info_text = (run_dir / "info.txt").read_text(encoding="utf-8", errors="ignore") if (run_dir / "info.txt").exists() else ""
            normalized_info = info_text.replace("Tot_CPU_time", "Tot CPU time")
            if "Tot CPU time" in normalized_info and "Accept_HMC" in normalized_info:
                completed_repeats += 1
        if requested_repeats > 0 and collected_repeats >= requested_repeats and completed_repeats >= requested_repeats:
            continue
        case_name = latest_run.parents[1].name
        l_value, nbos_value, u2_value = parse_tune_case_name(case_name)
        info_path = latest_run / "info.txt"
        nfrog = parse_info_int(info_path, "Leapfrog steps")
        hmc_dt = parse_info_float(info_path, "Leapfrog step size")
        point_name = latest_run.parent.name
        if nfrog > 0 and hmc_dt > 0.0:
            point_name = f"nf{nfrog}_dt{hmc_dt:.6g}"
        rows.append(
            {
                "label": tune_root.name,
                "case": case_name,
                "Lx": l_value,
                "Nbos": nbos_value,
                "U2": u2_value,
                "point": point_name,
                "completed_repeats": completed_repeats,
                "started_repeats": len(run_dirs),
                "measured_bins": measured_bins,
                "nfrog": nfrog,
                "hmc_dt": hmc_dt,
                "hmc_hybrid_local_sweeps": parse_info_int(info_path, "Hybrid local sweeps per HMC step"),
                "updated_epoch": activity_epoch,
            }
        )
    rows.sort(
        key=lambda row: (
            -float(row.get("updated_epoch", 0.0)),
            int(row.get("Lx", 0)),
            float(row.get("Nbos", 0.0)),
            float(row.get("U2", 0.0)),
            str(row.get("label", "")),
        )
    )
    return rows[:16]


def select_best_live_reports(live_reports: list[dict[str, str]]) -> list[dict[str, str]]:
    window_rank = {"post-cut": 0, "mixed": 0, "pre-cut": 1}
    best_by_case: dict[str, dict[str, str]] = {}
    for row in live_reports:
        case = str(row.get("case", "")).strip()
        if not case:
            continue
        current = best_by_case.get(case)
        candidate_score = (
            window_rank.get(str(row.get("window_mode", "")), 3),
            max(float(row.get("square_ratio", 0.0)), float(row.get("ipr_ratio", 0.0))),
            -int(float(row.get("longest_trace", 0))),
            str(row.get("label", "")),
        )
        if current is None:
            best_by_case[case] = row
            continue
        current_score = (
            window_rank.get(str(current.get("window_mode", "")), 3),
            max(float(current.get("square_ratio", 0.0)), float(current.get("ipr_ratio", 0.0))),
            -int(float(current.get("longest_trace", 0))),
            str(current.get("label", "")),
        )
        if candidate_score < current_score:
            best_by_case[case] = row
    return [best_by_case[key] for key in sorted(best_by_case)]


def write_report(
    output_dir: Path,
    stage_cases: list[dict[str, object]],
    stage_obs: list[dict[str, object]],
    stage_samples: list[dict[str, object]],
    tune_recommended: list[dict[str, object]],
    convergence_rows: list[dict[str, object]],
    live_reports: list[dict[str, str]],
    active_stage_configs: list[dict[str, object]],
    active_tune_jobs: list[dict[str, object]],
) -> None:
    def fill_hmc_defaults(row: dict[str, object]) -> dict[str, object]:
        row.setdefault("hmc_jitter", 0)
        row.setdefault("hmc_mass_spatial_uniform", 0.0)
        row.setdefault("hmc_mass_spatial_lowk", 0.0)
        row.setdefault("hmc_mass_spatial_lowk_shells", 3)
        row.setdefault("hmc_mass_spatial_midk", 0.0)
        row.setdefault("hmc_mass_spatial_midk_shells", 0)
        row.setdefault("hmc_mass_spatial_shell1", 0.0)
        row.setdefault("hmc_mass_spatial_shell2", 0.0)
        row.setdefault("hmc_mass_spatial_shell_map", "")
        row.setdefault("hmc_hybrid_local_sweeps", 0)
        return row

    all_representative_stage_cases = select_representative_stage_cases(stage_cases, stage_obs)
    representative_stage_cases = select_representative_stage_cases(stage_cases, stage_obs, stable_only=True)
    l6_conclusion_rows = build_l6_conclusion_rows(representative_stage_cases, convergence_rows)
    representative_by_case = {str(row["case"]): row for row in all_representative_stage_cases}
    frontier_cases = build_frontier_cases(all_representative_stage_cases, tune_recommended, live_reports)
    frontier_active_stage_configs = [
        row for row in active_stage_configs
        if str(row.get("case", "")).strip() in frontier_cases
    ]
    terminated_partial_stage_configs = scan_terminated_partial_stage_configs(output_dir.parent)
    active_branch_rows = build_active_branch_rows(active_stage_configs, frontier_cases)
    terminated_partial_branch_rows = build_active_branch_rows(terminated_partial_stage_configs, frontier_cases)
    filtered_live_reports: list[dict[str, str]] = []
    for row in live_reports:
        case = str(row.get("case", "")).strip()
        representative = representative_by_case.get(case)
        if representative is None:
            filtered_live_reports.append(row)
            continue
        rep_completed = int(representative.get("completed_repeats", 0))
        rep_requested = int(representative.get("requested_repeats", rep_completed))
        if rep_completed < 2 or rep_requested < 2:
            filtered_live_reports.append(row)
            continue
        if str(representative.get("status", "")) != "stable_window":
            filtered_live_reports.append(row)
            continue
        live_ratio = max(float(row.get("square_ratio", 0.0)), float(row.get("ipr_ratio", 0.0)))
        rep_ratio = float(representative.get("gate_drift_ratio_max", 0.0))
        if live_ratio <= rep_ratio:
            filtered_live_reports.append(row)
    recent_live_reports = sorted(filtered_live_reports, key=lambda row: float(row.get("updated_epoch", 0.0)), reverse=True)
    if recent_live_reports:
        latest_epoch = float(recent_live_reports[0].get("updated_epoch", 0.0))
        recent_live_reports = [
            row for row in recent_live_reports
        if latest_epoch - float(row.get("updated_epoch", 0.0)) <= 12.0 * 3600.0
        ] or recent_live_reports[:6]
        recent_live_reports = recent_live_reports[:4]
    recent_partial_stages = select_recent_partial_stage_rows(stage_cases, frontier_cases)
    recent_completed_frontier = select_recent_completed_frontier_rows(
        stage_cases, all_representative_stage_cases, frontier_cases
    )
    seed_family_aggregates = build_seed_family_aggregate_rows(stage_cases, stage_obs, frontier_cases)
    frontier_trace_labels_by_case: dict[str, set[str]] = defaultdict(set)
    for row in recent_completed_frontier:
        case = str(row.get("case", "")).strip()
        label = str(row.get("label", "")).strip()
        if case and label:
            frontier_trace_labels_by_case[case].add(label)
    for row in recent_partial_stages:
        case = str(row.get("case", "")).strip()
        label = str(row.get("label", "")).strip()
        if case and label:
            frontier_trace_labels_by_case[case].add(label)
    for row in all_representative_stage_cases:
        case = str(row.get("case", "")).strip()
        if case not in frontier_cases:
            continue
        label = str(row.get("label", "")).strip()
        if label:
            frontier_trace_labels_by_case[case].add(label)
    active_tune_cases = {
        str(row.get("case", "")).strip()
        for row in frontier_active_stage_configs
        if str(row.get("case", "")).strip()
    }
    active_tune_cases.update(
        str(row.get("case", "")).strip()
        for row in active_tune_jobs
        if str(row.get("case", "")).strip()
    )
    active_tune_cases.update(
        str(row.get("case", "")).strip()
        for row in live_reports
        if str(row.get("case", "")).strip()
    )
    for row in tune_recommended:
        case = str(row.get("case", "")).strip()
        if case and case not in representative_by_case:
            active_tune_cases.add(case)
    for case, representative in representative_by_case.items():
        if str(representative.get("status", "")) != "stable_window":
            active_tune_cases.add(case)
    staged_hmc_signatures = {
        hmc_signature(row)
        for row in stage_cases
        if int(row.get("completed_repeats", 0)) >= 1
    }
    active_tune_rows = [
        row for row in tune_recommended
        if hmc_signature(row) not in staged_hmc_signatures
    ]
    recent_tunes = select_recent_tune_rows(active_tune_rows, active_tune_cases)
    focus_cases = select_focus_cases(representative_stage_cases, convergence_rows)
    lines = [
        "# HMC Production Overview",
        "",
        "This is the unified entry point for the current `data/triangular_hmc_production/` campaign.",
        "It merges stage and tune summaries so the production ladder can be reviewed from one report.",
        "Short traces can look stable before a late slow-mode drift becomes visible, so always read the `samples/post` coverage before trusting a stage.",
        "The dashed marker in each trace is only the configured `thermal_cut`; it is not an inferred optimal cut.",
        "Each overlaid trace belongs to an independent stage run at the same physics point, not to a single continued Markov chain.",
    ]
    if frontier_cases:
        lines.extend(
            [
                "",
                "## Frontier Focus",
                "",
                "This is the main place to read the current unresolved frontier blocker(s), especially the live `L=8` production port.",
                "Read this section first when a case is still being promoted and the useful stable representative does not yet exist.",
            ]
        )
        frontier_case_list: list[str] = []
        for case in sorted(frontier_cases, key=parse_tune_case_name):
            has_seed_rows = any(str(row.get("case", "")) == case for row in seed_family_aggregates)
            has_terminated_rows = any(str(row.get("case", "")) == case for row in terminated_partial_branch_rows)
            has_active_rows = any(str(row.get("case", "")) == case for row in active_branch_rows)
            has_tune_rows = any(str(row.get("case", "")) == case for row in recent_tunes)
            has_active_tune_rows = any(str(row.get("case", "")) == case for row in active_tune_jobs)
            if has_seed_rows or has_terminated_rows or has_active_rows or has_tune_rows or has_active_tune_rows:
                frontier_case_list.append(case)
        for case in frontier_case_list:
            case_seed_rows = [row for row in seed_family_aggregates if str(row.get("case", "")) == case]
            case_terminated_rows = [row for row in terminated_partial_branch_rows if str(row.get("case", "")) == case]
            case_active_rows = [row for row in active_branch_rows if str(row.get("case", "")) == case]
            case_tune_rows = [row for row in recent_tunes if str(row.get("case", "")) == case]
            case_active_tune_rows = [row for row in active_tune_jobs if str(row.get("case", "")) == case]
            case_tag = safe_tag(case)
            frontier_trace_path = output_dir / f"frontier_trace_{case_tag}_IPR.png"
            frontier_trace_labels = frontier_trace_labels_by_case.get(case)
            if frontier_trace_labels:
                render_trace_plot(
                    stage_samples,
                    case,
                    "IPR",
                    frontier_trace_path,
                    frontier_trace_labels,
                )
            lines.extend(
                [
                    "",
                    f"### Frontier Case: {case}",
                    "",
                ]
            )
            if case_seed_rows:
                lines.extend(
                    [
                        "Collected branch verdicts:",
                        "",
                        "| branch | seeds | bins | cut | warm | nfrog | dt | hybrid_local | mean drift | worst drift | cross-seed span | status |",
                        "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |",
                    ]
                )
                for row in case_seed_rows:
                    lines.append(
                        "| {label} | {repeats} | {bins} | {thermal_cut} | {warm} | {nfrog} | {hmc_dt:.6g} | {hmc_hybrid_local_sweeps} | {gate_drift_ratio_mean:.3f} | {gate_drift_ratio_max:.3f} | {gate_repeat_span_ratio:.3f} | {status} |".format(
                            **row
                        )
                    )
            exhausted_seed_case = (
                bool(case_seed_rows)
                and not case_terminated_rows
                and not case_active_rows
                and all(str(row.get("status", "")) == "strong_drift" for row in case_seed_rows)
            )
            latest_seed_epoch = max((float(row.get("updated_epoch", 0.0)) for row in case_seed_rows), default=0.0)
            latest_tune_epoch = max((float(row.get("updated_epoch", 0.0)) for row in case_tune_rows), default=0.0)
            if exhausted_seed_case:
                if case_active_rows:
                    blocker_text = (
                        "The imported same-geometry seed-family bracket is exhausted. "
                        "The frontier has already moved to a geometry-retuned retained-window branch; "
                        "judge promotability from the active branch rows below."
                    )
                elif case_active_tune_rows:
                    blocker_text = (
                        "The imported same-geometry seed-family bracket is exhausted. "
                        "The geometry-level retune is already active in the tune jobs below; "
                        "do not reopen more same-geometry stage families first."
                    )
                elif latest_tune_epoch > latest_seed_epoch:
                    blocker_text = (
                        "The imported same-geometry seed-family bracket is exhausted. "
                        "The geometry-level retune has already collected and the current tune leads below "
                        "are now the ranking input for the next retained-window promotion."
                    )
                else:
                    blocker_text = (
                        "The collected seed-family bracket at the current staged geometry is exhausted with no survivor. "
                        "The next required action is a geometry-level retune, not deeper staging of the same exhausted family set."
                    )
                lines.extend(
                    [
                        "",
                        "Current blocker:",
                        "",
                        blocker_text,
                    ]
                )
            if case_terminated_rows:
                lines.extend(
                    [
                        "",
                        "Recent terminated partial branches:",
                        "",
                        "| branch | roots | bins | cut | warm | measured bins | phase | nfrog | dt | hybrid_local | squareOcc drift/span | IPR drift/span | status |",
                        "| --- | ---: | ---: | ---: | ---: | --- | --- | ---: | ---: | ---: | ---: | ---: | --- |",
                    ]
                )
                for row in case_terminated_rows:
                    measured = (
                        f"{int(row['measured_bins_min'])}"
                        if int(row["measured_bins_min"]) == int(row["measured_bins_max"])
                        else f"{int(row['measured_bins_min'])}-{int(row['measured_bins_max'])}"
                    )
                    lines.append(
                        f"| {row['label']} | {row['roots']} | {row['bins']} | {row['thermal_cut']} | {row['warm']} | {measured} | {row['progress_phase']} | {row['nfrog']} | {row['hmc_dt']:.6g} | {row['hmc_hybrid_local_sweeps']} | {row['square_ratio_max']:.3f} | {row['ipr_ratio_max']:.3f} | timeout_partial |"
                    )
            if case_active_rows:
                lines.extend(
                    [
                        "",
                        "Active running branches:",
                        "",
                        "| branch | roots | bins | cut | warm | measured bins | phase | nfrog | dt | hybrid_local | squareOcc drift/span | IPR drift/span |",
                        "| --- | ---: | ---: | ---: | ---: | --- | --- | ---: | ---: | ---: | ---: | ---: |",
                    ]
                )
                for row in case_active_rows:
                    measured = (
                        f"{int(row['measured_bins_min'])}"
                        if int(row["measured_bins_min"]) == int(row["measured_bins_max"])
                        else f"{int(row['measured_bins_min'])}-{int(row['measured_bins_max'])}"
                    )
                    lines.append(
                        f"| {row['label']} | {row['roots']} | {row['bins']} | {row['thermal_cut']} | {row['warm']} | {measured} | {row['progress_phase']} | {row['nfrog']} | {row['hmc_dt']:.6g} | {row['hmc_hybrid_local_sweeps']} | {row['square_ratio_max']:.3f} | {row['ipr_ratio_max']:.3f} |"
                    )
            show_case_tune_rows = bool(case_tune_rows) and (
                not exhausted_seed_case or latest_tune_epoch > latest_seed_epoch
            )
            if show_case_tune_rows:
                lines.extend(
                    [
                        "",
                        "Current tune leads:",
                        "",
                        "| label | nfrog | dt | hybrid_local | acceptance | tau_int(doubleOcc) | ESS/sec | DeltaH_abs_max |",
                        "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
                    ]
                )
                for row in case_tune_rows:
                    lines.append(
                        "| {label} | {nfrog} | {hmc_dt:.6g} | {hmc_hybrid_local_sweeps} | {acceptance_mean:.3f} | {tau_int_doubleOcc_mean:.3f} | {ess_per_sec_doubleOcc_mean:.3f} | {hmc_deltaH_abs_max:.3f} |".format(
                            **row
                        )
                    )
            if case_active_tune_rows:
                lines.extend(
                    [
                        "",
                        "Active running tune jobs:",
                        "",
                        "| label | point | completed reps | started reps | measured bins | nfrog | dt | hybrid_local |",
                        "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |",
                    ]
                )
                for row in case_active_tune_rows:
                    lines.append(
                        "| {label} | {point} | {completed_repeats} | {started_repeats} | {measured_bins} | {nfrog} | {hmc_dt:.6g} | {hmc_hybrid_local_sweeps} |".format(
                            **row
                        )
                    )
            if frontier_trace_path.exists():
                lines.extend(
                    [
                        "",
                        "Frontier IPR sample-index trajectory:",
                        "",
                        "This panel keeps only the most recent collected frontier branches for this unresolved case, so stale resolved traces are excluded.",
                        "",
                        f"![{case} frontier IPR trace](frontier_trace_{case_tag}_IPR.png)",
                    ]
                )
    lines.extend(
        [
            "",
            "## Current Representative Stage Per Case",
            "",
            "This table keeps only useful `stable_window` representatives for each fixed `(L, Nbos, U2)` case.",
            "The selection prefers healthier retained-window behavior first, then lower cross-repeat mismatch, then deeper retained windows.",
            "Single-seed probe roots that already belong to a failed seed-family branch are excluded here.",
            "If an unresolved frontier case is absent from this table, use `Frontier Focus`, `Collected Seed-Family Verdicts`, and `Active Running Stage Jobs` below to judge promotability.",
            "",
            "| case | representative stage | beta | dtau | repeats | bins | cut | warm | samples/post | max drift | repeat span | nfrog | dt | mass | m_uniform | m_lowk | lowk_shells | m_midk | midk_shells | shell_map | hybrid_local | m_shell1 | m_shell2 | acceptance | tau_int(doubleOcc) | ESS/sec | status |",
            "| --- | --- | ---: | ---: | --- | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |",
        ]
    )
    for row in representative_stage_cases:
        row = fill_hmc_defaults(dict(row))
        lines.append(
            "| {case} | {label} | {beta:.6g} | {dtau:.6g} | {completed_repeats}/{requested_repeats} | {bins} | {thermal_cut} | {warm} | {trace_samples_mean:.0f}/{post_thermal_samples_mean:.0f} | {gate_drift_ratio_max:.3f} | {gate_repeat_span_ratio:.3f} | {nfrog} | {hmc_dt:.6g} | {hmc_mass:.6g} | {hmc_mass_spatial_uniform:.6g} | {hmc_mass_spatial_lowk:.6g} | {hmc_mass_spatial_lowk_shells:.0f} | {hmc_mass_spatial_midk:.6g} | {hmc_mass_spatial_midk_shells:.0f} | {hmc_mass_spatial_shell_map} | {hmc_hybrid_local_sweeps} | {hmc_mass_spatial_shell1:.6g} | {hmc_mass_spatial_shell2:.6g} | {acceptance_mean:.3f} | {tau_int_doubleOcc_mean:.3f} | {ess_per_sec_doubleOcc_mean:.3f} | {status} |".format(
                **row
            )
        )
    best_live = select_best_live_reports(recent_live_reports)
    if best_live:
        lines.extend(
            [
                "",
                "## Best Live Candidate Per Case",
                "",
                "These are in-flight stage traces only. They can be more informative than the completed representative table when a deeper retained-window rerun is still in progress.",
                "",
                "| case | live candidate | longest trace | window | squareOcc drift/span | IPR drift/span |",
                "| --- | --- | ---: | --- | ---: | ---: |",
            ]
        )
        for row in best_live:
            lines.append(
                f"| {row['case']} | {row['label']} | {row['longest_trace']} | {row['window_mode']} | {row['square_ratio']} | {row['ipr_ratio']} |"
            )
    useful_trace_labels_by_case: dict[str, set[str]] = defaultdict(set)
    for row in select_representative_stage_rows(stage_cases, stage_obs, stable_only=True):
        useful_trace_labels_by_case[str(row["case"])].add(str(row["label"]))
    if recent_partial_stages:
        lines.extend(
            [
                "",
                "## Active Partial Stage Candidates",
                "",
                "These rows have at least one fully collected repeat, but the full requested seed-family set is still in flight.",
                "They are the most useful bridge between raw live traces and the final representative-stage table.",
                "",
                "| label | case | repeats | bins | cut | warm | nfrog | dt | hybrid_local | acceptance | tau_int(doubleOcc) | ESS/sec | max drift | repeat span | status |",
                "| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |",
            ]
        )
        for row in recent_partial_stages:
            row = fill_hmc_defaults(dict(row))
            lines.append(
                "| {label} | {case} | {completed_repeats}/{requested_repeats} | {bins} | {thermal_cut} | {warm} | {nfrog} | {hmc_dt:.6g} | {hmc_hybrid_local_sweeps} | {acceptance_mean:.3f} | {tau_int_doubleOcc_mean:.3f} | {ess_per_sec_doubleOcc_mean:.3f} | {gate_drift_ratio_max:.3f} | {gate_repeat_span_ratio:.3f} | {status} |".format(
                    **row
                )
            )
    if l6_conclusion_rows:
        lines.extend(
            [
                "",
                "## Final Useful L=6 Conclusions",
                "",
                "Only the final useful `L=6` takeaways are kept here. Superseded tuning branches and stale frontier noise are intentionally omitted.",
                "",
                "| Nbos | U2 | useful production point | retained window | repeats | max drift | repeat span | ESS/sec | status | useful conclusion |",
                "| ---: | ---: | --- | --- | --- | ---: | ---: | ---: | --- | --- |",
            ]
        )
        for row in l6_conclusion_rows:
            lines.append(
                "| {Nbos:.0e} | {U2:g} | {geometry} | {window} | {repeats} | {gate_drift_ratio_max:.3f} | {gate_repeat_span_ratio:.3f} | {ess_per_sec_doubleOcc_mean:.3f} | {status} | {note} |".format(
                    **row
                )
            )
    if recent_completed_frontier:
        lines.extend(
            [
                "",
                "## Recent Completed Frontier Stages",
                "",
                "These runs are already fully collected and are more recent than the current representative stage for their case.",
                "They are often the most important completed frontier verdicts when a deeper rerun has not yet become the representative entry.",
                "",
                "| label | case | repeats | bins | cut | warm | nfrog | dt | hybrid_local | acceptance | tau_int(doubleOcc) | ESS/sec | max drift | repeat span | status |",
                "| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |",
            ]
        )
        for row in recent_completed_frontier:
            row = fill_hmc_defaults(dict(row))
            lines.append(
                "| {label} | {case} | {completed_repeats}/{requested_repeats} | {bins} | {thermal_cut} | {warm} | {nfrog} | {hmc_dt:.6g} | {hmc_hybrid_local_sweeps} | {acceptance_mean:.3f} | {tau_int_doubleOcc_mean:.3f} | {ess_per_sec_doubleOcc_mean:.3f} | {gate_drift_ratio_max:.3f} | {gate_repeat_span_ratio:.3f} | {status} |".format(
                    **row
                )
            )
    if seed_family_aggregates:
        lines.extend(
            [
                "",
                "## Collected Seed-Family Verdicts",
                "",
                "These rows aggregate one-seed frontier roots that share the same HMC geometry branch.",
                "Use this table, not any isolated `1/1` seed row, to decide whether a branch is promotable.",
                "",
                "| label | case | seeds | bins | cut | warm | nfrog | dt | hybrid_local | acceptance | tau_int(doubleOcc) | ESS/sec | mean drift | worst drift | cross-seed span | status |",
                "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- |",
            ]
        )
        for row in seed_family_aggregates:
            lines.append(
                "| {label} | {case} | {repeats} | {bins} | {thermal_cut} | {warm} | {nfrog} | {hmc_dt:.6g} | {hmc_hybrid_local_sweeps} | {acceptance_mean:.3f} | {tau_int_doubleOcc_mean:.3f} | {ess_per_sec_doubleOcc_mean:.3f} | {gate_drift_ratio_mean:.3f} | {gate_drift_ratio_max:.3f} | {gate_repeat_span_ratio:.3f} | {status} |".format(
                    **row
                )
            )
    if recent_tunes:
        lines.extend(
            [
                "",
                "## Active Tune Candidates",
                "",
                "Only the most recent tune recommendations are shown here. Older tune history has been removed from the unified report to reduce handoff noise.",
                "",
                "| label | case | beta | dtau | viable | nfrog | dt | mass | m_uniform | shell_map | hybrid_local | acceptance | tau_int(doubleOcc) | ESS/sec | DeltaH_abs_max |",
                "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: |",
            ]
        )
        for row in recent_tunes:
            row = fill_hmc_defaults(dict(row))
            lines.append(
                "| {label} | {case} | {beta:.6g} | {dtau:.6g} | {recommended_viable} | {nfrog} | {hmc_dt:.6g} | {hmc_mass:.6g} | {hmc_mass_spatial_uniform:.6g} | {hmc_mass_spatial_shell_map} | {hmc_hybrid_local_sweeps} | {acceptance_mean:.3f} | {tau_int_doubleOcc_mean:.3f} | {ess_per_sec_doubleOcc_mean:.3f} | {hmc_deltaH_abs_max:.3f} |".format(
                    **row
                )
            )
    if active_tune_jobs:
        lines.extend(
            [
                "",
                "## Active Running Tune Jobs",
                "",
                "These tune roots are still unsettled.",
                "Some already have partial `production_tune.json` summaries, while others are only visible from raw run directories.",
                "They are shown here so the current retune queue stays visible from the same merged report used for stage decisions.",
                "",
                "| label | case | point | completed reps | started reps | measured bins | nfrog | dt | hybrid_local |",
                "| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |",
            ]
        )
        for row in active_tune_jobs:
            lines.append(
                "| {label} | {case} | {point} | {completed_repeats} | {started_repeats} | {measured_bins} | {nfrog} | {hmc_dt:.6g} | {hmc_hybrid_local_sweeps} |".format(
                    **row
                )
            )
    if frontier_active_stage_configs:
        lines.extend(
            [
                "",
                "## Active Running Stage Jobs",
                "",
                "These stage jobs have not yet produced a collected stage summary.",
                "Some are still in warm-up, while others are already writing measurement traces; `measured bins` shows the current longest observable trace on disk.",
                "The drift ratios below are computed on the currently available trace, so `pre-cut` entries are only early warnings.",
                "",
                "| label | case | bins | cut | warm | measured bins | phase | squareOcc drift/span | IPR drift/span | nfrog | dt | hybrid_local |",
                "| --- | --- | ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: |",
            ]
        )
        for row in frontier_active_stage_configs:
            lines.append(
                "| {label} | {case} | {bins} | {thermal_cut} | {warm} | {measured_bins} | {progress_phase} | {square_ratio:.3f} | {ipr_ratio:.3f} | {nfrog} | {hmc_dt:.6g} | {hmc_hybrid_local_sweeps} |".format(
                    **row
                )
            )
    if recent_live_reports:
        lines.extend(
            [
                "",
                "## Live Progress",
                "",
                "These are the currently active in-flight stage traces. They are shown inline here so the production campaign can be reviewed from this one report.",
                "If `window` is `pre-cut`, the drift ratios are computed on the currently available trace because the configured `thermal_cut` has not been crossed yet.",
                "",
                "| label | longest trace | window | squareOcc drift/span | IPR drift/span |",
                "| --- | ---: | --- | ---: | ---: |",
            ]
        )
        for row in recent_live_reports:
            lines.append(
                f"| {row['label']} | {row['longest_trace']} | {row['window_mode']} | {row['square_ratio']} | {row['ipr_ratio']} |"
            )
        for row in recent_live_reports:
            if not row.get("trace_path"):
                continue
            trace_rel = rel_link(Path(str(row["trace_path"])), output_dir)
            lines.extend(
                [
                    "",
                    f"### Live Trace: {row['label']}",
                    "",
                    f"![{row['label']} live trace]({trace_rel})",
                ]
            )
    lines.extend(
        [
            "",
            "## Observable Trends",
            "",
            "These plots are the main place to judge whether `squareOcc` and `IPR` are already converged in `beta` or `dtau`.",
            "The combined plots are only a quick map. Read the per-case plots below when different parameter points sit on very different absolute scales.",
            "",
            "### squareOcc",
            "",
            "![squareOcc vs beta](squareOcc_vs_beta.png)",
            "",
            "![squareOcc vs dtau](squareOcc_vs_dtau.png)",
            "",
            "### IPR",
            "",
            "![IPR vs beta](IPR_vs_beta.png)",
            "",
            "![IPR vs dtau](IPR_vs_dtau.png)",
            "",
            "## Physics Trends Across Nbos And U2",
            "",
            "These curves use the current representative stage of each case, so they are the best campaign-level map of how the observables move with physical parameters.",
            "They are not a strict fixed-`beta/dtau` matched scan, but stale tuning branches are excluded.",
            "",
            "### squareOcc",
            "",
            "![squareOcc vs U2](squareOcc_vs_u2.png)",
            "",
            "![squareOcc vs Nbos](squareOcc_vs_nbos.png)",
            "",
            "### IPR",
            "",
            "![IPR vs U2](IPR_vs_u2.png)",
            "",
            "![IPR vs Nbos](IPR_vs_nbos.png)",
            "",
            "## Recommended Tune Trends",
            "",
            "![recommended tau vs beta](recommended_tau_int_doubleOcc_mean_vs_beta.png)",
            "",
            "![recommended ess vs beta](recommended_ess_per_sec_doubleOcc_mean_vs_beta.png)",
            "",
            "## Per-Case Convergence Summary",
            "",
            "This table compresses each fixed `(L, Nbos, U2)` ladder into relative changes of `squareOcc` and `IPR` across the available representative `beta/dtau` points.",
            "`rel spread` is `(max(mean) - min(mean)) / |first mean|`; `last-first` is `(last mean - first mean) / |first mean|`.",
            "",
            "| case | observable | n points | beta range | dtau range | rel spread | last-first |",
            "| --- | --- | ---: | --- | --- | ---: | ---: |",
        ]
    )
    for row in convergence_rows:
        if str(row["case"]) not in focus_cases:
            continue
        lines.append(
            "| {case} | {observable} | {n_points} | {beta_min:.6g} -> {beta_max:.6g} | {dtau_max:.6g} -> {dtau_min:.6g} | {rel_spread:.6e} | {rel_last_minus_first:.6e} |".format(
                **row
            )
        )
    for case in focus_cases:
        case_tag = safe_tag(case)
        lines.extend(
            [
                "",
                f"## Case Trends: {case}",
                "",
                f"![{case} squareOcc vs beta](trend_{case_tag}_squareOcc_vs_beta.png)",
                "",
                f"![{case} squareOcc vs dtau](trend_{case_tag}_squareOcc_vs_dtau.png)",
                "",
                f"![{case} relative squareOcc vs beta](trend_{case_tag}_squareOcc_relative_vs_beta.png)",
                "",
                f"![{case} relative squareOcc vs dtau](trend_{case_tag}_squareOcc_relative_vs_dtau.png)",
                "",
                f"![{case} IPR vs beta](trend_{case_tag}_IPR_vs_beta.png)",
                "",
                f"![{case} IPR vs dtau](trend_{case_tag}_IPR_vs_dtau.png)",
                "",
                f"![{case} relative IPR vs beta](trend_{case_tag}_IPR_relative_vs_beta.png)",
                "",
                f"![{case} relative IPR vs dtau](trend_{case_tag}_IPR_relative_vs_dtau.png)",
                "",
                f"## Useful Parameter-Point Traces: {case}",
                "",
                "These trace panels keep only the representative physical parameter points for this case; superseded tuning branches are omitted.",
                "",
                f"![{case} squareOcc trace](trace_{case_tag}_squareOcc.png)",
                "",
                f"![{case} IPR trace](trace_{case_tag}_IPR.png)",
            ]
        )
    (output_dir / "report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Render one unified report for data/triangular_hmc_production.")
    parser.add_argument("--root", default="data/triangular_hmc_production")
    parser.add_argument("--output-dir", default="data/triangular_hmc_production/overview")
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    root = Path(args.root).resolve()
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    stage_jsons, tune_jsons = scan_summaries(root)
    live_reports = scan_live_reports(root)
    active_stage_configs = scan_active_stage_configs(root)
    active_tune_jobs = scan_active_tune_jobs(root)
    stage_cases, stage_obs, stage_samples = load_stage_rows(stage_jsons)
    representative_stage_obs = select_representative_stage_rows(stage_cases, stage_obs, stable_only=True)
    tune_candidates, tune_recommended = load_tune_rows(tune_jsons)
    convergence_rows = build_case_convergence_rows(stage_cases, stage_obs, stable_only=True)

    write_csv(
        output_dir / "stage_cases.csv",
        stage_cases,
        [
            "label",
            "stage_label",
            "work_root",
            "case",
            "Lx",
            "Ly",
            "Nbos",
            "U2",
            "beta",
            "dtau",
            "bins",
            "thermal_cut",
            "warm",
            "nfrog",
            "hmc_dt",
            "hmc_mass",
            "hmc_jitter",
            "hmc_mass_spatial_uniform",
            "hmc_mass_spatial_lowk",
            "hmc_mass_spatial_lowk_shells",
            "hmc_mass_spatial_midk",
            "hmc_mass_spatial_midk_shells",
            "hmc_mass_spatial_shell1",
            "hmc_mass_spatial_shell2",
            "hmc_mass_spatial_shell_map",
            "hmc_hybrid_local_sweeps",
            "completed_repeats",
            "requested_repeats",
            "missing_repeats",
            "trace_samples_mean",
            "post_thermal_samples_mean",
            "trace_samples_max",
            "gate_drift_ratio_max",
            "gate_repeat_span_ratio",
            "acceptance_mean",
            "tau_int_doubleOcc_mean",
            "ess_per_sec_doubleOcc_mean",
            "status",
            "updated_epoch",
        ],
    )
    write_csv(
        output_dir / "stage_observables.csv",
        representative_stage_obs,
        [
            "label",
            "stage_label",
            "case",
            "Lx",
            "Ly",
            "Nbos",
            "U2",
            "beta",
            "dtau",
            "observable",
            "mean",
            "stderr",
            "span_mean",
            "drift_over_span",
            "drift_over_span_mean",
            "drift_over_span_max",
            "repeat_mean_span_over_span",
            "status",
        ],
    )
    write_csv(
        output_dir / "case_convergence.csv",
        convergence_rows,
        ["case", "Lx", "Ly", "Nbos", "U2", "observable", "n_points", "beta_min", "beta_max", "dtau_min", "dtau_max", "first_label", "last_label", "first_mean", "last_mean", "min_mean", "max_mean", "rel_spread", "rel_last_minus_first"],
    )
    write_csv(
        output_dir / "stage_samples.csv",
        stage_samples,
        ["label", "stage_label", "case", "repeat", "observable", "sample_index", "post_thermal", "thermal_cut", "warm", "value"],
    )
    write_csv(
        output_dir / "tune_candidates.csv",
        tune_candidates,
        ["label", "work_root", "case", "beta", "dtau", "nfrog", "hmc_dt", "hmc_mass", "hmc_jitter", "hmc_mass_spatial_uniform", "hmc_mass_spatial_lowk", "hmc_mass_spatial_lowk_shells", "hmc_mass_spatial_midk", "hmc_mass_spatial_midk_shells", "hmc_mass_spatial_shell1", "hmc_mass_spatial_shell2", "hmc_mass_spatial_shell_map", "hmc_hybrid_local_sweeps", "acceptance_mean", "tau_int_doubleOcc_mean", "ess_per_sec_doubleOcc_mean", "hmc_deltaH_abs_max"],
    )
    write_csv(
        output_dir / "tune_recommended.csv",
        tune_recommended,
        ["label", "work_root", "case", "beta", "dtau", "recommended_viable", "nfrog", "hmc_dt", "hmc_mass", "hmc_jitter", "hmc_mass_spatial_uniform", "hmc_mass_spatial_lowk", "hmc_mass_spatial_lowk_shells", "hmc_mass_spatial_midk", "hmc_mass_spatial_midk_shells", "hmc_mass_spatial_shell1", "hmc_mass_spatial_shell2", "hmc_mass_spatial_shell_map", "hmc_hybrid_local_sweeps", "acceptance_mean", "tau_int_doubleOcc_mean", "ess_per_sec_doubleOcc_mean", "hmc_deltaH_abs_max", "updated_epoch"],
    )

    for observable in TREND_OBSERVABLES:
        render_trend_plot(representative_stage_obs, observable, "beta", output_dir / f"{observable}_vs_beta.png")
        render_trend_plot(representative_stage_obs, observable, "dtau", output_dir / f"{observable}_vs_dtau.png")
        render_grouped_scan_plot(representative_stage_obs, observable, "U2", ("Lx", "Nbos"), output_dir / f"{observable}_vs_u2.png")
        render_grouped_scan_plot(representative_stage_obs, observable, "Nbos", ("Lx", "U2"), output_dir / f"{observable}_vs_nbos.png")
    render_recommended_plot(tune_recommended, "tau_int_doubleOcc_mean", "beta", output_dir / "recommended_tau_int_doubleOcc_mean_vs_beta.png")
    render_recommended_plot(tune_recommended, "ess_per_sec_doubleOcc_mean", "beta", output_dir / "recommended_ess_per_sec_doubleOcc_mean_vs_beta.png")
    useful_trace_labels_by_case: dict[str, set[str]] = defaultdict(set)
    for row in representative_stage_obs:
        useful_trace_labels_by_case[str(row["case"])].add(str(row["label"]))
    for case in sorted({str(row["case"]) for row in stage_cases}):
        case_tag = safe_tag(case)
        for observable in TREND_OBSERVABLES:
            render_case_trend_plot(representative_stage_obs, case, observable, "beta", output_dir / f"trend_{case_tag}_{observable}_vs_beta.png")
            render_case_trend_plot(representative_stage_obs, case, observable, "dtau", output_dir / f"trend_{case_tag}_{observable}_vs_dtau.png")
            render_case_relative_trend_plot(representative_stage_obs, case, observable, "beta", output_dir / f"trend_{case_tag}_{observable}_relative_vs_beta.png")
            render_case_relative_trend_plot(representative_stage_obs, case, observable, "dtau", output_dir / f"trend_{case_tag}_{observable}_relative_vs_dtau.png")
        render_trace_plot(
            stage_samples,
            case,
            "squareOcc",
            output_dir / f"trace_{case_tag}_squareOcc.png",
            useful_trace_labels_by_case.get(case),
        )
        render_trace_plot(
            stage_samples,
            case,
            "IPR",
            output_dir / f"trace_{case_tag}_IPR.png",
            useful_trace_labels_by_case.get(case),
        )
    write_report(output_dir, stage_cases, stage_obs, stage_samples, tune_recommended, convergence_rows, live_reports, active_stage_configs, active_tune_jobs)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
