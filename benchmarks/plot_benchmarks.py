"""Plot BPQMC vs QuSpin ED benchmark comparison summary."""
from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def plot_benchmark_summary(cases: list[dict], output_dir: Path) -> Path:
    output_dir.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2), constrained_layout=True)

    labels = [c["id"] for c in cases]
    x = np.arange(len(labels))

    e_qmc = np.array([c["qmc"]["energy"]["mean"] for c in cases])
    e_sem = np.array([c["qmc"]["energy"]["sem"] for c in cases])
    e_ed = np.array([c["ed"]["observables"]["energy"] for c in cases])

    k_qmc = np.array([c["qmc"]["kinetic"]["mean"] for c in cases])
    k_sem = np.array([c["qmc"]["kinetic"]["sem"] for c in cases])
    k_ed = np.array([c["ed"]["observables"]["kinetic"] for c in cases])

    ax0, ax1 = axes
    ax0.errorbar(x, e_qmc - e_ed, yerr=e_sem, fmt="o", capsize=3, color="#1b4f72", label="BPQMC - ED")
    ax0.axhline(0.0, color="#666666", linestyle="--", linewidth=1.0)
    ax0.set_xticks(x)
    ax0.set_xticklabels(labels, rotation=28, ha="right", fontsize=8)
    ax0.set_ylabel(r"$E_{\mathrm{BPQMC}} - E_{\mathrm{ED}}$")
    ax0.set_title("Total Energy per Unit Cell Residual")
    ax0.grid(alpha=0.25)

    ax1.errorbar(x, k_qmc - k_ed, yerr=k_sem, fmt="s", capsize=3, color="#922b21", label="BPQMC - ED")
    ax1.axhline(0.0, color="#666666", linestyle="--", linewidth=1.0)
    ax1.set_xticks(x)
    ax1.set_xticklabels(labels, rotation=28, ha="right", fontsize=8)
    ax1.set_ylabel(r"$K_{\mathrm{BPQMC}} - K_{\mathrm{ED}}$")
    ax1.set_title("Kinetic Energy per Unit Cell Residual")
    ax1.grid(alpha=0.25)

    out_path = output_dir / "bpqmc_ed_benchmarks.pdf"
    fig.savefig(out_path)
    fig.savefig(output_dir / "bpqmc_ed_benchmarks.png", dpi=180)
    plt.close(fig)
    return out_path
