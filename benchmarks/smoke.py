"""Fast end-to-end smoke check for BPQMC + QuSpin ED + analysis + plot."""
from __future__ import annotations

import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

from benchmarks.analysis import compare_to_ed, save_tables, summarize_run_dir

ROOT = Path(__file__).resolve().parents[1]
EXECUTABLE = ROOT / "src/bpqmc/build/bpqmc.out"
ED_SCRIPT = ROOT / "benchmarks/ed/ed_bpqmc.py"


def _f64(val: float) -> str:
    s = f"{float(val):.12g}"
    return s.replace("e", "d").replace("E", "d") if ("e" in s or "E" in s) else f"{s}d0"


def write_namelist(case: dict, dst: Path) -> None:
    hmc = case.get("hmc", {})
    nml = (
        "&bpqmc_meta\n"
        "    schema = 'bpqmc_v1'\n"
        "/\n"
        "&model\n"
        f"    lattice_type = '{case['lattice_type']}'\n"
        f"    trial_type = '{case['trial_type']}'\n"
        f"    updater = '{case['updater']}'\n"
        f"    t_hop = {_f64(case.get('t_hop', 1.0))}\n"
        f"    U1 = {_f64(case['U1'])}\n"
        f"    U2 = {_f64(case['U2'])}\n"
        f"    Nbos = {case['Nbos']}\n"
        f"    imbalance = {_f64(case.get('imbalance', 0.0))}\n"
        "    allow_sign_problem = .false.\n"
        "/\n"
        "&lattice\n"
        f"    Nlx = {case['Nlx']}\n"
        f"    Nly = {case['Nly']}\n"
        f"    Ltrot = {case['Ltrot']}\n"
        f"    Beta = {_f64(case['Beta'])}\n"
        f"    NlxTherm = {case['Nlx']}\n"
        f"    NlyTherm = {case['Nly']}\n"
        f"    LtrotTherm = {case['Ltrot']}\n"
        "/\n"
        "&sampling\n"
        f"    Nwrap = {case.get('Nwrap', 5)}\n"
        f"    Nbin = {case['Nbin']}\n"
        f"    Nsweep = {case['Nsweep']}\n"
        f"    shiftLoc = {_f64(case.get('shiftLoc', 1.5))}\n"
        "    is_tau = .false.\n"
        "    Nthermal = 0\n"
        "    is_warm = .true.\n"
        f"    Nwarm = {case.get('Nwarm', 20)}\n"
        "    shiftWarm = 1.5d0, 1.5d0\n"
        "/\n"
        "&hmc\n"
        f"    Nfrog = {hmc.get('Nfrog', 8)}\n"
        f"    NfrogJitter = {hmc.get('NfrogJitter', 1)}\n"
        f"    hmc_hybrid_local_sweeps = {hmc.get('hmc_hybrid_local_sweeps', 1)}\n"
        f"    hmc_dt = {_f64(hmc.get('hmc_dt', 0.06))}\n"
        f"    hmc_mass = {_f64(hmc.get('hmc_mass', 1.0))}\n"
        f"    hmc_mass_spatial_uniform = {_f64(hmc.get('hmc_mass_spatial_uniform', 0.0))}\n"
        "/\n"
        "&init\n"
        "    iniType = 2\n"
        "    iniAmpl = 0.1d0\n"
        "    iniBias = 0.0d0, 0.0d0\n"
        "    iniHam = 0\n"
        "    iniTwist = 0.0d0\n"
        "/\n"
    )
    dst.write_text(nml, encoding="utf-8", newline="\n")


def run_case(case: dict, run_dir: Path, python_ed: str, np_ranks: int = 1) -> dict:
    if run_dir.exists():
        shutil.rmtree(run_dir)
    run_dir.mkdir(parents=True)
    write_namelist(case, run_dir / "bpqmc.nml")
    (run_dir / "confin.txt").write_text("0\n", encoding="utf-8", newline="\n")
    seeds = "\n".join(str(case.get("seed_base", 12345) + 1000 * r) for r in range(max(4, np_ranks)))
    (run_dir / "seeds.txt").write_text(seeds + "\n", encoding="utf-8", newline="\n")

    env = os.environ.copy()
    for name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMBA_NUM_THREADS"):
        env.setdefault(name, "1")
    subprocess.run(["mpirun", "-np", str(np_ranks), str(EXECUTABLE)], cwd=run_dir, env=env, check=True)

    ed_params = {
        "lattice_type": case["lattice_type"],
        "trial_type": case["trial_type"],
        "Nlx": case["Nlx"],
        "Nly": case["Nly"],
        "t_hop": case.get("t_hop", 1.0),
        "U1": case["U1"],
        "U2": case["U2"],
        "Nbos": case["Nbos"],
        "imbalance": case.get("imbalance", 0.0),
    }
    ed_params_path = run_dir / "ed_params.json"
    ed_out_path = run_dir / "ed_result.json"
    ed_params_path.write_text(json.dumps(ed_params, indent=2) + "\n", encoding="utf-8", newline="\n")
    subprocess.run([python_ed, str(ED_SCRIPT), "--params", str(ed_params_path), "-o", str(ed_out_path)], env=env, check=True)

    ed_data = json.loads(ed_out_path.read_text(encoding="utf-8"))
    qmc_summary = summarize_run_dir(run_dir, discard_bins=case.get("discard_bins", 5))
    checks = compare_to_ed(qmc_summary, ed_data["observables"], z_limit=4.5, abs_floor=0.08)
    return {
        **case,
        "qmc": qmc_summary,
        "ed": ed_data,
        "checks": checks,
        "all_ok": all(row["ok"] for row in checks),
    }


def smoke(output_dir: Path, python_ed: str, np_ranks: int = 1) -> dict:
    if not EXECUTABLE.is_file():
        subprocess.run(["make", "-C", str(ROOT / "src/bpqmc"), "build"], check=True)

    smoke_cases = [
        {
            "id": "smoke_1d_chain",
            "lattice_type": "1d_chain",
            "trial_type": "rank2_product",
            "updater": "local",
            "t_hop": 1.0,
            "U1": 1.0,
            "U2": 0.0,
            "Nbos": 4,
            "imbalance": 0.0,
            "Nlx": 4,
            "Nly": 1,
            "Ltrot": 80,
            "Beta": 8.0,
            "Nwrap": 5,
            "Nwarm": 20,
            "Nbin": 25,
            "Nsweep": 25,
            "discard_bins": 5,
            "shiftLoc": 1.5,
            "seed_base": 10001,
        },
        {
            "id": "smoke_rank1_triangular",
            "lattice_type": "triangular",
            "trial_type": "rank1",
            "updater": "local",
            "t_hop": 1.0,
            "U1": 0.0,
            "U2": -0.25,
            "Nbos": 4,
            "imbalance": 0.0,
            "Nlx": 2,
            "Nly": 2,
            "Ltrot": 80,
            "Beta": 8.0,
            "Nwrap": 5,
            "Nwarm": 20,
            "Nbin": 25,
            "Nsweep": 25,
            "discard_bins": 5,
            "shiftLoc": 1.5,
            "seed_base": 20001,
        },
    ]

    from benchmarks.plot_benchmarks import plot_benchmark_summary
    results = [run_case(c, output_dir / "runs" / c["id"], python_ed, np_ranks=np_ranks) for c in smoke_cases]
    save_tables(results, output_dir)
    plot_benchmark_summary(results, output_dir / "figures")
    for res in results:
        if not res["all_ok"]:
            failing = [r for r in res["checks"] if not r["ok"]]
            raise ValueError(f"Smoke benchmark mismatch in {res['id']}: {failing}")
    print(f"Smoke run passed for {len(results)} cases. Output: {output_dir}")
    return {"cases": results}
