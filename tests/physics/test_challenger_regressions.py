"""Regression tests from Gate 2 empirical challenger probes."""
from __future__ import annotations

import json
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
import sys
import tempfile
import unittest

from benchmarks.analysis import blocking_stats, read_scalar_series

ROOT = Path(__file__).resolve().parents[2]
EXE = ROOT / "src/bpqmc/build/bpqmc.out"
ED_SCRIPT = ROOT / "benchmarks/ed/ed_bpqmc.py"


def _base_env() -> dict[str, str]:
    env = os.environ.copy()
    for name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMBA_NUM_THREADS"):
        env.setdefault(name, "1")
    return env


def _f64(val: float) -> str:
    s = f"{float(val):.12g}"
    return s.replace("e", "d").replace("E", "d") if ("e" in s or "E" in s) else f"{s}d0"


def _write_run_files(
    run_dir: Path,
    *,
    lattice: str = "triangular",
    trial: str = "rank2_product",
    updater: str = "hmc",
    u1: float = 1.5,
    u2: float = -0.25,
    nbos: int = 2,
    imbalance: float = 0.0,
    nlx: int = 3,
    nly: int = 3,
    ltrot: int = 40,
    beta: float = 4.0,
    nwrap: int = 5,
    nbin: int = 10,
    nsweep: int = 5,
    nwarm: int = 5,
    hmc_block: str = "",
    np_ranks: int = 1,
) -> None:
    run_dir.mkdir(parents=True, exist_ok=True)
    nml = (
        "&bpqmc_meta\n"
        "    schema = 'bpqmc_v1'\n"
        "/\n"
        "&model\n"
        f"    lattice_type = '{lattice}'\n"
        f"    trial_type = '{trial}'\n"
        f"    updater = '{updater}'\n"
        "    t_hop = 1.0d0\n"
        f"    U1 = {_f64(u1)}\n"
        f"    U2 = {_f64(u2)}\n"
        f"    Nbos = {nbos}\n"
        f"    imbalance = {_f64(imbalance)}\n"
        "    allow_sign_problem = .false.\n"
        "/\n"
        "&lattice\n"
        f"    Nlx = {nlx}\n"
        f"    Nly = {nly}\n"
        f"    Ltrot = {ltrot}\n"
        f"    Beta = {_f64(beta)}\n"
        f"    NlxTherm = {nlx}\n"
        f"    NlyTherm = {nly}\n"
        f"    LtrotTherm = {ltrot}\n"
        "/\n"
        "&sampling\n"
        f"    Nwrap = {nwrap}\n"
        f"    Nbin = {nbin}\n"
        f"    Nsweep = {nsweep}\n"
        "    shiftLoc = 1.2d0\n"
        "    is_tau = .false.\n"
        "    Nthermal = 0\n"
        "    is_warm = .true.\n"
        f"    Nwarm = {nwarm}\n"
        "    shiftWarm = 1.2d0, 1.2d0\n"
        "/\n"
        "&hmc\n"
        f"{hmc_block}\n"
        "/\n"
        "&init\n"
        "    iniType = 2\n"
        "    iniAmpl = 0.1d0\n"
        "    iniBias = 0.0d0, 0.0d0\n"
        "    iniHam = 0\n"
        "    iniTwist = 0.0d0\n"
        "/\n"
    )
    (run_dir / "bpqmc.nml").write_text(nml, encoding="utf-8", newline="\n")
    (run_dir / "confin.txt").write_text("0\n", encoding="utf-8", newline="\n")
    seeds = "\n".join(str(71001 + 1000 * r) for r in range(max(2, np_ranks))) + "\n"
    (run_dir / "seeds.txt").write_text(seeds, encoding="utf-8", newline="\n")


@unittest.skipUnless(
    platform.system() == "Linux" and EXE.is_file() and shutil.which("mpirun") is not None,
    "requires built bpqmc.out and mpirun on Linux/WSL",
)
class ChallengerRegressionTests(unittest.TestCase):
    def test_hmc_spatial_lowk_preconditioner_no_segfault(self):
        # Regression: global_update.f90 HMC_build_shell_basis used merge(n_against, 0, present(n_against)),
        # dereferencing absent optional n_against and causing SIGSEGV for low-k preconditioning.
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp) / "hmc_lowk"
            hmc_block = (
                "    Nfrog = 10\n"
                "    NfrogJitter = 0\n"
                "    hmc_hybrid_local_sweeps = 0\n"
                "    hmc_dt = 0.005d0\n"
                "    hmc_mass = 1.0d0\n"
                "    hmc_mass_spatial_lowk = 1.5d0\n"
                "    hmc_mass_spatial_lowk_shells = 1"
            )
            _write_run_files(d, hmc_block=hmc_block)
            res = subprocess.run(
                ["mpirun", "-np", "1", str(EXE)],
                cwd=d,
                env=_base_env(),
                capture_output=True,
                text=True,
                timeout=60,
            )
            self.assertEqual(res.returncode, 0, msg=res.stdout + res.stderr)
            series = read_scalar_series(d / "energy")
            self.assertEqual(series.size, 10)

    def test_hmc_spatial_shell_map_no_segfault(self):
        # Regression: shell-map preconditioner also calls HMC_build_shell_basis without n_against.
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp) / "hmc_shellmap"
            hmc_block = (
                "    Nfrog = 8\n"
                "    NfrogJitter = 0\n"
                "    hmc_hybrid_local_sweeps = 0\n"
                "    hmc_dt = 0.01d0\n"
                "    hmc_mass = 1.0d0\n"
                "    hmc_mass_spatial_shell_map_count = 1\n"
                "    hmc_mass_spatial_shell_map(1) = 1.5d0"
            )
            _write_run_files(d, hmc_block=hmc_block)
            res = subprocess.run(
                ["mpirun", "-np", "1", str(EXE)],
                cwd=d,
                env=_base_env(),
                capture_output=True,
                text=True,
                timeout=60,
            )
            self.assertEqual(res.returncode, 0, msg=res.stdout + res.stderr)

    def test_hmc_spatial_shell1_light_mass_conserves_hamiltonian(self):
        # Regression: HMC_kinetic_energy divided shell1_sq by max(hmc_mass_spatial_shell1, hmc_mass)
        # instead of hmc_mass_spatial_shell1, breaking Hamiltonian conservation when shell1_mass < hmc_mass.
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp) / "hmc_shell1_light"
            hmc_block = (
                "    Nfrog = 20\n"
                "    NfrogJitter = 0\n"
                "    hmc_hybrid_local_sweeps = 0\n"
                "    hmc_dt = 0.005d0\n"
                "    hmc_mass = 2.0d0\n"
                "    hmc_mass_spatial_shell1 = 0.25d0"
            )
            _write_run_files(d, ltrot=80, beta=8.0, nbin=10, nsweep=5, nwarm=10, hmc_block=hmc_block)
            res = subprocess.run(
                ["mpirun", "-np", "1", str(EXE)],
                cwd=d,
                env=_base_env(),
                capture_output=True,
                text=True,
                timeout=60,
            )
            self.assertEqual(res.returncode, 0, msg=res.stdout + res.stderr)
            info_txt = (d / "info.txt").read_text(encoding="utf-8")
            m = re.search(r"HMC DeltaH abs max\s*:\s*([0-9.EDed+-]+)", info_txt)
            self.assertIsNotNone(m, msg=info_txt)
            delta_h_max = float(m.group(1).replace("D", "E").replace("d", "e"))
            self.assertLess(delta_h_max, 5.0e-3, msg=f"DeltaH abs max={delta_h_max} indicates kinetic-energy mass mismatch")

    def test_free_boson_boundary_kagome_imbalance_matches_ed(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp) / "free_kagome_imb"
            _write_run_files(
                d,
                lattice="kagome",
                trial="rank2_product",
                updater="local",
                u1=0.0,
                u2=0.0,
                nbos=2,
                imbalance=0.3,
                nlx=2,
                nly=2,
                ltrot=60,
                beta=6.0,
                nbin=8,
                nsweep=4,
                nwarm=4,
            )
            env = _base_env()
            subprocess.run(["mpirun", "-np", "1", str(EXE)], cwd=d, env=env, check=True, capture_output=True, text=True)
            ed_params = {
                "lattice_type": "kagome",
                "trial_type": "rank2_product",
                "Nlx": 2,
                "Nly": 2,
                "t_hop": 1.0,
                "U1": 0.0,
                "U2": 0.0,
                "Nbos": 2,
                "imbalance": 0.3,
            }
            (d / "ed_params.json").write_text(json.dumps(ed_params), encoding="utf-8")
            subprocess.run(
                [sys.executable, str(ED_SCRIPT), "--params", str(d / "ed_params.json"), "-o", str(d / "ed_out.json")],
                env=env,
                check=True,
            )
            ed_obs = json.loads((d / "ed_out.json").read_text(encoding="utf-8"))["observables"]
            e_mean, _ = blocking_stats(read_scalar_series(d / "energy"))
            self.assertAlmostEqual(e_mean, ed_obs["energy"], delta=1.0e-8)

    def test_mpi_multirank_hmc_u1_u2_matches_ed(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp) / "mpi2_hmc"
            hmc_block = (
                "    Nfrog = 8\n"
                "    NfrogJitter = 1\n"
                "    hmc_hybrid_local_sweeps = 1\n"
                "    hmc_dt = 0.06d0\n"
                "    hmc_mass = 1.0d0"
            )
            _write_run_files(
                d,
                lattice="triangular",
                trial="rank2_product",
                updater="hmc",
                u1=1.5,
                u2=-0.2,
                nbos=3,
                nlx=2,
                nly=2,
                ltrot=60,
                beta=6.0,
                nbin=30,
                nsweep=20,
                nwarm=20,
                hmc_block=hmc_block,
                np_ranks=2,
            )
            env = _base_env()
            subprocess.run(["mpirun", "-np", "2", str(EXE)], cwd=d, env=env, check=True, capture_output=True, text=True)
            ed_params = {
                "lattice_type": "triangular",
                "trial_type": "rank2_product",
                "Nlx": 2,
                "Nly": 2,
                "t_hop": 1.0,
                "U1": 1.5,
                "U2": -0.2,
                "Nbos": 3,
                "imbalance": 0.0,
            }
            (d / "ed_params.json").write_text(json.dumps(ed_params), encoding="utf-8")
            subprocess.run(
                [sys.executable, str(ED_SCRIPT), "--params", str(d / "ed_params.json"), "-o", str(d / "ed_out.json")],
                env=env,
                check=True,
            )
            ed_obs = json.loads((d / "ed_out.json").read_text(encoding="utf-8"))["observables"]
            e_mean, e_sem = blocking_stats(read_scalar_series(d / "energy")[5:])
            self.assertLessEqual(abs(e_mean - ed_obs["energy"]), max(0.04, 4.0 * e_sem))

    def test_large_nbos_ipr_avoids_int32_overflow(self):
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp) / "large_nbos"
            _write_run_files(
                d,
                lattice="1d_chain",
                trial="rank2_product",
                updater="local",
                u1=0.0,
                u2=0.0,
                nbos=60000,
                nlx=4,
                nly=1,
                ltrot=4,
                beta=0.4,
                nbin=3,
                nsweep=1,
                nwarm=1,
            )
            subprocess.run(["mpirun", "-np", "1", str(EXE)], cwd=d, env=_base_env(), check=True, capture_output=True, text=True)
            ipr_vals = read_scalar_series(d / "IPR")
            self.assertTrue(all(abs(v - 0.25) < 1.0e-10 for v in ipr_vals), f"Expected IPR=0.25 without int32 overflow, got {ipr_vals}")


if __name__ == "__main__":
    unittest.main()
