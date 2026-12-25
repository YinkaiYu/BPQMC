"""Unit tests for adaptive shift and correlated pair-move namelist validation."""
from __future__ import annotations

import os
from pathlib import Path
import platform
import shutil
import subprocess
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[2]
EXE = ROOT / "src/bpqmc/build/bpqmc.out"


def _run_solver(work: Path, sampling_extra: str) -> subprocess.CompletedProcess:
    (work / "confin.txt").write_text("0\n", encoding="utf-8")
    (work / "seeds.txt").write_text("12345\n", encoding="utf-8")
    (work / "bpqmc.nml").write_text(
        "&bpqmc_meta\n schema='bpqmc_v1'\n/\n"
        "&model\n lattice_type='1d_chain'\n trial_type='rank2_product'\n updater='local'\n"
        " t_hop=1.0d0\n U1=1.0d0\n U2=0.0d0\n Nbos=2\n/\n"
        "&lattice\n Nlx=4\n Nly=1\n Ltrot=4\n Beta=0.4d0\n NlxTherm=4\n NlyTherm=1\n LtrotTherm=4\n/\n"
        f"&sampling\n Nwrap=2\n Nbin=1\n Nsweep=1\n shiftLoc=1.0d0\n is_warm=.false.\n {sampling_extra}\n/\n",
        encoding="utf-8",
    )
    env = os.environ.copy()
    for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMBA_NUM_THREADS"):
        env.setdefault(k, "1")
    return subprocess.run(
        ["mpirun", "-np", "1", str(EXE)],
        cwd=work,
        env=env,
        capture_output=True,
        text=True,
        timeout=30,
    )


@unittest.skipUnless(
    platform.system() == "Linux" and EXE.is_file() and shutil.which("mpirun") is not None,
    "requires built bpqmc.out and mpirun on Linux/WSL",
)
class SamplingControlsValidationTests(unittest.TestCase):
    def test_rejects_target_accept_out_of_range(self):
        for bad in ("0.0d0", "1.0d0", "-0.1d0", "1.2d0"):
            with self.subTest(target_accept=bad), tempfile.TemporaryDirectory() as tmp:
                res = _run_solver(Path(tmp), f"auto_shift=.true.\n target_accept={bad}")
                self.assertNotEqual(res.returncode, 0)
                self.assertIn("target_accept", res.stdout + res.stderr)

    def test_rejects_invalid_shift_bounds(self):
        for extra in (
            "auto_shift=.true.\n shift_min=0.0d0",
            "auto_shift=.true.\n shift_min=-1.0d-3",
            "auto_shift=.true.\n shift_min=2.0d0\n shift_max=1.0d0",
        ):
            with self.subTest(extra=extra), tempfile.TemporaryDirectory() as tmp:
                res = _run_solver(Path(tmp), extra)
                self.assertNotEqual(res.returncode, 0)
                self.assertIn("shift_", res.stdout + res.stderr)

    def test_rejects_invalid_pair_move_prob(self):
        for bad in ("-0.05d0", "1.05d0"):
            with self.subTest(pair_move_prob=bad), tempfile.TemporaryDirectory() as tmp:
                res = _run_solver(Path(tmp), f"pair_move_prob={bad}")
                self.assertNotEqual(res.returncode, 0)
                self.assertIn("pair_move_prob", res.stdout + res.stderr)

    def test_accepts_default_and_explicit_valid_sampling_controls(self):
        with tempfile.TemporaryDirectory() as tmp:
            res = _run_solver(
                Path(tmp),
                "auto_shift=.false.\n target_accept=0.50d0\n shift_min=1.0d-4\n shift_max=10.0d0\n pair_move_prob=0.0d0",
            )
            self.assertEqual(res.returncode, 0, msg=res.stdout + res.stderr)


if __name__ == "__main__":
    unittest.main()
