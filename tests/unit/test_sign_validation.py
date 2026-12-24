"""Unit tests for sign-free parameter validation in BPQMC."""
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


def _run_nml(nml_text: str) -> subprocess.CompletedProcess:
    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        (d / "bpqmc.nml").write_text(nml_text, encoding="utf-8")
        (d / "confin.txt").write_text("0\n", encoding="utf-8")
        (d / "seeds.txt").write_text("12345\n", encoding="utf-8")
        env = os.environ.copy()
        for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMBA_NUM_THREADS"):
            env.setdefault(k, "1")
        return subprocess.run(
            ["mpirun", "-np", "1", str(EXE)],
            cwd=d,
            env=env,
            capture_output=True,
            text=True,
            timeout=30,
        )


def _nml(trial: str, u1: float, u2: float, nbos: int, allow_sign: bool = False, ini_ham: int = 0, ini_twist: float = 0.0) -> str:
    flag = ".true." if allow_sign else ".false."
    return (
        "&bpqmc_meta\n schema='bpqmc_v1'\n/\n"
        f"&model\n lattice_type='triangular'\n trial_type='{trial}'\n updater='local'\n"
        f" t_hop=1.0d0\n U1={u1}d0\n U2={u2}d0\n Nbos={nbos}\n allow_sign_problem={flag}\n/\n"
        "&lattice\n Nlx=2\n Nly=2\n Ltrot=4\n Beta=0.4d0\n NlxTherm=2\n NlyTherm=2\n LtrotTherm=4\n/\n"
        "&sampling\n Nwrap=2\n Nbin=1\n Nsweep=1\n shiftLoc=1.0d0\n is_warm=.false.\n/\n"
        f"&init\n iniType=2\n iniAmpl=0.1d0\n iniHam={ini_ham}\n iniTwist={ini_twist}d0\n/\n"
    )


@unittest.skipUnless(
    platform.system() == "Linux" and EXE.is_file() and shutil.which("mpirun") is not None,
    "requires built bpqmc.out and mpirun on Linux/WSL",
)
class SignValidationTests(unittest.TestCase):
    def test_rejects_negative_u1(self):
        res = _run_nml(_nml("rank2_product", u1=-1.0, u2=0.0, nbos=2))
        self.assertNotEqual(res.returncode, 0)
        self.assertIn("U1", res.stdout + res.stderr)

    def test_rejects_positive_u2_for_rank2(self):
        res = _run_nml(_nml("rank2_product", u1=0.0, u2=1.0, nbos=2))
        self.assertNotEqual(res.returncode, 0)
        self.assertIn("U2", res.stdout + res.stderr)

    def test_rejects_rank1_with_odd_nbos(self):
        res = _run_nml(_nml("rank1", u1=0.0, u2=-0.5, nbos=3))
        self.assertNotEqual(res.returncode, 0)
        self.assertIn("even Nbos", res.stdout + res.stderr)

    def test_rejects_rank1_with_nonzero_u1(self):
        res = _run_nml(_nml("rank1", u1=1.0, u2=0.0, nbos=4))
        self.assertNotEqual(res.returncode, 0)
        self.assertIn("U1 = 0", res.stdout + res.stderr)

    def test_rejects_rank1_with_complex_peierls_phase(self):
        res = _run_nml(_nml("rank1", u1=0.0, u2=-0.5, nbos=4, ini_ham=5, ini_twist=0.1))
        self.assertNotEqual(res.returncode, 0)
        self.assertIn("iniHam=5", res.stdout + res.stderr)

    def test_allows_rank1_odd_nbos_when_override_set(self):
        res = _run_nml(_nml("rank1", u1=0.0, u2=-0.5, nbos=3, allow_sign=True))
        self.assertEqual(res.returncode, 0, msg=res.stdout + res.stderr)


if __name__ == "__main__":
    unittest.main()
