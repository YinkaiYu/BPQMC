"""Gate 1 black-box acceptance tests for BPQMC SPEC M3 contracts."""
from __future__ import annotations

import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[2]
EXE = ROOT / "src/bpqmc/build/bpqmc.out"


def _nml(
    *,
    lattice: str = "triangular",
    trial: str = "rank2_product",
    u1: float = 0.0,
    u2: float = 0.0,
    nbos: int = 2,
    imbalance: float = 0.0,
    allow_sign: bool = False,
    is_tau: bool = False,
) -> str:
    nlx = 4 if lattice == "1d_chain" else 2
    nly = 1 if lattice == "1d_chain" else 2
    allow_flag = ".true." if allow_sign else ".false."
    tau_flag = ".true." if is_tau else ".false."
    return (
        "&bpqmc_meta\n schema='bpqmc_v1'\n/\n"
        f"&model\n lattice_type='{lattice}'\n trial_type='{trial}'\n updater='local'\n"
        f" t_hop=1.0d0\n U1={u1}d0\n U2={u2}d0\n Nbos={nbos}\n imbalance={imbalance}d0\n"
        f" allow_sign_problem={allow_flag}\n/\n"
        f"&lattice\n Nlx={nlx}\n Nly={nly}\n Ltrot=4\n Beta=0.4d0\n"
        f" NlxTherm={nlx}\n NlyTherm={nly}\n LtrotTherm=4\n/\n"
        f"&sampling\n Nwrap=2\n Nbin=1\n Nsweep=1\n shiftLoc=1.0d0\n is_tau={tau_flag}\n is_warm=.false.\n/\n"
    )


def _run_solver(nml_text: str) -> tuple[subprocess.CompletedProcess, str]:
    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        (d / "bpqmc.nml").write_text(nml_text, encoding="utf-8")
        (d / "confin.txt").write_text("0\n", encoding="utf-8")
        (d / "seeds.txt").write_text("12345\n", encoding="utf-8")
        env = os.environ.copy()
        for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMBA_NUM_THREADS"):
            env.setdefault(k, "1")
        res = subprocess.run(
            ["mpirun", "-np", "1", str(EXE)],
            cwd=d,
            env=env,
            capture_output=True,
            text=True,
            timeout=30,
        )
        info = (d / "info.txt").read_text(encoding="utf-8") if (d / "info.txt").is_file() else ""
        energy_ok = (d / "energy").is_file() and bool((d / "energy").read_text(encoding="utf-8").strip())
        if energy_ok:
            info += "\n[HAS_ENERGY]"
        return res, info


class Gate1AcceptanceTests(unittest.TestCase):
    def test_run_example_rejects_legacy_param_only_directory(self):
        with tempfile.TemporaryDirectory() as tmp:
            legacy_dir = Path(tmp) / "legacy_case"
            legacy_dir.mkdir()
            (legacy_dir / "paramC_sets.txt").write_text("1.0 -0.2 1.0 4\n", encoding="utf-8")
            res = subprocess.run(
                [sys.executable, str(ROOT / "scripts/run_example.py"), str(legacy_dir)],
                cwd=ROOT,
                capture_output=True,
                text=True,
                timeout=15,
            )
            self.assertNotEqual(res.returncode, 0)
            self.assertIn("Missing bpqmc.nml", res.stdout + res.stderr)

    def test_zero_cross_checkout_paths_or_private_cluster_leaks_in_code(self):
        skip_parts = {".git", "build", ".build", "runs", "output", "__pycache__", "docs", ".agents"}
        rel_parent_re = re.compile(r"((?:\.\./)+[^\s'\"`)]*)")
        private_patterns: tuple[tuple[str, re.Pattern[str]], ...] = (
            ("hardcoded /home/<user>/ path", re.compile(r"/home/(?!path/to)[A-Za-z0-9._-]+/")),
            ("hardcoded Windows user path", re.compile(r"[A-Za-z]:\\Users\\[A-Za-z0-9._-]+\\")),
            ("private SSH host command", re.compile(r"\bssh\s+(?!user@host\b|example\b)[A-Za-z0-9._-]+(?=\s|$|`)")),
            ("site-specific Slurm directive", re.compile(r"#SBATCH\s+-J\s+")),
        )

        for path in ROOT.rglob("*"):
            if not path.is_file():
                continue
            rel = path.relative_to(ROOT)
            if any(part in skip_parts for part in rel.parts):
                continue
            if rel.as_posix() == "tests/unit/test_docs_check.py":
                continue
            if path.suffix in {".png", ".pdf", ".o", ".mod", ".out", ".pyc"}:
                continue
            text = path.read_text(encoding="utf-8", errors="ignore")

            for label, pattern in private_patterns:
                match = pattern.search(text)
                self.assertIsNone(match, f"{rel} contains {label}: {match.group(0) if match else ''!r}")

            if path.suffix in {".py", ".f90", ".nml", ".json", ".ps1", ".sh", ".mk"} or path.name == "Makefile":
                for match in rel_parent_re.finditer(text):
                    resolved = (path.parent / match.group(1)).resolve()
                    self.assertTrue(
                        resolved == ROOT or ROOT in resolved.parents,
                        f"{rel} has ../ path escaping repository root: {match.group(1)!r}",
                    )

    @unittest.skipUnless(
        platform.system() == "Linux" and EXE.is_file() and shutil.which("mpirun") is not None,
        "requires built bpqmc.out and mpirun on Linux/WSL",
    )
    def test_sign_override_imbalance_and_is_tau_contracts(self):
        # rank1 with U2 > 0 requires allow_sign_problem = .true.
        res_rej, _ = _run_solver(_nml(trial="rank1", u1=0.0, u2=0.5, nbos=4, allow_sign=False))
        self.assertNotEqual(res_rej.returncode, 0)

        res_ok, _ = _run_solver(_nml(trial="rank1", u1=0.0, u2=0.5, nbos=4, allow_sign=True))
        self.assertEqual(res_ok.returncode, 0, msg=res_ok.stdout + res_ok.stderr)

        # rank1 with U1 != 0 and rank2_product with U1 < 0 / U2 > 0 stay rejected even with override
        for kwargs in (
            {"trial": "rank1", "u1": 0.5, "u2": 0.0, "nbos": 4, "allow_sign": True},
            {"trial": "rank2_product", "u1": -0.5, "u2": 0.0, "nbos": 2, "allow_sign": True},
            {"trial": "rank2_product", "u1": 0.0, "u2": 0.5, "nbos": 2, "allow_sign": True},
            {"lattice": "1d_chain", "trial": "rank2_product", "u1": 1.0, "nbos": 2, "imbalance": 0.2},
            {"lattice": "triangular", "trial": "rank2_product", "u1": 1.0, "nbos": 2, "imbalance": 0.2},
        ):
            with self.subTest(kwargs=kwargs):
                res, _ = _run_solver(_nml(**kwargs))
                self.assertNotEqual(res.returncode, 0)

        # is_tau = .true. prints explicit stub notice and measures equal-time observables
        res_tau, info = _run_solver(_nml(trial="rank2_product", u1=1.0, u2=0.0, nbos=2, is_tau=True))
        self.assertEqual(res_tau.returncode, 0, msg=res_tau.stdout + res_tau.stderr)
        self.assertIn("NOTE: is_tau=.true. activates clean interface stubs only", info)
        self.assertIn("[HAS_ENERGY]", info)


if __name__ == "__main__":
    unittest.main()
