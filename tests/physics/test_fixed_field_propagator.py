"""Check fixed-field BPQMC propagation against independent dense matrix products."""
from __future__ import annotations

import os
from pathlib import Path
import platform
import shutil
import subprocess
import tempfile
import unittest

import numpy as np
from scipy.linalg import expm

ROOT = Path(__file__).resolve().parents[2]
EXE = ROOT / "src/bpqmc/build/bpqmc.out"

NLX = 4
NLY = 1
LQ = NLX * NLY
NDIM = LQ
NSLICE = 6
BETA = 0.6
DT = BETA / NSLICE
NBIN = 2
TOLERANCE = 1.0e-10


def prescribed_fields() -> np.ndarray:
    # Shape (NSLICE, NDIM, 2): nf=0 -> U1, nf=1 -> U2
    tau = np.arange(1, NSLICE + 1, dtype=float)[:, None]
    site = np.arange(1, NDIM + 1, dtype=float)[None, :]
    phi1 = -0.35 + 0.45 * np.cos(0.41 * tau - 0.57 * site)
    phi2 = 0.22 - 0.31 * np.sin(0.33 * tau + 0.49 * site)
    return np.stack([phi1, phi2], axis=-1)


def chain_hopping_matrix() -> np.ndarray:
    ham = np.zeros((NDIM, NDIM), dtype=float)
    for ix in range(NLX):
        jj = (ix + 1) % NLX
        ham[ix, jj] += 1.0
        ham[jj, ix] += 1.0
    return ham


def dense_fixed_field_observables(fields: np.ndarray, u1: float, u2: float, nbos: int, is_rank1: bool) -> dict:
    ham_t = chain_hopping_matrix()
    evals, evecs = np.linalg.eigh(ham_t)
    # Non-degenerate ground state at k=pi; match Fortran phase convention
    p0 = evecs[:, 0].astype(complex)
    imax = int(np.argmax(np.abs(p0)))
    p0 = p0 * np.conj(p0[imax]) / abs(p0[imax])

    exp_t_half = expm(-0.5 * DT * ham_t).astype(complex)
    alpha1 = 1j * np.sqrt(2.0 * DT * u1) if u1 > 1.0e-10 else 0.0
    alpha2 = np.sqrt(-2.0 * DT * u2) if u2 < -1.0e-10 else 0.0

    slices = []
    for nt in range(NSLICE):
        diag = np.exp(alpha1 * fields[nt, :, 0] + alpha2 * fields[nt, :, 1])
        slices.append(exp_t_half @ np.diag(diag) @ exp_t_half)

    # Measurement at boundary nt = NSLICE // 2 (between slice NSLICE//2 and NSLICE//2 + 1)
    mid = NSLICE // 2
    u_r = p0.copy()
    for nt in range(mid):
        u_r = slices[nt] @ u_r
    u_l = p0.conj().copy()
    for nt in range(NSLICE - 1, mid - 1, -1):
        u_l = u_l @ slices[nt]

    overlap = np.dot(u_l, u_r)
    gbar = (nbos / overlap) * np.outer(u_r, u_l)
    grupc = gbar.T
    grdoc = grupc.conj()

    gg = (nbos - 1.0) / nbos
    kin = 0.0
    for ix in range(NLX):
        jj = (ix + 1) % NLX
        if is_rank1:
            kin += np.real(grupc[ix, jj] + grupc[jj, ix]) / LQ
        else:
            kin += np.real(grupc[ix, jj] + grupc[jj, ix] + grdoc[ix, jj] + grdoc[jj, ix]) / LQ

    if is_rank1:
        dbl = 0.0
        sq = float(np.sum(gg * np.real(np.diag(grupc) ** 2) + np.real(np.diag(grupc))) / LQ)
        energy = kin + (u1 + u2) * sq
    else:
        dbl = float(np.sum(np.real(np.diag(grupc) * np.diag(grdoc))) / LQ)
        sq = float(
            np.sum(
                gg * np.real(np.diag(grupc) ** 2 + np.diag(grdoc) ** 2)
                + np.real(np.diag(grupc) + np.diag(grdoc))
            )
            / LQ
        )
        energy = kin + u1 * (sq - 2.0 * dbl) + u2 * (sq + 2.0 * dbl)

    return {"energy": energy, "kinetic": kin, "doubleOcc": dbl, "squareOcc": sq}


@unittest.skipUnless(
    platform.system() == "Linux" and EXE.is_file() and shutil.which("mpirun") is not None,
    "requires built bpqmc.out and mpirun on Linux/WSL",
)
class FixedFieldPropagatorTests(unittest.TestCase):
    def _run_fixed_field_check(self, trial_type: str, u1: float, u2: float, nbos: int) -> None:
        fields = prescribed_fields()
        ref = dense_fixed_field_observables(fields, u1, u2, nbos, is_rank1=(trial_type == "rank1"))
        with tempfile.TemporaryDirectory() as tmp:
            env = os.environ.copy()
            for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMBA_NUM_THREADS"):
                env.setdefault(k, "1")
            for nwrap in (1, 2, NSLICE):
                d = Path(tmp) / f"wrap-{nwrap}"
                d.mkdir()
                (d / "bpqmc.nml").write_text(
                    "&bpqmc_meta\n schema='bpqmc_v1'\n/\n"
                    f"&model\n lattice_type='1d_chain'\n trial_type='{trial_type}'\n updater='local'\n"
                    f" t_hop=1.0d0\n U1={u1}d0\n U2={u2}d0\n Nbos={nbos}\n/\n"
                    f"&lattice\n Nlx={NLX}\n Nly={NLY}\n Ltrot={NSLICE}\n Beta={BETA}d0\n"
                    f" NlxTherm={NLX}\n NlyTherm={NLY}\n LtrotTherm={NSLICE}\n/\n"
                    f"&sampling\n Nwrap={nwrap}\n Nbin={NBIN}\n Nsweep=1\n shiftLoc=0.0d0\n is_warm=.false.\n/\n",
                    encoding="utf-8",
                )
                (d / "confin.txt").write_text(
                    "13579\n" + "".join(f"{val:.17g}\n" for val in fields.ravel()),
                    encoding="utf-8",
                )
                (d / "seeds.txt").write_text("24681\n", encoding="utf-8")
                subprocess.run(["mpirun", "-np", "1", str(EXE)], cwd=d, env=env, check=True, capture_output=True)

                for name, expected in ref.items():
                    vals = [float(line.strip()) for line in (d / name).read_text().splitlines() if line.strip()]
                    self.assertEqual(len(vals), NBIN)
                    for actual in vals:
                        with self.subTest(trial=trial_type, nwrap=nwrap, observable=name):
                            self.assertAlmostEqual(actual, expected, delta=TOLERANCE)

    def test_fixed_field_rank2_with_u1_and_u2(self):
        self._run_fixed_field_check("rank2_product", u1=0.7, u2=-0.25, nbos=4)

    def test_fixed_field_rank1_with_u2(self):
        self._run_fixed_field_check("rank1", u1=0.0, u2=-0.35, nbos=4)


if __name__ == "__main__":
    unittest.main()
