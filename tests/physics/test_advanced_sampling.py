"""Physics & algorithmic verification for auto_shift and correlated two-site pair moves."""
from __future__ import annotations

import json
import os
from pathlib import Path
import platform
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
import unittest

from benchmarks.analysis import compare_to_ed, summarize_run_dir

ROOT = Path(__file__).resolve().parents[2]
EXE = ROOT / "src/bpqmc/build/bpqmc.out"
OBJ_DIR = ROOT / "src/bpqmc/build/obj"
MOD_DIR = ROOT / "src/bpqmc/build/mod"
ED_SCRIPT = ROOT / "benchmarks/ed/ed_bpqmc.py"


def _base_env() -> dict[str, str]:
    env = os.environ.copy()
    for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMBA_NUM_THREADS"):
        env.setdefault(k, "1")
    return env


def _f64(val: float) -> str:
    s = f"{float(val):.12g}"
    return s.replace("e", "d").replace("E", "d") if ("e" in s or "E" in s) else f"{s}d0"


def _write_case(case: dict, run_dir: Path, np_ranks: int = 1) -> None:
    run_dir.mkdir(parents=True, exist_ok=True)
    sampling_lines = [
        f"    Nwrap = {case.get('Nwrap', 5)}",
        f"    Nbin = {case['Nbin']}",
        f"    Nsweep = {case['Nsweep']}",
        f"    shiftLoc = {_f64(case.get('shiftLoc', 1.5))}",
        "    is_tau = .false.",
        f"    Nthermal = {case.get('Nthermal', 0)}",
        f"    is_warm = {'.true.' if case.get('is_warm', True) else '.false.'}",
        f"    Nwarm = {case.get('Nwarm', 20)}",
        f"    shiftWarm = {_f64(case.get('shiftWarm', 1.5))}, {_f64(case.get('shiftWarm', 1.5))}",
    ]
    for key in ("auto_shift", "target_accept", "shift_min", "shift_max", "pair_move_prob"):
        if key in case:
            val = case[key]
            if isinstance(val, bool):
                sampling_lines.append(f"    {key} = {'.true.' if val else '.false.'}")
            else:
                sampling_lines.append(f"    {key} = {_f64(val)}")
    nml = (
        "&bpqmc_meta\n    schema = 'bpqmc_v1'\n/\n"
        "&model\n"
        f"    lattice_type = '{case['lattice_type']}'\n"
        f"    trial_type = '{case['trial_type']}'\n"
        f"    updater = '{case.get('updater', 'local')}'\n"
        f"    t_hop = {_f64(case.get('t_hop', 1.0))}\n"
        f"    U1 = {_f64(case['U1'])}\n"
        f"    U2 = {_f64(case['U2'])}\n"
        f"    Nbos = {case['Nbos']}\n"
        f"    imbalance = {_f64(case.get('imbalance', 0.0))}\n"
        "    allow_sign_problem = .false.\n/\n"
        "&lattice\n"
        f"    Nlx = {case['Nlx']}\n"
        f"    Nly = {case['Nly']}\n"
        f"    Ltrot = {case['Ltrot']}\n"
        f"    Beta = {_f64(case['Beta'])}\n"
        f"    NlxTherm = {case['Nlx']}\n"
        f"    NlyTherm = {case['Nly']}\n"
        f"    LtrotTherm = {case['Ltrot']}\n/\n"
        "&sampling\n" + "\n".join(sampling_lines) + "\n/\n"
        "&init\n"
        "    iniType = 2\n"
        "    iniAmpl = 0.1d0\n"
        "    iniBias = 0.0d0, 0.0d0\n"
        "    iniHam = 0\n"
        "    iniTwist = 0.0d0\n/\n"
    )
    (run_dir / "bpqmc.nml").write_text(nml, encoding="utf-8", newline="\n")
    (run_dir / "confin.txt").write_text("0\n", encoding="utf-8", newline="\n")
    seeds = "\n".join(str(case.get("seed_base", 55001) + 1000 * r) for r in range(max(4, np_ranks)))
    (run_dir / "seeds.txt").write_text(seeds + "\n", encoding="utf-8", newline="\n")


def _extract_info_float(info_txt: str, label: str) -> float:
    m = re.search(rf"{re.escape(label)}\s*:\s*([0-9.EDed+-]+)", info_txt)
    if m is None:
        raise AssertionError(f"Label {label!r} not found in info.txt:\n{info_txt}")
    return float(m.group(1).replace("D", "E").replace("d", "e"))


def _print_make_config() -> dict[str, str]:
    out = subprocess.check_output(["make", "-s", "-C", str(ROOT / "src/bpqmc"), "print-config"], text=True)
    cfg: dict[str, str] = {}
    for line in out.splitlines():
        if "=" in line:
            k, v = line.split("=", 1)
            cfg[k.strip()] = v.strip()
    return cfg


FORTRAN_PAIR_RATIO_DRIVER = r"""
program test_pair_ratio
    use CalcBasic, only: Ndim, Nbos, Dtau
    use LocalU_mod, only: LocalU_expm1_complex, LocalU_pair_delta_term, LocalU_pair_overlap_ratio
    implicit none
    integer, parameter :: N = 5, Nslice = 4
    complex(kind=8) :: H(N, N), B_left(N, N), B_right(N, N), P_R(N), P_L(N)
    complex(kind=8) :: B_mid(N, N), B_mid_new(N, N), B_tot(N, N), tmp(N), UUR(N), UUL(N)
    complex(kind=8) :: alpha, darg_i, darg_j, delta_i, delta_j, ov_old, ov_new, ov_fast
    complex(kind=8) :: r_dense, r_fast, dterm
    real(kind=8) :: phi(N), phi_new(N), u_list(2), dval, max_err, err
    real(kind=8) :: log_w_dense, log_w_fast, max_w_err, w_err
    integer :: ic, isite, jsite, imode, nt, k, Nb_list(2)

    Ndim = N
    Dtau = 0.1d0
    max_err = 0.d0
    max_w_err = 0.d0

    ! Build a simple non-diagonal symmetric Hermitian hopping-like matrix propagator via Taylor series
    H = dcmplx(0.d0, 0.d0)
    do k = 1, N
        H(k, mod(k, N) + 1) = dcmplx(1.d0, 0.d0)
        H(mod(k, N) + 1, k) = dcmplx(1.d0, 0.d0)
    enddo

    ! Build deterministic non-trivial left/right propagators and trial states
    do k = 1, N
        P_R(k) = dcmplx(cos(0.37d0 * k), 0.25d0 * sin(0.61d0 * k))
        P_L(k) = dcmplx(cos(0.29d0 * k + 0.1d0), -0.31d0 * sin(0.43d0 * k))
    enddo

    B_left = dcmplx(0.d0, 0.d0)
    B_right = dcmplx(0.d0, 0.d0)
    do k = 1, N
        B_left(k, k) = dcmplx(1.d0, 0.d0)
        B_right(k, k) = dcmplx(1.d0, 0.d0)
    enddo
    do nt = 1, Nslice
        do k = 1, N
            B_right(k, mod(k, N) + 1) = B_right(k, mod(k, N) + 1) + dcmplx(0.11d0 * nt, 0.03d0 * k)
            B_left(mod(k, N) + 1, k)  = B_left(mod(k, N) + 1, k)  + dcmplx(0.09d0 * nt, -0.04d0 * k)
        enddo
    enddo

    u_list = (/ 1.5d0, -0.35d0 /)
    Nb_list = (/ 4, 50000 /)

    ! Test complex rank2_product (U1>0 and U2<0) and real rank1 (U2<0) across pairs, modes, and scales
    do ic = 1, 3
        if (ic == 1) then
            alpha = dcmplx(0.d0, sqrt(2.d0 * u_list(1) * Dtau))
        elseif (ic == 2) then
            alpha = dcmplx(sqrt(-2.d0 * u_list(2) * Dtau), 0.d0)
        else
            alpha = dcmplx(sqrt(-2.d0 * u_list(2) * Dtau), 0.d0)
            P_R = dcmplx(dble(P_R), 0.d0)
            P_L = dcmplx(dble(P_L), 0.d0)
            B_left = dcmplx(dble(B_left), 0.d0)
            B_right = dcmplx(dble(B_right), 0.d0)
        endif

        do k = 1, N
            phi(k) = -0.6d0 + 0.35d0 * sin(0.73d0 * k + 0.2d0 * ic)
        enddo

        B_mid = dcmplx(0.d0, 0.d0)
        do k = 1, N
            B_mid(k, k) = exp(alpha * phi(k))
        enddo

        ! Full propagated vectors with V_tau(phi) included on left of UUR
        tmp = matmul(B_right, P_R)
        UUR = matmul(B_mid, tmp)
        UUL = matmul(conjg(P_L), B_left)
        ov_old = sum(UUL * UUR)

        do isite = 1, N
            do jsite = 1, N
                if (isite == jsite) cycle
                do imode = 1, 5
                    phi_new = phi
                    if (imode == 1) then
                        dval = 0.43d0
                        phi_new(isite) = phi(isite) + dval
                        phi_new(jsite) = phi(jsite) - dval
                    elseif (imode == 2) then
                        dval = 1.d-7
                        phi_new(isite) = phi(isite) + dval
                        phi_new(jsite) = phi(jsite) - dval
                    elseif (imode == 3) then
                        phi_new(isite) = phi(jsite)
                        phi_new(jsite) = phi(isite)
                    elseif (imode == 4) then
                        dval = 0.31d0
                        phi_new(isite) = phi(isite) + dval
                        phi_new(jsite) = phi(jsite) + dval
                    else
                        dval = 1.25d0
                        phi_new(isite) = phi(isite) + dval
                        phi_new(jsite) = phi(jsite) - dval
                    endif

                    ! Independent full dense matrix recomputation: P_L^\dagger (B_left B_mid_new B_right) P_R
                    B_mid_new = dcmplx(0.d0, 0.d0)
                    do k = 1, N
                        B_mid_new(k, k) = exp(alpha * phi_new(k))
                    enddo
                    B_tot = matmul(B_left, matmul(B_mid_new, B_right))
                    ov_new = dot_product(P_L, matmul(B_tot, P_R))
                    r_dense = ov_new / ov_old

                    ! Exact O(1) solver routines
                    darg_i = alpha * (phi_new(isite) - phi(isite))
                    darg_j = alpha * (phi_new(jsite) - phi(jsite))
                    delta_i = LocalU_expm1_complex(darg_i)
                    delta_j = LocalU_expm1_complex(darg_j)
                    dterm = LocalU_pair_delta_term(delta_i, delta_j, UUR(isite), UUL(isite), &
                                                   UUR(jsite), UUL(jsite), ov_old)
                    r_fast = LocalU_pair_overlap_ratio(delta_i, delta_j, UUR(isite), UUL(isite), &
                                                       UUR(jsite), UUL(jsite), ov_old)
                    ov_fast = ov_old + delta_i * UUR(isite) * UUL(isite) + delta_j * UUR(jsite) * UUL(jsite)

                    err = max(abs(r_fast - r_dense), abs(ov_fast - ov_new) / max(1.d0, abs(ov_old)))
                    if (err > max_err) max_err = err

                    ! Verify log-weight consistency at Nb=4 and Nb=50000 for tiny shift (imode==2)
                    if (imode == 2) then
                        do k = 1, 2
                            Nbos = Nb_list(k)
                            if (ic == 3) then
                                log_w_dense = dble(Nbos) * log(abs(r_dense))
                                log_w_fast  = dble(Nbos) * log(abs(dcmplx(1.d0, 0.d0) + dterm))
                            else
                                log_w_dense = 2.d0 * dble(Nbos) * log(abs(r_dense))
                                log_w_fast  = 2.d0 * dble(Nbos) * log(abs(dcmplx(1.d0, 0.d0) + dterm))
                            endif
                            w_err = abs(log_w_fast - log_w_dense) / max(1.d0, abs(log_w_dense))
                            if (w_err > max_w_err) max_w_err = w_err
                        enddo
                    endif
                enddo
            enddo
        enddo
    enddo

    write(6,'(A,ES24.16)') 'MAX_RATIO_ERR=', max_err
    write(6,'(A,ES24.16)') 'MAX_WEIGHT_ERR=', max_w_err
    if (max_err > 1.d-12 .or. max_w_err > 1.d-10) error stop 1
end program test_pair_ratio
"""


@unittest.skipUnless(
    platform.system() == "Linux" and EXE.is_file() and shutil.which("mpirun") is not None,
    "requires built bpqmc.out and mpirun on Linux/WSL",
)
class AdvancedSamplingTests(unittest.TestCase):
    def _assert_ed_case(self, case: dict, np_ranks: int = 1) -> str:
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp) / case["id"]
            _write_case(case, d, np_ranks=np_ranks)
            env = _base_env()
            subprocess.run(["mpirun", "-np", str(np_ranks), str(EXE)], cwd=d, env=env, check=True, capture_output=True, text=True)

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
            ed_params_path = d / "ed_params.json"
            ed_out_path = d / "ed_result.json"
            ed_params_path.write_text(json.dumps(ed_params, indent=2) + "\n", encoding="utf-8")
            subprocess.run([sys.executable, str(ED_SCRIPT), "--params", str(ed_params_path), "-o", str(ed_out_path)], env=env, check=True)
            ed_data = json.loads(ed_out_path.read_text(encoding="utf-8"))
            qmc_summary = summarize_run_dir(d, discard_bins=case.get("discard_bins", 8))
            checks = compare_to_ed(qmc_summary, ed_data["observables"], z_limit=4.5, abs_floor=0.08)
            for row in checks:
                with self.subTest(case=case["id"], observable=row["observable"]):
                    self.assertTrue(
                        row["ok"],
                        f"{case['id']} {row['observable']}: bpqmc={row['bpqmc_mean']:.6f}±{row['bpqmc_sem']:.6f}, ed={row['ed']:.6f}",
                    )
            return (d / "info.txt").read_text(encoding="utf-8")

    def test_exact_two_site_ratio_matches_dense_propagator(self):
        cfg = _print_make_config()
        fc = cfg["FC"]
        ldlibs = shlex.split(cfg["LDLIBS"])
        objs = sorted(str(p) for p in OBJ_DIR.glob("*.o") if p.name != "main.o")
        self.assertTrue(objs, "Expected compiled solver object files in src/bpqmc/build/obj")
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            src = tdir / "test_pair_ratio.f90"
            exe = tdir / "test_pair_ratio.out"
            src.write_text(FORTRAN_PAIR_RATIO_DRIVER, encoding="utf-8", newline="\n")
            cmd = [fc, "-O2", f"-I{MOD_DIR}", str(src), *objs, "-o", str(exe), *ldlibs]
            comp = subprocess.run(cmd, env=_base_env(), capture_output=True, text=True, timeout=60)
            self.assertEqual(comp.returncode, 0, msg=comp.stdout + comp.stderr)
            run = subprocess.run([str(exe)], env=_base_env(), capture_output=True, text=True, timeout=30)
            self.assertEqual(run.returncode, 0, msg=run.stdout + run.stderr)
            m = re.search(r"MAX_RATIO_ERR=\s*([0-9.EDed+-]+)", run.stdout)
            self.assertIsNotNone(m, msg=run.stdout)
            max_err = float(m.group(1).replace("D", "E").replace("d", "e"))
            self.assertLess(max_err, 1.0e-12, msg=run.stdout)

    def test_pair_moves_match_ed_across_lattices_and_trials(self):
        cases = [
            {
                "id": "pair_1d_chain_u1",
                "lattice_type": "1d_chain",
                "trial_type": "rank2_product",
                "U1": 1.0,
                "U2": 0.0,
                "Nbos": 4,
                "Nlx": 4,
                "Nly": 1,
                "Ltrot": 80,
                "Beta": 8.0,
                "Nwrap": 5,
                "Nwarm": 30,
                "Nbin": 40,
                "Nsweep": 25,
                "discard_bins": 8,
                "shiftLoc": 1.5,
                "pair_move_prob": 0.5,
                "seed_base": 51001,
            },
            {
                "id": "pair_triangular_u1_u2_auto",
                "lattice_type": "triangular",
                "trial_type": "rank2_product",
                "U1": 1.5,
                "U2": -0.2,
                "Nbos": 3,
                "Nlx": 2,
                "Nly": 2,
                "Ltrot": 80,
                "Beta": 8.0,
                "Nwrap": 5,
                "Nwarm": 30,
                "Nbin": 40,
                "Nsweep": 25,
                "discard_bins": 8,
                "shiftLoc": 5.0,
                "auto_shift": True,
                "target_accept": 0.5,
                "pair_move_prob": 0.5,
                "seed_base": 52001,
            },
            {
                "id": "pair_kagome_u1_u2_imb",
                "lattice_type": "kagome",
                "trial_type": "rank2_product",
                "U1": 1.5,
                "U2": -0.1,
                "Nbos": 2,
                "imbalance": 0.3,
                "Nlx": 2,
                "Nly": 1,
                "Ltrot": 80,
                "Beta": 8.0,
                "Nwrap": 5,
                "Nwarm": 30,
                "Nbin": 40,
                "Nsweep": 25,
                "discard_bins": 8,
                "shiftLoc": 1.5,
                "pair_move_prob": 0.5,
                "seed_base": 53001,
            },
            {
                "id": "pair_rank1_triangular_u2",
                "lattice_type": "triangular",
                "trial_type": "rank1",
                "U1": 0.0,
                "U2": -0.25,
                "Nbos": 4,
                "Nlx": 2,
                "Nly": 2,
                "Ltrot": 80,
                "Beta": 8.0,
                "Nwrap": 5,
                "Nwarm": 30,
                "Nbin": 40,
                "Nsweep": 25,
                "discard_bins": 8,
                "shiftLoc": 1.5,
                "pair_move_prob": 0.5,
                "seed_base": 54001,
            },
            {
                "id": "pair_only_ergodicity_1d",
                "lattice_type": "1d_chain",
                "trial_type": "rank2_product",
                "U1": 1.0,
                "U2": -0.1,
                "Nbos": 3,
                "Nlx": 4,
                "Nly": 1,
                "Ltrot": 80,
                "Beta": 8.0,
                "Nwrap": 5,
                "Nwarm": 30,
                "Nbin": 45,
                "Nsweep": 25,
                "discard_bins": 10,
                "shiftLoc": 1.5,
                "pair_move_prob": 1.0,
                "seed_base": 55001,
            },
        ]
        for case in cases:
            with self.subTest(case=case["id"]):
                info_txt = self._assert_ed_case(case)
                self.assertIn("Accept_U", info_txt)
                self.assertIn("_pair", info_txt)

    def test_auto_shift_rescues_large_nbos_and_freezes_during_measurement(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = {
                "lattice_type": "1d_chain",
                "trial_type": "rank2_product",
                "U1": 1.0,
                "U2": 0.0,
                "Nbos": 50000,
                "Nlx": 4,
                "Nly": 1,
                "Ltrot": 20,
                "Beta": 2.0,
                "Nwrap": 5,
                "Nwarm": 30,
                "Nthermal": 0,
                "Nbin": 20,
                "Nsweep": 10,
                "shiftLoc": 5.0,
                "shiftWarm": 5.0,
                "seed_base": 61001,
            }
            # Control: fixed stiff shiftLoc = 5.0 at Nbos = 50000 freezes (< 0.15 acceptance)
            d_fixed = Path(tmp) / "fixed_stiff"
            _write_case({**base, "auto_shift": False}, d_fixed)
            subprocess.run(["mpirun", "-np", "1", str(EXE)], cwd=d_fixed, env=_base_env(), check=True, capture_output=True)
            acc_fixed = _extract_info_float((d_fixed / "info.txt").read_text(encoding="utf-8"), "Accept_U1_shift")
            self.assertLess(acc_fixed, 0.15, msg=f"Expected stiff fixed shiftLoc=5.0 to freeze, got {acc_fixed}")

            # Rescue: auto_shift = .true. adapts into [0.25, 0.75] during warmup and freezes before measurement
            d_auto = Path(tmp) / "auto_rescue"
            _write_case({**base, "auto_shift": True, "target_accept": 0.50}, d_auto)
            subprocess.run(["mpirun", "-np", "1", str(EXE)], cwd=d_auto, env=_base_env(), check=True, capture_output=True)
            info_auto = (d_auto / "info.txt").read_text(encoding="utf-8")
            acc_auto = _extract_info_float(info_auto, "Accept_U1_shift")
            frozen_u1 = _extract_info_float(info_auto, "AutoShift frozen U1 shiftLoc")
            final_u1 = _extract_info_float(info_auto, "Final U1 shiftLoc")
            self.assertLess(frozen_u1, 0.5, msg=f"Expected auto_shift to shrink stiff shiftLoc=5.0, got {frozen_u1}")
            self.assertGreaterEqual(acc_auto, 0.25, msg=info_auto)
            self.assertLessEqual(acc_auto, 0.75, msg=info_auto)
            self.assertEqual(frozen_u1, final_u1, msg="shiftLoc must remain strictly frozen during measurement bins")

    def test_auto_shift_adapts_u1_and_u2_independently_and_with_nthermal(self):
        with tempfile.TemporaryDirectory() as tmp:
            # Dual-channel U1 + U2 at Nbos=50000 with is_warm=.false., Nthermal=20, and pair moves enabled
            case = {
                "lattice_type": "triangular",
                "trial_type": "rank2_product",
                "U1": 1.0,
                "U2": -0.05,
                "Nbos": 50000,
                "Nlx": 2,
                "Nly": 2,
                "Ltrot": 20,
                "Beta": 2.0,
                "Nwrap": 5,
                "is_warm": False,
                "Nwarm": 0,
                "Nthermal": 20,
                "Nbin": 35,
                "Nsweep": 5,
                "shiftLoc": 5.0,
                "auto_shift": True,
                "target_accept": 0.50,
                "shift_min": 1.0e-4,
                "shift_max": 10.0,
                "pair_move_prob": 0.3,
                "seed_base": 62001,
            }
            d = Path(tmp) / "dual_nthermal_mpi2"
            _write_case(case, d, np_ranks=2)
            res = subprocess.run(
                ["mpirun", "-np", "2", str(EXE)],
                cwd=d,
                env=_base_env(),
                check=True,
                capture_output=True,
                text=True,
            )
            self.assertEqual(res.returncode, 0, msg=res.stdout + res.stderr)
            info = (d / "info.txt").read_text(encoding="utf-8")
            frozen_u1 = _extract_info_float(info, "AutoShift frozen U1 shiftLoc")
            final_u1 = _extract_info_float(info, "Final U1 shiftLoc")
            frozen_u2 = _extract_info_float(info, "AutoShift frozen U2 shiftLoc")
            final_u2 = _extract_info_float(info, "Final U2 shiftLoc")
            prod_acc_u1 = _extract_info_float(info, "Prod_Accept_U1_shift")
            prod_acc_u2 = _extract_info_float(info, "Prod_Accept_U2_shift")
            self.assertEqual(frozen_u1, final_u1, msg=info)
            self.assertEqual(frozen_u2, final_u2, msg=info)
            self.assertNotAlmostEqual(frozen_u1, frozen_u2, places=3, msg=info)
            self.assertTrue(0.25 <= prod_acc_u1 <= 0.75, msg=info)
            self.assertTrue(0.25 <= prod_acc_u2 <= 0.75, msg=info)
            self.assertIn("Accept_U1_pair", info)
            self.assertIn("Accept_U2_pair", info)


if __name__ == "__main__":
    unittest.main()
