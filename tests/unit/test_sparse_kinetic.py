"""Unit/regression test & benchmark for O(N) sparse CSR Taylor kinetic propagation."""
from __future__ import annotations

import os
from pathlib import Path
import platform
import re
import shlex
import shutil
import subprocess
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[2]
OBJ_DIR = ROOT / "src/bpqmc/build/obj"
MOD_DIR = ROOT / "src/bpqmc/build/mod"

FORTRAN_SPARSE_TEST_DRIVER = r"""
program test_sparse_kinetic
    use CalcBasic
    use MyLattice
    use NonInteract
    use MyMats
    implicit none

    logical :: ok
    ok = .true.

    ! Case 1: Kagome L=12 (N=432), Dtau=0.1, imbalance=0.0
    call run_case('kagome', 12, 12, 0.1d0, 0.0d0, .true., 400, ok)
    ! Case 2: Kagome L=12 (N=432), Dtau=0.1, imbalance=0.3
    call run_case('kagome', 12, 12, 0.1d0, 0.3d0, .true., 200, ok)
    ! Case 3: Triangular L=12 (N=144), Dtau=0.05
    call run_case('triangular', 12, 12, 0.05d0, 0.0d0, .true., 800, ok)
    ! Case 4: Triangular L=12 (N=144), Dtau=0.10
    call run_case('triangular', 12, 12, 0.10d0, 0.0d0, .true., 800, ok)
    ! Case 5: Small lattice fallback (Triangular L=4, N=16 < 64)
    call run_fallback_case('triangular', 4, 4, 0.05d0, 0.0d0, ok)
    ! Case 6: Stiff eta fallback (Triangular L=8, N=64, Dtau=0.5 => eta=1.5 > 1.0)
    call run_fallback_case('triangular', 8, 8, 0.50d0, 0.0d0, ok)

    if (.not. ok) error stop 1

contains
    subroutine setup_lattice(lat_name, lx, ly, dt, imb, Latt)
        character(len=*), intent(in) :: lat_name
        integer, intent(in) :: lx, ly
        real(kind=8), intent(in) :: dt, imb
        type(Lattice), intent(out) :: Latt

        lattice_type = lat_name
        call set_lattice_layout()
        Nlx = lx
        Nly = ly
        Lq = Nlx * Nly
        Ndim = Lq * Norb
        t_hop = 1.0d0
        RT = t_hop
        Dtau = dt
        imbalance = imb
        call Lattice_make(Latt)
    end subroutine setup_lattice

    subroutine build_dense_ref(Latt, rexpP, rexpM, expP, expM)
        type(Lattice), intent(in) :: Latt
        real(kind=8), allocatable, intent(out) :: rexpP(:,:), rexpM(:,:)
        complex(kind=8), allocatable, intent(out) :: expP(:,:), expM(:,:)
        complex(kind=8), allocatable :: HamT(:,:), Hlp1(:,:), Hlp1dag(:,:), t1(:,:), t2(:,:)
        real(kind=8), allocatable :: WC(:)
        integer :: nr, nl
        complex(kind=8) :: d1, d2

        allocate(HamT(Ndim, Ndim), Hlp1(Ndim, Ndim), Hlp1dag(Ndim, Ndim))
        allocate(t1(Ndim, Ndim), t2(Ndim, Ndim), WC(Ndim))
        allocate(expP(Ndim, Ndim), expM(Ndim, Ndim), rexpP(Ndim, Ndim), rexpM(Ndim, Ndim))

        call def_hamT(HamT, Latt)
        call diag(HamT, Hlp1, WC)
        Hlp1dag = dconjg(transpose(Hlp1))
        do nr = 1, Ndim
            d1 = dcmplx(exp(-0.5d0 * Dtau * WC(nr)), 0.d0)
            d2 = dcmplx(exp( 0.5d0 * Dtau * WC(nr)), 0.d0)
            do nl = 1, Ndim
                t1(nl, nr) = Hlp1(nl, nr) * d1
                t2(nl, nr) = Hlp1(nl, nr) * d2
            enddo
        enddo
        call mmult(expP, t1, Hlp1dag)
        call mmult(expM, t2, Hlp1dag)
        rexpP = real(expP, kind=8)
        rexpM = real(expM, kind=8)
        deallocate(WC, t2, t1, Hlp1dag, Hlp1, HamT)
    end subroutine build_dense_ref

    real(kind=8) function rel_l2_err(a, b) result(err)
        complex(kind=8), intent(in) :: a(:), b(:)
        real(kind=8) :: num, den
        num = sqrt(sum(abs(a - b)**2))
        den = max(1.d-300, sqrt(sum(abs(b)**2)))
        err = num / den
    end function rel_l2_err

    subroutine run_case(lat_name, lx, ly, dt, imb, expect_csr, nbench, ok)
        character(len=*), intent(in) :: lat_name
        integer, intent(in) :: lx, ly, nbench
        real(kind=8), intent(in) :: dt, imb
        logical, intent(in) :: expect_csr
        logical, intent(inout) :: ok

        type(Lattice) :: Latt
        type(OperatorKinetic) :: OpT
        real(kind=8), allocatable :: rexpP(:,:), rexpM(:,:), rvin(:,:), rvout(:,:)
        complex(kind=8), allocatable :: expP(:,:), expM(:,:)
        complex(kind=8), allocatable :: v0(:,:), vr(:,:), vl(:,:), vref(:,:), mR(:,:), mL(:,:), mref(:,:)
        real(kind=8) :: e_rf, e_ri, e_lf, e_li, e_mr, e_ml, max_e, t_csr, t_den, speedup
        integer :: i, k, nflag
        integer(kind=8) :: c0, c1, crate
        external :: DGEMM

        call setup_lattice(lat_name, lx, ly, dt, imb, Latt)
        call OpT%make()
        call OpT%set(Latt)

        if (OpT%use_csr .neqv. expect_csr) then
            write(6,'(A,A,A,L1)') 'FAIL use_csr mismatch for ', trim(lat_name), ': ', OpT%use_csr
            ok = .false.
            return
        endif

        call build_dense_ref(Latt, rexpP, rexpM, expP, expM)
        allocate(v0(Ndim, 1), vr(Ndim, 1), vl(1, Ndim), vref(Ndim, 1))
        allocate(rvin(Ndim, 2), rvout(Ndim, 2))
        allocate(mR(Ndim, 3), mL(3, Ndim), mref(Ndim, 3))

        do i = 1, Ndim
            v0(i, 1) = dcmplx(sin(0.37d0 * i) + 0.25d0 * cos(0.91d0 * i), &
                              cos(0.53d0 * i) - 0.19d0 * sin(1.13d0 * i))
        enddo

        ! Right forward (exp(-0.5*Dtau*T) * v)
        vr = v0
        call OpT%mmult_R(vr, 1)
        vref(:, 1) = matmul(expP, v0(:, 1))
        e_rf = rel_l2_err(vr(:, 1), vref(:, 1))

        ! Right inverse (exp(+0.5*Dtau*T) * v)
        vr = v0
        call OpT%mmult_R(vr, -1)
        vref(:, 1) = matmul(expM, v0(:, 1))
        e_ri = rel_l2_err(vr(:, 1), vref(:, 1))

        ! Left forward (v^T * exp(-0.5*Dtau*T))
        vl(1, :) = v0(:, 1)
        call OpT%mmult_L(vl, 1)
        vref(:, 1) = matmul(v0(:, 1), expP)
        e_lf = rel_l2_err(vl(1, :), vref(:, 1))

        ! Left inverse (v^T * exp(+0.5*Dtau*T))
        vl(1, :) = v0(:, 1)
        call OpT%mmult_L(vl, -1)
        vref(:, 1) = matmul(v0(:, 1), expM)
        e_li = rel_l2_err(vl(1, :), vref(:, 1))

        ! Multi-column right and multi-row left checks
        do k = 1, 3
            do i = 1, Ndim
                mR(i, k) = dcmplx(cos(0.21d0 * dble(i) * dble(k)), sin(0.47d0 * dble(i) + 0.3d0 * dble(k)))
                mL(k, i) = mR(i, k)
            enddo
        enddo
        call mmult(mref, expP, mR)
        call OpT%mmult_R(mR, 1)
        e_mr = 0.d0
        do k = 1, 3
            e_mr = max(e_mr, rel_l2_err(mR(:, k), mref(:, k)))
        enddo

        mref = transpose(matmul(mL, expM))
        call OpT%mmult_L(mL, -1)
        e_ml = 0.d0
        do k = 1, 3
            e_ml = max(e_ml, rel_l2_err(mL(k, :), mref(:, k)))
        enddo

        max_e = max(e_rf, e_ri, e_lf, e_li, e_mr, e_ml)

        ! Benchmark CSR vs dense DGEMM (forward + inverse pairs)
        call SYSTEM_CLOCK(COUNT_RATE=crate)
        vr = v0
        call OpT%mmult_R(vr, 1)
        call OpT%mmult_R(vr, -1)

        call SYSTEM_CLOCK(COUNT=c0)
        do k = 1, nbench
            nflag = 1
            call OpT%mmult_R(vr, nflag)
            nflag = -1
            call OpT%mmult_R(vr, nflag)
        enddo
        call SYSTEM_CLOCK(COUNT=c1)
        t_csr = dble(c1 - c0) / dble(crate)

        do i = 1, Ndim
            rvin(i, 1) = real(v0(i, 1), kind=8)
            rvin(i, 2) = aimag(v0(i, 1))
        enddo
        call DGEMM('N', 'N', Ndim, 2, Ndim, 1.d0, rexpP, Ndim, rvin, Ndim, 0.d0, rvout, Ndim)
        call SYSTEM_CLOCK(COUNT=c0)
        do k = 1, nbench
            call DGEMM('N', 'N', Ndim, 2, Ndim, 1.d0, rexpP, Ndim, rvin, Ndim, 0.d0, rvout, Ndim)
            call DGEMM('N', 'N', Ndim, 2, Ndim, 1.d0, rexpM, Ndim, rvout, Ndim, 0.d0, rvin, Ndim)
        enddo
        call SYSTEM_CLOCK(COUNT=c1)
        t_den = dble(c1 - c0) / dble(crate)
        speedup = t_den / max(t_csr, 1.d-12)

        write(6,'(A,A,A,I0,A,I0,A,F6.3,A,I0,A,I0,A,ES10.3,A,F8.4,A,F8.4,A,F6.2,A)') &
            'CASE ', trim(lat_name), ' L=', lx, ' N=', Ndim, ' dt=', dt, &
            ' imb_m=', nint(imb * 1000.d0), ' K=', OpT%taylor_order, &
            ' max_rel_err=', max_e, ' t_csr=', t_csr, ' t_dense=', t_den, &
            ' speedup=', speedup, 'x'

        if (max_e >= 1.d-14) then
            write(6,'(A,ES20.12)') 'FAIL error exceeded 1e-14: ', max_e
            ok = .false.
        endif

        deallocate(mref, mL, mR, rvout, rvin, vref, vl, vr, v0)
        deallocate(rexpM, rexpP, expM, expP)
    end subroutine run_case

    subroutine run_fallback_case(lat_name, lx, ly, dt, imb, ok)
        character(len=*), intent(in) :: lat_name
        integer, intent(in) :: lx, ly
        real(kind=8), intent(in) :: dt, imb
        logical, intent(inout) :: ok
        type(Lattice) :: Latt
        type(OperatorKinetic) :: OpT

        call setup_lattice(lat_name, lx, ly, dt, imb, Latt)
        call OpT%make()
        call OpT%set(Latt)
        write(6,'(A,A,A,I0,A,I0,A,F6.3,A,L1)') &
            'FALLBACK ', trim(lat_name), ' L=', lx, ' N=', Ndim, ' dt=', dt, ' use_csr=', OpT%use_csr
        if (OpT%use_csr) then
            write(6,'(A)') 'FAIL expected dense fallback'
            ok = .false.
        endif
    end subroutine run_fallback_case
end program test_sparse_kinetic
"""


def _print_make_config() -> dict[str, str]:
    out = subprocess.check_output(["make", "-s", "-C", str(ROOT / "src/bpqmc"), "print-config"], text=True)
    cfg: dict[str, str] = {}
    for line in out.splitlines():
        if "=" in line:
            k, v = line.split("=", 1)
            cfg[k.strip()] = v.strip()
    return cfg


@unittest.skipUnless(
    platform.system() == "Linux" and OBJ_DIR.is_dir() and shutil.which("make") is not None,
    "requires built BPQMC object files on Linux/WSL",
)
class SparseKineticTests(unittest.TestCase):
    def test_csr_taylor_matches_dense_propagator_on_kagome_and_triangular(self):
        cfg = _print_make_config()
        fc = cfg["FC"]
        ldlibs = shlex.split(cfg["LDLIBS"])
        objs = sorted(str(p) for p in OBJ_DIR.glob("*.o") if p.name != "main.o")
        self.assertTrue(objs, "Expected compiled solver object files in src/bpqmc/build/obj")

        env = os.environ.copy()
        for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMBA_NUM_THREADS"):
            env[k] = "1"

        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            src = tdir / "test_sparse_kinetic.f90"
            exe = tdir / "test_sparse_kinetic.out"
            src.write_text(FORTRAN_SPARSE_TEST_DRIVER, encoding="utf-8", newline="\n")
            comp = subprocess.run(
                [fc, "-O3", f"-I{MOD_DIR}", str(src), *objs, "-o", str(exe), *ldlibs],
                env=env,
                capture_output=True,
                text=True,
                timeout=60,
            )
            self.assertEqual(comp.returncode, 0, msg=comp.stdout + comp.stderr)
            run = subprocess.run([str(exe)], env=env, capture_output=True, text=True, timeout=60)
            self.assertEqual(run.returncode, 0, msg=run.stdout + run.stderr)
            errs = [float(m) for m in re.findall(r"max_rel_err=\s*([0-9.EDed+-]+)", run.stdout)]
            self.assertEqual(len(errs), 4, msg=run.stdout)
            for err in errs:
                self.assertLess(err, 1.0e-14, msg=run.stdout)


if __name__ == "__main__":
    unittest.main()
