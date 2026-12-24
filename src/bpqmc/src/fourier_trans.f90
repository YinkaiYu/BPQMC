module FourierTrans_mod
    use DQMC_Model_mod
    use ObserEqual_mod
    use ObserTau_mod
    implicit none

    type, public :: FourierTrans
    contains
        procedure, private, nopass :: m_write_real_1
        procedure, private, nopass :: m_write_real_2
        generic :: write_real => m_write_real_1, m_write_real_2

        procedure, private, nopass :: m_write_cmplx_1
        procedure, private, nopass :: m_write_cmplx_3
        generic :: write_cmplx => m_write_cmplx_1, m_write_cmplx_3

        procedure, private, nopass :: m_write_reciprocal_1
        procedure, private, nopass :: m_write_reciprocal_2
        procedure, private, nopass :: m_write_reciprocal_3
        generic :: write_reciprocal => m_write_reciprocal_1, m_write_reciprocal_2, m_write_reciprocal_3

        procedure, private, nopass :: m_write_k_1
        procedure, private, nopass :: m_write_k_2
        procedure, private, nopass :: m_write_k_3
        generic :: write_k => m_write_k_1, m_write_k_2, m_write_k_3

        procedure, private :: write_obs_equal => m_write_obs_equal
        procedure, private :: write_obs_tau => m_write_obs_tau

        procedure, public :: preq => m_process_obs_equal
        procedure, public :: prtau => m_process_obs_tau
    end type FourierTrans

contains
    subroutine m_write_real_1(gr, filek)
        real(kind=8), dimension(Lq), intent(in) :: gr
        character(len=*), intent(in) :: filek
        integer :: nr
        open(unit=20, file=filek, status='unknown', action="write", position="append")
        do nr = 1, Lq
            write(20,*) Latt%aimj_v(nr, 1), Latt%aimj_v(nr, 2)
            write(20,*) gr(nr)
        enddo
        close(20)
        return
    end subroutine m_write_real_1

    subroutine m_write_real_2(gr, filek)
        real(kind=8), dimension(:,:), intent(in) :: gr
        character(len=*), intent(in) :: filek
        integer :: nr, nf
        open(unit=20, file=filek, status='unknown', action="write", position="append")
        do nr = 1, Lq
            write(20,*) Latt%aimj_v(nr, 1), Latt%aimj_v(nr, 2)
            if (size(gr, 1) == Lq) then
                do nf = 1, Nbond
                    write(20,*) gr(nr, nf)
                enddo
            elseif (size(gr, 2) == Lq) then
                do nf = 1, Naux
                    write(20,*) gr(nf, nr)
                enddo
            else
                write(6,*) "ERROR: incorrect input size in write_real_2"; error stop 1
            endif
        enddo
        close(20)
        return
    end subroutine m_write_real_2

    subroutine m_write_cmplx_1(gr, filek)
        complex(kind=8), dimension(Lq), intent(in) :: gr
        character(len=*), intent(in) :: filek
        integer :: nr
        open(unit=20, file=filek, status='unknown', action="write", position="append")
        do nr = 1, Lq
            write(20,*) Latt%aimj_v(nr, 1), Latt%aimj_v(nr, 2)
            write(20,*) gr(nr)
        enddo
        close(20)
        return
    end subroutine m_write_cmplx_1

    subroutine m_write_cmplx_3(gr, filek)
        complex(kind=8), dimension(Lq, Norb, Norb), intent(in) :: gr
        character(len=*), intent(in) :: filek
        integer :: nr, no1, no2
        open(unit=20, file=filek, status='unknown', action="write", position="append")
        do no2 = 1, Norb
            do no1 = 1, Norb
                do nr = 1, Lq
                    write(20, '(1X,E16.8)', advance='no') real(gr(nr, no1, no2))
                enddo
            enddo
        enddo
        do no2 = 1, Norb
            do no1 = 1, Norb
                do nr = 1, Lq
                    write(20, '(1X,E16.8)', advance='no') aimag(gr(nr, no1, no2))
                enddo
            enddo
        enddo
        write(20, *)
        close(20)
        return
    end subroutine m_write_cmplx_3

    subroutine m_write_reciprocal_1(gk, filek)
        complex(kind=8), dimension(Lq), intent(in) :: gk
        character(len=*), intent(in) :: filek
        integer :: nk
        open(unit=20, file=filek, status='unknown', action="write", position="append")
        do nk = 1, Lq
            write(20,*) Latt%xk_v(nk, 1), Latt%xk_v(nk, 2)
            write(20,*) gk(nk)
        enddo
        close(20)
        return
    end subroutine m_write_reciprocal_1

    subroutine m_write_reciprocal_2(gk, filek)
        complex(kind=8), dimension(Lq, Nbond), intent(in) :: gk
        character(len=*), intent(in) :: filek
        integer :: nk, no
        open(unit=20, file=filek, status='unknown', action="write", position="append")
        do nk = 1, Lq
            write(20,*) Latt%xk_v(nk, 1), Latt%xk_v(nk, 2)
            do no = 1, Nbond
                write(20,*) gk(nk, no)
            enddo
        enddo
        close(20)
        return
    end subroutine m_write_reciprocal_2

    subroutine m_write_reciprocal_3(gk, filek)
        complex(kind=8), dimension(Lq, Nbond, Nbond), intent(in) :: gk
        character(len=*), intent(in) :: filek
        integer :: nk, no1, no2
        open(unit=20, file=filek, status='unknown', action="write", position="append")
        do nk = 1, Lq
            write(20,*) Latt%xk_v(nk, 1), Latt%xk_v(nk, 2)
            do no2 = 1, Nbond
                do no1 = 1, Nbond
                    write(20,*) gk(nk, no1, no2)
                enddo
            enddo
        enddo
        close(20)
        return
    end subroutine m_write_reciprocal_3

    subroutine m_write_k_1(gk, filek, momindex)
        complex(kind=8), dimension(Lq), intent(in) :: gk
        character(len=*), intent(in) :: filek
        integer, intent(in) :: momindex
        open(unit=30, file=filek, status='unknown', action="write", position="append")
        write(30, *) real(gk(momindex)), aimag(gk(momindex))
        close(30)
        return
    end subroutine m_write_k_1

    subroutine m_write_k_2(gk, filek, momindex, nf)
        complex(kind=8), dimension(Lq, Norb), intent(in) :: gk
        character(len=*), intent(in) :: filek
        integer, intent(in) :: momindex, nf
        open(unit=30, file=filek, status='unknown', action="write", position="append")
        write(30,*) real(gk(momindex, nf)), aimag(gk(momindex, nf))
        close(30)
        return
    end subroutine m_write_k_2

    subroutine m_write_k_3(gk, filek, momindex, no1, no2)
        complex(kind=8), dimension(Lq, Norb, Norb), intent(in) :: gk
        character(len=*), intent(in) :: filek
        integer, intent(in) :: momindex, no1, no2
        open(unit=30, file=filek, status='unknown', action="write", position="append")
        write(30,*) real(gk(momindex, no1, no2)), aimag(gk(momindex, no1, no2))
        close(30)
        return
    end subroutine m_write_k_3

    subroutine m_write_obs_equal(this, Obs)
        class(FourierTrans), intent(inout) :: this
        class(ObserEqual), intent(in) :: Obs
        complex(kind=8) :: correlation_up(Lq, Norb, Norb), correlation_do(Lq, Norb, Norb), correlation_updo(Lq)
        complex(kind=8) :: dentot_corr(Lq), dentot_corr_up(Lq), dentot_corr_do(Lq), SF_corr(Lq), temp_corr(Lq)
        complex(kind=8) :: denden_corr(Lq), ntot, denden_structure(Lq)
        complex(kind=8) :: SF_structure(Lq), SF_structure_up(Lq), SF_structure_do(Lq), PF_structure(Lq)
        complex(kind=8) :: C3_structure(Lq), C3_structure_up(Lq)
        complex(kind=8) :: dentot_structure(Lq), dentot_structure_up(Lq), dentot_structure_do(Lq)
        character(len=32) :: filek
        integer :: indexzero, no1, no2, index_K, index_M, nx, ny
        real(kind=8) :: C3breaking, C3breaking_up
        logical :: has_K, has_M

        indexzero = Latt%inv_cell_list(1, 1)
        has_K = (.not. is_1d_chain()) .and. (mod(Nlx, 3) == 0) .and. (mod(Nly, 3) == 0)
        has_M = (mod(Nlx, 2) == 0)

        if (has_K) then
            nx = 2*Nlx/3 + 1
            ny = Nly/3 + 1
            index_K = Latt%inv_cell_list(nx, ny)
        endif
        if (has_M) then
            nx = Nlx/2 + 1
            ny = 1
            index_M = Latt%inv_cell_list(nx, ny)
        endif

        open(unit=80, file='energy', status='unknown', action="write", position="append")
        write(80,*) Obs%energy
        close(80)

        open(unit=80, file='imbalance_energy', status='unknown', action="write", position="append")
        write(80,*) Obs%imbalance_energy
        close(80)

        open(unit=80, file='density', status='unknown', action="write", position="append")
        write(80,*) Obs%density
        close(80)

        open(unit=80, file='density_up', status='unknown', action="write", position="append")
        write(80,*) Obs%density_up
        close(80)

        open(unit=80, file='density_do', status='unknown', action="write", position="append")
        write(80,*) Obs%density_do
        close(80)

        open(unit=80, file='kinetic', status='unknown', action="write", position="append")
        write(80,*) Obs%kinetic
        close(80)

        open(unit=80, file='doubleOcc', status='unknown', action="write", position="append")
        write(80,*) Obs%doubleOcc
        close(80)

        open(unit=80, file='squareOcc', status='unknown', action="write", position="append")
        write(80,*) Obs%squareOcc
        close(80)

        open(unit=80, file='IPR', status='unknown', action="write", position="append")
        write(80,*) Obs%IPR
        close(80)

        open(unit=80, file='nearestOcc', status='unknown', action="write", position="append")
        write(80,*) Obs%nearestOcc
        close(80)

        open(unit=80, file='num_up', status='unknown', action="write", position="append")
        write(80,*) Obs%num_up
        close(80)

        open(unit=80, file='num_do', status='unknown', action="write", position="append")
        write(80,*) Obs%num_do
        close(80)

        open(unit=80, file='numsquare_up', status='unknown', action="write", position="append")
        write(80,*) Obs%numsquare_up
        close(80)

        open(unit=80, file='numsquare_do', status='unknown', action="write", position="append")
        write(80,*) Obs%numsquare_do
        close(80)

        open(unit=80, file='sign_phase', status='unknown', action="write", position="append")
        write(80,*) real(Obs%sign_phase), aimag(Obs%sign_phase)
        close(80)

        if (Norb >= 3) then
            C3breaking = real(sum(Obs%C3_corr))
            C3breaking_up = real(sum(Obs%C3_corr_up))
            open(unit=80, file='C3breaking', status='unknown', action="write", position="append")
            write(80,*) C3breaking
            close(80)
            open(unit=80, file='C3breaking_up', status='unknown', action="write", position="append")
            write(80,*) C3breaking_up
            close(80)
        endif

        dentot_corr_up = dcmplx(0.d0, 0.d0)
        dentot_corr_do = dcmplx(0.d0, 0.d0)
        do no1 = 1, Norb
            do no2 = 1, Norb
                dentot_corr_up = dentot_corr_up + Obs%den_corr_up(:, no1, no2)
                dentot_corr_do = dentot_corr_do + Obs%den_corr_do(:, no1, no2)
            enddo
        enddo

        dentot_corr = dentot_corr_up + dentot_corr_do + Obs%den_corr_updo + Obs%den_corr_updo
        SF_corr = Obs%SF_corr_up + Obs%SF_corr_do
        if (is_rank1) then
            ntot = dcmplx(dble(Nbos) / dble(Norb * Lq), 0.d0)
        else
            ntot = dcmplx(2.d0 * dble(Nbos) / dble(Norb * Lq), 0.d0)
        endif
        denden_corr = dentot_corr + ntot

        call Fourier_R_to_K(Obs%den_corr_up, correlation_up, Latt)
        call Fourier_R_to_K(Obs%den_corr_do, correlation_do, Latt)
        call Fourier_R_to_K(Obs%den_corr_updo, correlation_updo, Latt)
        call Fourier_R_to_K(Obs%SF_corr_up, SF_structure_up, Latt)
        call Fourier_R_to_K(Obs%SF_corr_do, SF_structure_do, Latt)
        call Fourier_R_to_K(Obs%PF_corr, PF_structure, Latt)
        call Fourier_R_to_K(dentot_corr, dentot_structure, Latt)
        call Fourier_R_to_K(dentot_corr_up, dentot_structure_up, Latt)
        call Fourier_R_to_K(dentot_corr_do, dentot_structure_do, Latt)
        call Fourier_R_to_K(denden_corr, denden_structure, Latt)
        SF_structure = SF_structure_up + SF_structure_do

        if (Norb >= 3) then
            call Fourier_R_to_K(Obs%C3_corr, C3_structure, Latt)
            call Fourier_R_to_K(Obs%C3_corr_up, C3_structure_up, Latt)
        endif

        do no1 = 1, Norb
            do no2 = 1, Norb
                write(filek, "('den_upup_sub',I0,'',I0)") no1, no2
                call this%write_k(correlation_up, filek, indexzero, no1, no2)
                write(filek, "('den_dodo_sub',I0,'',I0)") no1, no2
                call this%write_k(correlation_do, filek, indexzero, no1, no2)
                write(filek, "('dencorr_up_sub',I0,'',I0)") no1, no2
                temp_corr = Obs%den_corr_up(:, no1, no2)
                call this%write_cmplx(temp_corr, filek)
                write(filek, "('SFcorr_up_sub',I0,'',I0)") no1, no2
                temp_corr = Obs%single_corr(:, no1, no2)
                call this%write_cmplx(temp_corr, filek)
            enddo
        enddo

        call this%write_k(correlation_updo, 'den_updo', indexzero)
        call this%write_k(SF_structure, 'SF_Gamma', indexzero)
        call this%write_k(SF_structure_up, 'SF_up_Gamma', indexzero)
        call this%write_k(SF_structure_do, 'SF_do_Gamma', indexzero)
        call this%write_k(PF_structure, 'PF_Gamma', indexzero)
        call this%write_k(dentot_structure, 'dentot_Gamma', indexzero)
        call this%write_k(dentot_structure_up, 'dentot_up_Gamma', indexzero)
        call this%write_k(dentot_structure_do, 'dentot_do_Gamma', indexzero)
        call this%write_k(denden_structure, 'denden_Gamma', indexzero)
        if (Norb >= 3) then
            call this%write_k(C3_structure, 'C3_Gamma', indexzero)
            call this%write_k(C3_structure_up, 'C3_up_Gamma', indexzero)
        endif

        if (has_K) then
            call this%write_k(SF_structure, 'SF_K', index_K)
            call this%write_k(PF_structure, 'PF_K', index_K)
            call this%write_k(dentot_structure, 'dentot_K', index_K)
            call this%write_k(denden_structure, 'denden_K', index_K)
            if (Norb >= 3) call this%write_k(C3_structure, 'C3_K', index_K)
        endif

        if (has_M) then
            call this%write_k(SF_structure, 'SF_M', index_M)
            call this%write_k(PF_structure, 'PF_M', index_M)
            call this%write_k(dentot_structure, 'dentot_M', index_M)
            call this%write_k(denden_structure, 'denden_M', index_M)
            if (Norb >= 3) call this%write_k(C3_structure, 'C3_M', index_M)
        endif

        call this%write_cmplx(SF_corr, 'SF_corr')
        call this%write_cmplx(Obs%SF_corr_up, 'SF_corr_up')
        call this%write_cmplx(Obs%SF_corr_do, 'SF_corr_do')
        call this%write_cmplx(Obs%PF_corr, 'PF_corr')
        call this%write_cmplx(dentot_corr, 'dentot_corr')
        call this%write_cmplx(dentot_corr_up, 'dentot_corr_up')
        call this%write_cmplx(dentot_corr_do, 'dentot_corr_do')
        call this%write_cmplx(denden_corr, 'denden_corr')

        call this%write_reciprocal(SF_structure, 'SF_structure')
        call this%write_reciprocal(SF_structure_up, 'SF_structure_up')
        call this%write_reciprocal(SF_structure_do, 'SF_structure_do')
        call this%write_reciprocal(PF_structure, 'PF_structure')
        call this%write_reciprocal(dentot_structure, 'dentot_structure')
        call this%write_reciprocal(dentot_structure_up, 'dentot_structure_up')
        call this%write_reciprocal(dentot_structure_do, 'dentot_structure_do')
        call this%write_reciprocal(denden_structure, 'denden_structure')

        if (Norb >= 3) then
            call this%write_cmplx(Obs%C3_corr, 'C3_corr')
            call this%write_cmplx(Obs%C3_corr_up, 'C3_corr_up')
            call this%write_reciprocal(C3_structure, 'C3_structure')
            call this%write_reciprocal(C3_structure_up, 'C3_structure_up')
        endif
        return
    end subroutine m_write_obs_equal

    subroutine m_process_obs_equal(this, Obs)
        include 'mpif.h'
        class(FourierTrans), intent(inout) :: this
        class(ObserEqual), intent(inout) :: Obs
        real(kind=8) :: Collect0
        complex(kind=8) :: Collect0c
        complex(kind=8), dimension(Lq) :: Collect1cmplx
        complex(kind=8) :: Collect3(Lq, Norb, Norb)
        integer :: N

        call reduce_real_scalar(Obs%energy)
        call reduce_real_scalar(Obs%imbalance_energy)
        call reduce_real_scalar(Obs%density)
        call reduce_real_scalar(Obs%density_up)
        call reduce_real_scalar(Obs%density_do)
        call reduce_real_scalar(Obs%kinetic)
        call reduce_real_scalar(Obs%doubleOcc)
        call reduce_real_scalar(Obs%squareOcc)
        call reduce_real_scalar(Obs%IPR)
        call reduce_real_scalar(Obs%nearestOcc)
        call reduce_real_scalar(Obs%num_up)
        call reduce_real_scalar(Obs%num_do)
        call reduce_real_scalar(Obs%numsquare_up)
        call reduce_real_scalar(Obs%numsquare_do)

        Collect0c = dcmplx(0.d0, 0.d0)
        call MPI_REDUCE(Obs%sign_phase, Collect0c, 1, MPI_complex16, MPI_SUM, 0, MPI_COMM_WORLD, IERR)
        if (IRANK == 0) Obs%sign_phase = Collect0c / dcmplx(dble(ISIZE), 0.d0)

        N = Lq * Norb * Norb
        Collect3 = dcmplx(0.d0, 0.d0)
        call MPI_REDUCE(Obs%den_corr_up, Collect3, N, MPI_complex16, MPI_SUM, 0, MPI_COMM_WORLD, IERR)
        if (IRANK == 0) Obs%den_corr_up = Collect3 / dcmplx(dble(ISIZE), 0.d0)

        Collect3 = dcmplx(0.d0, 0.d0)
        call MPI_REDUCE(Obs%den_corr_do, Collect3, N, MPI_complex16, MPI_SUM, 0, MPI_COMM_WORLD, IERR)
        if (IRANK == 0) Obs%den_corr_do = Collect3 / dcmplx(dble(ISIZE), 0.d0)

        Collect3 = dcmplx(0.d0, 0.d0)
        call MPI_REDUCE(Obs%single_corr, Collect3, N, MPI_complex16, MPI_SUM, 0, MPI_COMM_WORLD, IERR)
        if (IRANK == 0) Obs%single_corr = Collect3 / dcmplx(dble(ISIZE), 0.d0)

        N = Lq
        call reduce_cmplx_vec(Obs%den_corr_updo)
        call reduce_cmplx_vec(Obs%SF_corr_up)
        call reduce_cmplx_vec(Obs%SF_corr_do)
        call reduce_cmplx_vec(Obs%PF_corr)
        call reduce_cmplx_vec(Obs%C3_corr)
        call reduce_cmplx_vec(Obs%C3_corr_up)

        if (IRANK == 0) call this%write_obs_equal(Obs)
        return
    contains
        subroutine reduce_real_scalar(val)
            real(kind=8), intent(inout) :: val
            Collect0 = 0.d0
            call MPI_REDUCE(val, Collect0, 1, MPI_real8, MPI_SUM, 0, MPI_COMM_WORLD, IERR)
            if (IRANK == 0) val = Collect0 / dble(ISIZE)
        end subroutine reduce_real_scalar

        subroutine reduce_cmplx_vec(vec)
            complex(kind=8), intent(inout) :: vec(Lq)
            Collect1cmplx = dcmplx(0.d0, 0.d0)
            call MPI_REDUCE(vec, Collect1cmplx, Lq, MPI_complex16, MPI_SUM, 0, MPI_COMM_WORLD, IERR)
            if (IRANK == 0) vec = Collect1cmplx / dcmplx(dble(ISIZE), 0.d0)
        end subroutine reduce_cmplx_vec
    end subroutine m_process_obs_equal

    subroutine m_write_obs_tau(this, Obs)
        class(FourierTrans), intent(inout) :: this
        class(ObserTau), intent(in) :: Obs
        return
    end subroutine m_write_obs_tau

    subroutine m_process_obs_tau(this, Obs)
        class(FourierTrans), intent(inout) :: this
        class(ObserTau), intent(inout) :: Obs
        if (IRANK == 0) call this%write_obs_tau(Obs)
        return
    end subroutine m_process_obs_tau
end module FourierTrans_mod
