module NonInteract
    use MyLattice
    implicit none

    public
    public :: def_hamT

    type :: OperatorKinetic
        complex(kind=8), dimension(:,:), allocatable :: expT_P, expT_M
        real(kind=8), dimension(:,:), allocatable :: rexpT_P, rexpT_M
        logical :: is_real_sym = .false.
        real(kind=8) :: energy_min, energy_max, bandwidth
    contains
        procedure :: make    => opT_make
        procedure :: set     => opT_set
        procedure :: mmult_R => opT_mmult_R
        procedure :: mmult_L => opT_mmult_L
        final :: opT_clear
    end type OperatorKinetic

contains
    subroutine opT_make(this)
        class(OperatorKinetic), intent(inout) :: this
        allocate(this%expT_P(Ndim, Ndim), this%expT_M(Ndim, Ndim))
        allocate(this%rexpT_P(Ndim, Ndim), this%rexpT_M(Ndim, Ndim))
        this%expT_P = dcmplx(0.d0, 0.d0)
        this%expT_M = dcmplx(0.d0, 0.d0)
        this%rexpT_P = 0.d0
        this%rexpT_M = 0.d0
        this%is_real_sym = .false.
        return
    end subroutine opT_make

    subroutine opT_clear(this)
        type(OperatorKinetic), intent(inout) :: this
        if (allocated(this%expT_P)) deallocate(this%expT_P, this%expT_M)
        if (allocated(this%rexpT_P)) deallocate(this%rexpT_P, this%rexpT_M)
        return
    end subroutine opT_clear

    subroutine def_hamT(HamT, Latt)
        complex(kind=8), dimension(Ndim, Ndim), intent(inout) :: HamT
        class(Lattice), intent(in) :: Latt
        complex(kind=8) :: Z
        integer :: ii, jj, nb, no

        HamT = dcmplx(0.d0, 0.d0)
        Z = dcmplx(RT, 0.d0)
        do ii = 1, Ndim
            do nb = 1, Nbond
                jj = Latt%L_bonds(ii, nb)
                HamT(ii, jj) = HamT(ii, jj) + Z
                HamT(jj, ii) = HamT(jj, ii) + dconjg(Z)
            enddo
        enddo

        if (Norb >= 3 .and. abs(imbalance) > Zero) then
            do ii = 1, Ndim
                no = Latt%dim_list(ii, 2)
                if (no == 1) HamT(ii, ii) = HamT(ii, ii) + dcmplx(-imbalance, 0.d0)
                if (no == 3) HamT(ii, ii) = HamT(ii, ii) + dcmplx( imbalance, 0.d0)
            enddo
        endif
        return
    end subroutine def_hamT

    subroutine opT_set(this, Latt)
        use MyMats
        class(OperatorKinetic), intent(inout) :: this
        class(Lattice), intent(in) :: Latt
        integer :: i, nl, nr
        complex(kind=8), allocatable :: HamT(:,:), Hlp1(:,:), Hlp1dag(:,:), temp1(:,:), temp2(:,:)
        real(kind=8), allocatable :: WC(:)
        complex(kind=8), allocatable :: dmat1(:), dmat2(:)

        allocate(HamT(Ndim, Ndim), Hlp1(Ndim, Ndim), Hlp1dag(Ndim, Ndim))
        allocate(temp1(Ndim, Ndim), temp2(Ndim, Ndim))
        allocate(WC(Ndim), dmat1(Ndim), dmat2(Ndim))

        call def_hamT(HamT, Latt)
        call diag(HamT, Hlp1, WC)

        this%energy_min = minval(WC)
        this%energy_max = maxval(WC)
        this%bandwidth = this%energy_max - this%energy_min

        ! Symmetric second-order Trotter factors: exp(-0.5 * Dtau * T) and exp(+0.5 * Dtau * T)
        do i = 1, Ndim
            dmat1(i) = dcmplx(exp(-0.5d0 * Dtau * WC(i)), 0.d0)
            dmat2(i) = dcmplx(exp( 0.5d0 * Dtau * WC(i)), 0.d0)
        enddo
        Hlp1dag = dconjg(transpose(Hlp1))
        do nr = 1, Ndim
            do nl = 1, Ndim
                temp1(nl, nr) = Hlp1(nl, nr) * dmat1(nr)
                temp2(nl, nr) = Hlp1(nl, nr) * dmat2(nr)
            enddo
        enddo
        call mmult(this%expT_P, temp1, Hlp1dag)
        call mmult(this%expT_M, temp2, Hlp1dag)
        this%is_real_sym = (maxval(abs(aimag(this%expT_P))) < 1.d-13 .and. &
                            maxval(abs(aimag(this%expT_M))) < 1.d-13 .and. &
                            maxval(abs(this%expT_P - transpose(this%expT_P))) < 1.d-13)
        if (this%is_real_sym) then
            this%rexpT_P = real(this%expT_P, kind=8)
            this%rexpT_M = real(this%expT_M, kind=8)
        endif

        deallocate(dmat2, dmat1, WC, temp2, temp1, Hlp1dag, Hlp1, HamT)
        return
    end subroutine opT_set

    subroutine opT_mmult_R(this, Mat, nflag)
        use MyMats
        class(OperatorKinetic), intent(in) :: this
        complex(kind=8), dimension(:,:), intent(inout) :: Mat
        integer, intent(in) :: nflag
        complex(kind=8), dimension(size(Mat, 1), size(Mat, 2)) :: temp
        real(kind=8), dimension(Ndim, 2) :: rvin, rvout
        integer :: i
        external :: DGEMM
        if (this%is_real_sym .and. size(Mat, 1) == Ndim .and. size(Mat, 2) == 1) then
            do i = 1, Ndim
                rvin(i, 1) = real(Mat(i, 1), kind=8)
                rvin(i, 2) = aimag(Mat(i, 1))
            enddo
            if (nflag == 1) then
                call DGEMM('N', 'N', Ndim, 2, Ndim, 1.d0, this%rexpT_P, Ndim, rvin, Ndim, 0.d0, rvout, Ndim)
            elseif (nflag == -1) then
                call DGEMM('N', 'N', Ndim, 2, Ndim, 1.d0, this%rexpT_M, Ndim, rvin, Ndim, 0.d0, rvout, Ndim)
            else
                write(6,*) "incorrect nflag in opT_mmult_R"; error stop 1
            endif
            do i = 1, Ndim
                Mat(i, 1) = dcmplx(rvout(i, 1), rvout(i, 2))
            enddo
            return
        endif
        if (nflag == 1) then
            call mmult(temp, this%expT_P, Mat)
        elseif (nflag == -1) then
            call mmult(temp, this%expT_M, Mat)
        else
            write(6,*) "incorrect nflag in opT_mmult_R"; error stop 1
        endif
        Mat = temp
        return
    end subroutine opT_mmult_R

    subroutine opT_mmult_L(this, Mat, nflag)
        use MyMats
        class(OperatorKinetic), intent(in) :: this
        complex(kind=8), dimension(:,:), intent(inout) :: Mat
        integer, intent(in) :: nflag
        complex(kind=8), dimension(size(Mat, 1), size(Mat, 2)) :: temp
        real(kind=8), dimension(Ndim, 2) :: rvin, rvout
        integer :: i
        external :: DGEMM
        if (this%is_real_sym .and. size(Mat, 1) == 1 .and. size(Mat, 2) == Ndim) then
            do i = 1, Ndim
                rvin(i, 1) = real(Mat(1, i), kind=8)
                rvin(i, 2) = aimag(Mat(1, i))
            enddo
            if (nflag == 1) then
                call DGEMM('N', 'N', Ndim, 2, Ndim, 1.d0, this%rexpT_P, Ndim, rvin, Ndim, 0.d0, rvout, Ndim)
            elseif (nflag == -1) then
                call DGEMM('N', 'N', Ndim, 2, Ndim, 1.d0, this%rexpT_M, Ndim, rvin, Ndim, 0.d0, rvout, Ndim)
            else
                write(6,*) "incorrect nflag in opT_mmult_L"; error stop 1
            endif
            do i = 1, Ndim
                Mat(1, i) = dcmplx(rvout(i, 1), rvout(i, 2))
            enddo
            return
        endif
        if (nflag == 1) then
            call mmult(temp, Mat, this%expT_P)
        elseif (nflag == -1) then
            call mmult(temp, Mat, this%expT_M)
        else
            write(6,*) "incorrect nflag in opT_mmult_L"; error stop 1
        endif
        Mat = temp
        return
    end subroutine opT_mmult_L
end module NonInteract
