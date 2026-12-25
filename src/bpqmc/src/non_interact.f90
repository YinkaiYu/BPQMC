module NonInteract
    use MyLattice
    implicit none

    public
    public :: def_hamT

    type :: OperatorKinetic
        complex(kind=8), dimension(:,:), allocatable :: expT_P, expT_M
        real(kind=8), dimension(:,:), allocatable :: rexpT_P, rexpT_M
        logical :: is_real_sym = .false.
        logical :: use_csr = .false.
        logical :: csr_is_real_sym = .false.
        integer :: csr_nnz = 0
        integer :: taylor_order = 0
        real(kind=8) :: csr_eta = 0.d0
        integer, dimension(:), allocatable :: csr_row_ptr, csr_col_idx
        real(kind=8), dimension(:), allocatable :: csr_rval
        complex(kind=8), dimension(:), allocatable :: csr_zval
        real(kind=8), dimension(:), allocatable :: csr_vin_r, csr_vin_i
        real(kind=8), dimension(:), allocatable :: csr_w1r, csr_w1i, csr_w2r, csr_w2i
        complex(kind=8), dimension(:), allocatable :: csr_zvin, csr_zw1, csr_zw2
        real(kind=8) :: energy_min, energy_max, bandwidth
    contains
        procedure :: make    => opT_make
        procedure :: set     => opT_set
        procedure :: mmult_R => opT_mmult_R
        procedure :: mmult_L => opT_mmult_L
        final :: opT_clear
    end type OperatorKinetic

    integer, parameter, private :: CSR_MIN_NDIM = 64
    integer, parameter, private :: CSR_MIN_TAYLOR_ORDER = 12
    integer, parameter, private :: CSR_MAX_TAYLOR_ORDER = 28
    real(kind=8), parameter, private :: CSR_MAX_ETA = 1.0d0
    real(kind=8), parameter, private :: CSR_TAYLOR_TOL = 1.0d-16

contains
    subroutine opT_make(this)
        class(OperatorKinetic), intent(inout) :: this
        this%is_real_sym = .false.
        this%use_csr = .false.
        this%csr_is_real_sym = .false.
        this%csr_nnz = 0
        this%taylor_order = 0
        this%csr_eta = 0.d0
        this%energy_min = 0.d0
        this%energy_max = 0.d0
        this%bandwidth = 0.d0
        return
    end subroutine opT_make

    subroutine opT_clear(this)
        type(OperatorKinetic), intent(inout) :: this
        if (allocated(this%expT_P)) deallocate(this%expT_P, this%expT_M)
        if (allocated(this%rexpT_P)) deallocate(this%rexpT_P, this%rexpT_M)
        if (allocated(this%csr_row_ptr)) deallocate(this%csr_row_ptr)
        if (allocated(this%csr_col_idx)) deallocate(this%csr_col_idx)
        if (allocated(this%csr_rval)) deallocate(this%csr_rval)
        if (allocated(this%csr_zval)) deallocate(this%csr_zval)
        if (allocated(this%csr_vin_r)) deallocate(this%csr_vin_r, this%csr_vin_i)
        if (allocated(this%csr_w1r)) deallocate(this%csr_w1r, this%csr_w1i, this%csr_w2r, this%csr_w2i)
        if (allocated(this%csr_zvin)) deallocate(this%csr_zvin, this%csr_zw1, this%csr_zw2)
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

    pure integer function choose_taylor_order(eta) result(order)
        real(kind=8), intent(in) :: eta
        real(kind=8) :: term, rem_bound
        integer :: k
        if (eta <= 0.d0) then
            order = 0
            return
        endif
        term = 1.d0
        order = CSR_MAX_TAYLOR_ORDER
        do k = 1, CSR_MAX_TAYLOR_ORDER
            term = term * eta / dble(k)
            rem_bound = term * (eta / dble(k + 1)) / max(0.5d0, 1.d0 - eta / dble(k + 2))
            if (k >= CSR_MIN_TAYLOR_ORDER .and. rem_bound < CSR_TAYLOR_TOL) then
                order = k
                return
            endif
        enddo
        return
    end function choose_taylor_order

    subroutine build_csr_from_hamT(this, HamT, eta)
        class(OperatorKinetic), intent(inout) :: this
        complex(kind=8), dimension(Ndim, Ndim), intent(in) :: HamT
        real(kind=8), intent(in) :: eta
        integer :: i, j, nnz, pos
        real(kind=8) :: half_dt

        half_dt = -0.5d0 * Dtau
        nnz = 0
        do i = 1, Ndim
            do j = 1, Ndim
                if (abs(HamT(i, j)) > 0.d0) nnz = nnz + 1
            enddo
        enddo

        this%csr_nnz = nnz
        this%csr_eta = eta
        this%taylor_order = choose_taylor_order(eta)
        this%csr_is_real_sym = (maxval(abs(aimag(HamT))) < 1.d-14 .and. &
                                maxval(abs(HamT - transpose(HamT))) < 1.d-14)
        this%is_real_sym = this%csr_is_real_sym

        allocate(this%csr_row_ptr(Ndim + 1), this%csr_col_idx(max(nnz, 1)))
        pos = 1
        if (this%csr_is_real_sym) then
            allocate(this%csr_rval(max(nnz, 1)))
            allocate(this%csr_vin_r(Ndim), this%csr_vin_i(Ndim))
            allocate(this%csr_w1r(Ndim), this%csr_w1i(Ndim), this%csr_w2r(Ndim), this%csr_w2i(Ndim))
            do i = 1, Ndim
                this%csr_row_ptr(i) = pos
                do j = 1, Ndim
                    if (abs(HamT(i, j)) > 0.d0) then
                        this%csr_col_idx(pos) = j
                        this%csr_rval(pos) = half_dt * real(HamT(i, j), kind=8)
                        pos = pos + 1
                    endif
                enddo
            enddo
            this%csr_row_ptr(Ndim + 1) = pos
        else
            allocate(this%csr_zval(max(nnz, 1)))
            allocate(this%csr_zvin(Ndim), this%csr_zw1(Ndim), this%csr_zw2(Ndim))
            do i = 1, Ndim
                this%csr_row_ptr(i) = pos
                do j = 1, Ndim
                    if (abs(HamT(i, j)) > 0.d0) then
                        this%csr_col_idx(pos) = j
                        this%csr_zval(pos) = half_dt * HamT(i, j)
                        pos = pos + 1
                    endif
                enddo
            enddo
            this%csr_row_ptr(Ndim + 1) = pos
        endif
        this%use_csr = .true.
        return
    end subroutine build_csr_from_hamT

    subroutine opT_set(this, Latt)
        use MyMats
        class(OperatorKinetic), intent(inout) :: this
        class(Lattice), intent(in) :: Latt
        integer :: i, j, nl, nr, nnz
        real(kind=8) :: row_sum, eta
        complex(kind=8), allocatable :: HamT(:,:), Hlp1(:,:), Hlp1dag(:,:), temp1(:,:), temp2(:,:)
        real(kind=8), allocatable :: WC(:)
        complex(kind=8), allocatable :: dmat1(:), dmat2(:)

        call opT_clear(this)
        this%use_csr = .false.
        this%csr_is_real_sym = .false.
        this%csr_nnz = 0
        this%taylor_order = 0
        this%csr_eta = 0.d0
        this%is_real_sym = .false.

        allocate(HamT(Ndim, Ndim))
        call def_hamT(HamT, Latt)

        ! Compute scaled infinity/1-norm eta = 0.5 * |Dtau| * max_i sum_j |T_ij| and sparsity
        eta = 0.d0
        nnz = 0
        do i = 1, Ndim
            row_sum = 0.d0
            do j = 1, Ndim
                if (abs(HamT(i, j)) > 0.d0) then
                    nnz = nnz + 1
                    row_sum = row_sum + abs(HamT(i, j))
                endif
            enddo
            if (row_sum > eta) eta = row_sum
        enddo
        eta = 0.5d0 * abs(Dtau) * eta

        allocate(Hlp1(Ndim, Ndim), WC(Ndim))
        call diag(HamT, Hlp1, WC)
        this%energy_min = minval(WC)
        this%energy_max = maxval(WC)
        this%bandwidth = this%energy_max - this%energy_min

        ! Rebuild exact un-overwritten HamT for CSR extraction or dense check (diag may overwrite its input).
        call def_hamT(HamT, Latt)

        if (Ndim >= CSR_MIN_NDIM .and. eta <= CSR_MAX_ETA .and. 4 * nnz < Ndim * Ndim) then
            call build_csr_from_hamT(this, HamT, eta)
            deallocate(WC, Hlp1, HamT)
            return
        endif

        ! Dense eigendecomposition path (small lattices N < 64 or stiff time steps eta > 1.0)
        allocate(this%expT_P(Ndim, Ndim), this%expT_M(Ndim, Ndim))
        allocate(Hlp1dag(Ndim, Ndim), temp1(Ndim, Ndim), temp2(Ndim, Ndim))
        allocate(dmat1(Ndim), dmat2(Ndim))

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
            allocate(this%rexpT_P(Ndim, Ndim), this%rexpT_M(Ndim, Ndim))
            this%rexpT_P = real(this%expT_P, kind=8)
            this%rexpT_M = real(this%expT_M, kind=8)
        endif

        deallocate(dmat2, dmat1, WC, temp2, temp1, Hlp1dag, Hlp1, HamT)
        return
    end subroutine opT_set

    subroutine csr_horner_real_sym(n, row_ptr, col_idx, rval, vin_r, vin_i, w1r, w1i, w2r, w2i, norder, sgn)
        integer, intent(in) :: n, norder
        integer, intent(in) :: row_ptr(n + 1), col_idx(*)
        real(kind=8), intent(in) :: rval(*), sgn
        real(kind=8), intent(inout) :: vin_r(n), vin_i(n)
        real(kind=8), intent(inout) :: w1r(n), w1i(n), w2r(n), w2i(n)
        real(kind=8) :: coeff, acc_r, acc_i, a_ij
        integer :: i, j, k, p
        logical :: src_is_w1

        if (norder == 0) return
        do i = 1, n
            w1r(i) = vin_r(i)
            w1i(i) = vin_i(i)
        enddo
        src_is_w1 = .true.
        do k = norder, 1, -1
            coeff = sgn / dble(k)
            if (src_is_w1) then
                do i = 1, n
                    acc_r = 0.d0
                    acc_i = 0.d0
                    do p = row_ptr(i), row_ptr(i + 1) - 1
                        j = col_idx(p)
                        a_ij = rval(p)
                        acc_r = acc_r + a_ij * w1r(j)
                        acc_i = acc_i + a_ij * w1i(j)
                    enddo
                    w2r(i) = vin_r(i) + coeff * acc_r
                    w2i(i) = vin_i(i) + coeff * acc_i
                enddo
            else
                do i = 1, n
                    acc_r = 0.d0
                    acc_i = 0.d0
                    do p = row_ptr(i), row_ptr(i + 1) - 1
                        j = col_idx(p)
                        a_ij = rval(p)
                        acc_r = acc_r + a_ij * w2r(j)
                        acc_i = acc_i + a_ij * w2i(j)
                    enddo
                    w1r(i) = vin_r(i) + coeff * acc_r
                    w1i(i) = vin_i(i) + coeff * acc_i
                enddo
            endif
            src_is_w1 = .not. src_is_w1
        enddo
        if (src_is_w1) then
            do i = 1, n
                vin_r(i) = w1r(i)
                vin_i(i) = w1i(i)
            enddo
        else
            do i = 1, n
                vin_r(i) = w2r(i)
                vin_i(i) = w2i(i)
            enddo
        endif
        return
    end subroutine csr_horner_real_sym

    subroutine csr_apply_real_sym(this, nflag)
        ! Applies exp(sgn * A) to (csr_vin_r, csr_vin_i) via Horner Taylor evaluation in L1/L2 cache.
        ! Result is left in (csr_vin_r, csr_vin_i).
        class(OperatorKinetic), intent(inout) :: this
        integer, intent(in) :: nflag
        real(kind=8) :: sgn

        sgn = merge(1.d0, -1.d0, nflag == 1)
        call csr_horner_real_sym(Ndim, this%csr_row_ptr, this%csr_col_idx, this%csr_rval, &
                                 this%csr_vin_r, this%csr_vin_i, this%csr_w1r, this%csr_w1i, &
                                 this%csr_w2r, this%csr_w2i, this%taylor_order, sgn)
        return
    end subroutine csr_apply_real_sym

    subroutine csr_apply_complex(this, nflag, apply_transpose)
        class(OperatorKinetic), intent(inout) :: this
        integer, intent(in) :: nflag
        logical, intent(in) :: apply_transpose
        real(kind=8) :: sgn, coeff
        complex(kind=8) :: acc, wi
        integer :: i, j, k, p
        logical :: src_is_w1

        if (this%taylor_order == 0) return
        sgn = merge(1.d0, -1.d0, nflag == 1)
        this%csr_zw1 = this%csr_zvin
        src_is_w1 = .true.
        do k = this%taylor_order, 1, -1
            coeff = sgn / dble(k)
            if (.not. apply_transpose) then
                if (src_is_w1) then
                    do i = 1, Ndim
                        acc = dcmplx(0.d0, 0.d0)
                        do p = this%csr_row_ptr(i), this%csr_row_ptr(i + 1) - 1
                            acc = acc + this%csr_zval(p) * this%csr_zw1(this%csr_col_idx(p))
                        enddo
                        this%csr_zw2(i) = this%csr_zvin(i) + coeff * acc
                    enddo
                else
                    do i = 1, Ndim
                        acc = dcmplx(0.d0, 0.d0)
                        do p = this%csr_row_ptr(i), this%csr_row_ptr(i + 1) - 1
                            acc = acc + this%csr_zval(p) * this%csr_zw2(this%csr_col_idx(p))
                        enddo
                        this%csr_zw1(i) = this%csr_zvin(i) + coeff * acc
                    enddo
                endif
            else
                if (src_is_w1) then
                    this%csr_zw2 = this%csr_zvin
                    do i = 1, Ndim
                        wi = coeff * this%csr_zw1(i)
                        do p = this%csr_row_ptr(i), this%csr_row_ptr(i + 1) - 1
                            j = this%csr_col_idx(p)
                            this%csr_zw2(j) = this%csr_zw2(j) + this%csr_zval(p) * wi
                        enddo
                    enddo
                else
                    this%csr_zw1 = this%csr_zvin
                    do i = 1, Ndim
                        wi = coeff * this%csr_zw2(i)
                        do p = this%csr_row_ptr(i), this%csr_row_ptr(i + 1) - 1
                            j = this%csr_col_idx(p)
                            this%csr_zw1(j) = this%csr_zw1(j) + this%csr_zval(p) * wi
                        enddo
                    enddo
                endif
            endif
            src_is_w1 = .not. src_is_w1
        enddo
        if (src_is_w1) then
            this%csr_zvin = this%csr_zw1
        else
            this%csr_zvin = this%csr_zw2
        endif
        return
    end subroutine csr_apply_complex

    subroutine opT_mmult_R(this, Mat, nflag)
        use MyMats
        class(OperatorKinetic), intent(inout) :: this
        complex(kind=8), dimension(:,:), intent(inout) :: Mat
        integer, intent(in) :: nflag
        complex(kind=8), dimension(:,:), allocatable :: temp
        real(kind=8), dimension(:,:), allocatable :: rvin, rvout
        integer :: i, jc, ncol
        external :: DGEMM

        if (nflag /= 1 .and. nflag /= -1) then
            write(6,*) "incorrect nflag in opT_mmult_R"; error stop 1
        endif

        if (this%use_csr) then
            ncol = size(Mat, 2)
            if (this%csr_is_real_sym) then
                do jc = 1, ncol
                    do i = 1, Ndim
                        this%csr_vin_r(i) = real(Mat(i, jc), kind=8)
                        this%csr_vin_i(i) = aimag(Mat(i, jc))
                    enddo
                    call csr_apply_real_sym(this, nflag)
                    do i = 1, Ndim
                        Mat(i, jc) = dcmplx(this%csr_vin_r(i), this%csr_vin_i(i))
                    enddo
                enddo
            else
                do jc = 1, ncol
                    this%csr_zvin = Mat(:, jc)
                    call csr_apply_complex(this, nflag, .false.)
                    Mat(:, jc) = this%csr_zvin
                enddo
            endif
            return
        endif

        if (this%is_real_sym .and. size(Mat, 1) == Ndim .and. size(Mat, 2) == 1) then
            allocate(rvin(Ndim, 2), rvout(Ndim, 2))
            do i = 1, Ndim
                rvin(i, 1) = real(Mat(i, 1), kind=8)
                rvin(i, 2) = aimag(Mat(i, 1))
            enddo
            if (nflag == 1) then
                call DGEMM('N', 'N', Ndim, 2, Ndim, 1.d0, this%rexpT_P, Ndim, rvin, Ndim, 0.d0, rvout, Ndim)
            else
                call DGEMM('N', 'N', Ndim, 2, Ndim, 1.d0, this%rexpT_M, Ndim, rvin, Ndim, 0.d0, rvout, Ndim)
            endif
            do i = 1, Ndim
                Mat(i, 1) = dcmplx(rvout(i, 1), rvout(i, 2))
            enddo
            deallocate(rvin, rvout)
            return
        endif
        allocate(temp(size(Mat, 1), size(Mat, 2)))
        if (nflag == 1) then
            call mmult(temp, this%expT_P, Mat)
        else
            call mmult(temp, this%expT_M, Mat)
        endif
        Mat = temp
        deallocate(temp)
        return
    end subroutine opT_mmult_R

    subroutine opT_mmult_L(this, Mat, nflag)
        use MyMats
        class(OperatorKinetic), intent(inout) :: this
        complex(kind=8), dimension(:,:), intent(inout) :: Mat
        integer, intent(in) :: nflag
        complex(kind=8), dimension(:,:), allocatable :: temp
        real(kind=8), dimension(:,:), allocatable :: rvin, rvout
        integer :: i, ir, nrow
        external :: DGEMM

        if (nflag /= 1 .and. nflag /= -1) then
            write(6,*) "incorrect nflag in opT_mmult_L"; error stop 1
        endif

        if (this%use_csr) then
            nrow = size(Mat, 1)
            if (this%csr_is_real_sym) then
                do ir = 1, nrow
                    do i = 1, Ndim
                        this%csr_vin_r(i) = real(Mat(ir, i), kind=8)
                        this%csr_vin_i(i) = aimag(Mat(ir, i))
                    enddo
                    call csr_apply_real_sym(this, nflag)
                    do i = 1, Ndim
                        Mat(ir, i) = dcmplx(this%csr_vin_r(i), this%csr_vin_i(i))
                    enddo
                enddo
            else
                do ir = 1, nrow
                    this%csr_zvin = Mat(ir, :)
                    call csr_apply_complex(this, nflag, .true.)
                    Mat(ir, :) = this%csr_zvin
                enddo
            endif
            return
        endif

        if (this%is_real_sym .and. size(Mat, 1) == 1 .and. size(Mat, 2) == Ndim) then
            allocate(rvin(Ndim, 2), rvout(Ndim, 2))
            do i = 1, Ndim
                rvin(i, 1) = real(Mat(1, i), kind=8)
                rvin(i, 2) = aimag(Mat(1, i))
            enddo
            if (nflag == 1) then
                call DGEMM('N', 'N', Ndim, 2, Ndim, 1.d0, this%rexpT_P, Ndim, rvin, Ndim, 0.d0, rvout, Ndim)
            else
                call DGEMM('N', 'N', Ndim, 2, Ndim, 1.d0, this%rexpT_M, Ndim, rvin, Ndim, 0.d0, rvout, Ndim)
            endif
            do i = 1, Ndim
                Mat(1, i) = dcmplx(rvout(i, 1), rvout(i, 2))
            enddo
            deallocate(rvin, rvout)
            return
        endif
        allocate(temp(size(Mat, 1), size(Mat, 2)))
        if (nflag == 1) then
            call mmult(temp, Mat, this%expT_P)
        else
            call mmult(temp, Mat, this%expT_M)
        endif
        Mat = temp
        deallocate(temp)
        return
    end subroutine opT_mmult_L
end module NonInteract
