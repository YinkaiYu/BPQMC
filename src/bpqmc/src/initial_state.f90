module MakeInitialState
    use MyLattice
    use MyMats
    use NonInteract
    implicit none

    public

    type :: Initial
        complex(kind=8), dimension(:,:), allocatable :: PR
        complex(kind=8), dimension(:,:), allocatable :: PL
        real(kind=8) :: energy_ground
        real(kind=8) :: energy_gap
        real(kind=8) :: norm_factor
    contains
        procedure :: make    => initial_make
        procedure :: set     => initial_set
        procedure :: get_PR  => initial_get_PR
        procedure :: get_PL  => initial_get_PL
        procedure :: get_gap => initial_get_gap
        final :: initial_clear
    end type Initial

contains
    subroutine initial_make(this)
        class(Initial), intent(inout) :: this
        allocate(this%PR(Ndim, 1))
        allocate(this%PL(1, Ndim))
        this%PR = dcmplx(0.d0, 0.d0)
        this%PL = dcmplx(0.d0, 0.d0)
        this%energy_ground = 0.d0
        this%energy_gap = 0.d0
        this%norm_factor = 1.d0
        return
    end subroutine initial_make

    subroutine initial_clear(this)
        type(Initial), intent(inout) :: this
        if (allocated(this%PR)) deallocate(this%PR)
        if (allocated(this%PL)) deallocate(this%PL)
        return
    end subroutine initial_clear

    subroutine initial_set(this, Latt, iseed)
        class(Initial), intent(inout) :: this
        class(Lattice), intent(in) :: Latt
        integer, intent(inout) :: iseed

        complex(kind=8), allocatable :: HamT_initial(:,:), eigvecs(:,:)
        real(kind=8), allocatable :: eigvals(:)
        complex(kind=8) :: phase_fix
        integer :: i, imax

        allocate(HamT_initial(Ndim, Ndim), eigvecs(Ndim, Ndim), eigvals(Ndim))
        call def_hamT_initial(HamT_initial, Latt, iseed)
        call diag(HamT_initial, eigvecs, eigvals)

        this%energy_ground = eigvals(1)
        if (Ndim > 1) then
            this%energy_gap = eigvals(2) - eigvals(1)
        else
            this%energy_gap = 0.d0
        endif

        do i = 1, Ndim
            this%PR(i, 1) = eigvecs(i, 1)
        enddo

        ! Align global phase of the ground-state vector when HamT_initial is real symmetric,
        ! ensuring real trial vectors under Theta = K for rank1.
        if (maxval(abs(aimag(HamT_initial))) < 1.d-12) then
            imax = maxloc(abs(this%PR(:, 1)), dim=1)
            if (abs(this%PR(imax, 1)) > 1.d-14) then
                phase_fix = dconjg(this%PR(imax, 1)) / abs(this%PR(imax, 1))
                this%PR(:, 1) = this%PR(:, 1) * phase_fix
            endif
        endif

        do i = 1, Ndim
            this%PL(1, i) = dconjg(this%PR(i, 1))
        enddo

        this%norm_factor = sqrt(real(sum(dconjg(this%PR(:, 1)) * this%PR(:, 1))))
        if (abs(this%norm_factor - 1.d0) > 1.d-12) then
            this%PR(:, 1) = this%PR(:, 1) / this%norm_factor
            this%PL(1, :) = this%PL(1, :) / this%norm_factor
        endif

        deallocate(eigvals, eigvecs, HamT_initial)
        return
    end subroutine initial_set

    subroutine def_hamT_initial(HamT_initial, Latt, iseed)
        complex(kind=8), dimension(Ndim, Ndim), intent(inout) :: HamT_initial
        class(Lattice), intent(in) :: Latt
        integer, intent(inout) :: iseed
        real(kind=8), external :: ranf
        real(kind=8) :: twist_val
        complex(kind=8) :: Z, Peierls_phase
        integer :: ii, jj, nb, no

        select case (iniHam)
        case (5) ! directional Peierls phase on bond 1
            HamT_initial = dcmplx(0.d0, 0.d0)
            Peierls_phase = exp(dcmplx(0.d0, 2.d0 * PI * iniTwist))
            do ii = 1, Ndim
                do nb = 1, Nbond
                    jj = Latt%L_bonds(ii, nb)
                    if (nb == 1) then
                        Z = dcmplx(RT, 0.d0) * Peierls_phase
                    else
                        Z = dcmplx(RT, 0.d0)
                    endif
                    HamT_initial(ii, jj) = HamT_initial(ii, jj) + Z
                    HamT_initial(jj, ii) = HamT_initial(jj, ii) + dconjg(Z)
                enddo
            enddo
            if (Norb >= 3 .and. abs(imbalance) > Zero) then
                do ii = 1, Ndim
                    no = Latt%dim_list(ii, 2)
                    if (no == 1) HamT_initial(ii, ii) = HamT_initial(ii, ii) + dcmplx(-imbalance, 0.d0)
                    if (no == 3) HamT_initial(ii, ii) = HamT_initial(ii, ii) + dcmplx( imbalance, 0.d0)
                enddo
            endif
        case (3) ! sublattice chemical potential twist
            HamT_initial = dcmplx(0.d0, 0.d0)
            Z = dcmplx(RT, 0.d0)
            do ii = 1, Ndim
                do nb = 1, Nbond
                    jj = Latt%L_bonds(ii, nb)
                    HamT_initial(ii, jj) = HamT_initial(ii, jj) + Z
                    HamT_initial(jj, ii) = HamT_initial(jj, ii) + dconjg(Z)
                enddo
            enddo
            do ii = 1, Ndim
                no = Latt%dim_list(ii, 2)
                if (no == 1) HamT_initial(ii, ii) = HamT_initial(ii, ii) + dcmplx(-iniTwist, 0.d0)
                if (no == 3) HamT_initial(ii, ii) = HamT_initial(ii, ii) + dcmplx( iniTwist, 0.d0)
            enddo
        case (2) ! random hopping perturbation
            call def_hamT(HamT_initial, Latt)
            do ii = 1, Ndim
                do nb = 1, Nbond
                    jj = Latt%L_bonds(ii, nb)
                    twist_val = (ranf(iseed) - 0.5d0) * 2.d0 * iniTwist
                    HamT_initial(ii, jj) = HamT_initial(ii, jj) + dcmplx(twist_val, 0.d0)
                    HamT_initial(jj, ii) = HamT_initial(jj, ii) + dcmplx(twist_val, 0.d0)
                enddo
            enddo
        case (1) ! random chemical potential perturbation
            call def_hamT(HamT_initial, Latt)
            do ii = 1, Ndim
                twist_val = (ranf(iseed) - 0.5d0) * 2.d0 * iniTwist
                HamT_initial(ii, ii) = HamT_initial(ii, ii) + dcmplx(twist_val, 0.d0)
            enddo
        case (0) ! unperturbed Hamiltonian
            call def_hamT(HamT_initial, Latt)
        case (-1) ! localized on sublattice/orbital 1
            HamT_initial = dcmplx(0.d0, 0.d0)
            do ii = 1, Ndim
                if (Latt%dim_list(ii, 2) == 1) HamT_initial(ii, ii) = dcmplx(-1.d0, 0.d0)
            enddo
        case default
            call def_hamT(HamT_initial, Latt)
        end select
        return
    end subroutine def_hamT_initial

    function initial_get_PR(this) result(PR_out)
        class(Initial), intent(in) :: this
        complex(kind=8), dimension(Ndim, 1) :: PR_out
        PR_out = this%PR
    end function initial_get_PR

    function initial_get_PL(this) result(PL_out)
        class(Initial), intent(in) :: this
        complex(kind=8), dimension(1, Ndim) :: PL_out
        PL_out = this%PL
    end function initial_get_PL

    function initial_get_gap(this) result(gap)
        class(Initial), intent(in) :: this
        real(kind=8) :: gap
        gap = this%energy_gap
    end function initial_get_gap
end module MakeInitialState
