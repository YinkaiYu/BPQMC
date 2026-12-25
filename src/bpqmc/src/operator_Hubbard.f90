module OperatorHubbard_mod
    use MyLattice
    implicit none
    public

    type :: AccCounter
        real(kind=8), private :: NC_eff_up = 0.d0, ACC_eff_up = 0.d0
        real(kind=8), public :: acc = 0.d0
        integer, public :: nbins_active = 0
    contains
        procedure :: init          => Acc_init
        procedure :: reset         => Acc_reset
        procedure :: count         => Acc_count
        procedure :: ratio         => Acc_calc_ratio
        procedure :: current_ratio => Acc_current_ratio
    end type AccCounter

    type :: OperatorHubbard
        complex(kind=8), private :: alpha = (0.d0, 0.d0)
        complex(kind=8), private :: gaussian = (1.d0, 0.d0)
        complex(kind=8), private :: expalpha = (1.d0, 0.d0)

        complex(kind=8), public :: Delta = (0.d0, 0.d0)
        complex(kind=8), public :: ratio_gaussian = (1.d0, 0.d0)
        type(AccCounter), public :: Acc_U_local, Acc_U_therm, Acc_U_pair, Acc_U_pair_shift
    contains
        procedure          :: set       => opU_set
        procedure          :: get_alpha => opU_get_alpha
        procedure, private :: get_exp   => opU_get_exp
        procedure          :: get_delta => opU_get_delta
        procedure          :: mmult_R   => opU_mmult_R
        procedure          :: mmult_L   => opU_mmult_L
    end type OperatorHubbard

contains
    subroutine opU_set(this, coupling)
        class(OperatorHubbard), intent(inout) :: this
        real(kind=8), intent(in) :: coupling
        this%alpha = dcmplx(0.d0, 0.d0)
        if (coupling < -Zero) this%alpha = dcmplx(sqrt(-2.d0 * coupling * Dtau), 0.d0)
        if (coupling >  Zero) this%alpha = dcmplx(0.d0, sqrt(2.d0 * coupling * Dtau))
        return
    end subroutine opU_set

    pure function opU_get_alpha(this) result(alpha)
        class(OperatorHubbard), intent(in) :: this
        complex(kind=8) :: alpha
        alpha = this%alpha
        return
    end function opU_get_alpha

    subroutine opU_get_exp(this, phi, nflag)
        class(OperatorHubbard), intent(inout) :: this
        integer, intent(in) :: nflag
        real(kind=8), intent(in) :: phi
        this%gaussian = dcmplx(exp(-0.5d0 * phi * phi), 0.d0)
        this%expalpha = exp(this%alpha * phi * nflag)
        return
    end subroutine opU_get_exp

    subroutine opU_get_delta(this, phi_old, phi_new)
        class(OperatorHubbard), intent(inout) :: this
        real(kind=8), intent(in) :: phi_old, phi_new
        complex(kind=8) :: gaussian_old, gaussian_new
        complex(kind=8) :: expalpha_old, expalpha_new
        call this%get_exp(phi_old, 1)
        gaussian_old = this%gaussian
        expalpha_old = this%expalpha
        call this%get_exp(phi_new, 1)
        gaussian_new = this%gaussian
        expalpha_new = this%expalpha
        this%ratio_gaussian = gaussian_new / gaussian_old
        this%Delta = expalpha_new / expalpha_old - dcmplx(1.d0, 0.d0)
        return
    end subroutine opU_get_delta

    subroutine opU_mmult_R(this, Mat, Latt, phi, ii, nflag)
        class(OperatorHubbard), intent(inout) :: this
        complex(kind=8), dimension(:,:), intent(inout) :: Mat
        class(Lattice), intent(in) :: Latt
        real(kind=8), intent(in) :: phi
        integer, intent(in) :: ii, nflag
        integer :: jj

        call this%get_exp(phi, nflag)
        do jj = 1, size(Mat, 2)
            Mat(ii, jj) = this%expalpha * Mat(ii, jj)
        enddo
        return
    end subroutine opU_mmult_R

    subroutine opU_mmult_L(this, Mat, Latt, phi, jj, nflag)
        class(OperatorHubbard), intent(inout) :: this
        complex(kind=8), dimension(:,:), intent(inout) :: Mat
        class(Lattice), intent(in) :: Latt
        real(kind=8), intent(in) :: phi
        integer, intent(in) :: jj, nflag
        integer :: ii

        call this%get_exp(phi, nflag)
        do ii = 1, size(Mat, 1)
            Mat(ii, jj) = Mat(ii, jj) * this%expalpha
        enddo
        return
    end subroutine opU_mmult_L

    subroutine Acc_init(this)
        class(AccCounter), intent(inout) :: this
        this%acc = 0.d0
        this%nbins_active = 0
        this%NC_eff_up = 0.d0
        this%ACC_eff_up = 0.d0
        return
    end subroutine Acc_init

    subroutine Acc_reset(this)
        class(AccCounter), intent(inout) :: this
        this%NC_eff_up = 0.d0
        this%ACC_eff_up = 0.d0
        return
    end subroutine Acc_reset

    subroutine Acc_count(this, toggle)
        class(AccCounter), intent(inout) :: this
        logical, intent(in) :: toggle
        this%NC_eff_up = this%NC_eff_up + 1.d0
        if (toggle) this%ACC_eff_up = this%ACC_eff_up + 1.d0
        return
    end subroutine Acc_count

    subroutine Acc_calc_ratio(this)
        class(AccCounter), intent(inout) :: this
        if (this%NC_eff_up > 0.d0) then
            this%acc = this%acc + this%ACC_eff_up / this%NC_eff_up
            this%nbins_active = this%nbins_active + 1
        endif
        return
    end subroutine Acc_calc_ratio

    subroutine Acc_current_ratio(this, ratio_val, has_samples)
        class(AccCounter), intent(in) :: this
        real(kind=8), intent(out) :: ratio_val
        logical, intent(out) :: has_samples
        if (this%NC_eff_up > 0.d0) then
            ratio_val = this%ACC_eff_up / this%NC_eff_up
            has_samples = .true.
        else
            ratio_val = 0.d0
            has_samples = .false.
        endif
        return
    end subroutine Acc_current_ratio
end module OperatorHubbard_mod
