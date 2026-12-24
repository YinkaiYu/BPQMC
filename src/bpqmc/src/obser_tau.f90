module ObserTau_mod
    use ProcessMatrix
    use DQMC_Model_mod
    implicit none

    ! Interface stub for imaginary-time-displaced observables (is_tau = .true.).
    ! Equal-time observables are implemented in ObserEqual_mod.
    type, public :: ObserTau
    contains
        procedure :: make  => Obs_tau_make
        procedure :: reset => Obs_tau_reset
        procedure :: ave   => Obs_tau_ave
        procedure :: calc  => Obs_tau_calc
        final :: Obs_tau_clear
    end type ObserTau

contains
    subroutine Obs_tau_make(this)
        class(ObserTau), intent(inout) :: this
        return
    end subroutine Obs_tau_make

    subroutine Obs_tau_reset(this)
        class(ObserTau), intent(inout) :: this
        return
    end subroutine Obs_tau_reset

    subroutine Obs_tau_ave(this, Nobst)
        class(ObserTau), intent(inout) :: this
        integer, intent(in) :: Nobst
        return
    end subroutine Obs_tau_ave

    subroutine Obs_tau_clear(this)
        type(ObserTau), intent(inout) :: this
        return
    end subroutine Obs_tau_clear

    subroutine Obs_tau_calc(this, PropGr, ntau)
        class(ObserTau), intent(inout) :: this
        class(PropGreen), intent(in) :: PropGr
        integer, intent(in) :: ntau
        return
    end subroutine Obs_tau_calc
end module ObserTau_mod
