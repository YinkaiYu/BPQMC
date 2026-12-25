module LocalSweep_mod
    use Dynamics_mod
    use LocalU_mod
    use ObserEqual_mod
    use Stabilize_mod
    implicit none

    public
    private :: Dyn

    type :: LocalSweep
    contains
        procedure                   :: init         => Local_sweep_init
        procedure                   :: clear        => Local_sweep_clear
        procedure, private, nopass  :: reset        => Local_sweep_reset
        procedure                   :: therm        => Local_sweep_therm
        procedure                   :: pre          => Local_sweep_pre
        procedure, private, nopass  :: sweep_L      => Local_sweep_L
        procedure, private, nopass  :: sweep_R      => Local_sweep_R
        procedure                   :: sweep        => Local_sweep
        procedure, nopass           :: ctrl_print_l => Local_control_print
        procedure, nopass           :: ctrl_print_t => Therm_control_print
        procedure, nopass           :: ctrl_print_shift => Local_shift_print
    end type LocalSweep

    type(ObserTau), allocatable :: Obs_tau
    type(ObserEqual), allocatable :: Obs_equal
    type(Dynamics) :: Dyn
    real(kind=8), save :: prod_acc_u_local(Naux) = 0.d0
    integer, save :: prod_bins_u_local(Naux) = 0

contains
    subroutine Local_sweep_init(this, Init_obj)
        class(LocalSweep), intent(inout) :: this
        class(Initial), intent(in) :: Init_obj
        if (allocated(Obs_equal)) deallocate(Obs_equal)
        allocate(Obs_equal)
        call Obs_equal%make()
        if (is_tau) then
            if (allocated(Obs_tau)) deallocate(Obs_tau)
            allocate(Obs_tau)
            call Obs_tau%make()
            call Dyn%init(Init_obj)
        endif
        call LocalU_init(Op_U1)
        call LocalU_init(Op_U2)
        prod_acc_u_local = 0.d0
        prod_bins_u_local = 0
        return
    end subroutine Local_sweep_init

    subroutine Local_sweep_clear(this)
        class(LocalSweep), intent(inout) :: this
        if (allocated(Obs_equal)) deallocate(Obs_equal)
        call LocalU_clear(Op_U1)
        call LocalU_clear(Op_U2)
        if (is_tau) then
            if (allocated(Obs_tau)) deallocate(Obs_tau)
            call Dyn%clear()
        endif
        return
    end subroutine Local_sweep_clear

    subroutine Local_sweep_reset(toggle)
        logical, intent(in) :: toggle
        call LocalU_reset(Op_U1)
        call LocalU_reset(Op_U2)
        call Obs_equal%reset()
        if (toggle .and. is_tau .and. allocated(Obs_tau)) call Obs_tau%reset()
        return
    end subroutine Local_sweep_reset

    subroutine Local_sweep_therm(this, Prop, WrList, iseed, allow_adapt)
        class(LocalSweep), intent(inout) :: this
        class(Propagator), intent(inout) :: Prop
        class(WrapList), intent(inout) :: WrList
        integer, intent(inout) :: iseed
        logical, intent(in), optional :: allow_adapt
        integer :: Nobs, Nobst
        logical :: adapt_now
        real(kind=8) :: old_acc_u1, old_acc_u2

        adapt_now = .false.
        if (present(allow_adapt)) adapt_now = allow_adapt .and. auto_shift .and. (.not. shift_frozen)

        call this%reset(.false.)
        Nobs = 0
        Nobst = 0
        old_acc_u1 = Op_U1%Acc_U_local%acc
        old_acc_u2 = Op_U2%Acc_U_local%acc
        if (Ltrot > 0) then
            call this%sweep_L(Prop, WrList, iseed, Nobs)
            call this%sweep_R(Prop, WrList, iseed, .false., Nobs, Nobst)
        endif
        if (abs(U1) > Zero) then
            if (adapt_now) call LocalU_adapt_shift(Op_U1, 1)
            call Op_U1%Acc_U_local%ratio()
            Op_U1%Acc_U_therm%acc = Op_U1%Acc_U_therm%acc + (Op_U1%Acc_U_local%acc - old_acc_u1)
            Op_U1%Acc_U_local%acc = old_acc_u1
        endif
        if (abs(U2) > Zero) then
            if (adapt_now) call LocalU_adapt_shift(Op_U2, 2)
            call Op_U2%Acc_U_local%ratio()
            Op_U2%Acc_U_therm%acc = Op_U2%Acc_U_therm%acc + (Op_U2%Acc_U_local%acc - old_acc_u2)
            Op_U2%Acc_U_local%acc = old_acc_u2
        endif
        return
    end subroutine Local_sweep_therm

    subroutine Local_sweep_pre(this, Prop, WrList)
        class(LocalSweep), intent(inout) :: this
        class(Propagator), intent(inout) :: Prop
        class(WrapList), intent(inout) :: WrList
        integer :: nt

        call this%reset(.false.)
        call Prop%reset(Init)
        call WrList%reset()
        if (Ltrot > 0) then
            do nt = 1, Ltrot
                call propT_pre(Prop)
                if (abs(U1) > Zero) call propU_pre(Op_U1, Prop, 1, nt)
                if (abs(U2) > Zero) call propU_pre(Op_U2, Prop, 2, nt)
                call propT_pre(Prop)
                if (mod(nt, Nwrap) == 0 .or. nt == Ltrot) call Wrap_pre(Prop, WrList, nt)
            enddo
        endif
        return
    end subroutine Local_sweep_pre

    subroutine Local_sweep_L(Prop, WrList, iseed, Nobs)
        class(Propagator), intent(inout) :: Prop
        class(WrapList), intent(inout) :: WrList
        integer, intent(inout) :: iseed, Nobs
        integer :: nt

        do nt = Ltrot, 1, -1
            if (mod(nt, Nwrap) == 0 .or. nt == Ltrot) call Wrap_L(Prop, WrList, nt, "S")
            if (nt == Ltrot / 2) then
                call Obs_equal%calc(Prop, nt)
                Nobs = Nobs + 1
            endif
            call propT_L(Prop)
            if (abs(U2) > Zero) call LocalU_prop_L(Op_U2, Prop, iseed, 2, nt)
            if (abs(U1) > Zero) call LocalU_prop_L(Op_U1, Prop, iseed, 1, nt)
            call propT_L(Prop)
        enddo
        return
    end subroutine Local_sweep_L

    subroutine Local_sweep_R(Prop, WrList, iseed, toggle, Nobs, Nobst)
        class(Propagator), intent(inout) :: Prop
        class(WrapList), intent(inout) :: WrList
        logical, intent(in) :: toggle
        integer, intent(inout) :: iseed, Nobs, Nobst
        integer :: nt

        if (toggle .and. is_tau .and. allocated(Obs_tau)) then
            call Dyn%reset(Prop)
            call Dyn%sweep_R(Obs_tau, WrList)
            Nobst = Nobst + 1
        endif
        do nt = 1, Ltrot
            call propT_R(Prop)
            if (abs(U1) > Zero) call LocalU_prop_R(Op_U1, Prop, iseed, 1, nt)
            if (abs(U2) > Zero) call LocalU_prop_R(Op_U2, Prop, iseed, 2, nt)
            call propT_R(Prop)
            if (mod(nt, Nwrap) == 0 .or. nt == Ltrot) call Wrap_R(Prop, WrList, nt, "S")
            if (nt == Ltrot / 2) then
                call Obs_equal%calc(Prop, nt)
                Nobs = Nobs + 1
            endif
        enddo
        return
    end subroutine Local_sweep_R

    subroutine Local_sweep(this, Prop, WrList, iseed, is_beta, toggle, allow_adapt)
        class(LocalSweep), intent(inout) :: this
        class(Propagator), intent(inout) :: Prop
        class(WrapList), intent(inout) :: WrList
        integer, intent(inout) :: iseed
        logical, intent(inout) :: is_beta
        logical, intent(in) :: toggle
        logical, intent(in), optional :: allow_adapt
        integer :: Nobs, Nobst, nsw
        logical :: adapt_now, has_samples
        real(kind=8) :: cur_ratio

        adapt_now = .false.
        if (present(allow_adapt)) adapt_now = allow_adapt .and. auto_shift .and. (.not. shift_frozen)

        call this%reset(toggle)
        Nobs = 0
        Nobst = 0
        if (Ltrot == 0) then
            do nsw = 1, Nsweep
                call Obs_equal%calc(Prop, 0)
                Nobs = Nobs + 1
            enddo
        else
            do nsw = 1, Nsweep
                if (is_beta) then
                    call this%sweep_L(Prop, WrList, iseed, Nobs)
                    call this%sweep_R(Prop, WrList, iseed, toggle, Nobs, Nobst)
                else
                    call this%sweep_R(Prop, WrList, iseed, toggle, Nobs, Nobst)
                    call this%sweep_L(Prop, WrList, iseed, Nobs)
                endif
            enddo
        endif
        call Obs_equal%ave(Nobs)
        if (toggle .and. is_tau .and. allocated(Obs_tau)) call Obs_tau%ave(Nobst)
        if (abs(U1) > Zero) then
            if (adapt_now) call LocalU_adapt_shift(Op_U1, 1)
            if (auto_shift .and. shift_frozen) then
                call Op_U1%Acc_U_local%current_ratio(cur_ratio, has_samples)
                if (has_samples) then
                    prod_acc_u_local(1) = prod_acc_u_local(1) + cur_ratio
                    prod_bins_u_local(1) = prod_bins_u_local(1) + 1
                endif
            endif
            call Op_U1%Acc_U_local%ratio()
            if (pair_move_prob > 0.d0) then
                call Op_U1%Acc_U_pair%ratio()
                call Op_U1%Acc_U_pair_shift%ratio()
            endif
        endif
        if (abs(U2) > Zero) then
            if (adapt_now) call LocalU_adapt_shift(Op_U2, 2)
            if (auto_shift .and. shift_frozen) then
                call Op_U2%Acc_U_local%current_ratio(cur_ratio, has_samples)
                if (has_samples) then
                    prod_acc_u_local(2) = prod_acc_u_local(2) + cur_ratio
                    prod_bins_u_local(2) = prod_bins_u_local(2) + 1
                endif
            endif
            call Op_U2%Acc_U_local%ratio()
            if (pair_move_prob > 0.d0) then
                call Op_U2%Acc_U_pair%ratio()
                call Op_U2%Acc_U_pair_shift%ratio()
            endif
        endif
        return
    end subroutine Local_sweep

    subroutine Local_shift_print(label)
        include 'mpif.h'
        character(len=*), intent(in) :: label
        real(kind=8) :: val_sum, val_min, val_max
        integer :: nf

        do nf = 1, Naux
            if (nf == 1 .and. abs(U1) <= Zero) cycle
            if (nf == 2 .and. abs(U2) <= Zero) cycle
            val_sum = 0.d0
            val_min = 0.d0
            val_max = 0.d0
            call MPI_Reduce(shiftLoc_ch(nf), val_sum, 1, MPI_Real8, MPI_SUM, 0, MPI_COMM_WORLD, IERR)
            call MPI_Reduce(shiftLoc_ch(nf), val_min, 1, MPI_Real8, MPI_MIN, 0, MPI_COMM_WORLD, IERR)
            call MPI_Reduce(shiftLoc_ch(nf), val_max, 1, MPI_Real8, MPI_MAX, 0, MPI_COMM_WORLD, IERR)
            if (IRANK == 0) then
                if (nf == 1) then
                    write(50,'(1X,A47,A,1X,ES23.15)') trim(label) // ' U1 shiftLoc', ':', val_sum / dble(ISIZE)
                else
                    write(50,'(1X,A47,A,1X,ES23.15)') trim(label) // ' U2 shiftLoc', ':', val_sum / dble(ISIZE)
                endif
                if (ISIZE > 1) then
                    if (nf == 1) then
                        write(50,'(1X,A47,A,2(1X,ES23.15))') trim(label) // ' U1 shiftLoc (min, max)', ':', val_min, val_max
                    else
                        write(50,'(1X,A47,A,2(1X,ES23.15))') trim(label) // ' U2 shiftLoc (min, max)', ':', val_min, val_max
                    endif
                endif
            endif
        enddo
        return
    end subroutine Local_shift_print

    subroutine Local_control_print(toggle)
        include 'mpif.h'
        logical, intent(in) :: toggle
        real(kind=8) :: collect
        integer :: collect_bins

        if (abs(U1) > Zero) then
            collect = 0.d0
            call MPI_Reduce(Op_U1%Acc_U_local%acc, collect, 1, MPI_Real8, MPI_SUM, 0, MPI_COMM_WORLD, IERR)
            if (IRANK == 0) then
                Op_U1%Acc_U_local%acc = collect / dble(ISIZE * Nbin)
                write(50,*) 'Accept_U1_shift                                :', Op_U1%Acc_U_local%acc
            endif
            if (auto_shift .and. Nthermal > 0) then
                collect = 0.d0
                collect_bins = 0
                call MPI_Reduce(prod_acc_u_local(1), collect, 1, MPI_Real8, MPI_SUM, 0, MPI_COMM_WORLD, IERR)
                call MPI_Reduce(prod_bins_u_local(1), collect_bins, 1, MPI_Integer, MPI_SUM, 0, MPI_COMM_WORLD, IERR)
                if (IRANK == 0 .and. collect_bins > 0) then
                    write(50,*) 'Prod_Accept_U1_shift                           :', collect / dble(collect_bins)
                endif
            endif
            if (pair_move_prob > 0.d0) then
                collect = 0.d0
                collect_bins = 0
                call MPI_Reduce(Op_U1%Acc_U_pair%acc, collect, 1, MPI_Real8, MPI_SUM, 0, MPI_COMM_WORLD, IERR)
                call MPI_Reduce(Op_U1%Acc_U_pair%nbins_active, collect_bins, 1, MPI_Integer, MPI_SUM, 0, MPI_COMM_WORLD, IERR)
                if (IRANK == 0) then
                    write(50,*) 'Accept_U1_pair                                 :', collect / dble(max(1, collect_bins))
                endif
                collect = 0.d0
                collect_bins = 0
                call MPI_Reduce(Op_U1%Acc_U_pair_shift%acc, collect, 1, MPI_Real8, MPI_SUM, 0, MPI_COMM_WORLD, IERR)
                call MPI_Reduce(Op_U1%Acc_U_pair_shift%nbins_active, collect_bins, 1, MPI_Integer, MPI_SUM, 0, MPI_COMM_WORLD, IERR)
                if (IRANK == 0) then
                    write(50,*) 'Accept_U1_pair_shift                           :', collect / dble(max(1, collect_bins))
                endif
            endif
        endif
        if (abs(U2) > Zero) then
            collect = 0.d0
            call MPI_Reduce(Op_U2%Acc_U_local%acc, collect, 1, MPI_Real8, MPI_SUM, 0, MPI_COMM_WORLD, IERR)
            if (IRANK == 0) then
                Op_U2%Acc_U_local%acc = collect / dble(ISIZE * Nbin)
                write(50,*) 'Accept_U2_shift                                :', Op_U2%Acc_U_local%acc
            endif
            if (auto_shift .and. Nthermal > 0) then
                collect = 0.d0
                collect_bins = 0
                call MPI_Reduce(prod_acc_u_local(2), collect, 1, MPI_Real8, MPI_SUM, 0, MPI_COMM_WORLD, IERR)
                call MPI_Reduce(prod_bins_u_local(2), collect_bins, 1, MPI_Integer, MPI_SUM, 0, MPI_COMM_WORLD, IERR)
                if (IRANK == 0 .and. collect_bins > 0) then
                    write(50,*) 'Prod_Accept_U2_shift                           :', collect / dble(collect_bins)
                endif
            endif
            if (pair_move_prob > 0.d0) then
                collect = 0.d0
                collect_bins = 0
                call MPI_Reduce(Op_U2%Acc_U_pair%acc, collect, 1, MPI_Real8, MPI_SUM, 0, MPI_COMM_WORLD, IERR)
                call MPI_Reduce(Op_U2%Acc_U_pair%nbins_active, collect_bins, 1, MPI_Integer, MPI_SUM, 0, MPI_COMM_WORLD, IERR)
                if (IRANK == 0) then
                    write(50,*) 'Accept_U2_pair                                 :', collect / dble(max(1, collect_bins))
                endif
                collect = 0.d0
                collect_bins = 0
                call MPI_Reduce(Op_U2%Acc_U_pair_shift%acc, collect, 1, MPI_Real8, MPI_SUM, 0, MPI_COMM_WORLD, IERR)
                call MPI_Reduce(Op_U2%Acc_U_pair_shift%nbins_active, collect_bins, 1, MPI_Integer, MPI_SUM, 0, MPI_COMM_WORLD, IERR)
                if (IRANK == 0) then
                    write(50,*) 'Accept_U2_pair_shift                           :', collect / dble(max(1, collect_bins))
                endif
            endif
        endif
        if (auto_shift) call Local_shift_print('Final')
        if (toggle .and. is_tau) call Dyn%ctrl_print()
        return
    end subroutine Local_control_print

    subroutine Therm_control_print()
        include 'mpif.h'
        real(kind=8) :: collect

        if (abs(U1) > Zero) then
            collect = 0.d0
            call MPI_Reduce(Op_U1%Acc_U_therm%acc, collect, 1, MPI_Real8, MPI_SUM, 0, MPI_COMM_WORLD, IERR)
            if (IRANK == 0) then
                if (Nwarm > 0) then
                    Op_U1%Acc_U_therm%acc = collect / dble(ISIZE * Nwarm)
                else
                    Op_U1%Acc_U_therm%acc = 0.d0
                endif
                write(50,*) "Thermalize U1 Accept Ratio                     :", Op_U1%Acc_U_therm%acc
            endif
        endif
        if (abs(U2) > Zero) then
            collect = 0.d0
            call MPI_Reduce(Op_U2%Acc_U_therm%acc, collect, 1, MPI_Real8, MPI_SUM, 0, MPI_COMM_WORLD, IERR)
            if (IRANK == 0) then
                if (Nwarm > 0) then
                    Op_U2%Acc_U_therm%acc = collect / dble(ISIZE * Nwarm)
                else
                    Op_U2%Acc_U_therm%acc = 0.d0
                endif
                write(50,*) "Thermalize U2 Accept Ratio                     :", Op_U2%Acc_U_therm%acc
            endif
        endif
        return
    end subroutine Therm_control_print
end module LocalSweep_mod
