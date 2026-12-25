module Stabilize_mod
    use ProcessMatrix
    use MyMats
    use CalcBasic, only: norm_diff_vec, norm_threshold
    implicit none

    private
    public :: Wrap_pre, Wrap_L, Wrap_R, Wrap_tau
    public :: Stabilize_init, Stabilize_clear
    logical :: warned_wrap_tau
    integer :: wrap_warn_count
    integer, parameter :: MAX_WRAP_WARN = 20

contains
    subroutine Stabilize_init()
        warned_wrap_tau = .false.
        wrap_warn_count = 0
        return
    end subroutine Stabilize_init

    subroutine Stabilize_clear()
        return
    end subroutine Stabilize_clear

    subroutine stab_UR(Prop)
        class(Propagator), intent(inout) :: Prop
        real(kind=8) :: norm_val, norm_safe
        real(kind=8), external :: DZNRM2
        external :: ZDSCAL

        norm_val = DZNRM2(Ndim, Prop%UUR(1,1), 1)
        if (norm_val < 1.d-12) write(6,*) "Warning: very small norm in stab_UR, norm=", norm_val
        norm_safe = max(norm_val, 1.d-300)
        Prop%log_norm_ur = Prop%log_norm_ur + log(norm_safe)
        call ZDSCAL(Ndim, 1.d0 / norm_safe, Prop%UUR(1,1), 1)
        return
    end subroutine stab_UR

    subroutine stab_UL(Prop)
        class(Propagator), intent(inout) :: Prop
        real(kind=8) :: norm_val, norm_safe
        real(kind=8), external :: DZNRM2
        external :: ZDSCAL

        norm_val = DZNRM2(Ndim, Prop%UUL(1,1), 1)
        if (norm_val < 1.d-12) write(6,*) "Warning: very small norm in stab_UL, norm=", norm_val
        norm_safe = max(norm_val, 1.d-300)
        Prop%log_norm_ul = Prop%log_norm_ul + log(norm_safe)
        call ZDSCAL(Ndim, 1.d0 / norm_safe, Prop%UUL(1,1), 1)
        return
    end subroutine stab_UL

    subroutine Wrap_pre(Prop, WrList, nt)
        class(Propagator), intent(inout) :: Prop
        class(WrapList), intent(inout) :: WrList
        integer, intent(in) :: nt
        integer :: nt_st

        if (Nst <= 0) return
        if (nt < 1 .or. nt > Ltrot) then
            write(6,*) "incorrect preortho time slice, NT = ", nt; error stop 1
        endif
        nt_st = (nt - 1) / Nwrap + 1
        call stab_UR(Prop)
        WrList%URlist(1:Ndim, 1, nt_st) = Prop%UUR(1:Ndim, 1)
        WrList%log_ur_list(nt_st) = Prop%log_norm_ur
        return
    end subroutine Wrap_pre

    subroutine Wrap_L(Prop, WrList, nt, flag)
        class(Propagator), intent(inout) :: Prop
        class(WrapList), intent(inout) :: WrList
        integer, intent(in) :: nt
        character(len=*), optional, intent(in) :: flag
        integer :: nt_st
        real(kind=8) :: dif_wr

        if (Nst <= 0) return
        if (nt < 1 .or. nt > Ltrot) then
            write(6,*) "incorrect ortholeft time slice, NT = ", nt; error stop 1
        endif
        nt_st = (nt - 1) / Nwrap + 1
        call stab_UR(Prop)
        call stab_UL(Prop)
        dif_wr = norm_diff_vec(Prop%UUR(:,1), WrList%URlist(:,1,nt_st), Ndim)
        Prop%Xmaxm = max(Prop%Xmaxm, dif_wr)
        Prop%Xmeanm = Prop%Xmeanm + dif_wr
        if (dif_wr > norm_threshold) then
            wrap_warn_count = wrap_warn_count + 1
            if (wrap_warn_count <= MAX_WRAP_WARN) then
                write(6,*) "wrap_L UR diff at nt=", nt, " diff=", dif_wr, " rank=", IRANK
                if (wrap_warn_count == MAX_WRAP_WARN) then
                    write(6,*) "Note: further wrap diff warnings suppressed; full summary in control file."
                endif
            endif
        endif
        Prop%UUR(1:Ndim, 1) = WrList%URlist(1:Ndim, 1, nt_st)
        Prop%log_norm_ur = WrList%log_ur_list(nt_st)
        WrList%ULlist(1, 1:Ndim, nt_st) = Prop%UUL(1, 1:Ndim)
        WrList%log_ul_list(nt_st) = Prop%log_norm_ul
        return
    end subroutine Wrap_L

    subroutine Wrap_R(Prop, WrList, nt, flag)
        class(Propagator), intent(inout) :: Prop
        class(WrapList), intent(inout) :: WrList
        integer, intent(in) :: nt
        character(len=*), optional, intent(in) :: flag
        integer :: nt_st
        real(kind=8) :: dif_wr

        if (Nst <= 0) return
        if (nt < 1 .or. nt > Ltrot) then
            write(6,*) "incorrect orthoright time slice, NT = ", nt; error stop 1
        endif
        nt_st = (nt - 1) / Nwrap + 1
        call stab_UL(Prop)
        call stab_UR(Prop)
        dif_wr = norm_diff_vec(Prop%UUL(1,:), WrList%ULlist(1,1:Ndim,nt_st), Ndim)
        Prop%Xmaxm = max(Prop%Xmaxm, dif_wr)
        Prop%Xmeanm = Prop%Xmeanm + dif_wr
        if (dif_wr > norm_threshold) then
            wrap_warn_count = wrap_warn_count + 1
            if (wrap_warn_count <= MAX_WRAP_WARN) then
                write(6,*) "wrap_R UL diff at nt=", nt, " diff=", dif_wr, " rank=", IRANK
                if (wrap_warn_count == MAX_WRAP_WARN) then
                    write(6,*) "Note: further wrap diff warnings suppressed; full summary in control file."
                endif
            endif
        endif
        Prop%UUL(1, 1:Ndim) = WrList%ULlist(1, 1:Ndim, nt_st)
        Prop%log_norm_ul = WrList%log_ul_list(nt_st)
        WrList%URlist(1:Ndim, 1, nt_st) = Prop%UUR(1:Ndim, 1)
        WrList%log_ur_list(nt_st) = Prop%log_norm_ur
        return
    end subroutine Wrap_R

    subroutine Wrap_tau(Prop, PropGr, WrList, nt)
        class(Propagator), intent(inout) :: Prop
        class(PropGreen), intent(inout) :: PropGr
        class(WrapList), intent(in) :: WrList
        integer, intent(in) :: nt
        integer :: nt_st

        if (Nst <= 0) return
        if (nt <= 0 .or. nt > Ltrot) then
            write(6,*) "incorrect orthobig time slice, NT = ", nt; error stop 1
        endif
        nt_st = (nt - 1) / Nwrap + 1
        call stab_UR(Prop)
        call stab_UL(Prop)
        Prop%UUL(1, 1:Ndim) = WrList%ULlist(1, 1:Ndim, nt_st)
        Prop%log_norm_ul = WrList%log_ul_list(nt_st)
        if (.not. warned_wrap_tau) then
            if (IRANK == 0) write(6,*) "Wrap_tau: imaginary-time Green's function interface stub active (equal-time observables only)"
            warned_wrap_tau = .true.
        endif
        return
    end subroutine Wrap_tau
end module Stabilize_mod
