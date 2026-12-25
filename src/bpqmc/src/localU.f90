module LocalU_mod
    use Multiply_mod
    use ProcessMatrix
    use CalcBasic, only: Nbos, is_rank1, allow_sign_problem
    implicit none

    public
    private :: LocalU_metro, LocalU_metro_therm, clog1p
    integer, save :: small_ov_warn_count = 0
    integer, parameter :: MAX_SMALL_OV_WARN = 20

contains
    subroutine LocalU_init(Op_U)
        type(OperatorHubbard), intent(inout) :: Op_U
        call Op_U%Acc_U_local%init()
        call Op_U%Acc_U_therm%init()
        return
    end subroutine LocalU_init

    subroutine LocalU_clear(Op_U)
        type(OperatorHubbard), intent(inout) :: Op_U
        return
    end subroutine LocalU_clear

    subroutine LocalU_reset(Op_U)
        type(OperatorHubbard), intent(inout) :: Op_U
        call Op_U%Acc_U_local%reset()
        call Op_U%Acc_U_therm%reset()
        return
    end subroutine LocalU_reset

    subroutine LocalU_metro(Op_U, Prop, iseed, nf, ii, ntau)
        type(OperatorHubbard), intent(inout) :: Op_U
        class(Propagator), intent(inout) :: Prop
        integer, intent(inout) :: iseed
        integer, intent(in) :: ii, ntau, nf

        real(kind=8), external :: ranf
        real(kind=8) :: phi_old, phi_new
        real(kind=8) :: xflip, Xdif, random
        real(kind=8) :: log_ratio_abs, log_random, ratio_exp_abs, weight_exp
        complex(kind=8) :: ratio_exp, ratio_Pfa, delta_term, log_r_b, uur_old

        phi_old = Conf%phi_list(nf, ii, ntau)
        xflip = ranf(iseed)
        Xdif = (xflip - 0.5d0) * abs(shiftLoc)
        phi_new = phi_old + Xdif

        call Op_U%get_delta(phi_old, phi_new)
        ratio_exp = Op_U%ratio_gaussian
        uur_old = Prop%UUR(ii, 1)
        if (abs(Prop%overlap) < 1.d-14) then
            small_ov_warn_count = small_ov_warn_count + 1
            if (small_ov_warn_count <= MAX_SMALL_OV_WARN) then
                write(6,*) "Warning: small overlap in LocalU_metro, tau=", ntau, "site=", ii
            endif
        endif

        delta_term = Op_U%Delta * uur_old * Prop%UUL(1, ii) / Prop%overlap
        log_r_b = clog1p(delta_term)

        if (is_rank1) then
            ! Single-flavor trial state: ratio_Pfa = (1 + delta_term)^Nbos without dconjg.
            ! For Theta^2 = +I (real propagator/trial state) and even Nbos, weight is real >= 0.
            ratio_Pfa = exp(dcmplx(dble(Nbos), 0.d0) * log_r_b)
            if (.not. allow_sign_problem) then
                if (abs(aimag(ratio_Pfa)) > 1.d-7 * max(1.d0, abs(real(ratio_Pfa))) .or. &
                    real(ratio_Pfa) < -1.d-8 * max(1.d0, abs(ratio_Pfa))) then
                    write(6,*) "ERROR: Sign-free rank1 ratio check failed at tau=", ntau, " site=", ii, " ratio_Pfa=", ratio_Pfa
                    error stop 2
                endif
            endif
            weight_exp = dble(Nbos)
        else
            ! Conjugate rank-2 trial state: |ratio_Pfa|^2 = |1 + delta_term|^(2 * Nbos)
            weight_exp = 2.d0 * dble(Nbos)
        endif

        ratio_exp_abs = abs(ratio_exp)
        if (ratio_exp_abs > 0.d0) then
            log_ratio_abs = log(ratio_exp_abs) + weight_exp * real(log_r_b)
        else
            log_ratio_abs = -huge(1.d0)
        endif

        random = ranf(iseed)
        log_random = log(max(random, tiny(1.d0)))
        if (log_ratio_abs >= 0.d0 .or. log_ratio_abs > log_random) then
            call Op_U%Acc_U_local%count(.true.)
            Prop%UUR(ii, 1) = (dcmplx(1.d0, 0.d0) + Op_U%Delta) * uur_old
            Prop%overlap = Prop%overlap + Op_U%Delta * uur_old * Prop%UUL(1, ii)
            Conf%phi_list(nf, ii, ntau) = phi_new
        else
            call Op_U%Acc_U_local%count(.false.)
        endif
        return
    end subroutine LocalU_metro

    subroutine LocalU_prop_L(Op_U, Prop, iseed, nf, ntau)
        type(OperatorHubbard), intent(inout) :: Op_U
        class(Propagator), intent(inout) :: Prop
        integer, intent(inout) :: iseed
        integer, intent(in) :: ntau, nf
        integer :: ii

        Prop%overlap = sum(Prop%UUL(1, 1:Ndim) * Prop%UUR(1:Ndim, 1))
        do ii = Ndim, 1, -1
            call LocalU_metro(Op_U, Prop, iseed, nf, ii, ntau)
        enddo
        do ii = Ndim, 1, -1
            call Op_U%mmult_L(Prop%UUL, Latt, Conf%phi_list(nf, ii, ntau), ii, 1)
            call Op_U%mmult_R(Prop%UUR, Latt, Conf%phi_list(nf, ii, ntau), ii, -1)
        enddo
        return
    end subroutine LocalU_prop_L

    subroutine LocalU_prop_R(Op_U, Prop, iseed, nf, ntau)
        type(OperatorHubbard), intent(inout) :: Op_U
        class(Propagator), intent(inout) :: Prop
        integer, intent(inout) :: iseed
        integer, intent(in) :: ntau, nf
        integer :: ii

        do ii = 1, Ndim
            call Op_U%mmult_R(Prop%UUR, Latt, Conf%phi_list(nf, ii, ntau), ii, 1)
            call Op_U%mmult_L(Prop%UUL, Latt, Conf%phi_list(nf, ii, ntau), ii, -1)
        enddo
        Prop%overlap = sum(Prop%UUL(1, 1:Ndim) * Prop%UUR(1:Ndim, 1))
        do ii = 1, Ndim
            call LocalU_metro(Op_U, Prop, iseed, nf, ii, ntau)
        enddo
        return
    end subroutine LocalU_prop_R

    subroutine LocalU_metro_therm(Op_U, nf, ii, ntau, iseed)
        type(OperatorHubbard), intent(inout) :: Op_U
        integer, intent(inout) :: iseed
        integer, intent(in) :: ii, ntau, nf
        real(kind=8), external :: ranf
        real(kind=8) :: phi_old, phi_new, xflip, Xdif, random, ratio_abs

        phi_old = Conf%phi_list(nf, ii, ntau)
        xflip = ranf(iseed)
        Xdif = (xflip - 0.5d0) * abs(shiftWarm(nf))
        phi_new = phi_old + Xdif
        call Op_U%get_delta(phi_old, phi_new)
        ratio_abs = abs(Op_U%ratio_gaussian)
        random = ranf(iseed)
        if (ratio_abs > random) then
            call Op_U%Acc_U_therm%count(.true.)
            Conf%phi_list(nf, ii, ntau) = phi_new
        else
            call Op_U%Acc_U_therm%count(.false.)
        endif
        return
    end subroutine LocalU_metro_therm

    subroutine LocalU_prop_therm(Op_U, iseed, nf, ntau)
        type(OperatorHubbard), intent(inout) :: Op_U
        integer, intent(inout) :: iseed
        integer, intent(in) :: ntau, nf
        integer :: ii
        do ii = 1, Ndim
            call LocalU_metro_therm(Op_U, nf, ii, ntau, iseed)
        enddo
        return
    end subroutine LocalU_prop_therm

    pure function clog1p(z) result(res)
        complex(kind=8), intent(in) :: z
        complex(kind=8) :: res
        real(kind=8), parameter :: small_thresh = 1.d-6
        complex(kind=8) :: z_sq
        if (abs(z) < small_thresh) then
            z_sq = z * z
            res = z - 0.5d0 * z_sq + (z * z_sq) / 3.d0
        else
            res = log(dcmplx(1.d0, 0.d0) + z)
        endif
        return
    end function clog1p
end module LocalU_mod
