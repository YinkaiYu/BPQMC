module LocalU_mod
    use Multiply_mod
    use ProcessMatrix
    use CalcBasic, only: Nbos, is_rank1, allow_sign_problem, auto_shift, target_accept, &
                         shift_min, shift_max, pair_move_prob, shiftLoc_ch, shift_frozen
    implicit none

    public
    private :: LocalU_metro, LocalU_pair_metro, LocalU_metro_therm, clog1p
    integer, save :: small_ov_warn_count = 0
    integer, parameter :: MAX_SMALL_OV_WARN = 20

contains
    subroutine LocalU_init(Op_U)
        type(OperatorHubbard), intent(inout) :: Op_U
        call Op_U%Acc_U_local%init()
        call Op_U%Acc_U_therm%init()
        call Op_U%Acc_U_pair%init()
        call Op_U%Acc_U_pair_shift%init()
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
        call Op_U%Acc_U_pair%reset()
        call Op_U%Acc_U_pair_shift%reset()
        return
    end subroutine LocalU_reset

    subroutine LocalU_adapt_shift(Op_U, nf)
        type(OperatorHubbard), intent(in) :: Op_U
        integer, intent(in) :: nf
        real(kind=8) :: acc, err, log_step, low_rescue, high_rescue
        logical :: has_samples

        if (.not. auto_shift .or. shift_frozen) return
        if (nf < 1 .or. nf > Naux) return

        call Op_U%Acc_U_local%current_ratio(acc, has_samples)
        if (.not. has_samples) then
            call Op_U%Acc_U_pair_shift%current_ratio(acc, has_samples)
        endif
        if (.not. has_samples) return

        low_rescue = min(0.02d0, 0.2d0 * target_accept)
        high_rescue = max(0.98d0, 1.0d0 - 0.2d0 * (1.0d0 - target_accept))
        err = acc - target_accept
        if (acc < low_rescue) then
            log_step = -1.2d0
        elseif (acc > high_rescue) then
            log_step = 1.0d0
        else
            log_step = max(-1.0d0, min(1.0d0, 1.5d0 * err))
        endif
        shiftLoc_ch(nf) = max(shift_min, min(shift_max, shiftLoc_ch(nf) * exp(log_step)))
        return
    end subroutine LocalU_adapt_shift

    pure function LocalU_expm1_complex(z) result(res)
        complex(kind=8), intent(in) :: z
        complex(kind=8) :: res
        real(kind=8), parameter :: small_thresh = 1.d-5
        complex(kind=8) :: z_sq
        if (abs(z) < small_thresh) then
            z_sq = z * z
            res = z + 0.5d0 * z_sq + (z * z_sq) / 6.d0
        else
            res = exp(z) - dcmplx(1.d0, 0.d0)
        endif
        return
    end function LocalU_expm1_complex

    pure function LocalU_pair_delta_term(delta_i, delta_j, uur_i, uul_i, uur_j, uul_j, overlap) result(delta_term)
        complex(kind=8), intent(in) :: delta_i, delta_j, uur_i, uul_i, uur_j, uul_j, overlap
        complex(kind=8) :: delta_term
        delta_term = (delta_i * uur_i * uul_i + delta_j * uur_j * uul_j) / overlap
        return
    end function LocalU_pair_delta_term

    pure function LocalU_pair_overlap_ratio(delta_i, delta_j, uur_i, uul_i, uur_j, uul_j, overlap) result(ratio)
        complex(kind=8), intent(in) :: delta_i, delta_j, uur_i, uul_i, uur_j, uul_j, overlap
        complex(kind=8) :: ratio
        ratio = dcmplx(1.d0, 0.d0) + LocalU_pair_delta_term(delta_i, delta_j, uur_i, uul_i, uur_j, uul_j, overlap)
        return
    end function LocalU_pair_overlap_ratio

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
        Xdif = (xflip - 0.5d0) * shiftLoc_ch(nf)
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

    subroutine LocalU_pair_metro(Op_U, Prop, iseed, nf, ii, ntau)
        ! Exact detailed-balance correlated two-site move on distinct sites (ii, jj).
        ! Because V_tau(phi) is diagonal, modifying two distinct entries adds linearly to
        ! the rank-1 overlap without any determinant cross-term:
        !   r_b^(ij) = 1 + (delta_i * UUL(i) * UUR(i) + delta_j * UUL(j) * UUR(j)) / overlap.
        type(OperatorHubbard), intent(inout) :: Op_U
        class(Propagator), intent(inout) :: Prop
        integer, intent(inout) :: iseed
        integer, intent(in) :: ii, ntau, nf

        real(kind=8), external :: ranf
        integer :: jj, ib, offset
        logical :: is_shift_move
        real(kind=8) :: r_partner, r_mode, Xdif, random
        real(kind=8) :: phi_i_old, phi_j_old, phi_i_new, phi_j_new, dphi_i, dphi_j
        real(kind=8) :: log_ratio_gauss, log_ratio_abs, log_random, weight_exp
        complex(kind=8) :: alpha, darg_i, darg_j, delta_i, delta_j
        complex(kind=8) :: uur_i_old, uur_j_old, delta_term, one_plus_delta, log_r_b, ratio_Pfa

        if (Ndim < 2) return

        ! State-independent partner selection: 50% nearest-neighbor bond, 50% uniform distinct site.
        r_partner = ranf(iseed)
        if (r_partner < 0.5d0 .and. Nbond >= 1) then
            ib = nranf(iseed, Nbond)
            jj = Latt%L_bonds(ii, ib)
            if (jj == ii) then
                offset = nranf(iseed, Ndim - 1)
                jj = mod(ii - 1 + offset, Ndim) + 1
            endif
        else
            offset = nranf(iseed, Ndim - 1)
            jj = mod(ii - 1 + offset, Ndim) + 1
        endif
        if (jj == ii) return

        phi_i_old = Conf%phi_list(nf, ii, ntau)
        phi_j_old = Conf%phi_list(nf, jj, ntau)

        ! Symmetric pair proposal kernel (each sub-kernel satisfies detailed balance individually):
        !   [0.00, 0.50): antisymmetric shift (phi_i + d, phi_j - d) -- transfers weight across sites
        !   [0.50, 0.85): exact site-swap (phi_j, phi_i) -- scale-free involution, r_G = 1
        !   [0.85, 1.00): symmetric shift (phi_i + d, phi_j + d) -- preserves ergodicity even at p=1
        r_mode = ranf(iseed)
        if (r_mode < 0.50d0) then
            Xdif = (ranf(iseed) - 0.5d0) * shiftLoc_ch(nf)
            phi_i_new = phi_i_old + Xdif
            phi_j_new = phi_j_old - Xdif
            is_shift_move = .true.
        elseif (r_mode < 0.85d0) then
            phi_i_new = phi_j_old
            phi_j_new = phi_i_old
            is_shift_move = .false.
        else
            Xdif = (ranf(iseed) - 0.5d0) * shiftLoc_ch(nf)
            phi_i_new = phi_i_old + Xdif
            phi_j_new = phi_j_old + Xdif
            is_shift_move = .true.
        endif

        dphi_i = phi_i_new - phi_i_old
        dphi_j = phi_j_new - phi_j_old
        log_ratio_gauss = -0.5d0 * (dphi_i * (phi_i_new + phi_i_old) + dphi_j * (phi_j_new + phi_j_old))

        alpha = Op_U%get_alpha()
        darg_i = alpha * dphi_i
        darg_j = alpha * dphi_j
        if (real(darg_i) > 650.d0 .or. real(darg_j) > 650.d0) then
            call Op_U%Acc_U_pair%count(.false.)
            if (is_shift_move) call Op_U%Acc_U_pair_shift%count(.false.)
            return
        endif

        if (abs(Prop%overlap) < 1.d-14) then
            small_ov_warn_count = small_ov_warn_count + 1
            if (small_ov_warn_count <= MAX_SMALL_OV_WARN) then
                write(6,*) "Warning: small overlap in LocalU_pair_metro, tau=", ntau, "sites=", ii, jj
            endif
        endif
        if (abs(Prop%overlap) <= 1.d-300) then
            call Op_U%Acc_U_pair%count(.false.)
            if (is_shift_move) call Op_U%Acc_U_pair_shift%count(.false.)
            return
        endif

        delta_i = LocalU_expm1_complex(darg_i)
        delta_j = LocalU_expm1_complex(darg_j)
        uur_i_old = Prop%UUR(ii, 1)
        uur_j_old = Prop%UUR(jj, 1)
        delta_term = LocalU_pair_delta_term(delta_i, delta_j, uur_i_old, Prop%UUL(1, ii), &
                                            uur_j_old, Prop%UUL(1, jj), Prop%overlap)
        one_plus_delta = dcmplx(1.d0, 0.d0) + delta_term
        if (abs(one_plus_delta) <= 1.d-300) then
            log_ratio_abs = -huge(1.d0)
        else
            log_r_b = clog1p(delta_term)
            if (is_rank1) then
                ratio_Pfa = exp(dcmplx(dble(Nbos), 0.d0) * log_r_b)
                if (.not. allow_sign_problem) then
                    if (abs(aimag(ratio_Pfa)) > 1.d-7 * max(1.d0, abs(real(ratio_Pfa))) .or. &
                        real(ratio_Pfa) < -1.d-8 * max(1.d0, abs(ratio_Pfa))) then
                        write(6,*) "ERROR: Sign-free rank1 ratio check failed in LocalU_pair_metro at tau=", ntau, &
                                   " sites=", ii, jj, " ratio_Pfa=", ratio_Pfa
                        error stop 2
                    endif
                endif
                weight_exp = dble(Nbos)
            else
                weight_exp = 2.d0 * dble(Nbos)
            endif
            log_ratio_abs = log_ratio_gauss + weight_exp * real(log_r_b)
        endif

        random = ranf(iseed)
        log_random = log(max(random, tiny(1.d0)))
        if (log_ratio_abs >= 0.d0 .or. log_ratio_abs > log_random) then
            call Op_U%Acc_U_pair%count(.true.)
            if (is_shift_move) call Op_U%Acc_U_pair_shift%count(.true.)
            Prop%UUR(ii, 1) = (dcmplx(1.d0, 0.d0) + delta_i) * uur_i_old
            Prop%UUR(jj, 1) = (dcmplx(1.d0, 0.d0) + delta_j) * uur_j_old
            Prop%overlap = Prop%overlap + delta_i * uur_i_old * Prop%UUL(1, ii) &
                                        + delta_j * uur_j_old * Prop%UUL(1, jj)
            Conf%phi_list(nf, ii, ntau) = phi_i_new
            Conf%phi_list(nf, jj, ntau) = phi_j_new
        else
            call Op_U%Acc_U_pair%count(.false.)
            if (is_shift_move) call Op_U%Acc_U_pair_shift%count(.false.)
        endif
        return
    end subroutine LocalU_pair_metro

    subroutine LocalU_prop_L(Op_U, Prop, iseed, nf, ntau)
        type(OperatorHubbard), intent(inout) :: Op_U
        class(Propagator), intent(inout) :: Prop
        integer, intent(inout) :: iseed
        integer, intent(in) :: ntau, nf
        real(kind=8), external :: ranf
        integer :: ii

        Prop%overlap = sum(Prop%UUL(1, 1:Ndim) * Prop%UUR(1:Ndim, 1))
        do ii = Ndim, 1, -1
            if (pair_move_prob > 0.d0 .and. Ndim >= 2) then
                if (ranf(iseed) < pair_move_prob) then
                    call LocalU_pair_metro(Op_U, Prop, iseed, nf, ii, ntau)
                else
                    call LocalU_metro(Op_U, Prop, iseed, nf, ii, ntau)
                endif
            else
                call LocalU_metro(Op_U, Prop, iseed, nf, ii, ntau)
            endif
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
        real(kind=8), external :: ranf
        integer :: ii

        do ii = 1, Ndim
            call Op_U%mmult_R(Prop%UUR, Latt, Conf%phi_list(nf, ii, ntau), ii, 1)
            call Op_U%mmult_L(Prop%UUL, Latt, Conf%phi_list(nf, ii, ntau), ii, -1)
        enddo
        Prop%overlap = sum(Prop%UUL(1, 1:Ndim) * Prop%UUR(1:Ndim, 1))
        do ii = 1, Ndim
            if (pair_move_prob > 0.d0 .and. Ndim >= 2) then
                if (ranf(iseed) < pair_move_prob) then
                    call LocalU_pair_metro(Op_U, Prop, iseed, nf, ii, ntau)
                else
                    call LocalU_metro(Op_U, Prop, iseed, nf, ii, ntau)
                endif
            else
                call LocalU_metro(Op_U, Prop, iseed, nf, ii, ntau)
            endif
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
