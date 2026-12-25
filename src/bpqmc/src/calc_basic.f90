module CalcBasic ! Global parameters and keyed namelist input
    implicit none

! constants
    real(kind=8),           parameter           :: Zero = 1.0d-10
    real(kind=8),           parameter           :: PI = acos(-1.d0)
    real(kind=8),           parameter           :: upbound = 1.0d+200
    character(len=*),       parameter           :: expected_schema = 'bpqmc_v1'
! schema and mode selectors
    character(len=32),      public,     save    :: schema = ''
    character(len=16),      public,     save    :: lattice_type = 'kagome'
    character(len=16),      public,     save    :: trial_type = 'rank2_product'
    character(len=16),      public,     save    :: updater = 'local'
    logical,                public,     save    :: is_rank1 = .false.
    logical,                public,     save    :: allow_sign_problem = .false.
! lattice parameters
    integer,                parameter           :: Naux  = 2  ! nf=1 -> U1, nf=2 -> U2
    integer,                public,     save    :: Norb = 3
    integer,                public,     save    :: Nsub = 3
    integer,                public,     save    :: Nbond = 2
    integer,                public              :: Nlx = 6, Nly = 6, NlxTherm = 6, NlyTherm = 6
    integer,                public              :: Lq, LqTherm
    integer,                public              :: Ndim, NdimTherm
    real(kind=8),           public              :: Dtau
    real(kind=8),           public              :: Beta = 4.0d0
    integer,                public              :: Ltrot = 40, LtrotTherm = 40
! Hamiltonian parameters (canonical U1 >= 0, U2 <= 0)
    real(kind=8),           public,     save    :: t_hop = 1.0d0
    real(kind=8),           public,     save    :: RT = 1.0d0
    real(kind=8),           public,     save    :: U1 = 0.0d0
    real(kind=8),           public,     save    :: U2 = 0.0d0
    integer,                public,     save    :: Nbos = 12
    real(kind=8),           public,     save    :: imbalance = 0.0d0
! update parameters
    real(kind=8),           public              :: shiftLoc = 1.0d0
    logical,                public,     save    :: auto_shift = .false.
    real(kind=8),           public,     save    :: target_accept = 0.50d0
    real(kind=8),           public,     save    :: shift_min = 1.0d-4
    real(kind=8),           public,     save    :: shift_max = 10.0d0
    real(kind=8),           public,     save    :: pair_move_prob = 0.0d0
    real(kind=8),           public,     save    :: shiftLoc_ch(Naux) = 1.0d0
    logical,                public,     save    :: shift_frozen = .true.
    logical,                public              :: is_global = .false. ! true => HMC, false => local
    integer,                public              :: Nfrog = 10
    integer,                public              :: NfrogJitter = 0
    integer,                public              :: hmc_hybrid_local_sweeps = 0
    real(kind=8),           public              :: hmc_dt = 0.05d0
    real(kind=8),           public              :: hmc_mass = 1.0d0
    real(kind=8),           public              :: hmc_mass_spatial_uniform = 0.0d0
    real(kind=8),           public              :: hmc_mass_spatial_lowk = 0.0d0
    integer,                public              :: hmc_mass_spatial_lowk_shells = 3
    real(kind=8),           public              :: hmc_mass_spatial_midk = 0.0d0
    integer,                public              :: hmc_mass_spatial_midk_shells = 0
    integer,                parameter, public   :: hmc_shell_map_max = 16
    real(kind=8),           public              :: hmc_mass_spatial_shell1 = 0.0d0
    real(kind=8),           public              :: hmc_mass_spatial_shell2 = 0.0d0
    integer,                public              :: hmc_mass_spatial_shell_map_count = 0
    real(kind=8),           public              :: hmc_mass_spatial_shell_map(hmc_shell_map_max) = 0.0d0
    integer,                public              :: hmc_block_tau = 0
    integer,                public              :: hmc_block_sites = 0
! initial state parameters
    integer,                public              :: iniType = 2
    real(kind=8),           public              :: iniAmpl = 0.1d0
    real(kind=8),           public              :: iniBias(Naux) = 0.0d0
    integer,                public              :: iniHam = 0
    real(kind=8),           public              :: iniTwist = 0.0d0
! process control parameters
    logical,                    public          :: is_tau = .false.
    integer,                    public          :: Nthermal = 0
    logical,                    public          :: is_warm = .true.
    integer,                    public          :: Nwarm = 10
    real(kind=8),               public          :: shiftWarm(Naux) = 1.0d0
    integer,                    public          :: Nst = 0
    integer,                    public          :: Nwrap = 5
    integer,                    public          :: Nbin = 10
    integer,                    public          :: Nsweep = 10
    integer,                    public          :: ISIZE, IRANK, IERR
! utilities
    real(kind=8),               public          :: norm_threshold = 1.0d-6

contains
    subroutine read_input()
        include 'mpif.h'
        character(len=256) :: config_path, err_msg
        logical :: cfg_exists, legacy_exists
        integer :: ios, env_status

        namelist /bpqmc_meta/ schema
        namelist /model/ lattice_type, trial_type, updater, t_hop, U1, U2, Nbos, imbalance, allow_sign_problem
        namelist /lattice/ Nlx, Nly, Ltrot, Beta, NlxTherm, NlyTherm, LtrotTherm
        namelist /sampling/ Nwrap, Nbin, Nsweep, shiftLoc, is_tau, Nthermal, is_warm, Nwarm, shiftWarm, &
                            auto_shift, target_accept, shift_min, shift_max, pair_move_prob
        namelist /hmc/ Nfrog, NfrogJitter, hmc_hybrid_local_sweeps, hmc_dt, hmc_mass, &
                       hmc_mass_spatial_uniform, hmc_mass_spatial_lowk, hmc_mass_spatial_lowk_shells, &
                       hmc_mass_spatial_midk, hmc_mass_spatial_midk_shells, &
                       hmc_mass_spatial_shell1, hmc_mass_spatial_shell2, &
                       hmc_mass_spatial_shell_map_count, hmc_mass_spatial_shell_map, &
                       hmc_block_tau, hmc_block_sites
        namelist /init/ iniType, iniAmpl, iniBias, iniHam, iniTwist

        if (IRANK == 0) then
            config_path = 'bpqmc.nml'
            call get_environment_variable('BPQMC_CONFIG', config_path, status=env_status)
            if (env_status /= 0 .or. len_trim(config_path) == 0) config_path = 'bpqmc.nml'

            inquire(file=trim(config_path), exist=cfg_exists)
            if (.not. cfg_exists) then
                inquire(file='paramC_sets.txt', exist=legacy_exists)
                if (legacy_exists) then
                    write(6,'(A)') 'ERROR: bpqmc.nml not found, while legacy paramC_sets.txt is present.'
                    write(6,'(A)') 'Legacy positional input is not read directly because RU1/RU2 changed to canonical U1/U2.'
                    write(6,'(A)') 'Convert explicitly with: python3 scripts/convert_legacy_input.py paramC_sets.txt -o bpqmc.nml'
                else
                    write(6,'(A,A)') 'ERROR: Configuration file not found: ', trim(config_path)
                endif
                call MPI_Abort(MPI_COMM_WORLD, 2, IERR)
                error stop 2
            endif

            open(unit=20, file=trim(config_path), status='old', action='read', iostat=ios, iomsg=err_msg)
            if (ios /= 0) then
                write(6,'(A,A,A,A)') 'ERROR: Cannot open ', trim(config_path), ': ', trim(err_msg)
                call MPI_Abort(MPI_COMM_WORLD, 2, IERR)
                error stop 2
            endif

            rewind(20)
            read(20, nml=bpqmc_meta, iostat=ios, iomsg=err_msg)
            if (ios /= 0) then
                write(6,'(A,A)') 'ERROR: Missing or invalid &bpqmc_meta namelist: ', trim(err_msg)
                close(20)
                call MPI_Abort(MPI_COMM_WORLD, 2, IERR)
                error stop 2
            endif

            rewind(20)
            read(20, nml=model, iostat=ios, iomsg=err_msg)
            if (ios /= 0) then
                write(6,'(A,A)') 'ERROR: Missing or invalid &model namelist: ', trim(err_msg)
                close(20)
                call MPI_Abort(MPI_COMM_WORLD, 2, IERR)
                error stop 2
            endif

            rewind(20)
            read(20, nml=lattice, iostat=ios, iomsg=err_msg)
            if (ios /= 0) then
                write(6,'(A,A)') 'ERROR: Missing or invalid &lattice namelist: ', trim(err_msg)
                close(20)
                call MPI_Abort(MPI_COMM_WORLD, 2, IERR)
                error stop 2
            endif

            rewind(20)
            read(20, nml=sampling, iostat=ios, iomsg=err_msg)
            if (ios /= 0) then
                write(6,'(A,A)') 'ERROR: Missing or invalid &sampling namelist: ', trim(err_msg)
                close(20)
                call MPI_Abort(MPI_COMM_WORLD, 2, IERR)
                error stop 2
            endif

            rewind(20)
            read(20, nml=hmc, iostat=ios, iomsg=err_msg)
            if (ios > 0) then
                write(6,'(A,A)') 'ERROR: Invalid &hmc namelist: ', trim(err_msg)
                close(20)
                call MPI_Abort(MPI_COMM_WORLD, 2, IERR)
                error stop 2
            endif

            rewind(20)
            read(20, nml=init, iostat=ios, iomsg=err_msg)
            if (ios > 0) then
                write(6,'(A,A)') 'ERROR: Invalid &init namelist: ', trim(err_msg)
                close(20)
                call MPI_Abort(MPI_COMM_WORLD, 2, IERR)
                error stop 2
            endif
            close(20)

            call read_env_real("BPQMC_HMC_MASS_SPATIAL_UNIFORM", hmc_mass_spatial_uniform)
            call read_env_real("BPQMC_HMC_MASS_SPATIAL_LOWK", hmc_mass_spatial_lowk)
            call read_env_int("BPQMC_HMC_MASS_SPATIAL_LOWK_SHELLS", hmc_mass_spatial_lowk_shells)
            call read_env_real("BPQMC_HMC_MASS_SPATIAL_MIDK", hmc_mass_spatial_midk)
            call read_env_int("BPQMC_HMC_MASS_SPATIAL_MIDK_SHELLS", hmc_mass_spatial_midk_shells)
            call read_env_real("BPQMC_HMC_MASS_SPATIAL_SHELL1", hmc_mass_spatial_shell1)
            call read_env_real("BPQMC_HMC_MASS_SPATIAL_SHELL2", hmc_mass_spatial_shell2)
            call read_env_real_list("BPQMC_HMC_MASS_SPATIAL_SHELL_MAP", hmc_mass_spatial_shell_map, hmc_mass_spatial_shell_map_count)
            call read_env_int("BPQMC_HMC_HYBRID_LOCAL_SWEEPS", hmc_hybrid_local_sweeps)
        endif

        call MPI_BCAST(schema, len(schema), MPI_CHARACTER, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(lattice_type, len(lattice_type), MPI_CHARACTER, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(trial_type, len(trial_type), MPI_CHARACTER, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(updater, len(updater), MPI_CHARACTER, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(allow_sign_problem, 1, MPI_Logical, 0, MPI_COMM_WORLD, IERR)

        call MPI_BCAST(Beta, 1, MPI_Real8, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(t_hop, 1, MPI_Real8, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(U1, 1, MPI_Real8, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(U2, 1, MPI_Real8, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(Nbos, 1, MPI_Integer, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(imbalance, 1, MPI_Real8, 0, MPI_COMM_WORLD, IERR)

        call MPI_BCAST(shiftLoc, 1, MPI_Real8, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(auto_shift, 1, MPI_Logical, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(target_accept, 1, MPI_Real8, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(shift_min, 1, MPI_Real8, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(shift_max, 1, MPI_Real8, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(pair_move_prob, 1, MPI_Real8, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(hmc_dt, 1, MPI_Real8, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(hmc_mass, 1, MPI_Real8, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(hmc_mass_spatial_uniform, 1, MPI_Real8, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(hmc_mass_spatial_lowk, 1, MPI_Real8, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(hmc_mass_spatial_lowk_shells, 1, MPI_Integer, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(hmc_mass_spatial_midk, 1, MPI_Real8, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(hmc_mass_spatial_midk_shells, 1, MPI_Integer, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(hmc_mass_spatial_shell1, 1, MPI_Real8, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(hmc_mass_spatial_shell2, 1, MPI_Real8, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(hmc_mass_spatial_shell_map_count, 1, MPI_Integer, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(hmc_mass_spatial_shell_map, hmc_shell_map_max, MPI_Real8, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(hmc_block_tau, 1, MPI_Integer, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(hmc_block_sites, 1, MPI_Integer, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(shiftWarm, Naux, MPI_Real8, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(iniAmpl, 1, MPI_Real8, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(iniBias, Naux, MPI_Real8, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(iniType, 1, MPI_Integer, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(iniHam, 1, MPI_Integer, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(iniTwist, 1, MPI_Real8, 0, MPI_COMM_WORLD, IERR)

        call MPI_BCAST(Nlx, 1, MPI_Integer, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(Nly, 1, MPI_Integer, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(Ltrot, 1, MPI_Integer, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(NlxTherm, 1, MPI_Integer, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(NlyTherm, 1, MPI_Integer, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(LtrotTherm, 1, MPI_Integer, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(Nwrap, 1, MPI_Integer, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(Nbin, 1, MPI_Integer, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(Nwarm, 1, MPI_Integer, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(Nfrog, 1, MPI_Integer, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(NfrogJitter, 1, MPI_Integer, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(hmc_hybrid_local_sweeps, 1, MPI_Integer, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(Nthermal, 1, MPI_Integer, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(Nsweep, 1, MPI_Integer, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(is_tau, 1, MPI_Logical, 0, MPI_COMM_WORLD, IERR)
        call MPI_BCAST(is_warm, 1, MPI_Logical, 0, MPI_COMM_WORLD, IERR)
        norm_threshold = 1.d-6
        return
    end subroutine read_input

    subroutine abort_with_message(msg)
        include 'mpif.h'
        character(len=*), intent(in) :: msg
        if (IRANK == 0) write(6,'(A,A)') 'ERROR: ', trim(msg)
        call MPI_Abort(MPI_COMM_WORLD, 2, IERR)
        error stop 2
    end subroutine abort_with_message

    subroutine Params_set()
        if (trim(adjustl(schema)) /= expected_schema) then
            call abort_with_message("schema must equal '" // expected_schema // "', got '" // trim(adjustl(schema)) // "'")
        endif

        lattice_type = normalize_lattice_name(lattice_type)
        trial_type = normalize_trial_name(trial_type)
        updater = normalize_updater_name(updater)
        RT = t_hop

        call set_lattice_layout()

        select case (trim(trial_type))
        case ('rank2_product')
            is_rank1 = .false.
        case ('rank1')
            is_rank1 = .true.
        case default
            call abort_with_message("Unsupported trial_type: " // trim(trial_type))
        end select

        select case (trim(updater))
        case ('local')
            is_global = .false.
        case ('hmc')
            is_global = .true.
        case default
            call abort_with_message("Unsupported updater: " // trim(updater))
        end select

        if (Nbos < 1) call abort_with_message("Nbos must be >= 1")
        if (Nlx < 1 .or. Nly < 1) call abort_with_message("Nlx and Nly must be >= 1")
        if (NlxTherm < 1 .or. NlyTherm < 1) call abort_with_message("NlxTherm and NlyTherm must be >= 1")
        if (is_1d_chain() .and. (Nly /= 1 .or. NlyTherm /= 1)) then
            call abort_with_message("1d_chain requires Nly = 1 and NlyTherm = 1")
        endif
        if ((.not. is_kagome_lattice()) .and. abs(imbalance) > Zero) then
            call abort_with_message("imbalance is only defined on kagome lattice")
        endif

        ! Sign-free validation
        if (.not. is_rank1) then
            ! rank2_product uses the conjugate-pair propagator B_b = B_a^*, which requires U1 >= 0 and U2 <= 0.
            if (U1 < -Zero) then
                call abort_with_message("Sign-problem check: U1 (for (n_a-n_b)^2) must be >= 0 for rank2_product")
            endif
            if (U2 > Zero) then
                call abort_with_message("Sign-problem check: U2 (for (n_a+n_b)^2) must be <= 0 for rank2_product")
            endif
        else
            if (.not. allow_sign_problem) then
                if (abs(U1) > Zero) then
                    call abort_with_message("Sign-problem check: rank1 is single-flavor and requires U1 = 0")
                endif
                if (U2 > Zero) then
                    call abort_with_message("Sign-problem check: rank1 requires U2 <= 0 unless allow_sign_problem = .true.")
                endif
                if (mod(Nbos, 2) /= 0) then
                    call abort_with_message("Sign-problem check: rank1 requires even Nbos for nonnegative weights unless allow_sign_problem = .true.")
                endif
                if (iniHam == 5 .and. abs(iniTwist) > Zero) then
                    call abort_with_message("Sign-problem check: rank1 with iniHam=5 breaks real TRS (Theta^2=+I) unless allow_sign_problem = .true.")
                endif
            else
                if (abs(U1) > Zero) then
                    call abort_with_message("rank1 is single-flavor and only supports U2 * n_a^2 (set U1 = 0)")
                endif
            endif
        endif

        Lq = Nlx * Nly
        LqTherm = NlxTherm * NlyTherm
        Ndim = Lq * Norb
        NdimTherm = LqTherm * Norb
        if (Ltrot > 0) then
            if (Beta <= 0.d0) call abort_with_message("Beta must be positive when Ltrot > 0")
            Dtau = Beta / dble(Ltrot)
        else
            Dtau = 0.d0
        endif
        if (Nwrap <= 0) call abort_with_message("Nwrap must be positive")
        if (Nbin <= 0) call abort_with_message("Nbin must be positive")
        if (Nsweep <= 0) call abort_with_message("Nsweep must be positive")
        if (target_accept <= 0.d0 .or. target_accept >= 1.d0) then
            call abort_with_message("target_accept must satisfy 0 < target_accept < 1")
        endif
        if (shift_min <= 0.d0) call abort_with_message("shift_min must be positive")
        if (shift_max < shift_min) call abort_with_message("shift_max must be >= shift_min")
        if (pair_move_prob < 0.d0 .or. pair_move_prob > 1.d0) then
            call abort_with_message("pair_move_prob must satisfy 0 <= pair_move_prob <= 1")
        endif
        if (auto_shift .and. .not. is_global) then
            shiftLoc_ch(:) = max(shift_min, min(shift_max, abs(shiftLoc)))
            shift_frozen = .false.
        else
            shiftLoc_ch(:) = abs(shiftLoc)
            shift_frozen = .true.
        endif

        if (is_global) then
            if (Ltrot <= 0) call abort_with_message("Ltrot must be positive in HMC mode")
            if (Nfrog <= 0) call abort_with_message("Nfrog must be positive in HMC mode")
            if (NfrogJitter < 0) call abort_with_message("NfrogJitter must be non-negative in HMC mode")
            if (hmc_hybrid_local_sweeps < 0) call abort_with_message("hmc_hybrid_local_sweeps must be non-negative")
            if (hmc_dt <= 0.d0) call abort_with_message("hmc_dt must be positive in HMC mode")
            if (hmc_mass <= 0.d0) call abort_with_message("hmc_mass must be positive in HMC mode")
            if (hmc_mass_spatial_uniform < 0.d0) call abort_with_message("hmc_mass_spatial_uniform must be non-negative")
            if (hmc_mass_spatial_lowk < 0.d0) call abort_with_message("hmc_mass_spatial_lowk must be non-negative")
            if (hmc_mass_spatial_lowk > 0.d0 .and. hmc_mass_spatial_lowk_shells <= 0) then
                call abort_with_message("hmc_mass_spatial_lowk_shells must be positive when low-k HMC mass is enabled")
            endif
            if (hmc_mass_spatial_midk < 0.d0) call abort_with_message("hmc_mass_spatial_midk must be non-negative")
            if (hmc_mass_spatial_midk > 0.d0 .and. hmc_mass_spatial_midk_shells <= 0) then
                call abort_with_message("hmc_mass_spatial_midk_shells must be positive when mid-k HMC mass is enabled")
            endif
            if (hmc_mass_spatial_shell1 < 0.d0 .or. hmc_mass_spatial_shell2 < 0.d0) then
                call abort_with_message("hmc_mass_spatial_shell1/2 must be non-negative")
            endif
            if (hmc_mass_spatial_shell_map_count < 0 .or. hmc_mass_spatial_shell_map_count > hmc_shell_map_max) then
                call abort_with_message("hmc_mass_spatial_shell_map_count is out of range")
            endif
            if (hmc_mass_spatial_shell_map_count > 0) then
                if (any(hmc_mass_spatial_shell_map(1:hmc_mass_spatial_shell_map_count) < 0.d0)) then
                    call abort_with_message("hmc_mass_spatial_shell_map entries must be non-negative")
                endif
            endif
            if (hmc_block_tau < 0 .or. hmc_block_tau > Ltrot) call abort_with_message("hmc_block_tau out of range")
            if (hmc_block_sites < 0 .or. hmc_block_sites > Ndim) call abort_with_message("hmc_block_sites out of range")
        endif

        if (Ltrot <= 0) then
            Nst = 0
        else
            Nst = (Ltrot + Nwrap - 1) / Nwrap
        endif
        return
    end subroutine Params_set

    subroutine set_lattice_layout()
        select case (trim(lattice_type))
        case ('1d_chain')
            Norb = 1
            Nsub = 1
            Nbond = 1
        case ('triangular')
            Norb = 1
            Nsub = 1
            Nbond = 3
        case ('kagome')
            Norb = 3
            Nsub = 3
            Nbond = 2
        case default
            call abort_with_message("Unsupported lattice_type: " // trim(lattice_type))
        end select
        return
    end subroutine set_lattice_layout

    pure function to_lower(text) result(lower)
        character(len=*), intent(in) :: text
        character(len=len(text)) :: lower
        integer :: idx, code
        lower = adjustl(text)
        do idx = 1, len_trim(lower)
            code = ichar(lower(idx:idx))
            if (code >= ichar('A') .and. code <= ichar('Z')) then
                lower(idx:idx) = achar(code + 32)
            endif
        enddo
    end function to_lower

    pure function normalize_lattice_name(text) result(name)
        character(len=*), intent(in) :: text
        character(len=16) :: name
        name = to_lower(text)
        select case (trim(name))
        case ('1d', 'chain', '1d-chain', '1d_chain')
            name = '1d_chain'
        case ('tri', 'triangle', 'triangular')
            name = 'triangular'
        case ('kag', 'kagome')
            name = 'kagome'
        end select
    end function normalize_lattice_name

    pure function normalize_trial_name(text) result(name)
        character(len=*), intent(in) :: text
        character(len=16) :: name
        name = to_lower(text)
        select case (trim(name))
        case ('rank2', 'rank2_product', 'rank-2')
            name = 'rank2_product'
        case ('rank1', 'rank-1')
            name = 'rank1'
        end select
    end function normalize_trial_name

    pure function normalize_updater_name(text) result(name)
        character(len=*), intent(in) :: text
        character(len=16) :: name
        name = to_lower(text)
    end function normalize_updater_name

    subroutine read_env_real(name, value)
        character(len=*), intent(in) :: name
        real(kind=8), intent(inout) :: value
        character(len=64) :: env_value
        integer :: env_status, ios
        call get_environment_variable(name, env_value, status=env_status)
        if (env_status /= 0 .or. len_trim(env_value) == 0) return
        read(env_value, *, iostat=ios) value
    end subroutine read_env_real

    subroutine read_env_int(name, value)
        character(len=*), intent(in) :: name
        integer, intent(inout) :: value
        character(len=64) :: env_value
        integer :: env_status, ios
        call get_environment_variable(name, env_value, status=env_status)
        if (env_status /= 0 .or. len_trim(env_value) == 0) return
        read(env_value, *, iostat=ios) value
    end subroutine read_env_int

    subroutine read_env_real_list(name, values, count)
        character(len=*), intent(in) :: name
        real(kind=8), intent(inout) :: values(:)
        integer, intent(inout) :: count
        character(len=512) :: env_value, buffer, token
        integer :: env_status, ios, pos
        call get_environment_variable(name, env_value, status=env_status)
        if (env_status /= 0) return
        buffer = adjustl(trim(env_value))
        if (len_trim(buffer) == 0) return
        values = 0.d0
        count = 0
        do while (len_trim(buffer) > 0 .and. count < size(values))
            pos = index(buffer, ',')
            if (pos > 0) then
                token = adjustl(buffer(:pos-1))
                if (pos < len(buffer)) then
                    buffer = adjustl(buffer(pos+1:))
                else
                    buffer = ''
                endif
            else
                token = adjustl(buffer)
                buffer = ''
            endif
            if (len_trim(token) == 0) cycle
            read(token, *, iostat=ios) values(count + 1)
            if (ios /= 0) then
                values = 0.d0
                count = 0
                return
            endif
            count = count + 1
        enddo
    end subroutine read_env_real_list

    pure logical function is_1d_chain()
        is_1d_chain = trim(lattice_type) == '1d_chain'
    end function is_1d_chain

    pure logical function is_triangular_lattice()
        is_triangular_lattice = trim(lattice_type) == 'triangular'
    end function is_triangular_lattice

    pure logical function is_kagome_lattice()
        is_kagome_lattice = trim(lattice_type) == 'kagome'
    end function is_kagome_lattice

    real(kind=8) function norm_diff_vec(vec1, vec2, n)
        complex(kind=8), intent(in) :: vec1(:), vec2(:)
        integer, intent(in) :: n
        integer :: i
        real(kind=8) :: acc
        acc = 0.d0
        do i = 1, n
            acc = acc + abs(vec1(i) - vec2(i))**2
        enddo
        norm_diff_vec = sqrt(acc)
    end function norm_diff_vec

    integer function nranf(iseed, N)
        integer, intent(inout) :: iseed
        integer, intent(in) :: N
        real(kind=8), external :: ranf
        nranf = nint(ranf(iseed)*dble(N) + 0.5)
        if (nranf .lt. 1) nranf = 1
        if (nranf .gt. N) nranf = N
    end function nranf

    integer function npbc(nr, L)
        integer, intent(in) :: nr, L
        npbc = nr
        if (nr .gt. L) npbc = nr - L
        if (nr .lt. 1) npbc = nr + L
    end function npbc

    pure function sqr_vec(vec)
        real(kind=8) :: sqr_vec
        real(kind=8), dimension(Naux), intent(in) :: vec
        integer :: ns
        sqr_vec = 0.d0
        do ns = 1, Naux
            sqr_vec = sqr_vec + vec(ns) * vec(ns)
        enddo
    end function sqr_vec

    subroutine write_info()
        if (IRANK == 0) then
            open (unit=50, file='info.txt', status='unknown', action="write")
            write(50,*) '========================='
            write(50,*) 'BPQMC simulation summary (schema: ', trim(schema), ')'
            write(50,*) 'Lattice type                                   :', trim(lattice_type)
            write(50,*) 'Trial state type                               :', trim(trial_type)
            write(50,*) 'Updater                                        :', trim(updater)
            write(50,*) 'Allow sign problem override                    :', allow_sign_problem
            write(50,*) 'Number of orbitals per cell                    :', Norb
            write(50,*) 'Number of bonds per site                       :', Nbond
            write(50,*) 'Linear length Lx                               :', Nlx
            write(50,*) 'Linear length Ly                               :', Nly
            write(50,*) 'Hopping t                                      :', t_hop
            write(50,*) 'Canonical U1 ((n_a - n_b)^2 >= 0)              :', U1
            write(50,*) 'Canonical U2 ((n_a + n_b)^2 <= 0)              :', U2
            write(50,*) 'Boson particle number per flavor Nbos          :', Nbos
            if (is_global) then
                write(50,*) 'Leapfrog steps                                 :', Nfrog
                write(50,*) 'Leapfrog jitter                                :', NfrogJitter
                write(50,*) 'Hybrid local sweeps per HMC step               :', hmc_hybrid_local_sweeps
                write(50,*) 'Leapfrog step size                             :', hmc_dt
                write(50,*) 'Leapfrog mass                                  :', hmc_mass
                write(50,*) 'HMC tau block size                             :', hmc_block_tau
                write(50,*) 'HMC site block size                            :', hmc_block_sites
            else
                write(50,*) 'Local update auxiliary field magnitude Shift   :', shiftLoc
                write(50,*) 'Auto shift adaptation (warmup/Nthermal only)   :', auto_shift
                if (auto_shift) then
                    write(50,*) 'Auto shift target acceptance                   :', target_accept
                    write(50,*) 'Auto shift bounds (min, max)                   :', shift_min, shift_max
                endif
                write(50,*) 'Correlated two-site pair move probability      :', pair_move_prob
            endif
            if (is_global .and. auto_shift) then
                write(50,*) 'NOTE: auto_shift applies only to updater=local and is inactive in HMC mode.'
            endif
            if (is_warm) then
                write(50,*) '# Warm                                         :', Nwarm
                if (.not. is_global) then
                    write(50,*) 'Thermalize auxiliary field magnitude for U1    :', shiftWarm(1)
                    write(50,*) 'Thermalize auxiliary field magnitude for U2    :', shiftWarm(2)
                endif
            endif
            write(50,*) 'Initial field type                             :', iniType
            write(50,*) 'Magnitude of initial field noise               :', iniAmpl
            write(50,*) 'Initial Hamiltonian mode                       :', iniHam
            write(50,*) 'Initial Hamiltonian twist amplitude            :', iniTwist
            write(50,*) 'Sublattice chemical potential imbalance        :', imbalance
            write(50,*) 'Beta                                           :', Beta
            write(50,*) 'Trotter number                                 :', Ltrot
            write(50,*) '=>Dtau                                         :', Dtau
            write(50,*) 'N_Ortho                                        :', Nwrap
            write(50,*) '# Bins                                         :', Nbin
            write(50,*) '# Nsweep in one bin                            :', Nsweep
            write(50,*) '# Cores                                        :', ISIZE
            if (is_tau) then
                write(50,*) 'NOTE: is_tau=.true. activates clean interface stubs only; equal-time observables are active.'
            endif
        endif
        return
    end subroutine write_info

end module CalcBasic
