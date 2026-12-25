module DQMC_Model_mod
    use NonInteract
    use Fields_mod
    use OperatorHubbard_mod
    use MakeInitialState
    implicit none

    public
    type(Lattice), allocatable          :: Latt
    type(OperatorKinetic), allocatable  :: Op_T
    type(OperatorHubbard)               :: Op_U1, Op_U2
    type(AuxConf), allocatable          :: Conf
    type(Initial), allocatable          :: Init

contains
    subroutine Model_init(iseed)
        integer, intent(out) :: iseed
        call read_input()
        call Params_set()
        call write_info()

        allocate(Latt)
        call Lattice_make(Latt)

        allocate(Conf)
        call Conf%make()
        call conf_in(Conf, iseed, Latt)

        allocate(Op_T)
        call Op_T%make()
        call Op_T%set(Latt)
        if (IRANK == 0) then
            write(50,*) 'highest energy level of single particle Ham     :', Op_T%energy_max
            write(50,*) 'lowest  energy level of single particle Ham     :', Op_T%energy_min
            write(50,*) 'bandwidth            of single particle Ham     :', Op_T%bandwidth
            if (Op_T%use_csr) then
                write(50,*) 'Kinetic propagator mode                        : sparse CSR Taylor'
                write(50,'(1X,A47,A,1X,I0,A,F8.4,A,I0)') 'Kinetic CSR nnz / eta / Taylor order', ':', &
                    Op_T%csr_nnz, ' /', Op_T%csr_eta, ' / ', Op_T%taylor_order
            else
                write(50,*) 'Kinetic propagator mode                        : dense expT'
            endif
        endif

        ! nf=1 -> U1 ((n_a - n_b)^2 >= 0); nf=2 -> U2 ((n_a + n_b)^2 <= 0)
        call Op_U1%set(U1)
        call Op_U2%set(U2)

        allocate(Init)
        call Init%make()
        call Init%set(Latt, iseed)
        if (IRANK == 0) then
            write(50,*) 'ground state energy                            :', Init%energy_ground
            write(50,*) 'energy gap to first excited state              :', Init%energy_gap
        endif
        return
    end subroutine Model_init

    subroutine Model_clear(iseed)
        integer, intent(in) :: iseed
        call conf_out(Conf, iseed)
        if (allocated(Op_T)) deallocate(Op_T)
        if (allocated(Conf)) deallocate(Conf)
        if (allocated(Init)) deallocate(Init)
        if (allocated(Latt)) deallocate(Latt)
        return
    end subroutine Model_clear
end module DQMC_Model_mod
