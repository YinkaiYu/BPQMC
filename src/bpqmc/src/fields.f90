module Fields_mod
    use MyLattice
    implicit none

    public :: AuxConf, conf_in, conf_out
    private

    type :: AuxConf
        real(kind=8), dimension(:,:,:), public, allocatable :: phi_list
    contains
        procedure :: make => AuxConf_make
        final :: AuxConf_clear
    end type AuxConf

contains
    subroutine AuxConf_make(this)
        class(AuxConf), intent(inout) :: this
        allocate(this%phi_list(Naux, Ndim, max(Ltrot, 1)))
        this%phi_list = 0.d0
        return
    end subroutine AuxConf_make

    subroutine AuxConf_clear(this)
        type(AuxConf), intent(inout) :: this
        if (allocated(this%phi_list)) deallocate(this%phi_list)
        return
    end subroutine AuxConf_clear

    subroutine conf_in(Conf, iseed, Latt)
        class(AuxConf), intent(inout) :: Conf
        integer, intent(out) :: iseed
        class(Lattice), intent(in) :: Latt
        real(kind=8), allocatable :: phi_list_therm(:,:,:)

        if (Ltrot == 0) then
            iseed = 1234567
            return
        endif
        allocate(phi_list_therm(Naux, NdimTherm, max(LtrotTherm, 1)))
        call conf_therm_in(phi_list_therm, iseed)
        call conf_transfer(Conf%phi_list, phi_list_therm, Latt)
        deallocate(phi_list_therm)
        return
    end subroutine conf_in

    subroutine conf_therm_in(phi_list_therm, iseed)
        include 'mpif.h'
        real(kind=8), dimension(Naux, NdimTherm, LtrotTherm), intent(inout) :: phi_list_therm
        integer, intent(out) :: iseed
        integer :: status(MPI_STATUS_SIZE)
        integer :: iseed0, itmp
        integer :: ii, ns, nt, N
        real(kind=8), allocatable :: phi_list_itmp(:,:,:)

        allocate(phi_list_itmp(Naux, NdimTherm, LtrotTherm))
        if (IRANK == 0) then
            open(unit=30, file='confin.txt', status='old', action='read')
            open(unit=10, file='seeds.txt', status='old', action='read')
            read(30,*) iseed
            if (iseed == 0) then
                read(10,*) iseed0
                do N = 1, ISIZE - 1
                    read(10,*) itmp
                    call conf_set(phi_list_itmp, itmp)
                    call MPI_SEND(itmp, 1, MPI_Integer, N, N, MPI_COMM_WORLD, IERR)
                    call MPI_SEND(phi_list_itmp, NdimTherm*Naux*LtrotTherm, MPI_Real8, N, N+1024, MPI_COMM_WORLD, IERR)
                enddo
                iseed = iseed0
                call conf_set(phi_list_therm, iseed)
            else
                do nt = 1, LtrotTherm
                    do ii = 1, NdimTherm
                        do ns = 1, Naux
                            read(30,*) phi_list_therm(ns, ii, nt)
                        enddo
                    enddo
                enddo
                do N = 1, ISIZE - 1
                    read(30,*) itmp
                    do nt = 1, LtrotTherm
                        do ii = 1, NdimTherm
                            do ns = 1, Naux
                                read(30,*) phi_list_itmp(ns, ii, nt)
                            enddo
                        enddo
                    enddo
                    call MPI_SEND(itmp, 1, MPI_Integer, N, N, MPI_COMM_WORLD, IERR)
                    call MPI_SEND(phi_list_itmp, Naux*NdimTherm*LtrotTherm, MPI_Real8, N, N+1024, MPI_COMM_WORLD, IERR)
                enddo
            endif
            close(30)
            close(10)
        else
            call MPI_RECV(iseed, 1, MPI_Integer, 0, IRANK, MPI_COMM_WORLD, status, IERR)
            call MPI_RECV(phi_list_therm, Naux*NdimTherm*LtrotTherm, MPI_Real8, 0, IRANK + 1024, MPI_COMM_WORLD, status, IERR)
        endif
        deallocate(phi_list_itmp)
        return
    end subroutine conf_therm_in

    subroutine conf_set(phi_list, itmp)
        real(kind=8), dimension(Naux, NdimTherm, LtrotTherm), intent(out) :: phi_list
        integer, intent(inout) :: itmp
        integer :: ii, ns, nt
        real(kind=8) :: X
        real(kind=8), external :: ranf

        if (iniType == 1) then
            do nt = 1, LtrotTherm
                do ii = 1, NdimTherm
                    do ns = 1, Naux
                        X = ranf(itmp)
                        phi_list(ns, ii, nt) = iniBias(ns) + iniAmpl * (X - 0.5d0)
                    enddo
                enddo
            enddo
        elseif (iniType == 2) then
            do nt = 1, LtrotTherm
                do ii = 1, NdimTherm
                    do ns = 1, Naux
                        X = rng_Gaussian(itmp)
                        phi_list(ns, ii, nt) = iniBias(ns) + iniAmpl * X
                    enddo
                enddo
            enddo
        elseif (iniType == 3) then
            do nt = 1, LtrotTherm
                do ii = 1, NdimTherm
                    do ns = 1, Naux
                        X = rng_Gaussian(itmp)
                        phi_list(ns, ii, nt) = iniBias(ns) + iniAmpl * abs(X)
                    enddo
                enddo
            enddo
        else
            write(6,*) "incorrect iniType input", iniType, " on rank ", IRANK
            error stop 2
        endif
        return
    end subroutine conf_set

    subroutine conf_transfer(phi_list, phi_list_therm, Latt)
        real(kind=8), dimension(Naux, Ndim, Ltrot), intent(inout) :: phi_list
        real(kind=8), dimension(Naux, NdimTherm, LtrotTherm), intent(in) :: phi_list_therm
        class(Lattice), intent(in) :: Latt
        integer :: nt, ntt, nx, ny, ii, iit, nc, no, n, src_x, src_y
        integer :: cell_list_therm(LqTherm, 1:2), inv_cell_list_therm(NlxTherm, NlyTherm)
        integer :: dim_list_therm(NdimTherm, 1:2), inv_dim_list_therm(LqTherm, Norb)

        nc = 0
        do no = 1, Norb
            do n = 1, LqTherm
                nc = nc + 1
                dim_list_therm(nc, 1) = n
                dim_list_therm(nc, 2) = no
                inv_dim_list_therm(n, no) = nc
            enddo
        enddo
        nc = 0
        do ny = 1, NlyTherm
            do nx = 1, NlxTherm
                nc = nc + 1
                cell_list_therm(nc, 1) = nx
                cell_list_therm(nc, 2) = ny
                inv_cell_list_therm(nx, ny) = nc
            enddo
        enddo

        do no = 1, Norb
            do nt = 1, min(Ltrot, LtrotTherm)
                do ny = 1, Nly
                    src_y = mod(ny - 1, NlyTherm) + 1
                    do nx = 1, Nlx
                        src_x = mod(nx - 1, NlxTherm) + 1
                        iit = inv_dim_list_therm(inv_cell_list_therm(src_x, src_y), no)
                        ii  = Latt%inv_dim_list(Latt%inv_cell_list(nx, ny), no)
                        phi_list(:, ii, nt) = phi_list_therm(:, iit, nt)
                    enddo
                enddo
            enddo
        enddo

        do ii = 1, Ndim
            do nt = LtrotTherm + 1, Ltrot
                ntt = mod(nt - 1, LtrotTherm) + 1
                phi_list(:, ii, nt) = phi_list(:, ii, ntt)
            enddo
        enddo
        return
    end subroutine conf_transfer

    subroutine conf_out(Conf, iseed)
        include 'mpif.h'
        class(AuxConf), intent(in) :: Conf
        integer, intent(in) :: iseed
        integer :: ii, ns, nt, N, iseed_recv
        integer :: status(MPI_STATUS_SIZE)
        real(kind=8), allocatable :: phi_recv(:,:,:)

        if (Ltrot == 0) return
        if (IRANK == 0) open(unit=35, file='confout.txt', status='unknown', action='write')
        if (IRANK .ne. 0) then
            call MPI_SEND(iseed, 1, MPI_Integer, 0, IRANK, MPI_COMM_WORLD, IERR)
            call MPI_SEND(Conf%phi_list, Ndim*Naux*Ltrot, MPI_Real8, 0, IRANK+1024, MPI_COMM_WORLD, IERR)
        endif
        if (IRANK == 0) then
            write(35,*) iseed
            do nt = 1, Ltrot
                do ii = 1, Ndim
                    do ns = 1, Naux
                        write(35,*) Conf%phi_list(ns, ii, nt)
                    enddo
                enddo
            enddo
            if (ISIZE > 1) allocate(phi_recv(Naux, Ndim, Ltrot))
            do N = 1, ISIZE - 1
                call MPI_RECV(iseed_recv, 1, MPI_Integer, N, N, MPI_COMM_WORLD, status, IERR)
                call MPI_RECV(phi_recv, Ndim*Naux*Ltrot, MPI_Real8, N, N+1024, MPI_COMM_WORLD, status, IERR)
                write(35,*) iseed_recv
                do nt = 1, Ltrot
                    do ii = 1, Ndim
                        do ns = 1, Naux
                            write(35,*) phi_recv(ns, ii, nt)
                        enddo
                    enddo
                enddo
            enddo
            if (allocated(phi_recv)) deallocate(phi_recv)
            close(35)
        endif
        return
    end subroutine conf_out

    real(kind=8) function rng_Gaussian(iseed) result(X)
        integer, intent(inout) :: iseed
        real(kind=8), external :: ranf
        real(kind=8) :: X1, X2
        X1 = max(ranf(iseed), 1.d-12)
        X2 = ranf(iseed)
        X = sqrt(-2.d0 * log(X1)) * cos(2.d0 * PI * X2)
        return
    end function rng_Gaussian
end module Fields_mod
