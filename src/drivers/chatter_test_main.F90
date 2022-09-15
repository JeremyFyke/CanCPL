program chatter_test
    use mpi
    use com_cpl, only : cpl_master, atm_master, define_group
    use, intrinsic :: iso_fortran_env

    implicit none
    integer :: ierror, mysize, myrank, mycomm
    integer :: world_comm_size
    integer :: gem_step_count, my_step_count, gem_step_total, step_total
    real :: runtime_seconds
    real(kind=REAL64) :: gem_step_seconds

    call MPI_INIT(ierror)
    call define_group('cpl', mycomm)
    call MPI_COMM_SIZE(mycomm, mysize, ierror)
    call MPI_COMM_RANK(MPI_COMM_WORLD, myrank, ierror)
    call MPI_COMM_SIZE(MPI_COMM_WORLD, world_comm_size, ierror)
    write(6,*) 'WORLD SIZE: ', world_comm_size
    write(6,*) 'CPL SIZE: ', mysize
    write(6,*) 'ATM MAIN: ', atm_master
    write(6,*) 'CPL MAIN: ', cpl_master

    ! Get step information from GEM
    if ( myrank == cpl_master ) then
        call MPI_RECV(gem_step_total, 1, MPI_INT, atm_master, 1, MPI_COMM_WORLD, &
            MPI_STATUS_IGNORE, ierror)
        call MPI_RECV(gem_step_seconds, 1, MPI_DOUBLE_PRECISION, atm_master, 2, MPI_COMM_WORLD, &
            MPI_STATUS_IGNORE, ierror)
        write(6,*) 'CANCPL: running gem for ', gem_step_total, ' steps'
        write(6,*) '   with a step size of ', gem_step_seconds, ' seconds'
    end if

    step_total = gem_step_total
    do my_step_count = 0, step_total
        write(6,*) 'CANCPL rank: ', myrank, ' within world'
        write(6,*) 'CANCPL step: ', my_step_count
        flush(6)
        if ( myrank == cpl_master ) then
            call MPI_RECV(gem_step_count, 1, MPI_INT, atm_master, 1, MPI_COMM_WORLD, &
                            MPI_STATUS_IGNORE, ierror)
            write(6,*) 'CanCPL: GEM tells me its on step ', gem_step_count
            flush(6)
        end if
    end do
    write(6,*) 'CanCPL: Shutting down'
    call MPI_FINALIZE(ierror)
end program chatter_test
