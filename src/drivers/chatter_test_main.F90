program chatter_test
    use mpi
    use com_cpl

    implicit none
    integer :: ierror, mysize, myrank, mycomm
    integer :: world_comm_size
    integer :: gem_step_count, my_step_count, step_total
    real :: runtime_seconds
    real :: gem_step_seconds

    step_total = 14 ! hard code this for now
                    ! In the example configuration it runs 12 steps as part of some digital 
                    !   initialization scheme and then resets to 6, and runs 2 more

    call MPI_INIT(ierror)
    call define_group('cpl', mycomm)
    call MPI_COMM_SIZE(mycomm, mysize, ierror)
    call MPI_COMM_RANK(MPI_COMM_WORLD, myrank, ierror)
    call MPI_COMM_SIZE(MPI_COMM_WORLD, world_comm_size, ierror)
    write(6,*), 'WORLD SIZE: ', world_comm_size
    write(6,*), 'CPL SIZE: ', mysize
    write(6,*), 'ATM MAIN: ', atm_master
    write(6,*), 'CPL MAIN: ', cpl_master
    do my_step_count = 0, step_total
        write(6,*), 'CANCPL rank: ', myrank, ' within world'
        write(6,*), 'CANCPL step: ', my_step_count
        call flush(6)
        if ( myrank == cpl_master ) then
            call MPI_RECV(gem_step_count, 1, MPI_INT, atm_master, 1, MPI_COMM_WORLD, &
                            MPI_STATUS_IGNORE, ierror)
            write(6,*), 'CanCPL: GEM tells me its on step ', gem_step_count
            call flush(6)
        end if
    end do
    call MPI_FINALIZE(ierror)
end program chatter_test
