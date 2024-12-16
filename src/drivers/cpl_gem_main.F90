! NOTE: using more than one MPI task for the coupler is currently not 
!   supported!
program cpl_gem_main
    use cpl_gem_main_mod, only: cpl_init, cpl_step, cpl_shutdown
    implicit none
    logical :: cpl_continue = .true.
    call cpl_init()
    do while ( cpl_continue )
        call cpl_step(cpl_continue)
    end do
    call cpl_shutdown()
end program cpl_gem_main
