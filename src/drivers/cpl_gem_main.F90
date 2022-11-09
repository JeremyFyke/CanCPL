! NOTE: using more than one MPI task for the coupler is currently not 
!   supported!
program cpl_gem_main
    use cpl_gem_main_mod, only: cpl_init, cpl_step, cpl_shutdown
    use cpl_gem_main_mod, only: cpl_continue
    implicit none
    call cpl_init()
    do
        if ( .not. cpl_continue ) exit
        call cpl_step()
    end do
    call cpl_shutdown()
end program cpl_gem_main
