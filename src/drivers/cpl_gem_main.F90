! NOTE: using more than one MPI task for the coupler is currently not 
!   supported!
program cpl_gem_main
    use cpl_gem_main_mod, only: cpl_init, cpl_step, cpl_shutdown
    use cpl_gem_main_mod, only: step_count, step_total
    implicit none
    call cpl_init()
    do step_count = 0, step_total
        call cpl_step()
    end do
    call cpl_shutdown()
end program cpl_gem_main
