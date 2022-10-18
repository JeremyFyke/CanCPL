!==============================
!> @author
!> Clint Seinen
!
!> Routines and Variables for CanCPL driver supporting GEM
!==============================
module cpl_gem_main_mod
    use, intrinsic :: iso_fortran_env
    use mpi
    use com_cpl, only : cpl_master, atm_master, define_group, current_rank, model_world_size, model_communicator
    use cpl_main_mod, only : read_namelists_and_define_var_list
    
    implicit none
    private

    ! Define public routines/variables that will be used within the driver
    public :: cpl_init
    public :: cpl_step
    public :: cpl_shutdown
    integer, public :: step_total, step_count

    ! Local
    ! TODO: check if these exist in com_cpl arleady
    integer :: ierror, mycomm, mysize
    integer :: atm_step_count, atm_step_total
    real(kind=REAL64) :: atm_step_size !> Atmospheric step size (seconds)

contains
    subroutine cpl_init()
        !=========================
        !> @author
        !> Clint Seinen
        !
        !> Perform all coupler initialization steps
        !=========================
        implicit none

        ! initialize the communicators and determine main ranks for each component
        call init_communications()

        ! read the main coupler namelist and initiate the transfer list,
        !   which defines the POTENTIAL variables to be transfered
        call read_namelists_and_define_var_list()

        ! Get step information from Atmosphere
        ! TODO: think on how this communication would work if we ever think of running
        !       the coupler on more than one mpi task
        if ( current_rank == cpl_master ) then

            ! Get atmosphere step information (ocean not yet implemented)
            call MPI_RECV(atm_step_total, 1, MPI_INT, atm_master, 1, model_communicator, &
                MPI_STATUS_IGNORE, ierror)
            call MPI_RECV(atm_step_size, 1, MPI_DOUBLE_PRECISION, atm_master, 2, model_communicator, &
                MPI_STATUS_IGNORE, ierror)
            write(6,*) 'CANCPL: running atmosphere for ', atm_step_total, ' steps'
            write(6,*) '   with a step size of ', atm_step_size, ' seconds'

            ! As of now, we just assume we are "coupling" every atmosphere step
            step_total = atm_step_total
        end if
    end subroutine cpl_init

    subroutine cpl_step
        !============================
        !> @author
        !> Clint Seinen
        !
        !> Step the coupler and exchange information
        !============================
        implicit none
        write(6,*) 'Stepping the coupler!'
        write(6,*) 'CANCPL rank: ', current_rank, ' within world'
        write(6,*) 'CANCPL step: ', step_count
        flush(6)
        if ( current_rank == cpl_master ) then
            call MPI_RECV(atm_step_count, 1, MPI_INT, atm_master, 1, model_communicator, &
                            MPI_STATUS_IGNORE, ierror)
            write(6,*) 'CanCPL: atmosphere tells me its on step ', atm_step_count
            flush(6)
        end if
    end subroutine cpl_step

    subroutine cpl_shutdown()
        !==========================
        !> @author
        !> Clint Seinen
        !
        !> Shutdown
        !==========================
        implicit none
        write(6,*) 'CanCPL: Shutting down'
        call MPI_FINALIZE(ierror)
    end subroutine cpl_shutdown

    subroutine init_communications()
        !=====================================
        !> @author
        !> Clint Seinen
        !
        !> initialize the MPI communications
        !=====================================
        implicit none

        call MPI_INIT(ierror)
        call define_group('cpl', mycomm)
        call MPI_COMM_SIZE(mycomm, mysize, ierror)
        call MPI_COMM_RANK(model_communicator, current_rank, ierror)
        call MPI_COMM_SIZE(model_communicator, model_world_size, ierror)
        write(6,*) 'MODEL WORLD SIZE: ', model_world_size
        write(6,*) 'CPL SIZE: ', mysize
        write(6,*) 'ATM MAIN: ', atm_master
        write(6,*) 'CPL MAIN: ', cpl_master

    end subroutine init_communications

end module cpl_gem_main_mod
