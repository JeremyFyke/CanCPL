module cpl_timers
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ! Coupler timers module
    !
    !   This module implements a simple timing system that can be used
    !   via (really in any code that 'use's this module):
    !
    !       call start_timer("TIMERID")
    !           ...
    !       call stop_timer("TIMERID")
    !
    !   and eventually:
    !
    !       call print_timers()
    !
    !   which will print out the min, max, and averaged elapsed time
    !   between the start and stop invocations, as well as the number
    !   of times the code section was timed.
    !
    !   Notes:
    !       - for now we just use a static max timer count.. if we want,
    !           we could create a linked list implementation of the timer
    !           list, but that has its own complexity/performance issues
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    use mpi
    use, intrinsic :: iso_fortran_env, only : REAL64, INT64, REAL32, INT32, &
                                              stdin => input_unit,          &
                                              stdout => output_unit,        &
                                              stderr => error_unit
    implicit none
    private

    public :: start_timer
    public :: stop_timer
    public :: print_timers

    !~~~~~~~~~~~~~~~~~~
    ! Precision params
    !~~~~~~~~~~~~~~~~~~
    ! Note that we could get this from com_cpl, but defining these here
    !   makes it so this module has no dependencies, outside of MPI. Also,
    !   since this module is 'private' by default, we should avoid problems
    !   with namespace clashes
    integer, parameter, public :: dp  = REAL64
    integer, parameter, public :: sp  = REAL32
    integer, parameter, public :: idp = INT64
    integer, parameter, public :: isp = INT32

    !~~~~~~~~~~~~
    ! Timer type
    !~~~~~~~~~~~~
    ! NOTE: times are in seconds
    type timer
        character(len = 16) :: timer_status                         ! "stopped" or "running"
        real(kind=dp)       :: invocation_start_time    = 0         ! for a running timer, the start time
        real(kind=dp)       :: invocation_end_time      = 0         ! for a running timer, the end time
        real(kind=dp)       :: max_wall_time            = 0         ! over all invocations, the max wall time
        real(kind=dp)       :: min_wall_time            = 0         ! over all invocations, the min wall time
        real(kind=dp)       :: avg_wall_time            = 0         ! over all invocations, the average wall time
        real(kind=dp)       :: total_wall_time          = 0         ! over all invocations, the total wall time
        integer             :: num_invocations          = 0         ! the number of times the timer has been used
        integer             :: max_wall_time_invocation_number = 0  ! the invocation number that resulted in the max wall time
        integer             :: min_wall_time_invocation_number = 0  ! the invocation number that resulted in the min wall time
    end type timer

    !~~~~~~~~~~~~~
    ! Timer Array
    !~~~~~~~~~~~~~
    integer, parameter  :: max_timers = 100             ! number of allowed timers
    integer             :: num_timers = 0               ! current number of used timers
    type(timer),         dimension(max_timers) :: timers
    character(len = 64), dimension(max_timers) :: timer_names ! defines map between timer names and indices
                                                              !     used 'timers' array. Lets us use the findloc
                                                              !     intrinsic to find timer indices

    character(len = 32) :: module_identifier = "CPL_TIMERS"
contains

    subroutine start_timer(timer_id)
        implicit none

        !~~~~~~~~   
        ! INPUTS
        !~~~~~~~~
        character(*), intent(in) :: timer_id

        !~~~~~~~
        ! LOCAL
        !~~~~~~~
        integer         :: timer_index, ierr
        logical(kind=4) :: mpi_has_been_initialized

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Make sure MPI has been initialized and initialize if not
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        call MPI_INITIALIZED(mpi_has_been_initialized, ierr)
        if ( .not. mpi_has_been_initialized ) then
            call MPI_INIT(ierr)
        end if

        !~~~~~~~~~~~~~~~~~~~~~~
        ! Determine timer index
        !~~~~~~~~~~~~~~~~~~~~~~
        timer_index = find_timer_index(timer_id)

        if ( timer_index == 0 ) then
            !~~~~~~~~~~~~~~~~~~~~~~~~~
            ! Add and start new timer
            !~~~~~~~~~~~~~~~~~~~~~~~~~
            if ( num_timers == max_timers ) then
                call error_stop("Unable to define new timer for "//trim(timer_id)//&
                                    ". Max timers reached! Increase in "//trim(module_identifier)//" if necessary!")
            end if
            num_timers                               = num_timers + 1
            timer_names(num_timers)                  = trim(timer_id)
            timers(num_timers)%timer_status          = "running"
            timers(num_timers)%invocation_start_time = MPI_WTIME()
        else
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            ! Increment invocation count and start new invocation, in appropriate
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            if ( timer_is_running(timer_index) ) then
                call error_stop(trim(timer_id)//" is already running! Make sure you've added the appropriate 'stop_timer' call!")
            end if
            timers(timer_index)%timer_status          = "running"
            timers(timer_index)%invocation_start_time = MPI_WTIME()
        end if
    end subroutine start_timer

    subroutine stop_timer(timer_id)
        implicit none

        !~~~~~~~~   
        ! INPUTS
        !~~~~~~~~
        character(*), intent(in) :: timer_id

        !~~~~~~~
        ! LOCAL
        !~~~~~~~
        integer :: timer_index
        real(kind = idp) :: elapsed_time

        !~~~~~~~~~~~~~~~~~~~~~~
        ! Determine timer index
        !~~~~~~~~~~~~~~~~~~~~~~
        timer_index = find_timer_index(timer_id)

        if ( timer_index == 0 ) then
            call error_stop("Failed to find a timer object for "//trim(timer_id)//&
                                "! You must add a 'start_timer' call to initiate timers!")
        else
            if ( .not. timer_is_running(timer_index) ) then
                call error_stop(trim(timer_id)//" is not running!"//&
                                    "Make sure you've added 'start_timer' in the appropriate location!")
            end if
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            ! Calculate current invocation's wall time and update statistics
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            timers(timer_index)%num_invocations     = timers(timer_index)%num_invocations + 1
            timers(timer_index)%timer_status        = "stopped"
            timers(timer_index)%invocation_end_time = MPI_WTIME()
            elapsed_time = timers(timer_index)%invocation_end_time - timers(timer_index)%invocation_start_time
            if ( timers(timer_index)%num_invocations == 1 )  then
                timers(timer_index)%min_wall_time   = elapsed_time
                timers(timer_index)%max_wall_time   = elapsed_time
                timers(timer_index)%avg_wall_time   = elapsed_time
                timers(timer_index)%total_wall_time = elapsed_time
                timers(timer_index)%min_wall_time_invocation_number = 1
                timers(timer_index)%max_wall_time_invocation_number = 1
            else
                ! Min wall time
                if ( elapsed_time < timers(timer_index)%min_wall_time ) then
                    timers(timer_index)%min_wall_time = elapsed_time
                    timers(timer_index)%min_wall_time_invocation_number = timers(timer_index)%num_invocations
                end if

                ! Max wall time
                if ( elapsed_time > timers(timer_index)%max_wall_time ) then
                    timers(timer_index)%max_wall_time = elapsed_time
                    timers(timer_index)%max_wall_time_invocation_number = timers(timer_index)%num_invocations
                end if
                
                ! Total wall time
                timers(timer_index)%total_wall_time = timers(timer_index)%total_wall_time + elapsed_time

                ! Average wall time
                timers(timer_index)%avg_wall_time = timers(timer_index)%total_wall_time/timers(timer_index)%num_invocations
            end if
        end if
    end subroutine stop_timer

    subroutine print_timers()
        implicit none

        !~~~~~~~
        ! LOCAL
        !~~~~~~~
        integer :: i
        integer :: file_unit
        character(32) :: file_name = "cpl.timing"

        open(newunit=file_unit, file=file_name, status="replace", action="write")

        if ( num_timers > 0 ) then
            write(file_unit,*) ""
            write(file_unit,*) trim(module_identifier)//": timer stats!"
            do i = 1, num_timers
                call print_timer_stats(i, file_unit)
            end do
        else
            write(file_unit,*) ""
            write(file_unit,*) trim(module_identifier)//": no timers used"
            write(file_unit,*) ""
        end if
        ! flush(file_unit)
        close(file_unit)
        
    end subroutine

    subroutine print_timer_stats(timer_index, timer_log_unit)
        implicit none

        !~~~~~~~~
        ! INPUTS
        !~~~~~~~~
        integer, intent(in) :: timer_index
        integer, intent(in) :: timer_log_unit
        write(timer_log_unit,*)                 "   "//trim(timer_names(timer_index))
        write(timer_log_unit,'(a,f12.4,a)')     "       average wall time:", timers(timer_index)%avg_wall_time,   " seconds"
        write(timer_log_unit,'(a,f12.4,a)')     "         total wall time:", timers(timer_index)%total_wall_time, " seconds"
        write(timer_log_unit,'(a,f12.4,a,i12)') "           max wall time:", timers(timer_index)%max_wall_time,   " seconds"&
                                             //", at measurement ", timers(timer_index)%max_wall_time_invocation_number
        write(timer_log_unit,'(a,f12.4,a,i12)') "           min wall time:", timers(timer_index)%min_wall_time,   " seconds"&
                                             //", at measurement ", timers(timer_index)%min_wall_time_invocation_number
        write(timer_log_unit,'(a,i12)')         "       num. measurements:", timers(timer_index)%num_invocations
        write(timer_log_unit,*) ""
    end subroutine

    logical function timer_is_running(timer_index) result(is_running)
        implicit none
        integer, intent(in) :: timer_index
        
        select case (trim(timers(timer_index)%timer_status))
            case ("stopped")
                is_running = .false.
            case ("running")
                is_running = .true.
            case default
                call error_stop("Invalid timer status for "//trim(timer_names(timer_index))//"!")
        end select
    end function timer_is_running

    integer function find_timer_index(timer_id) result(timer_index)
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Using the timer id string, find the matching index within
        !   the current timer list.
        !
        ! Returns 0 if no matching index was found
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        implicit none
        character(len=*), intent(in) :: timer_id
        timer_index = findloc(timer_names, trim(timer_id), dim = 1)
    end function find_timer_index

    subroutine error_stop(error_string)
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Abort execution of entire MPI_COMM_WORLD
        !
        !   Note: we may want to add support to this module
        !       such that it doesn't use MPI_COMM_WORLD here.
        !       It wouldn't be too hard, but I'm not sure its
        !       necessary, as if something needs to shutdown,
        !       we'd generally want to bring down the MPI_COMM_WORLD
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        implicit none
        character(len=*), intent(in) :: error_string
        integer(kind=isp) :: ierror
        integer(kind=isp) :: error_code = 99

        write(stderr,*) trim(module_identifier)//":"
        write(stderr,*) "   "//trim(error_string)
        flush(stderr)
        call MPI_ABORT(MPI_COMM_WORLD, error_code, ierror)
    end subroutine error_stop

end module cpl_timers
