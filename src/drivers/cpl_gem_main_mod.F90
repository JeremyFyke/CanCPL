!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
!> @author
!> Clint Seinen
!
!> Routines and Variables for CanCPL driver supporting GEM
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
module cpl_gem_main_mod
    use, intrinsic :: iso_fortran_env, only : stdin => input_unit, &
                                              stdout => output_unit,&
                                              stderr => error_unit
    use mpi
    use ESMF
    use com_cpl,        only : cpl_master, atm_master, define_group, current_rank, model_world_size, model_communicator
    use com_cpl,        only : atm_delt, sim_start_year, sim_start_month, sim_start_day, sim_start_hour, sim_start_min
    use com_cpl,        only : sim_stop_year, sim_stop_month, sim_stop_day, sim_stop_hour, sim_stop_min
    use com_cpl,        only : nevents, event
    use com_cpl,        only : cpl_initialize_events, err_exit
    use com_cpl,        only : cpl_time_step_secs, cpl_time_string
    use com_cpl,        only : cpl_elapsed_time_secs, cpl_start_time_secs
    use com_cpl,        only : cpl_rs_file_name_in, cpl_rs_file_name_out, cpl_hist_file_name
    use com_cpl,        only : cpl_use_initial_conditions
    use com_cpl,        only : bcastGroup, impi
    use com_cpl,        only : write_time_dependent_history
    use com_cpl,        only : dp, sp, idp, isp
    use com_cpl,        only : cpl_river_route
    use com_cpl,        only : cpl_verbosity
    use river_route,    only : river_routing_init, write_river_route_restart
    use ccc_esmf,       only : init_esmf, init_grids, create_atm_grid_file, create_ocn_grid_file, validate_land_fractions_yin_yang
    use ccc_esmf,       only : define_events, handle_ESMF_err, set_alarms, get_time_string
    use ccc_esmf,       only : alarm
    use cpl_main_mod,   only : read_namelists_and_define_var_list, get_cpl_step, execute_event
    use restart,        only : restart_write, restart_read
    use history,        only : history_write
    use cpl_timers,     only : start_timer, stop_timer, print_timers
    
    implicit none
    private

    ! Define public routines/variables that will be used within the driver
    public :: cpl_init
    public :: cpl_step
    public :: cpl_shutdown
    integer, public :: step_count

    ! Local
    integer(impi) :: ierror, mycomm, mysize
    integer :: atm_step_count
    integer :: seconds_per_day = 86400
    integer(ESMF_KIND_I), dimension(12) :: days_in_month = &
        [ 31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31 ]
    type(ESMF_Time) :: start_time, stop_time, current_time
    type(ESMF_TimeInterval) :: simulation_length, esmf_time_step
    type(ESMF_Clock) :: cpl_clock
    character(20) :: start_date, stop_date
    logical :: write_corrections_to_history_file  = .true.
    logical :: write_srcdst_fracs_to_history_file = .true.

    ! Options to control river-routing in CanCPL
    !     If activated (cpl_river_route = .true.) the coupler expects to receive runoff overland from the AGCM,
    !     and uses that to calculate river outflow at the continental edges. If deactivated, expectes to receive
    !     the river outflow directly from the AGCM.
    character(len=256), public :: cpl_river_param_file       = "cpl_river_parameters.nc"
    character(len=256), public :: cpl_river_restart_file_in  = "cpl_river_restart.nc"
    character(len=256), public :: cpl_river_restart_file_out = "cpl_river_restart_out.nc"

contains
    subroutine cpl_init()
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        !> @author
        !> Clint Seinen
        !
        !> Perform all coupler initialization steps
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        implicit none
        call start_timer("cpl_init")

        ! initialize the communicators and determine main ranks for each component
        call start_timer("init_communications")
        call init_communications()
        call stop_timer("init_communications")

        ! read the main coupler namelist and initiate the transfer list,
        !   which defines the POTENTIAL variables to be transfered
        call start_timer("read_namelists_and_define_var_list")
        call read_namelists_and_define_var_list()
        call stop_timer("read_namelists_and_define_var_list")

        ! initialize transfer event list
        call start_timer("cpl_initialize_events")
        call cpl_initialize_events()
        call stop_timer("cpl_initialize_events")

        ! initialize rivers paramters
        if ( cpl_river_route ) then
           call river_routing_init( static_param_file = cpl_river_param_file,         &
                                    dynamic_restart_file = cpl_river_restart_file_in, &
                                    init_dyn_fields = cpl_use_initial_conditions)
        endif

        ! initialize ESMF
        call start_timer("init_esmf")
        call init_esmf(mycomm, "cpl.log")
        call stop_timer("init_esmf")

        ! create grid objects
        call start_timer("init_grids")
        call init_grids(verbosity = cpl_verbosity)
        call stop_timer("init_grids")

        ! FINISH defining the (transfer) events array
        ! TODO: assess we we do a partial initialization under cpl_initialize_events...
        call start_timer("define_events")
        call define_events()
        call stop_timer("define_events")

        ! initialize clock objects/start time/stop time/coupler step
        call start_timer("init_time_keeping")
        call init_time_keeping()
        call stop_timer("init_time_keeping")

        ! create alarms for the transfer events
        call start_timer("set_alarms")
        call set_alarms(cpl_clock, start_time)
        call stop_timer("set_alarms")

        ! initialize coupler fields
        call start_timer("init_cpl_fields")
        call init_cpl_fields()
        call stop_timer("init_cpl_fields")

        step_count = 0
        write(stdout,*) "CanCPL initialized. GEM's step size is ", atm_delt, " seconds"
        call stop_timer("cpl_init")
    end subroutine cpl_init

    subroutine cpl_step(cpl_continue)
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        !> @author
        !> Clint Seinen
        !
        !> Step the coupler and exchange information
        !
        !   Note that the spectral coupler driver does
        !   some weird things with the steps. I.e. for
        !   the LAST iteration, it exits the time loop
        !   before doing any exchanges? It seems to me
        !   that they should instead do one final exchange
        !   potentially, and then shut down?
        !       - assess if my method can work properly
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        use com_cpl, only: cpl_ocn_freq
        implicit none
        logical, intent(inout)    :: cpl_continue
        integer(ESMF_KIND_I)      :: esmf_rc, ringing_alarm_count
        integer                   :: i, event_rc
        integer(kind=idp)         :: time_in_seconds
        real(kind=dp)             :: fractional_days
        character(:), allocatable :: curr_method


        write(stdout,*) 'Stepping the coupler!'
        write(stdout,*) 'CANCPL rank: ', current_rank, ' within world'
        write(stdout,*) 'CANCPL step: ', step_count
        call start_timer("cpl_step")

        !~~~~~~~~~~~~~~~
        ! Init variables
        !~~~~~~~~~~~~~~~
        ringing_alarm_count = 0
        curr_method = "cpl_step"

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Advance the clock and populate time keeping vars
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        call ESMF_ClockAdvance(cpl_clock, ringingAlarmCount = ringing_alarm_count, rc = esmf_rc)
        call handle_ESMF_err(esmf_rc, "cpl_step: Failed to advance the clock!")

        !-- store the current time object
        call ESMF_ClockGet(cpl_clock, currTime = current_time, rc = esmf_rc)
        call handle_ESMF_err(esmf_rc, "cpl_step: Failed to get the current ESMF time object!")

        !-- get the new date in string format
        call ESMF_TimeGet(current_time, timeStringISOFrac = cpl_time_string)
        write(stdout,*) "Coupler clock's current time: ", trim(adjustl(cpl_time_string))

        !-- get the elapsed time in seconds
        !   (This gets used in defining the time value when things are put into storage)
        call ESMF_TimeGet(current_time, s_i8 = time_in_seconds)
        cpl_elapsed_time_secs = time_in_seconds - cpl_start_time_secs

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Process any ringing alarms (i.e. perform data exchanges)
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        if (ringing_alarm_count > 0) then
            ! figure out which alarms are ringing, execute the event, and turn off the ringer
            do i = 1, nevents
                if ( ESMF_AlarmIsRinging( alarm(event(i)%alarm_index), rc = esmf_rc ) ) then
                    call start_timer("execute_event")
                    call execute_event(i, cpl_clock, event_rc)
                    call stop_timer("execute_event")
                    call ESMF_AlarmRingerOff ( alarm(event(i)%alarm_index), rc = esmf_rc )
                    if ( event_rc /= 0 ) then
                        ! TODO: assess this weird event_rc = 1 exit status?
                        write(stderr,*) "cpl_step: problem execute transfer event ", i
                        call err_exit("cpl_step", -1)
                    endif
                endif
            enddo
        endif

        !~~~~~~~~~~~~~~~~~~~~~~~
        ! Write to history file
        !~~~~~~~~~~~~~~~~~~~~~~~
        if ( write_time_dependent_history ) then
            write(stdout,*) curr_method, ": Writing requested variables to history file at ", cpl_elapsed_time_secs
            fractional_days = real(cpl_elapsed_time_secs,dp)/real(seconds_per_day,dp)
            call history_write(cpl_hist_file_name, &
                                days_since_sim_start = fractional_days, &
                                write_variable_correction = write_corrections_to_history_file , &
                                write_srcdst_frac = write_srcdst_fracs_to_history_file )

            ! After writing corrections and source/dest fractions on the first run through
            !   avoid trying to write them again
            write_corrections_to_history_file  = .false.
            write_srcdst_fracs_to_history_file = .false.
        end if

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Check if this is the last step and update step count
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        if ( ESMF_ClockIsStopTime(cpl_clock) ) then
            cpl_continue = .false.
        end if
        step_count = step_count + 1

        !~~~~~~~~~
        ! Cleanup
        !~~~~~~~~~
        deallocate(curr_method)
        call stop_timer("cpl_step")
    end subroutine cpl_step

    subroutine cpl_shutdown()
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~
        !> @author
        !> Clint Seinen
        !
        !> Shutdown
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~
        implicit none
        character(len=32) :: time_string = ""

        time_string = get_time_string(cpl_clock)
        write(stdout,*) 'CanCPL: Shutting down at '//trim(time_string)

        ! Write restart
        if ( len_trim(cpl_rs_file_name_out) < 1 ) then
            write(stderr,*) "A filname for the output restart is required! (cpl_rs_file_name_out)"
            flush(stderr)
            call err_exit("cpl_shutdown", -1)
        endif
        call restart_write(trim(cpl_rs_file_name_out), time_string)
        if ( cpl_river_route ) then
           call write_river_route_restart(trim(cpl_river_restart_file_out), trim(time_string))
        end if

        ! Print timers
        call print_timers()

        ! Shut down!
        call MPI_FINALIZE(ierror)
    end subroutine cpl_shutdown

    subroutine init_communications()
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        !> @author
        !> Clint Seinen
        !
        !> initialize the MPI communications
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        implicit none

        call define_group('cpl', mycomm)
        call MPI_COMM_SIZE(mycomm, mysize, ierror)
        call MPI_COMM_RANK(model_communicator, current_rank, ierror)
        call MPI_COMM_SIZE(model_communicator, model_world_size, ierror)
        write(stdout,*) 'MODEL WORLD SIZE: ', model_world_size
        write(stdout,*) 'CPL SIZE: ', mysize
        write(stdout,*) 'ATM MAIN: ', atm_master
        write(stdout,*) 'CPL MAIN: ', cpl_master

    end subroutine init_communications

    subroutine init_time_keeping()
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        !> @author
        !> Clint Seinen
        !
        !> Initialize the ESMF Clock, setting start/stop times,
        !  and the coupling step
        !
        !  TODO: assess adding comparisons between the runtime for
        !          the component models
        !
        !  TODO: assess if we need to actually use refTime for the clock.
        !          The reason why it was in the spectral/cpl driver isn't
        !          clear.
        !
        !  TODO: assess if we can/should move this to ccc_esmf and send
        !          in the local vars (start_time,stop_time,cpl_clock,etc.)
        !          as inputs.
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        implicit none
        integer(ESMF_KIND_I) :: esmf_rc, start_day, stop_day
        integer :: cancpl_rc

        write(stdout,*) "Initializing CanCPL Time keeping"

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Make sure the start/stop time variables have been set
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        if ( (sim_start_year <= 0) .or. (sim_start_month <= 0) .or. (sim_start_day <= 0) .or. &
             (sim_start_hour <  0) .or. (sim_start_min   <  0) .or. &
             (sim_stop_year  <= 0) .or. (sim_stop_month  <= 0) .or. (sim_stop_day  <= 0) .or. &
             (sim_stop_hour  <  0) .or. (sim_stop_min    <  0)) then
            write(stderr,*) "sim_[stop|start]_[year|month|day|hour|min] must ALL be set!"
            call err_exit("init_time_keeping", -1)
        endif

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Initialize the default calendar
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        call ESMF_CalendarSetDefault(ESMF_CALKIND_NOLEAP, rc = esmf_rc)
        call handle_ESMF_err(esmf_rc, "Failed to set the default calendar")

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Set start/stop time and simulation length
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        !-- start
        !       note that date in seconds is stored so we can easily determine length
        !       of the sim in seconds
        call ESMF_TimeSet(start_time,             &
                            yy = sim_start_year,  &
                            mm = sim_start_month, &
                            dd = sim_start_day,   &
                            h  = sim_start_hour,  &
                            m  = sim_start_min,   &
                            rc = esmf_rc)
        call handle_ESMF_err(esmf_rc, "Failed to set cpl start_time")
        call ESMF_TimeGet(start_time, timeStringISOFrac=start_date)
        call ESMF_TimeGet(start_time, s_i8 = cpl_start_time_secs)

        !-- stop
        call ESMF_TimeSet(stop_time,             &
                            yy = sim_stop_year,  &
                            mm = sim_stop_month, &
                            dd = sim_stop_day,   &
                            h  = sim_stop_hour,  &
                            m  = sim_stop_min,   &
                            rc = esmf_rc)
        call handle_ESMF_err(esmf_rc, "Failed to set cpl stop_time")
        call ESMF_TimeGet(stop_time, timeStringISOFrac=stop_date)

        !-- sim length
        simulation_length = stop_time - start_time

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Populate the global cpl_time_string var and communicate it component models
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        cpl_time_string = start_date
        call bcastGroup(cpl_time_string, cpl_master, model_communicator)

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Get coupler step by inspect coupling interval for all transfer events
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        cpl_time_step_secs = get_cpl_step(cancpl_rc)
        if ( cancpl_rc /= 0 ) then
            write(stderr,*) "Failed to determine the coupler step size!"
            call err_exit("init_time_keeping", -1)
        endif
        call ESMF_TimeIntervalSet(esmf_time_step, s = int(cpl_time_step_secs, kind=ESMF_KIND_I4), rc = esmf_rc)
        call handle_ESMF_err(esmf_rc, "Failed to set cpl esmf_time_step")

        !~~~~~~~~~~~~~~~~~~
        ! Create the clock!
        !~~~~~~~~~~~~~~~~~~
        cpl_clock = ESMF_ClockCreate(esmf_time_step, startTime = start_time, &
                                                     stopTime = stop_time,   &
                                                     name = "Coupler Clock", &
                                                     rc = esmf_rc)

    end subroutine init_time_keeping

    subroutine init_cpl_fields()
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        !> @author
        !> Clint Seinen
        !
        !> Initialize by reading in a standard restart, or by creating
        !  an "initial condition" one and THEN reading it in
        !
        !  TODO: it seems like useless I/O to write a restart and then
        !          read it in.. consider removing this.
        !
        !  TODO: in the spectral/cancpl driver, it looks like there is
        !          the ability to generate a new coupler restart for
        !          AMIP, even though the 'cpl_use_initial_conditions'
        !          is false. This seems dubious - we will not add that
        !          for now, but we can add it if needed. I believe it
        !          is never used because we always have a coupler restart
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

        implicit none
        logical :: exists
        character(len=32) :: time_string = ""

        write(stdout,*) "Initializing CanCPL fields"

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Verify that the filename for the input restart is defined
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        if ( len_trim(cpl_rs_file_name_in) < 1 ) then
            write(stderr,*) "A filename for the input restart is required! (cpl_rs_file_name_in)"
            call err_exit("init_cpl_fields", -1)
        endif

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Check if we want a fresh restart, or if we _should_ find one on disk
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        if ( cpl_use_initial_conditions ) then
            ! initialize a restart for the beginning of the simulation
            time_string = get_time_string(cpl_clock)
            write(stdout,*) "Initializing restart with date ", time_string
            call restart_write(trim(cpl_rs_file_name_in), time_string, initial=.true.)
        else
            ! look for the restart on disk
            inquire( file = trim(cpl_rs_file_name_in),  exist = exists )
            if ( .not. exists ) then
                write(stderr,*) "Failed to find a coupler restart file, ", trim(cpl_rs_file_name_in)
                write(stderr,*) "   but cpl_use_initial_conditions is false!"
                call err_exit("init_cpl_fields", -1)
            end if
        end if

        !~~~~~~~~~~~~~~~~~~~
        ! Read the restart
        !~~~~~~~~~~~~~~~~~~~
        call restart_read(cpl_rs_file_name_in, time_string)
        write(stdout,*) "Fields initialized from restart with date ", time_string
        flush(stdout)

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Write out restart fields to history file
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! note that the variable corrections and src/dst fracs
        !   won't exist at this point, so never try to write
        !   them
        call history_write(cpl_hist_file_name, &
                            days_since_sim_start = 0.0_dp, &
                            date_of_sim_start = start_date, &
                            write_variable_correction = .false., &
                            write_srcdst_frac = .false. )

        call validate_land_fractions_yin_yang()

    end subroutine init_cpl_fields
end module cpl_gem_main_mod
