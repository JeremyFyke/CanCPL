module cpl_main_mod
  use mpi

  use ESMF
  use ccc_esmf, only : alarm, cpl_petcount, create_atm_grid_file, create_ocn_grid_file, set_alarms
  use ccc_esmf, only : define_events, get_time_string, handle_ESMF_err, init_esmf, init_grids, regrid_field

  use com_cpl,  only : model_communicator
  use com_cpl,  only : atm_grid_desc, ocn_grid_desc, ice_grid_desc
  use com_cpl,  only : atm_delt, atm_forcing_from_file, atm_kfinal, atm_kount, atm_kount2
  use com_cpl,  only : atm_kstart, atm_ksteps, atm_master, cpl_day_of_year
  use com_cpl,  only : cpl_hist_file_name, cpl_initialize_events, cpl_master, cpl_rs_file_name_in
  use com_cpl,  only : cpl_start_time_secs, cpl_rs_file_name_out, cpl_start_time_secs, cpl_time_step_iter
  use com_cpl,  only : cpl_time_step_secs, cpl_time_string, cpl_use_initial_conditions, cpl_year, define_group
  use com_cpl,  only : env_model, env_run_start_month, env_run_start_year, env_run_stop_month, env_run_stop_year
  use com_cpl,  only : env_runid, env_start, event, nemo_nn_date0, nemo_nn_it000, nemo_nn_itend, nemo_rn_rdt, use_nemo
  use com_cpl,  only : nevents, specified_bc_year_offset, atm_gid, atm_kstartc, cpl_elapsed_time_secs, filter_group_ID
  use com_cpl,  only : find_cpl_vinfo, format_ibuf, ice_master, msg_gid, ocn_gid, ocn_master
  use com_cpl,  only : impi, cpl_vinfo_t, send_data_rec, recv_data_rec, main_coupler_par, bcastGroup
  use com_cpl,  only : comm_coupler_horz_dims, nlon_a, nlat_a, olap_a, nlon_o, nlat_o, olap_o
  use com_cpl,  only : nlon_i, nlat_i, olap_i
  use com_cpl,  only : init_common_coupler_parameters
  use com_cpl,  only : stdout, stdin, stderr
  use com_cpl,  only : cpl_verbosity

  ! TODO: assess placement of these various things and see if we can better organize things
  use com_cpl,      only : cpl_river_route
  use river_route,  only : river_routing_init, write_river_route_restart

  use ccc_io, only : dump_farray
  use store
  use restart
  use history
  use field_ops
  use timer, only : wall_time, wall_time_stats

  !--- The mpi communicator assigned to the coupler group
  integer(kind=impi) :: cpl_comm

  !--- Integer parameters passed to mpi routines
  integer(kind=impi) :: ierr, rank, nproc, mynode

  !--- ESMF return status
  integer(ESMF_KIND_I) :: rc_esmf

  !--- Varibles used to hold time information
  type(ESMF_Time) :: start_time, cpl_stop_time, curr_time, cpl_start_time, ref_time
  type(ESMF_Time) :: env_run_start_time, env_run_stop_time, atm_time
  type(ESMF_TimeInterval) :: sim_time

  !--- The minimum coupling interval
  type(ESMF_TimeInterval) :: time_step

  !--- The length of time the coupler (and atm,ocn,...) will run
  type(ESMF_TimeInterval) :: cpl_total_time
  integer(ESMF_KIND_I8) :: ocn_run_time_secs, atm_run_time_secs
  integer(ESMF_KIND_I4) :: cpl_run_time_secs

  !--- The coupler clock
  type(ESMF_Clock) :: cpl_clock

  !--- Keep track of the number of ringing alarms
  integer(ESMF_KIND_I4) :: ringing_alarm_count = 0

  !--- Return code from event handler
  integer :: evrc

  !--- misc
  integer(ESMF_KIND_I4) :: start_year, start_month, start_day
  integer(ESMF_KIND_I4) :: start_hour, start_minute, start_second
  integer(ESMF_KIND_I4) :: i4year, i4month, i4day
  integer(ESMF_KIND_I4) :: i4hour, i4minute, i4second
  integer(ESMF_KIND_I4) :: tmp_year, tmp_month, tmp_day
  integer :: ix, iy, iz, idx
  integer(ESMF_KIND_I4) :: cpl_step
  integer(ESMF_KIND_I8) :: xbuf(8)
  character(len=32) :: name=" ", time_string=" "
  character(len=256) :: strng = " "
  type(cpl_vinfo_t) :: cpl_vinfo
  logical :: trans, found, exists
  logical :: remote_atm_grid_desc = .false.
  logical :: remote_ocn_grid_desc = .false.
  logical :: remote_ice_grid_desc = .false.

  integer(kind=8), parameter :: sec_per_year = 31536000
  integer(kind=8), parameter :: sec_per_day  =    86400
  integer(kind=8), parameter :: sec_per_hour =     3600
  integer(kind=8), parameter :: sec_per_min  =       60
  integer(kind=8) :: secs
  integer :: ymd_hms(6)

  !--- number of days since Jan 1 0:0:0 to the start of each month
  integer(kind=8), dimension(12) :: som_day = &
      (/ 0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334 /)

  !--- number of days since Jan 1 0:0:0 to the end of each month
  integer(kind=8), dimension(12) :: eom_day = &
      (/ 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334, 365 /)

  !--- number of days in each month
  integer(kind=8), dimension(12) :: days_in_month = &
      (/ 31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31 /)

  !--- Flag the write of certain debugging output to a file
  logical :: write_dbg_output = .false.
  integer, parameter :: iudbg = 494
  character(len=128) :: dbg_output_name = 'cpl_dbg_output'

  !--- Flag the write output to a file
  logical :: write_cpl_output = .false.

  !--- Integer flag to determine amount of diagnostic output to sdtout
  integer :: verbose=1

  !--- Work space used to hold logical records passed via MPI
  !--- and as the IO buffer for CCCma writes
  integer, parameter :: maxx=8392704  !---2049x4096
  real(ESMF_KIND_R8)    :: wrk(maxx), rbuf(8)
  integer(ESMF_KIND_I8) :: ibuf(8), idat(2*maxx)
  common /iocom/ ibuf,idat

  !--- Temporary wrk/ibuf arrays
  real(ESMF_KIND_R8)    :: tmp_wrk(maxx)
  integer(ESMF_KIND_I8) :: tmp_ibuf(8), tmp_idat(2*maxx)
  common /tmp_iocom/ tmp_ibuf,tmp_idat

  !--- Machine word size parameters (CCCma specific)
  integer, external :: me32o64, inteflt
  integer :: intsize, machine
  common /machtyp/ machine, intsize

  ! Options to control river-routing in CanCPL
  !     If activated (cpl_river_route = .true.) the coupler expects to receive runoff overland from the AGCM,
  !     and uses that to calculate river outflow at the continental edges. If deactivated, expectes to receive
  !     the river outflow directly from the AGCM.
  character(len=256), public :: cpl_river_param_file       = "cpl_river_parameters.nc"
  character(len=256), public :: cpl_river_restart_file_in  = "cpl_river_restart.nc"
  character(len=256), public :: cpl_river_restart_file_out = "cpl_river_restart_out.nc"

contains

  subroutine print_timeInterval(interval)
    type(ESMF_TimeInterval), intent(in) :: interval
    character(32) :: strng
    integer :: i, l
    strng = " "
    call ESMF_TimeIntervalGet(interval, timeStringISOFrac=strng)
    l = 0
    do i=1,len(strng)
      select case(strng(i:i))
        case("P")
          l = 1
          strng(i:i) = " "
        case("Y")
          strng(i:i) = "-"
        case("M")
          if ( l==1 ) strng(i:i) = "-"
          if ( l==2 ) strng(i:i) = ":"
        case("D")
          strng(i:i) = " "
        case("T")
          l = 2
          strng(i:i) = " "
        case("H")
          strng(i:i) = ":"
        case("S")
          strng(i:i) = " "
      end select
    enddo
    write(6,'(a)')trim(strng)
  end subroutine print_timeInterval

  function FilterTimeString(strng) result(filtered)
    character(*), intent(in) :: strng

    !--- Local
    character(64) :: filtered
    integer :: i

    filtered = " "
    filtered = trim(strng)
    do i=1,len_trim(filtered)
      select case(filtered(i:i))
        case("P")
          filtered(i:i) = " "
      end select
    enddo

  end function FilterTimeString

  subroutine FilterTS(strng)
    character(*) :: strng

    !--- Local
    integer :: idx

    do idx=1,len_trim(strng)
      if ( strng(idx:idx) .eq. "T" ) strng(idx:idx) = " "
    enddo

  end subroutine FilterTS

  recursive function gcd_rec(p,q) result(gcd)
    !--- Determine the greatest common divisor of 2 positive integers
    integer :: gcd
    integer, intent(in) :: p,q

    if (mod(p,q) /= 0) then
        gcd = gcd_rec(q, modulo(p,q))
    else
        gcd = q
    end if
  end function gcd_rec

  function get_cpl_step(rc) result(step)
    !--- Get the coupler time step in seconds
    !--- The coupler time step should satisfy the following constraints
    !---   1) It is no greater than the smallest coupling interval used by
    !---      any component model involved in the coupling process
    !---   2) The coupling intervals of all component models must be an
    !---      integer multiple of the coupler time step

    !--- A return status (rc == 0 means success)
    integer :: rc

    !--- Return the coupler time step in seconds
    integer :: step

    !--- Local
    integer :: idx1, idx2
    integer, allocatable :: all_freq(:)
    logical :: found

    rc = 0

    !--- Coupler events must be defined prior to calling this routine
    if ( nevents <= 0 ) then
      write(6,*)"get_cpl_step: The events array is not defined."
      call xit("get_cpl_step",-1)
    endif

    !--- Put the coupling frequency in seconds for every field transferred
    !--- by the coupler into a local array named all_freq
    allocate( all_freq(nevents) )
    do idx1=1,nevents
      all_freq(idx1) = event(idx1) % freq
    enddo

    if (verbose > 10) then
      write(6,*)'get_cpl_step: all_freq = ',all_freq(:)
    endif

    !--- This satisfies the first constraint
    step = minval( all_freq )

    if (verbose > 10) then
      write(6,*)'get_cpl_step: Smallest coupling interval is ',step
    endif

    found = .false.
    idx2 = 0
    do while (.not. found)
      idx2 = idx2 + 1
      if ( idx2 > 1000 ) then
        !--- Guard against potential runaway edge cases
        rc = 1
        exit
      endif

      !--- Modify step for values that do not satisfy the second constraint
      do idx1=1,nevents
        if ( modulo(all_freq(idx1),step) /= 0 ) then
          step = gcd_rec(all_freq(idx1), step)
        endif
      enddo

      if (verbose > 10) then
        write(6,*)'get_cpl_step: iteration ',idx2,'  step = ',step
      endif

      !--- If we satisfy the second constraint for all coupling intervals
      !--- then exit the loop, otherwise continue iterating to modify step
      found = .true.
      do idx1=1,nevents
        if ( modulo(all_freq(idx1),step) /= 0 ) found = .false.
      enddo
    enddo

    deallocate( all_freq )

  end function get_cpl_step

  subroutine read_namelists_and_define_var_list()
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    !> @author
    !> Clint Seinen
    !> Read namelists and define list of (potentially) transfered variables
    !
    !!   Top level of this reads in coupler driver specific namelist.
    !!   Below, in 'init_common_coupler_parameters' (which is called by all components)
    !!   read in coupler namelists used across components, as well as define
    !!   coupler variable list (see define_cpl_var_list)
    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    implicit none
    character(len=24) :: momentum_flux, &
                         water_flux,    &
                         heat_flux,     &
                         solar_flux,     &
                         windspeed,     &
                         ice_sens,      &
                         ice_melt,      &
                         pressure,      &
                         tracer

    ! Note that the sequencing cannot currently do type assignments in the namelist
    ! Otherwise, it would be simpler to just have the namelist by ocean_regrid%momentum_flux, etc.
    ! TODO: see if this is still the case
    namelist /ocean_regrid/ momentum_flux, &
                            water_flux,    &
                            heat_flux,     &
                            solar_flux,     &
                            windspeed,     &
                            ice_sens,      &
                            ice_melt,      &
                            pressure,      &
                            tracer

    ! Set default options for the ocean regridding options
    momentum_flux = "bilinear"
    water_flux    = "conservative"
    heat_flux     = "conservative"
    solar_flux    = "conservative"
    windspeed     = "conservative"
    ice_sens      = "bilinear"
    ice_melt      = "conservative"
    pressure      = "conservative"
    tracer        = "conservative"

    !--- Read the main_coupler_par namelist file.
    !--- The main_coupler_par namelist is defined in com_cpl
    !--- This must be done prior to the call to define_group
    inquire(file='nl_coupler_par', exist=found)
    if ( .not. found ) then
      write(stderr,'(a)')'=== cpl_main: Namelist file nl_coupler_par is missing.'
      flush(stderr)
      call xit("read_namelists_and_define_var_list",-1)
    endif
    open(95,file='nl_coupler_par',form='formatted')
    read(95,main_coupler_par); rewind(95)
    read(95,ocean_regrid)
    close(95)

    call init_common_coupler_parameters()

    ocean_regrid_methods%momentum_flux = momentum_flux
    ocean_regrid_methods%water_flux    = water_flux
    ocean_regrid_methods%heat_flux     = heat_flux
    ocean_regrid_methods%solar_flux    = solar_flux
    ocean_regrid_methods%windspeed     = windspeed
    ocean_regrid_methods%ice_sens      = ice_sens
    ocean_regrid_methods%ice_melt      = ice_melt
    ocean_regrid_methods%pressure      = pressure
    ocean_regrid_methods%tracer        = tracer

    !--- Overwrite atm_grid_desc or ocn_grid_desc files (from main_coupler_par)
    !--- Reading these files may be required again in the future but for now
    !--- overwrite them with blanks so that they will not be used
    ! TODO: assess removing this altogether
    atm_grid_desc = " "
    ocn_grid_desc = " "
    ice_grid_desc = " "

    if ( verbose > -10 ) then
      write(stdout,main_coupler_par)
      flush(stdout)
    endif

  end subroutine read_namelists_and_define_var_list

  subroutine execute_event(event_id, clock, evrc)
    !--- Do what needs to be done for this event
    implicit none

    !--- The event array index
    integer :: event_id

    !--- The coupler clock
    type(ESMF_Clock) :: clock

    !--- An integer return code (0 == success, 1 == DONE)
    integer :: evrc

    integer(ESMF_KIND_I)  :: rc
    character(32) :: time_string
    character(32) :: get_name, put_name
    character(32) :: get_model, put_model
    logical :: trans
    integer(kind=impi) :: get_master, put_master
    integer(ESMF_KIND_I8) :: xbuf(8)
    integer :: idx1, idx2
    integer :: regrid_id, ncopy
    logical :: is_msg
    integer :: verbose=1

    evrc = 0

    !--- Set parameters that are determined from the event array
    get_name   = trim(adjustl(event(event_id)%get_var))
    put_name   = trim(adjustl(event(event_id)%put_var))
    get_model  = event(event_id)%get_model
    put_model  = event(event_id)%put_model
    get_master = event(event_id)%get_master
    put_master = event(event_id)%put_master
    regrid_id  = event(event_id)%regrid_id
    ncopy      = event(event_id)%ncopy
    is_msg     = event(event_id)%is_msg

    if ( verbose > 1 ) then
      time_string = get_time_string(cpl_clock)
      write(stdout,'(a,i3,5a,i3)') "cpl_event ",event_id," at ",trim(time_string), &
        " :: ",trim(event(event_id)%action),'  copies = ',ncopy
      flush(stdout)
    endif

    !--- Process and return if this event is a special op
    if ( special_ops(event_id) ) return

    if ( .not. use_nemo ) then
      !--- Do not transfer any fields destined for the ocean
      !--- These fields will exist but are only meant to be written
      !--- to the coupler history file
      if ( trim(adjustl(get_model)) .eq. "cpl" .and. &
           trim(adjustl(put_model)) .eq. "ocn" ) then
        return
      endif
    endif

    !--- Set a timer for this event
    call wall_time(trim(event(event_id)%action), reset=.true.)

    !--- Perform the transfer operation ncopy times
    do idx1=1,ncopy
      if ( is_msg ) then
        !--- This is a message transfer
        if ( verbose > 10 ) then
          write(stdout,'(a,i3,a,i3,5a,3(i3,a))')"cpl_event ",event_id," copy ",idx1, &
            "  transfer_data(",trim(get_name),", ",trim(put_name),", ", &
            get_master,", ", put_master,", ",regrid_id,", xbuf)"
          flush(stdout)
        endif
        !--- For the time being use the name "MSG" for all message transfers
        !--- This is because the tag associated with MSG is hard coded into
        !--- the CanOM4 ocean and the agcm. The transfer will hang if the coupler
        !--- does not use this tag with its own mpi_send and mpi_recv
        !--- calls ("MSG" is associated with tag=900)
        !--- This implies that get_name is not necessarily "MSG"
        !---
        !--- Return a copy of the message buffer in xbuf
        xbuf(:) = 1
        trans = transfer_data("MSG", "MSG", get_master, put_master, &
                              regrid_id, xbuf=xbuf)
        select case ( trim(get_name) )
          case ('MSG_ocn')
            !--- This is a message from the ocean to the atm
            !--- xbuf(1) = 1 means continue, otherwise stop
            !--- xbuf(2) = coupler year
            !--- xbuf(3) = coupler day of the year   (1-365)
            !--- xbuf(4) = coupler second of the day (0-86399)

            if ( xbuf(1) /= 1 ) then
              !--- This is the signal from the ocean that it has finished
              !--- and when the atm gets this signal it will also stop
              !--- Therefore the coupler should stop
              !--- This needs to be rethought at some point but we stick with
              !--- the status quo for now
              write(stdout,'(a)')'execute_event: OCN signals DONE.'
              flush(stdout)
              !--- Tell the main program to exit TIME_LOOP
              evrc = 1
            endif

          case ('MSG_atm')
            !--- This is a message from the atm to the ocean
            !--- xbuf(1) = day of year
            !--- xbuf(2) = number of days since start of simulation (NDAYS)
            !--- xbuf(3) = present month (MONTH)
            !--- xbuf(4) = set to DONE if AGCM is at the end of a month
            !--- xbuf(5) = timestep (KSTART)
            !--- xbuf(6) = DELT
            !--- xbuf(7) = KOUNT
            write(stdout,'(a,8i12)')"execute_event: xbuf=",xbuf(1:8)
            flush(stdout)
            if ( transfer(xbuf(4),"XXXX") .eq. "DONE" ) then
              write(stdout,'(a)')'execute_event: ATM signals DONE.'
            endif
            flush(stdout)

          case ('MSG', 'MSG_ice')
            !--- These are valid message names

          case default
            write(stdout,'(2a)')'execute_event: ** WW ** Unknown message type ',trim(get_name)
            flush(stdout)

        end select

      else

        !--- This is a normal data transfer
        if ( verbose > 10 ) then
          write(stdout,'(a,i3,5a,3(i3,a))')"execute_event: ",idx1, &
            " transfer_data(",trim(get_name),", ",trim(put_name),", ", &
            get_master,", ", put_master,", ",regrid_id,")"
          flush(stdout)
        endif
        trans = transfer_data(trim(get_name), trim(put_name), get_master, put_master, &
                              regrid_id)

      endif
    enddo

    !--- Assign a time for this event
    call wall_time(trim(event(event_id)%action), verbose=0)

    flush(stdout)

  end subroutine execute_event

  function transfer_data(get_name, put_name, get_master, put_master, &
                         regrid_id, xbuf, dbg) result(success)
    implicit none

    !--- The return value is logical indicating whether or not transfer succeeded
    logical :: success

    !--- This is the name of the field that is received from get_master
    character(len=*), intent(in)   :: get_name

    !--- This is the name of the field that is sent to put_master
    character(len=*), intent(in)   :: put_name

    !--- get_master is the rank of the master task from which the data is received
    integer(kind=impi), intent(in) :: get_master

    !--- put_master is the rank of the master task to which the data is sent
    integer(kind=impi), intent(in) :: put_master

    !--- An integer flag to identify the type of regridding required (if any)
    integer, intent(in) :: regrid_id

    !--- The message buffer that was transferred will be returned to the caller
    integer(kind=8), intent(out), optional :: xbuf(:)

    !--- Debug level passed to (send|recv)_data_rec
    integer, intent(in), optional :: dbg

    !--- Local
    integer :: verbose=1
    character(len=32)  :: local_put_name
    integer :: ldbg, nwrds, gid, iu, nan_count
    type(cpl_vinfo_t) :: get_vinfo, put_vinfo
    logical :: is_msg, exists
    logical :: dump_send_and_recv_fields = .false.
    integer(kind=8) :: cpl_freq
    character(len=32) :: get_prog, put_prog
    character(len=4) :: vname
    real (kind=8) :: curr_avg
    real (kind=8), pointer :: data_ptr(:) => null()
    integer(kind=8), pointer :: ibuf_ptr(:) => null()
    success = .true.

    !--- Obtain information about the current variable
    !--- Note find_cpl_vinfo will abort if get_name is not valid
    get_vinfo = find_cpl_vinfo( name=trim(adjustl(get_name)) )
    put_vinfo = find_cpl_vinfo( name=trim(adjustl(put_name)) )

    !--- Go ahead with the transfer
    if ( present(dbg) ) then
      ldbg = dbg
    else
      ldbg = 1
    endif

    local_put_name = " "
    local_put_name = trim(put_name)

    !--- Do basic verification of input parameters and assign program names
    !--- for sending and receiving programs (used for diagnostic output only)
    get_prog = " "
    if ( get_master == cpl_master ) then
      get_prog = "CPL"
    else if ( get_master == atm_master ) then
      get_prog = "ATM"
    else if ( get_master == ocn_master ) then
      get_prog = "OCN"
    else if ( get_master == ice_master ) then
      get_prog = "ICE"
    else
      write(6,'(a,i8)')'transfer_data: Invalid get_master = ',get_master
      flush(6)
      call xit("transfer_data",-1)
    endif

    put_prog = " "
    if ( put_master == cpl_master ) then
      put_prog = "CPL"
    else if ( put_master == atm_master ) then
      put_prog = "ATM"
    else if ( put_master == ocn_master ) then
      put_prog = "OCN"
    else if ( put_master == ice_master ) then
      put_prog = "ICE"
    else
      write(6,'(a,i8)')'transfer_data: Invalid put_master = ',put_master
      flush(6)
      call xit("transfer_data",-2)
    endif

    if ( get_master == put_master ) then
      write(6,'(2a)')'transfer_data: Send and receive is from the same program ',trim(get_prog)
      flush(6)
      call xit("transfer_data",-3)
    endif

    if ( verbose > 10 ) then
      write(6,'(2a,2x,a,i8)')'transfer_data: get_name,put_name,freq ', &
                         trim(get_name), trim(put_name), get_vinfo%freq
      flush(6)
    endif

    !--- Determine whether or not the current transfer is a "msg" transfer
    is_msg = .false.
    if ( trim(adjustl(get_vinfo%grid)) .eq. "msg" ) is_msg = .true.

    if ( is_msg ) then
      !--- Handle MSG records separately from other records
      !--- Pass the message along unmodified but keep a copy of
      !--- the message in the coupler (in xbuf)

      if ( .not. present(xbuf) ) then
        write(6,'(a)')'transfer_data: xbuf is required for MSG records.'
        flush(6)
        call xit("transfer_data",-4)
      endif

      if ( get_master == cpl_master ) then
        !--- Assign xbuf and ibuf from data stored internal to the coupler
        if ( .true.) then
          !--- Hard code the message here for now
          ibuf(1) = transfer("GRID", 1_8)
          ibuf(2) = 0
          ibuf(3) = transfer(" MSG", 1_8)
          ibuf(4) = 1
          ibuf(5) = 8
          ibuf(6) = 1
          ibuf(7) = 0
          ibuf(8) = 1
          rbuf(:) = 1
          !--- and append it to storage
          call store_appendRecord(put_name, msg_gid, rbuf, ibuf, verbosity=cpl_verbosity)
        endif
        nwrds = store_readRecord(put_name, msg_gid, data_ptr, ibuf_ptr, idx=-1)
        !--- Retain a maximum of 2 records in the MSG list
        call store_ShiftRecord(put_name, msg_gid, max_size=2)
        if ( cpl_verbosity > 1 ) then
          call store_listRecord(put_name, msg_gid)
        endif
        if ( nwrds <= 1 ) then
          write(6,'(3a)')'transfer_data: Unable to read ',trim(put_name),' from storage.'
          call xit("transfer_data",-5)
        endif
        xbuf(1:nwrds) = data_ptr(1:nwrds)
        deallocate(data_ptr)
        ibuf(1:8) = ibuf_ptr(1:8)
        deallocate(ibuf_ptr)
        if ( verbose > 10 ) then
          write(6,'(4a)')"transfer_data: Read ",trim(put_name)," from storage: ", &
            trim(format_ibuf(ibuf))
          flush(6)
        endif
      else
        !--- Receive MSG as an integer array (xbuf) from get_master
        call recv_data_rec(xbuf, ibuf, get_master, trim(get_name), verbosity=cpl_verbosity)
        if ( get_master == atm_master ) then
          !--- This is a message from the atm
          !--- xbuf(1) = day of year
          !--- xbuf(2) = number of days since start of simulation (NDAYS)
          !--- xbuf(3) = present month (MONTH)
          !--- xbuf(4) = set to DONE if AGCM is at the end of a month
          !--- xbuf(5) = timestep (KSTART)
          !--- xbuf(6) = DELT
          !--- xbuf(7) = KOUNT
          !--- atm_kstartc and atm_kount2 are defined in com_cpl
          atm_kstartc = xbuf(5)
          atm_kount2  = xbuf(7)
          write(6,'(a,8i12)')"transfer_data: xbuf=",xbuf(1:8)
          flush(6)
          if ( transfer(xbuf(4),"XXXX") .eq. "DONE" ) then
            write(6,'(a)')'transfer_data: ATM signals DONE.'
          endif
          flush(6)
        endif
      endif

      if ( ldbg > 0 ) then
        write(6,'(5a,$)') '=== cpl_main: ',trim(get_name),' from ',trim(get_prog),' = '
        write(6,'(8i12)')xbuf(1:8)
        flush(6)
      endif

      if ( put_master == cpl_master ) then
        !--- Store xbuf and ibuf in coupler memory or on disk
        if ( verbose > 10 ) then
          write(6,'(2a)')"transfer_data: call store_appendRecord(name, xbuf, ibuf)  ibuf: ", &
              trim(format_ibuf(ibuf))
          flush(6)
        endif
        rbuf(:) = xbuf(:)
        call store_appendRecord(put_name, msg_gid, rbuf, ibuf, verbosity=cpl_verbosity)
        !--- Retain a maximum of 2 records in the MSG list
        call store_ShiftRecord(put_name, msg_gid, max_size=2)
        if ( cpl_verbosity > 1 ) then
          call store_listRecord(put_name, msg_gid)
        endif
      else
        !--- Send MSG as an integer array (xbuf) to put_master
        if ( verbose > 10 ) then
          write(6,'(2a,2x,3a)')"transfer_data: send to ", &
              trim(put_prog),trim(put_name),": ",trim(format_ibuf(ibuf))
          flush(6)
        endif
        call send_data_rec(xbuf, ibuf, put_master, trim(put_name), verbosity=cpl_verbosity)
      endif

    else

      if ( get_master == cpl_master ) then
        !--- Coupler sends data

        !--- Define the group ID for this variable
        if ( put_master == ocn_master ) then
          !--- coupler sends data to the ocean, assume this data is from the agcm
          gid = atm_gid
        else if ( put_master == atm_master ) then
          !--- coupler sends data to the agcm, assume this data is from the ocean
          gid = ocn_gid
        else
          write(6,*)"transfer_data: Invalid put_master for reading ",trim(put_name)
          call xit("transfer_data",-6)
        endif
        !--- Reset the group ID for certain variables
        gid = filter_group_ID(put_name, gid)

        !--- Assign wrk and ibuf from data stored internal to the coupler
        nwrds = store_readRecord(put_name, gid, data_ptr, ibuf_ptr, idx=-1)
        if ( nwrds <= 1 ) then
          write(6,'(3a)')'transfer_data: Unable to read ',trim(put_name),' from storage.'
          call xit("transfer_data",-6)
        endif
        wrk(1:nwrds) = data_ptr(1:nwrds)
        deallocate(data_ptr)
        ibuf(1:8) = ibuf_ptr(1:8)
        deallocate(ibuf_ptr)
        if ( verbose > 10 ) then
          write(6,'(4a)')"transfer_data: Read ",trim(put_name)," from storage: ", &
            trim(format_ibuf(ibuf))
          flush(6)
        endif
      else
        !--- Receive data from the program associated with get_master
        if ( verbose > 10 ) then
          write(6,'(4a)')"transfer_data: Receiving ",trim(get_name)," from ",trim(get_prog)
          flush(6)
        endif
        call recv_data_rec(wrk, ibuf, get_master, trim(get_name), verbosity=cpl_verbosity)

        if ( dump_send_and_recv_fields ) then
          !--- Dump the field to a disk file immediately after recieving (use for debugging)
          strng = " "
          write(strng,'(3a)')trim(get_name),"_recv_from_",trim(get_prog)
          nwrds = put_vinfo%size
!          call dump_farray(trim(strng),wrk(1:nwrds),idx=cpl_elapsed_time_secs)
        endif

        nwrds = put_vinfo%size
        nan_count = count( wrk(1:nwrds) /= wrk(1:nwrds) )
        if ( nan_count > 0 ) then
          write(6,*)"transfer_data: CPL receiving ",trim(get_name)," from ",trim(get_prog), &
                    "  found ",nan_count," Nans"
          flush(6)
          call xit("transfer_data",-90)
        endif

      endif

      if ( ibuf(3) < 10000 ) then
        !--- Assume that the sending program has written a non-character value
        !--- in ibuf3 (e.g. the atm will do this in some cases)
        !--- Insert the first 4 chars of the variable name as determined from
        !--- the coupler name in get_name
        ibuf(3) = transfer(get_vinfo%ccc_name(1:4), 1_8)
      endif

      if ( write_dbg_output ) then
        !--- Always force a packing density of 1
        ibuf(8) = 1
        open(iudbg,file=trim(dbg_output_name),form='unformatted',position='append')
        write(6,'(4a)')'Write to ',trim(dbg_output_name),': ',trim(format_ibuf(ibuf))
        call putfld2(iudbg,wrk,ibuf,maxx)
        close(iudbg)
      endif

      if ( regrid_id > 0 ) then
        !--- This field needs to be interpolated before being passed along
        write(6,'(3a,i3)')'transfer_data: ',trim(get_name),' regrid_id = ',regrid_id
        write(6,'(2a)')'transfer_data: regrid ibuf in  ',trim(format_ibuf(ibuf))

!dbg use tmp arrays and reset put_name until this is working
        tmp_wrk = wrk
        tmp_ibuf = ibuf
        local_put_name = get_name
!dbg use tmp arrays and reset put_name until this is working

        if ( .true. ) then
          open(iudbg,file=trim(dbg_output_name),form='unformatted',position='append')
          write(6,'(4a)')'Write to ',trim(dbg_output_name),': ',trim(format_ibuf(ibuf))
          tmp_ibuf(8) = 1
          call putfld2(iudbg,tmp_wrk,tmp_ibuf,maxx)
          close(iudbg)
        endif

        call regrid_field(regrid_id, get_vinfo%olap, put_vinfo%olap, tmp_wrk, verbosity = cpl_verbosity)
        tmp_ibuf(5) = put_vinfo%nlon + put_vinfo%olap
        tmp_ibuf(6) = put_vinfo%nlat
        write(6,'(2a)')'transfer_data: regrid ibuf out ',trim( format_ibuf(tmp_ibuf) )

        if ( .true. ) then
          open(iudbg,file=trim(dbg_output_name),form='unformatted',position='append')
          write(vname,'(i4.4)')regrid_id
          tmp_ibuf(3) = transfer(vname(1:4),1)
          tmp_ibuf(8) = 1
          write(6,'(4a)')'Write to ',trim(dbg_output_name),': ',trim(format_ibuf(tmp_ibuf))
          call putfld2(iudbg,tmp_wrk,tmp_ibuf,maxx)
          close(iudbg)
        endif

      else
        if ( trim(adjustl(get_name)) .ne. trim(adjustl(put_name)) ) then
          write(6,'(a)')"transfer_data: ** WW ** No regrid done but get_name and put_name differ."
          write(6,'(2a)')"transfer_data: ** WW ** get_name is ",trim(get_name)
          write(6,'(2a)')"transfer_data: ** WW ** put_name is ",trim(put_name)
          flush(6)
          !xxx call xit("transfer_data",-3)
        endif
      endif

      !--- NOTE: If regrid_field was called above then it will have redefined the wrk array
      if ( put_master == cpl_master ) then
        !--- Coupler receives data
        !--- Define the group ID for this variable
        if ( get_master == ocn_master ) then
          !--- Coupler receives data from the ocean
          gid = ocn_gid
        else if ( get_master == atm_master ) then
          !--- Coupler receives data from the agcm
          gid = atm_gid
        else
          write(6,*)"transfer_data: Invalid get_master for reading ",trim(local_put_name)
          call xit("transfer_data",-6)
        endif
        !--- Reset the group ID for certain variables
        gid = filter_group_ID(local_put_name, gid)
        if ( verbose > 10 ) then
          write(6,'(2a)')"transfer_data: call store_appendRecord(name, wrk, ibuf)  ibuf: ", &
              trim(format_ibuf(ibuf))
          flush(6)
        endif
        !--- Store wrk and ibuf in coupler memory or on disk
        call store_appendRecord(local_put_name, gid, wrk, ibuf, verbosity=cpl_verbosity)
        if ( cpl_verbosity > 1 ) then
          call store_listRecord(local_put_name, gid)
        endif

      else
        !--- Send data to the program associated with put_master
        if ( verbose > 10 ) then
          write(6,'(2a,2x,3a)')"transfer_data: send to ", &
              trim(put_prog),trim(local_put_name),": ",trim(format_ibuf(ibuf))
          flush(6)
        endif

        if ( dump_send_and_recv_fields ) then
          !--- Dump the field to a disk file immediately before sending (use for debugging)
          strng = " "
          write(strng,'(3a)')trim(local_put_name),"_sent_to_",trim(put_prog)
          nwrds = put_vinfo%size
!          call dump_farray(trim(strng),wrk(1:nwrds),idx=cpl_elapsed_time_secs)
        endif

        nwrds = put_vinfo%size
        nan_count = count( wrk(1:nwrds) /= wrk(1:nwrds) )
        if ( nan_count > 0 ) then
          write(6,*)"transfer_data: CPL sending ",trim(local_put_name)," to ",trim(put_prog), &
                    "  found ",nan_count," Nans"
          flush(6)
          call xit("transfer_data",-91)
        endif

        call send_data_rec(wrk, ibuf, put_master, trim(local_put_name), verbosity=cpl_verbosity)
      endif
    endif

    if ( verbose > 10 ) then
      write(6,'(3a,i8)')'transfer_data: Transferred ', &
                         trim(local_put_name),"  freq=",get_vinfo%freq
      flush(6)
    endif

  end function transfer_data

  subroutine secs2ymd(secs, ymd_hms)
    !--- Determine year, mon, day, hour, min, sec from total seconds
    !--- assuming a 365 day calander

    integer(kind=8) :: secs
    integer :: ymd_hms(6)

    !--- Local
    integer(kind=8), parameter :: sec_per_year = 31536000
    integer(kind=8), parameter :: sec_per_day  =    86400
    integer(kind=8), parameter :: sec_per_hour =     3600
    integer(kind=8), parameter :: sec_per_min  =       60
    integer(kind=8), parameter :: one = 1

    integer(kind=8) :: dt, doy, part_secs
    integer(kind=8) :: year, mon, day, hour, min, sec
    integer :: idx
    integer :: verbose = 0

    !--- number of days since Jan 1 0:0:0 to the start of each month
    integer(kind=8), save, dimension(12) :: som_day = &
      (/ 0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334 /)

    !--- number of days since Jan 1 0:0:0 to the end of each month
    integer(kind=8), save, dimension(12) :: eom_day = &
      (/ 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334, 365 /)

    year = secs/sec_per_year

    !--- Set part_secs to the number of seconds in the last partial year
    part_secs = mod(secs, sec_per_year)

    !--- current day of the year, as int
    doy = one + part_secs/sec_per_day

    mon=0
    do idx=1,12
      if (doy.le.eom_day(idx)) then
        mon=idx
        exit
      endif
    enddo
    if (mon.lt.1 .or. mon.gt.12) then
      write(6,'(a)')'secs2ymd: Unable to determine month.'
      call xit("secs2ymd",-1)
    endif

    !--- Determine day of the current month as int
    day = doy - som_day(mon)

    !--- Set dt to the number of seconds in the last partial day
    !--- and the determine partial H,M,S for this day
    dt = mod(part_secs, sec_per_day)
    hour = dt/sec_per_hour
    min  = (dt - hour*sec_per_hour)/sec_per_min
    sec  = dt - hour*sec_per_hour - min*sec_per_min

    !--- Assign the output array
    ymd_hms(1) = year
    ymd_hms(2) = mon
    ymd_hms(3) = day
    ymd_hms(4) = hour
    ymd_hms(5) = min
    ymd_hms(6) = sec

    if (verbose > 1) then
      write(6,'(a,i14,a,i4,5(a,i2.2))') "secs2ymd:  secs=",secs, &
        "   ",year,"-",mon,"-",day," ",hour,":",min,":",sec
    endif
  end subroutine secs2ymd

end module cpl_main_mod
