module restart
  !--- Restart related procedures for CanCPL

  use com_cpl
  use ccc_esmf
  use ccc_netcdf
  use store
  use ccc_io

  implicit none

  private
  public :: restart_read
  public :: restart_write
  public :: cpl_rs_var_name_atm
  public :: cpl_rs_var_name_ocn

  character(len=256), public :: rs_file_in  = " "
  character(len=256), public :: rs_file_out = " "

  !--- Define the list of variable to be saved in the restart file
  !--- Pad all initialized character variables with blanks to avoid a quirk of certain
  !--- compilers (e.g. xlf) wherein all initialized elements of a character array are
  !--- truncated to the length of the first element in the array

  !--- Variables on the ATM grid
  integer, save :: nvar_atm = 0
  character(32), pointer, save :: cpl_rs_var_name_atm(:) => null()
  integer, pointer, save       :: cpl_rs_var_gid_atm(:)  => null()

  !--- Variables on the OCN grid
  integer, save :: nvar_ocn = 0
  character(32), pointer, save :: cpl_rs_var_name_ocn(:) => null()
  integer, pointer, save       :: cpl_rs_var_gid_ocn(:)  => null()

  character(len=256) :: strng = " "

  !> Define all variable info needed for restart
  type restart_var_info
    character(32)   :: var_name         = ""
    integer         :: group_id         = -1 ! identifier to say what component this var originated from (used in storage)
    character(16)   :: short_grid_name  = "" ! short grid name (atm, atm_yin, atm_yang, ocn)
  end type restart_var_info

  contains

    subroutine determine_restart_vars(restart_vars, uniq_short_grid_names)
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        !
        !   Determine variables that are expected within
        !       the restart, along with the grid they live on
        !       and what group they belong to.
        !
        !   This information is determined by inspecting the transfer
        !       events array, and looking at the variable info stored
        !       in the central cpl_var_list.
        !
        !   Notes:
        !       - the short grid name is used so we can access the grid id later and
        !           get the dimensions for it
        !       - the group id is used to accesses the storage space
        !       - the PREVIOUS way this was done, in the old restart_init,
        !           it would do a bunch of work to make sure there weren't
        !           duplicate variables in the determined list.. Im not sure
        !           this complexity is necessary, so I avoid it here
        !       - assess the use of the group id variable... its not clear why its
        !           necessary
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        implicit none

        ! INPUTS
        type(restart_var_info), allocatable, dimension(:), intent(out) :: restart_vars
        character(len=16),      allocatable, dimension(:), intent(out) :: uniq_short_grid_names

        ! LOCAL
        integer :: i, j, group_id
        integer :: num_restart_vars, num_unique_grids
        logical :: short_grid_name_used
        character(len=16) :: short_grid_name
        character(:), allocatable :: method
        type(restart_var_info), dimension(100) :: tmp_restart_vars          ! work space to hold var info as we inspect the events
        character(len=16), dimension(10)       :: tmp_uniq_short_grid_names ! work space to hold short grid names 
        type(cpl_vinfo_t) :: tmp_var_info

        method = "determine_restart_vars"
        tmp_uniq_short_grid_names(:) = ""

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Determine number of restart vars necessary and their group ids and home grids
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        num_restart_vars = 0
        num_unique_grids = 0
        do i = 1, nevents
            ! skip msg events
            if ( event(i)%is_msg ) then
                cycle
            endif

            num_restart_vars = num_restart_vars + 1
            tmp_restart_vars(num_restart_vars)%var_name = trim(adjustl(event(i)%put_var))

            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            ! figure out the group id for this variable
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            ! NOTE: in the restart_init routine there was some odd filtering done on the group ids, via
            !   filter_group_ID.. This is skipped for now as its not clear this is necessary.
            select case ( trim(adjustl(event(i)%put_model)) )
                case ( "ocn" )
                    ! going to the ocn, assumed to come from the atmosphere
                    group_id = atm_gid
                case ( "atm" )
                    ! going to atm, assumed to come from ocn
                    group_id = ocn_gid
                case ( "cpl" )
                    ! check where the data is coming from
                    select case ( trim(adjustl(event(i)%get_model)) )
                        case ( "ocn" )
                            group_id = ocn_gid
                        case ( "atm" )
                            group_id = atm_gid
                        case default
                            write(stderr,*) method, ": unexpected get_model! --> ", trim(adjustl(event(i)%get_model)), " <--"
                            write(stderr,*) "   unable to determine group id"
                            call err_exit(method,-1)
                    end select
                case default
                    write(stderr,*) method, ": unexpected put_model! --> ", trim(adjustl(event(i)%put_model)), " <--"
                    write(stderr,*) "   unable to determine group id"
                    call err_exit(method,-1)
            end select
            tmp_restart_vars(num_restart_vars)%group_id = group_id

            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            ! figure out the grid id for associated with this variable
            !   (i.e: what grid it lives on)
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            tmp_var_info = find_cpl_vinfo( name = tmp_restart_vars(num_restart_vars)%var_name )
            short_grid_name = tmp_var_info%grid
            tmp_restart_vars(num_restart_vars)%short_grid_name = short_grid_name

            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            ! store short grid name if it hasn't been used
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            short_grid_name_used = .false.
            do j = 1, size(tmp_uniq_short_grid_names)
                if ( trim(adjustl(short_grid_name)) == trim(adjustl(tmp_uniq_short_grid_names(j))) ) then
                    short_grid_name_used = .true.
                    exit
                end if
            end do
            if ( .not. short_grid_name_used ) then
                num_unique_grids = num_unique_grids + 1
                tmp_uniq_short_grid_names(num_unique_grids) = short_grid_name
            end if
        end do

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Store info in appropriately sized arrays
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        allocate(restart_vars(num_restart_vars), uniq_short_grid_names(num_unique_grids))
        write(stdout,*) method, " found ", num_restart_vars, "necessary restart variables"
        write(stdout,*) "   on different", num_unique_grids, " grids"
        do i = 1, num_restart_vars
            restart_vars(i)%var_name         = tmp_restart_vars(i)%var_name
            restart_vars(i)%group_id         = tmp_restart_vars(i)%group_id
            restart_vars(i)%short_grid_name  = tmp_restart_vars(i)%short_grid_name
        end do
        do i = 1, num_unique_grids
            uniq_short_grid_names(i) = tmp_uniq_short_grid_names(i)
        end do
    end subroutine determine_restart_vars

    !***************************************************************************
    !--- Initialize cpl_rs_var_name_atm and cpl_rs_var_name_ocn
    !***************************************************************************
    subroutine restart_init()
      integer :: idx1, idx2, idx3, verbose=1
      character(32) :: tmp_names(200)
      integer :: tmp_gids(200), gid
      logical :: found

      if (nvar_ocn == 0) then
        !--- Define the list of variables on the ocn grid

        if ( .not. associated(event) ) then
          write(6,*)"restart_init: event is not defined."
          write(6,*)"    You must define cpl_rs_var_name_atm and cpl_rs_var_name_ocn manually."
          call xit("restart_init",-1)
        endif

        !--- Initialize a temporary list
        tmp_names(:) = " "
        tmp_gids(:) = 0

        !--- Extract ocn variable names from the event list
        do idx1=1,nevents
          if ( event(idx1)%is_msg ) then
            !--- Ignore message variables
            cycle
          endif

          !--- Count the number of variables to be sent to or received from the ocean
          !--- and populate tmp_names with their names
          if ( trim(adjustl(event(idx1)%put_model)) .eq. "ocn" .or. &
               trim(adjustl(event(idx1)%get_model)) .eq. "ocn" ) then
            if ( nvar_ocn == 0 ) then
              nvar_ocn = nvar_ocn + 1
              tmp_names(nvar_ocn) = trim(adjustl(event(idx1)%put_var))
              if ( trim(adjustl(event(idx1)%put_model)) .eq. "ocn" ) then
                !--- Sending data to ocean, assume data comes from the atm model
                tmp_gids(nvar_ocn) = atm_gid
              else
                !--- Sending data from the ocean
                tmp_gids(nvar_ocn) = ocn_gid
              endif
              !--- Reset the group ID for certain variables
              gid = tmp_gids(nvar_ocn)
              tmp_gids(nvar_ocn) = filter_group_ID(event(idx1)%put_var, gid)
            else
              !--- Make sure there are no duplicate names
              found = .false.
              do idx2=1,nvar_ocn
                if ( trim(adjustl(event(idx1)%put_var)) .eq. &
                     trim(adjustl(tmp_names(idx2))) ) then
                  !--- This is a duplicate variable name
                  found = .true.
                  exit
                endif
              enddo
              if ( .not. found ) then
                nvar_ocn = nvar_ocn + 1
                tmp_names(nvar_ocn) = trim(adjustl(event(idx1)%put_var))
                if ( trim(adjustl(event(idx1)%put_model)) .eq. "ocn" ) then
                  !--- Sending data to ocean, assume data comes from the atm model
                  tmp_gids(nvar_ocn) = atm_gid
                else
                  !--- Sending data from the ocean
                  tmp_gids(nvar_ocn) = ocn_gid
                endif
                !--- Reset the group ID for certain variables
                gid = tmp_gids(nvar_ocn)
                tmp_gids(nvar_ocn) = filter_group_ID(event(idx1)%put_var, gid)
              endif
            endif
          endif
        enddo

        if ( nvar_ocn > 0 ) then
          !--- Allocate and assign cpl_rs_var_name_ocn
          allocate( cpl_rs_var_name_ocn(nvar_ocn) )
          cpl_rs_var_name_ocn(1:nvar_ocn) = tmp_names(1:nvar_ocn)
          allocate( cpl_rs_var_gid_ocn(nvar_ocn) )
          cpl_rs_var_gid_ocn(1:nvar_ocn) = tmp_gids(1:nvar_ocn)
        else
          !--- Set nvar_ocn to -1 to indicate that there are no ocn variables
          !--- to be added to the restart file
          nvar_ocn = -1
        endif

        if ( verbose > 0 ) then
          write(6,'(a,i3)')'restart_init: nvar_ocn = ',nvar_ocn
          if ( nvar_ocn > 0 ) write(6,'(8(2x,a12," gid=",i2))') &
             (cpl_rs_var_name_ocn(idx1),cpl_rs_var_gid_ocn(idx1),idx1=1,nvar_ocn)
          flush(6)
        endif

      endif

      if (nvar_atm == 0) then
        !--- Define the list of variables on the atm grid

        if ( .not. associated(event) ) then
          write(6,*)"restart_init: event is not defined."
          write(6,*)"    You must define cpl_rs_var_name_atm and cpl_rs_var_name_atm manually."
          call xit("restart_init",-1)
        endif

        !--- Initialize a temporary list
        tmp_names(:) = " "
        tmp_gids(:) = 0

        !--- Extract atm variable names from the event list
        do idx1=1,nevents
          if ( event(idx1)%is_msg ) then
            !--- Ignore message variables
            cycle
          endif

          !--- Count the number of variables to be sent to or received from the atm
          !--- and populate tmp_names with their names
          if ( trim(adjustl(event(idx1)%put_model)) .eq. "atm" .or. &
               trim(adjustl(event(idx1)%get_model)) .eq. "atm" ) then
            if ( nvar_atm == 0 ) then
              nvar_atm = nvar_atm + 1
              tmp_names(nvar_atm) = trim(adjustl(event(idx1)%put_var))
              !--- Determine the group ID associated with this variable
              if ( trim(adjustl(event(idx1)%put_model)) .eq. "atm" ) then
                !--- Sending data to agcm, assume data comes from the ocean model
                tmp_gids(nvar_atm) = ocn_gid
              else
                !--- Sending data from the agcm
                tmp_gids(nvar_atm) = atm_gid
              endif
              !--- Reset the group ID for certain variables
              gid = tmp_gids(nvar_atm)
              tmp_gids(nvar_atm) = filter_group_ID(event(idx1)%put_var, gid)
            else
              !--- Make sure there are no duplicate names
              found = .false.
              do idx2=1,nvar_atm
                if ( trim(adjustl(event(idx1)%put_var)) .eq. &
                     trim(adjustl(tmp_names(idx2))) ) then
                  !--- This is a duplicate variable name
                  found = .true.
                  exit
                endif
              enddo
              if ( .not. found ) then
                nvar_atm = nvar_atm + 1
                tmp_names(nvar_atm) = trim(adjustl(event(idx1)%put_var))
                !--- Determine the group ID associated with this variable
                if ( trim(adjustl(event(idx1)%put_model)) .eq. "atm" ) then
                  !--- Sending data to agcm, assume data comes from the ocean model
                  tmp_gids(nvar_atm) = ocn_gid
                else
                  !--- Sending data from the agcm
                  tmp_gids(nvar_atm) = atm_gid
                endif
                !--- Reset the group ID for certain variables
                gid = tmp_gids(nvar_atm)
                tmp_gids(nvar_atm) = filter_group_ID(event(idx1)%put_var, gid)
              endif
            endif
          endif
        enddo

        if ( nvar_atm > 0 ) then
          !--- Allocate and assign cpl_rs_var_name_atm
          allocate( cpl_rs_var_name_atm(nvar_atm) )
          cpl_rs_var_name_atm(1:nvar_atm) = tmp_names(1:nvar_atm)
          allocate( cpl_rs_var_gid_atm(nvar_atm) )
          cpl_rs_var_gid_atm(1:nvar_atm) = tmp_gids(1:nvar_atm)
        else
          !--- Set nvar_atm to -1 to indicate that there are no atm variables
          !--- to be added to the restart file
          nvar_atm = -1
        endif

        if ( verbose > 0 ) then
          write(6,'(a,i3)')'restart_init: nvar_atm = ',nvar_atm
          if ( nvar_atm > 0 ) write(6,'(8(2x,a12," gid=",i2))') &
             (cpl_rs_var_name_atm(idx1),cpl_rs_var_gid_atm(idx1),idx1=1,nvar_atm)
          flush(6)
        endif

      endif

    end subroutine restart_init

    !***************************************************************************
    !--- Read a CanCPL restart file
    !***************************************************************************
    subroutine restart_read(rs_file, time_string, init)
      character(*), intent(in) :: rs_file
      character(*), intent(out) :: time_string
      integer, intent(in), optional :: init

      !--- Local
      integer(kind=4) :: rs_fid, ncstat, vid
      integer :: idx1, nwrds, gid
      integer :: local_init
      logical :: found
      character(32) :: var_name
      real(kind=8), pointer :: vals(:) => null()
      real(kind=8), pointer :: vals2d(:,:) => null()

      !--- Determine if restart values are initialized internally (and if so, how)
      !--- or read from the restart file
      if ( present(init) ) then
        !--- Set a flag to indicate the type of initialization
        local_init = init
      else
        !--- The default is to read from the restart file
        local_init = 0
      endif

      !--- Ensure the list of restart variables is defined
      call restart_init()

      !--- Open the restart file for reading
      ncstat = nf90_open(rs_file, NF90_NOWRITE, rs_fid)
      call nc_error_handler(rs_fid, ncstat, 1, "Attempting to read restart file "//trim(rs_file))

      !--- Read the global attribute restart_time into time_string
      strng = " "
      ncstat = nf90_get_att(rs_fid, NF90_GLOBAL, "restart_time", strng)
      call nc_error_handler(rs_fid, ncstat, 2, "reading global attribute restart_time")
      time_string = " "
      time_string = trim(strng)

      if ( nvar_atm > 0 ) then
        !--- Allocate space for 1D and 2D versions of a variable on the ATM grid
        allocate( vals(nlon_a_with_olap*nlat_a) )
        allocate( vals2d(nlon_a_with_olap,nlat_a) )

        !--- The total number of words in any ATM restart field
        nwrds = nlon_a_with_olap*nlat_a

        !--- Read all restart variables that are on the ATM grid
        do idx1=1,size(cpl_rs_var_name_atm)
          var_name = " "
          var_name = trim(cpl_rs_var_name_atm(idx1))
          gid = cpl_rs_var_gid_atm(idx1)

          !--- Read the current variable from a NEMO restart file, if possible
          !--- For certain variables on the ATM grid, read_nemo_restart will read a
          !--- corresponding NEMO variable and interpolate it onto the ATM grid
          call read_nemo_restart(var_name, gid, found)

          !--- If the NEMO restart file was present and the variable was found in it
          !--- then ignore the remainder of this loop
          if ( found ) cycle

          !--- Read the current variable from the coupler restart file
          ncstat =  nf90_inq_varid(rs_fid, trim(cpl_rs_var_name_atm(idx1)), vid)
          if (ncstat /= NF90_NOERR) then
            !--- The current variable does not exists in the restart file
            if ( cpl_rs_abort_if_missing_field ) then
              write(6,*)"restart_read: The variable ",trim(cpl_rs_var_name_atm(idx1)), &
                " is missing from the coupler restart file."
              call xit("restart_read",-1)
            endif
            call restart_get_initial_values(var_name, nlon_a_with_olap, nlat_a, vals2d)
            !--- Copy the values read from the netcdf file to a 1d array
            vals(1:nwrds) = reshape( vals2d(1:nlon_a_with_olap,1:nlat_a), (/ nwrds /) )
            write(6,*)"restart_read: ",trim(cpl_rs_var_name_atm(idx1)), &
                " is not in the coupler restart file. Inserting default values."
          else
            !--- The variable exists so read it
            ncstat = nf90_get_var(rs_fid, vid, vals2d)
            call nc_error_handler(rs_fid, ncstat, 3)

            !--- Copy the values read from the netcdf file to a 1d array
            vals(1:nwrds) = reshape( vals2d(1:nlon_a_with_olap,1:nlat_a), (/ nwrds /) )
          endif

          !!!!!!!!!!!!! The AGCM will die without this !!!!!!!!!!!!!!
          !--- The AGCM will die, typically via xit(-1) from PHYSICI
          !--- The zero values in GT cause a problem in SFCPROC when
          !--- it does its convoluted tiled surface temp calculation.
          !--- The problem arises in OIFPRP10 when it divides by the
          !--- internally calculated GTGAT (gathered from GTROT)
          !--- and the GTGAT array contains zeros, resulting in NaNs.
          if ( trim(adjustl(var_name)) .eq. "GT_atm" ) then
            where( vals < 10.0 ) vals = 273.15
          endif
          !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

          !--- Add this field to internal storage
          call store_AppendRecord(cpl_rs_var_name_atm(idx1), cpl_rs_var_gid_atm(idx1), &
                                  vals, create=.true.)

        enddo
        if ( associated(vals)   ) deallocate( vals )
        if ( associated(vals2d) ) deallocate( vals2d )
      endif

      if ( nvar_ocn > 0 ) then
        !--- Allocate space for 1D and 2D versions of a variable on the OCN grid
        allocate( vals(nlon_o_with_olap*nlat_o) )
        allocate( vals2d(nlon_o_with_olap,nlat_o) )

        !--- The total number of words in any OCN restart field
        nwrds = nlon_o_with_olap*nlat_o

        !--- Read all restart variables that are on the OCN grid
        do idx1=1,size(cpl_rs_var_name_ocn)
          var_name = " "
          var_name = trim(cpl_rs_var_name_ocn(idx1))
          gid = cpl_rs_var_gid_ocn(idx1)

          !--- Read the current variable from a NEMO restart file, if possible
          call read_nemo_restart(var_name, gid, found)

          !--- If the NEMO restart file was present and the variable was found in it
          !--- then ignore the remainder of this loop
          if ( found ) cycle

          !--- Read the current variable from the restart file
          ncstat =  nf90_inq_varid(rs_fid, trim(cpl_rs_var_name_ocn(idx1)), vid)
          if (ncstat /= NF90_NOERR) then
            !--- The current variable does not exists in the restart file
            if ( cpl_rs_abort_if_missing_field ) then
              write(6,*)"restart_read: The variable ",trim(cpl_rs_var_name_ocn(idx1)), &
                " is missing from the coupler restart file."
              call xit("restart_read",-1)
            endif
            call restart_get_initial_values(var_name, nlon_o_with_olap, nlat_o, vals2d)
            !--- Copy the values read from the netcdf file to a 1d array
            vals(1:nwrds) = reshape( vals2d(1:nlon_o_with_olap,1:nlat_o), (/ nwrds /) )
            write(6,*)"restart_read: ",trim(cpl_rs_var_name_ocn(idx1)), &
                " is not in the coupler restart file. Inserting default values."
          else
            !--- The variable exists so read it
            ncstat = nf90_get_var(rs_fid, vid, vals2d)
            call nc_error_handler(rs_fid, ncstat, 3)

            !--- Copy the values read from the netcdf file to a 1d array
            vals(1:nwrds) = reshape( vals2d(1:nlon_o_with_olap,1:nlat_o), (/ nwrds /) )
          endif

          !--- Add this field to internal storage
          call store_AppendRecord(cpl_rs_var_name_ocn(idx1), cpl_rs_var_gid_ocn(idx1), &
                                  vals, create=.true.)

        enddo
        if ( associated(vals)   ) deallocate( vals )
        if ( associated(vals2d) ) deallocate( vals2d )
      endif

      !--- Close the netcdf file
      ncstat = nf90_close(rs_fid)
      call nc_error_handler(rs_fid, ncstat, 99)

    end subroutine restart_read

    !***************************************************************************
    !--- Write a CanCPL restart file
    !***************************************************************************
    subroutine restart_write(rs_file, time_string, initial)

        !~~~~~~~~~~~~~~
        ! INPUTS/OUPUTS
        !~~~~~~~~~~~~~~
        character(*), intent(in) :: rs_file
        character(*), intent(in) :: time_string
        logical, intent(in), optional :: initial

        !~~~~~~~
        ! Local
        !~~~~~~~
        integer(kind=4) :: rs_fid, ncstat, var_id
        integer :: i, j, nwrds
        integer :: nlat, nlon, olap
        integer :: error_num = 1
        type(cpl_vinfo_t) :: tmp_vinfo
        character(32)     :: var_name
        character(128)    :: cs_file
        logical           :: write_initial_values
        character(:), allocatable :: method

        ! Arrays to store information about what should be in the restart
        character(16),          allocatable, dimension(:) :: uniq_short_grid_names
        type(restart_var_info), allocatable, dimension(:) :: restart_vars
        integer :: num_restart_vars = 0
        integer :: num_uniq_grids = 0

        ! Space for data that is read from storage and written to the restart
        real(kind=8), pointer,     dimension(:)   :: vals(:) ! ... needs to be a pointer to work with store_readRecord's assumption
        real(kind=8), allocatable, dimension(:,:) :: vals2d(:,:)
        integer(kind=8) :: time_out

        method = "restart_write"

        ! Are we writing initialized values?
        if ( present(initial) ) then
            write_initial_values = initial
        else
            write_initial_values = .false.
        endif

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Initialize restart file, with all the necessary vars defined (determined from the
        !     transfer events list) and return the variable list
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        call restart_create(rs_file = rs_file, rs_fid = rs_fid, time_string = time_string,  &
                                restart_vars = restart_vars,                                &
                                uniq_short_grid_names = uniq_short_grid_names)
        num_restart_vars = size(restart_vars)
        num_uniq_grids   = size(uniq_short_grid_names)
        if (( num_restart_vars == 0 ) .or. ( num_uniq_grids == 0 )) then
            write(stderr,*) method, " Failed to identify any restart vars or grids from the coupler transfer events!"
            call err_exit(method, -1)
        end if

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Loop over all variables and write values to the restart, loading
        !   initial values if desired
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        do i = 1, num_restart_vars
            ! figure out the expected size of this variable
            tmp_vinfo = find_cpl_vinfo(name = trim(restart_vars(i)%var_name))
            nlat = tmp_vinfo%nlat
            nlon = tmp_vinfo%nlon
            olap = tmp_vinfo%olap

            ! make sure we have the appropriate size for the storage space and 0 it out
            if ( allocated(vals2d) ) then
                if ( size(vals2d) /= (nlon+olap)*nlat ) then
                    ! previous use of workspace for for a different grid, reallocate
                    deallocate(vals2d)
                    allocate(vals2d( nlon+olap, nlat ))
                endif
            else
                allocate(vals2d( nlon+olap, nlat ))
            end if
            vals2d(:,:) = 0

            ! get values
            !-----------
            if ( write_initial_values ) then
                ! get initialized values
                call restart_get_initial_values(restart_vars(i)%var_name, (nlon+olap), nlat, vals2d)
            else
                ! pull the most recent record for this var
                nwrds = store_readRecord(restart_vars(i)%var_name, restart_vars(i)%group_id, vals, &
                                            idx=-1, time_out=time_out)

                ! make sure we get the right size of data
                if ( nwrds /= (nlon+olap)*nlat ) then
                    write(stderr,*) method, " Size mismatch when reading ", trim(restart_vars(i)%var_name)
                    write(stderr,*) "   from storage! Expected ", (nlon+olap)*nlat, " but found", nwrds
                    call err_exit(method, -2)
                end if

                ! store retrieved 1d values into 2d array
                vals2d(:,:) = reshape( vals(1:nwrds), (/nlon+olap, nlat/))
            end if

            ! write values
            !-------------
            ! get the variable id
            ncstat = nf90_inq_varid(rs_fid, trim(restart_vars(i)%var_name), var_id)
            call nc_error_handler(rs_fid, ncstat, error_num, "finding "//trim(restart_vars(i)%var_name)//" in restart")
            error_num = error_num+1

            ! write it!
            ncstat = nf90_put_var(rs_fid, var_id, vals2d)
            call nc_error_handler(rs_fid, ncstat, error_num, "writing "//trim(restart_vars(i)%var_name)//" in restart")
        end do

        ! Clean up
        if (allocated(vals2d)) deallocate(vals2d)
        if (associated(vals))  deallocate(vals)

        ! Close the restart file
        ncstat = nf90_close(rs_fid)
        call nc_error_handler(rs_fid, ncstat, 99)

    end subroutine restart_write

    !***************************************************************************
    !--- Assign initial values to a restart field, given its name
    !***************************************************************************
    subroutine restart_get_initial_values(vname, nx, ny, vals)
      character(*), intent(in)    :: vname
      integer(kind=4), intent(in) :: nx, ny
      real(kind=8), intent(inout) :: vals(nx,ny)

      !--- Local
      integer :: nwrds
      real(kind=8), pointer :: vals1d(:) => null()

      select case (trim(adjustl(vname)))
        case ("GT_atm")
          !--- Ground temperature
          vals(:,:) = 0.0

        case ("GC_atm")
          !--- Ground cover mask
          vals(:,:) = 0.0

        case ("SIC_atm")
          !--- Sea ice thickness
          vals(:,:) = 0.0

        case ("SICN_atm")
          !--- Sea ice fraction
          vals(:,:) = 0.0

        case ("SNO_atm")
          !--- Snow thickness
          vals(:,:) = 0.0

        case ("RES_atm")
          !--- Residual over lakes
          vals(:,:) = 0.0

        case ("OIceFrc")
          !--- Atmosphere-Ocean wind stress
          vals(:,:) = 0.0

        case ("O_OTaux1")
          !--- Atmosphere-Ocean wind stress
          vals(:,:) = 0.0

        case ("O_OTauy1")
          !--- Atmosphere-Ocean wind stress
          vals(:,:) = 0.0

        case ("O_OTaux2")
          !--- Atmosphere-Ocean wind stress
          !--- Set O_OTaux2 to O_OTaux1, if O_OTaux1 exists in storage
          !--- Otherwise initialize O_OTaux2 to zero
          call store_assign2d("O_OTaux1", ocn_gid, vals, nx, ny)

        case ("O_OTauy2")
          !--- Atmosphere-Ocean wind stress
          !--- Set O_OTauy2 to O_OTauy1, if O_OTauy1 exists in storage
          !--- Otherwise initialize O_OTauy2 to zero
          call store_assign2d("O_OTauy1", ocn_gid, vals, nx, ny)

        case ("O_ITaux1")
          !--- Atmosphere-Ice wind stress
          vals(:,:) = 0.0

        case ("O_ITauy1")
          !--- Atmosphere-Ice wind stress
          vals(:,:) = 0.0

        case ("O_ITaux2")
          !--- Atmosphere-Ice wind stress
          !--- Set O_ITaux2 to O_ITaux1, if O_ITaux1 exists in storage
          !--- Otherwise initialize O_ITaux2 to zero
          call store_assign2d("O_ITaux1", ocn_gid, vals, nx, ny)

        case ("O_ITauy2")
          !--- Atmosphere-Ice wind stress
          !--- Set O_ITauy2 to O_ITauy1, if O_ITauy1 exists in storage
          !--- Otherwise initialize O_ITauy2 to zero
          call store_assign2d("O_ITauy1", ocn_gid, vals, nx, ny)

        case ("O_QsrOce")
          !--- Solar heat flux over ocean
          vals(:,:) = 0.0

        case ("O_QsrIce")
          !--- Solar heat flux over ice
          vals(:,:) = 0.0

        case ("O_QsrMix")
          !--- Mixed solar heat flux over ocean and ice
          !--- Set O_QsrMix to O_QsrOce, if O_QsrOce exists in storage
          !--- Otherwise initialize O_QsrMix to zero
          call store_assign2d("O_QsrOce", ocn_gid, vals, nx, ny)

        case ("O_QnsOce")
          !--- Non-Solar heat flux over ocean
          vals(:,:) = 0.0

        case ("O_QnsIce")
          !--- Non-Solar heat flux over ice
          vals(:,:) = 0.0

        case ("O_QnsMix")
          !--- Mixed non-Solar heat flux over ocean and ice
          !--- Set O_QnsMix to O_QnsOce, if O_QnsOce exists in storage
          !--- Otherwise initialize O_QnsMix to zero
          call store_assign2d("O_QnsOce", ocn_gid, vals, nx, ny)

        case ("OTotRain")
          !--- Total liquid precipitation
          vals(:,:) = 0.0

        case ("OTotSnow")
          !--- Total solid precipitation
          vals(:,:) = 0.0

        case ("OTotEvap")
          !--- Total evaporation
          vals(:,:) = 0.0

        case ("OIceEvap")
          !--- Evaporation over ice
          vals(:,:) = 0.0

        case ("O_Wind10")
          !--- 10 meter wind
          vals(:,:) = 0.0

        case ("O_dQnsdT")
          !--- Non-solar sensitivity to temperature (dQns/dT)
          vals(:,:) = 0.0

        case ("O_Runoff")
          !--- Runoff
          vals(:,:) = 0.0

        case ("PMSL_atm")
          !--- mean sea level pressure (hPa)
          vals(:,:) = 1000.0

        case ("O_MSLP")
          !--- mean sea level pressure (atm)
          vals(:,:) = 1.0

        case ("CO2_atm")
          !--- CO2 concentration
          vals(:,:) = 288.0

        case ("O_AtmCO2")
          !--- CO2 concentration
          vals(:,:) = 288.0

        case ("CO2flx_atm")
          !--- CO2 flux
          vals(:,:) = 0.0

        case ("O_CO2FLX")
          !--- CO2 flux
          vals(:,:) = 0.0

        case ("OCalving")
          !--- Calving
          vals(:,:) = 0.0

        case ("O_TauMod")
          !--- Wind stress amplitude
          vals(:,:) = 0.0

        case ("OTopMlt")
          !--- top melt
          vals(:,:) = 0.0

        case ("OBotMlt")
          !--- bottom melt
          vals(:,:) = 0.0

        case default
          !--- Otherwise return a zero field
          vals(:,:) = 0.0
      end select

      !--- Clean up
      if ( associated(vals1d)   ) deallocate( vals1d )

    end subroutine restart_get_initial_values

    !***************************************************************************
    !--- Assign a 2D array with data from a storage variable
    !***************************************************************************
    subroutine store_assign2d(name, gid, vals2d, nx, ny)
      character(*), intent(in)    :: name
      integer, intent(in) :: gid
      real(kind=8), intent(inout) :: vals2d(:,:)
      integer(kind=4), intent(in) :: nx, ny

      !--- Local
      integer :: nwrds
      real(kind=8), pointer ::  vals1d(:) => null()

      nwrds = store_GetSize( trim(adjustl(name)), gid )
      if ( nwrds > 0 ) then
        !--- If nwrds > 0 then name exists in storage
        !--- Use name data to assign vals2d
        nwrds = store_readRecord(trim(adjustl(name)), gid, vals1d, idx=-1)
        if ( nwrds == nx*ny ) then
          vals2d(:,:) = reshape( vals1d(1:nwrds), (/nx,ny/) )
        else
          write(6,*)"store_assign2d: ",trim(name), &
              " contains no valid data. Initialize to zero."
          vals2d(:,:) = 0.0
        endif
      else
        write(6,*)"store_assign2d: ",trim(name), &
            " does not exist in storage. Initialize to zero."
        vals2d(:,:) = 0.0
      endif

      !--- Clean up
      if ( associated(vals1d) ) deallocate( vals1d )

    end subroutine store_assign2d

    subroutine restart_create(rs_file, rs_fid, time_string, restart_vars, uniq_short_grid_names)
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        !   Create restart file, with all the desired fields
        !   initialized (not filled).
        !
        !   Notes:
        !       - I don't like that we need to loop through the
        !           grid_dim_var_ids to find the matching
        !           index.. if only we could make a dictionary
        !           like structure..
        !       - in the earlier iteration of this routine it
        !           used nc_add_var_meta_data, which has
        !           hard coded information.. I don't use this
        !           here because we would need to add hard coded
        !           information to the routine.. we can
        !           probably add information to the vinfo type
        !           and use that?
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

        implicit none
        character(*),                                      intent(in)  :: rs_file
        character(*),                                      intent(in)  :: time_string
        integer(kind=4),                                   intent(out) :: rs_fid
        character(16),          allocatable, dimension(:), intent(out) :: uniq_short_grid_names
        type(restart_var_info), allocatable, dimension(:), intent(out) :: restart_vars

        !--- Local
        integer       :: ncstat, i, grid_id, j, grid_info_ind, vid
        integer       :: error_num = 1
        character(64) :: method = "restart_create"
        character(16) :: shrt_grid_name
        character(32) :: dim_var_name
        integer       :: num_restart_vars, num_uniq_grids
        integer       :: nlat, nlon, olap
        real, pointer, dimension(:,:) :: grid_lats => null() ! ugh these aren't used as pointers but we need to match
        real, pointer, dimension(:,:) :: grid_lons => null() !   the get_grid_coord interface..
        real, allocatable, dimension(:,:) :: lons_with_overlap
        real, allocatable, dimension(:,:) :: lats_with_overlap
        type(cpl_vinfo_t) :: tmp_vinfo

        ! define type that can be used to grid dimension ids, and
        !   its expected longitudal overlap, which
        !   can be achieved via its short grid name
        type grid_restart_info
            character(16) :: shrt_grid_name
            integer       :: nlon_id
            integer       :: nlat_id
            integer       :: lons_id
            integer       :: lats_id
            integer       :: expected_lon_overlap
        end type grid_restart_info
        type(grid_restart_info), allocatable, dimension(:) :: grid_dim_var_ids

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! get information on the necessary restart vars and determine
        !     how many grids need to be contained in the restart
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        call determine_restart_vars(restart_vars, uniq_short_grid_names)
        num_restart_vars = size(restart_vars)
        num_uniq_grids = size(uniq_short_grid_names)

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! initiate restart file and store some meta data
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ncstat = nf90_create(rs_file, NF90_NETCDF4, rs_fid)
        call nc_error_handler(rs_fid, ncstat, error_num, "Creating restart file "//trim(rs_file))
        error_num = error_num+1

        ! restart time
        ncstat = nf90_put_att(rs_fid, NF90_GLOBAL, "restart_time", trim(time_string) )
        call nc_error_handler(rs_fid, ncstat, error_num, "Adding restart time")
        error_num = error_num+1

        ! runid
        ncstat = nf90_put_att(rs_fid, NF90_GLOBAL, "CCCma_runid", trim(env_runid) )
        call nc_error_handler(rs_fid, ncstat, error_num, "Adding runid")
        error_num = error_num+1

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! define each unique grid, and determine if we need to account for long. overlap
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        allocate(grid_dim_var_ids(num_uniq_grids))
        do i = 1, num_uniq_grids
            ! access grid params
            !-------------------
            ! grid name
            shrt_grid_name = uniq_short_grid_names(i)
            grid_dim_var_ids(i)%shrt_grid_name = shrt_grid_name

            ! expected longitudinal overlap on housed variables
            !   (we need this because variables get stored in restarts with the overlaps)
            olap = -99
            do j = 1, num_restart_vars
                if ( trim(restart_vars(j)%short_grid_name) == trim(shrt_grid_name) ) then
                    ! Pull overlap value from first variable on matching grid
                    ! ASSUMES THAT THE OVERLAP IS CONSISTENT FOR EACH GRID
                    tmp_vinfo = find_cpl_vinfo(name = restart_vars(j)%var_name)
                    olap = tmp_vinfo%olap
                    exit
                end if
            end do
            if ( olap < 0 ) then
                write(stderr,*) trim(method), " failed to figure out the number of overlaps used for ", &
                                    trim(shrt_grid_name)
                call err_exit(method,-1)
            end if
            grid_dim_var_ids(i)%expected_lon_overlap = olap

            ! set the lon/lat dims
            grid_id = find_grid_id(grid_name = shrt_grid_name)
            nlon = cpl_grid(grid_id)%nx + olap
            nlat = cpl_grid(grid_id)%ny

            ! define dimensions
            !-------------------
            ! extents
            dim_var_name = "nlon_"//trim(adjustl(shrt_grid_name))
            ncstat = nf90_def_dim(rs_fid, trim(dim_var_name), nlon, grid_dim_var_ids(i)%nlon_id)
            call nc_error_handler(rs_fid, ncstat, error_num, "defining "//trim(dim_var_name))
            error_num = error_num+1

            dim_var_name = "nlat_"//trim(adjustl(shrt_grid_name))
            ncstat = nf90_def_dim(rs_fid, trim(dim_var_name), nlat, grid_dim_var_ids(i)%nlat_id)
            call nc_error_handler(rs_fid, ncstat, error_num, "defining "//trim(dim_var_name))
            error_num = error_num+1

            ! coordinate variables
            dim_var_name = "lon_"//trim(adjustl(shrt_grid_name))
            ncstat = nf90_def_var(rs_fid, trim(dim_var_name), NF90_DOUBLE, &
                                    (/grid_dim_var_ids(i)%nlon_id, grid_dim_var_ids(i)%nlat_id/), &
                                    grid_dim_var_ids(i)%lons_id)
            call nc_error_handler(rs_fid, ncstat, error_num, "defining "//trim(dim_var_name))
            error_num = error_num+1

            dim_var_name = "lat_"//trim(adjustl(shrt_grid_name))
            ncstat = nf90_def_var(rs_fid, trim(dim_var_name), NF90_DOUBLE, &
                                    (/grid_dim_var_ids(i)%nlon_id, grid_dim_var_ids(i)%nlat_id/), &
                                    grid_dim_var_ids(i)%lats_id)
            call nc_error_handler(rs_fid, ncstat, error_num, "defining "//trim(dim_var_name))
            error_num = error_num+1
        end do

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! define each variable on the appropriate grid
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        do i = 1, num_restart_vars
            ! get the grid name, and extract the necessary index of the dimension id array
            shrt_grid_name = restart_vars(i)%short_grid_name
            do j = 1, num_uniq_grids
                if ( trim(adjustl(shrt_grid_name)) == trim(adjustl(grid_dim_var_ids(j)%shrt_grid_name)) ) then
                    grid_info_ind = j
                    exit
                end if
            end do

            ! define variable
            ncstat = nf90_def_var(rs_fid, trim(adjustl(restart_vars(i)%var_name)), NF90_DOUBLE, &
                                  (/grid_dim_var_ids(grid_info_ind)%lons_id, grid_dim_var_ids(grid_info_ind)%lats_id/), &
                                  vid)
            call nc_error_handler(rs_fid, ncstat, error_num, "defining "//trim(restart_vars(i)%var_name))
            error_num = error_num+1
        end do

        !~~~~~~~~~~~~~~~~~~~~~~~~
        ! close definition state
        !~~~~~~~~~~~~~~~~~~~~~~~~
        ncstat = nf90_enddef(rs_fid)
        call nc_error_handler(rs_fid, ncstat, error_num, "exitting definition mode")
        error_num = error_num+1

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! write lon/lat arrays, accounting for long overlap
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        do i = 1, num_uniq_grids
            shrt_grid_name = grid_dim_var_ids(i)%shrt_grid_name
            grid_id = find_grid_id(grid_name = shrt_grid_name)

            ! get raw grid arrays
            call get_grid_coord(grid_lons, grid_id, "center", 1)
            call get_grid_coord(grid_lats, grid_id, "center", 2)

            ! account for longitudinal overlap
            olap = grid_dim_var_ids(i)%expected_lon_overlap
            nlon = size(grid_lons,1)
            nlat = size(grid_lons,2)
            if ( allocated(lons_with_overlap) ) then
                deallocate(lons_with_overlap)
            end if
            if ( allocated(lats_with_overlap) ) then
                deallocate(lats_with_overlap)
            end if
            allocate(lons_with_overlap(nlon+olap,nlat))
            allocate(lats_with_overlap(nlon+olap,nlat))
            if ( olap /= 0 ) then
                ! need to extend the grid longitudes
                lons_with_overlap(1:nlon,:)           = grid_lons(:,:)
                lons_with_overlap(nlon+1:nlon+olap,:) = grid_lons(1:olap,:) + 360
                lats_with_overlap(1:nlon,:)           = grid_lats(:,:)
                lats_with_overlap(nlon+1:nlon+olap,:) = grid_lats(1:olap,:)
            else
                lons_with_overlap(:,:) = grid_lons(:,:)
                lats_with_overlap(:,:) = grid_lats(:,:)
            end if

            ! write lons
            ncstat = nf90_put_var(rs_fid, grid_dim_var_ids(i)%lons_id, lons_with_overlap)
            call nc_error_handler(rs_fid, ncstat, error_num, "assigning lons for "//trim(shrt_grid_name))
            error_num = error_num+1

            ! write lats
            ncstat = nf90_put_var(rs_fid, grid_dim_var_ids(i)%lats_id, grid_lats)
            call nc_error_handler(rs_fid, ncstat, error_num, "assigning lats for "//trim(shrt_grid_name))
            error_num = error_num+1
        end do

        !~~~~~~~~~~~~~~~~~~~~
        ! clean up and return
        !~~~~~~~~~~~~~~~~~~~~
        deallocate(grid_dim_var_ids, grid_lons, grid_lats, lons_with_overlap, lats_with_overlap)
        write(stdout,*) trim(method), " : restart file initialized..."
    end subroutine restart_create

    !***************************************************************************
    !--- Read certain variables from a NEMO restart file
    !***************************************************************************
    subroutine read_nemo_restart(name, gid, found)
      character(*), intent(in) :: name
      integer, intent(in) :: gid
      logical, intent(out) :: found

      !--- Local
      character(128) :: nemo_ocn_rs, nemo_ice_rs
      integer :: iu
      logical :: exists
      integer(4) :: fid, vid, ncstat, nwrds, nx, nxid, ny, nyid, nz, nzid
      real(8), pointer :: src_data(:) => null(), dst_data(:) => null()
      real(8), pointer :: awrk2d(:,:) => null(), bwrk2d(:,:) => null()
      real(8), pointer :: wrk3d(:,:,:) => null()

      !--- These are the constant values for sea ice and snow density
      !--- that are used by lim2
      real(8), parameter :: rhoic=900.0_8  !--- Kg m-3
      real(8), parameter :: rhosn=330.0_8  !--- Kg m-3

      !--- The name of the NEMO ocean and ice restart files is currently
      !--- hard coded in nemo_prelude to be the following.
      !--- This may change.
      nemo_ocn_rs = "NEMO_ocn_global_rsin.nc"
      nemo_ice_rs = "NEMO_ice_global_rsin.nc"

      found = .false.
      select case( trim(adjustl(name)) )
        case("O_SSTSST", "GT_atm")
          !--- Sea surface temperature (K)
          !--- This is found in the NEMO ocean restart file
          inquire(file=trim(nemo_ocn_rs), exist=exists)
          if ( exists ) then

            !--- Read the 3D ocean temperature from the ocean restart file
            !--- NOTE: tn contains temperature in Celcius
            call ncdf_open(fid, nemo_ocn_rs, "r")
            call ncdf_read_var(fid, "tn", wrk3d, nt=1)
            call ncdf_close(fid)

            if ( nlon_o_with_olap /= size(wrk3d,dim=1) .or. nlat_o /= size(wrk3d,dim=2) ) then
              write(6,*)"read_nemo_restart: Dimension size mismatch for ",trim(name)
              write(6,*)"                   Reading tn from file ",trim(nemo_ocn_rs)
              write(6,*)"      read nx,ny: ",size(wrk3d,dim=1),size(wrk3d,dim=2)
              write(6,*)"  expected nx,ny: ",nlon_o_with_olap,nlat_o
              call xit("read_nemo_restart",-1)
            endif

            if ( associated(src_data) ) deallocate(src_data)
            allocate( src_data(nlon_o_with_olap*nlat_o) )
            !--- Level 1 of tn is SST
            src_data = reshape(wrk3d(1:nlon_o_with_olap,1:nlat_o,1), (/nlon_o_with_olap*nlat_o/))

            !--- Convert from Celcius to Kelvin
            src_data = src_data + 273.15_8

            !--- Add this field to internal storage
            if ( trim(adjustl(name)) .eq. "GT_atm" ) then
              !--- Interpolate tn, read from the NEMO restart file, onto the agcm grid
              call regrid_field_cv("O_SSTSST", src_data, "GT_atm", dst_data)

              !--- Store the interpolated field
              call store_AppendRecord("GT_atm", gid, dst_data, create=.true.)
            else
              !--- Store tn, as it was read from the NEMO restart file
              call store_AppendRecord("O_SSTSST", gid, src_data, create=.true.)
            endif

            found = .true.
          else
            write(6,*)"read_nemo_restart: Missing ocean restart file ",trim(nemo_ocn_rs)
          endif

        case("O_TepIce")
          !--- Surface temperature of sea ice
          !--- This is found in the NEMO ice restart file
          inquire(file=trim(nemo_ice_rs), exist=exists)
          if ( exists ) then

            !--- Read the 2D ice surface temperature from the ice restart file
            call ncdf_open(fid, nemo_ice_rs, "r")
            call ncdf_read_var(fid, "sist", awrk2d, nt=1)
            call ncdf_close(fid)

            if ( nlon_o_with_olap /= size(awrk2d,dim=1) .or. nlat_o /= size(awrk2d,dim=2) ) then
              write(6,*)"read_nemo_restart: Dimension size mismatch for ",trim(name)
              write(6,*)"                   Reading sist from file ",trim(nemo_ice_rs)
              write(6,*)"      read nx,ny: ",size(awrk2d,dim=1),size(awrk2d,dim=2)
              write(6,*)"  expected nx,ny: ",nlon_o_with_olap,nlat_o
              call xit("read_nemo_restart",-1)
            endif

            if ( associated(src_data) ) deallocate(src_data)
            allocate( src_data(nlon_o_with_olap*nlat_o) )
            !--- Assign sist to a 1D array
            src_data = reshape(awrk2d(1:nlon_o_with_olap,1:nlat_o), (/nlon_o_with_olap*nlat_o/))

            !--- Add this field to internal storage
            !--- Store sist, as it was read from the NEMO restart file
            call store_AppendRecord("O_TepIce", gid, src_data, create=.true.)

            found = .true.
          else
            write(6,*)"read_nemo_restart: Missing ice restart file ",trim(nemo_ice_rs)
          endif

        case("OIceFrc", "SICN_atm")
          !--- Sea ice fraction
          !--- This is found in the NEMO ice restart file
          inquire(file=trim(nemo_ice_rs), exist=exists)
          if ( exists ) then

            !--- Read the 2D lead fraction from the ice restart file
            call ncdf_open(fid, nemo_ice_rs, "r")
            call ncdf_read_var(fid, "frld", awrk2d, nt=1)
            call ncdf_close(fid)

            if ( nlon_o_with_olap /= size(awrk2d,dim=1) .or. nlat_o /= size(awrk2d,dim=2) ) then
              write(6,*)"read_nemo_restart: Dimension size mismatch for ",trim(name)
              write(6,*)"                   Reading frld from file ",trim(nemo_ice_rs)
              write(6,*)"      read nx,ny: ",size(awrk2d,dim=1),size(awrk2d,dim=2)
              write(6,*)"  expected nx,ny: ",nlon_o_with_olap,nlat_o
              call xit("read_nemo_restart",-1)
            endif

            if ( associated(src_data) ) deallocate(src_data)
            allocate( src_data(nlon_o_with_olap*nlat_o) )
            !--- Assign frld to a 1D array
            src_data = reshape(awrk2d(1:nlon_o_with_olap,1:nlat_o), (/nlon_o_with_olap*nlat_o/))

            !--- Convert frld to ice fraction
            src_data = 1.0_8 - src_data

            !--- Add this field to internal storage
            if ( trim(adjustl(name)) .eq. "SICN_atm" ) then
              !--- Interpolate 1-frld, read from the NEMO restart file, onto the agcm grid
              call regrid_field_cv("OIceFrc", src_data, "SICN_atm", dst_data)

              !--- The interpolation can result in values outside the range 0-1
              where (dst_data<0.0_8) dst_data = 0.0_8
              where (dst_data>1.0_8) dst_data = 1.0_8

              !--- Store the interpolated field
              call store_AppendRecord("SICN_atm", gid, dst_data, create=.true.)
            else
              !--- Store 1-frld, as it was read from the NEMO restart file
              call store_AppendRecord("OIceFrc", gid, src_data, create=.true.)
            endif

            found = .true.
          else
            write(6,*)"read_nemo_restart: Missing ice restart file ",trim(nemo_ice_rs)
          endif

        case("OIceTck", "SIC_atm")
          !--- Sea Ice Water Equivalent (kg m-2)
          !--- This is found in the NEMO ice restart file
          inquire(file=trim(nemo_ice_rs), exist=exists)
          if ( exists ) then

            !--- Read the 2D ice thickness (hicif) and lead fraction (frld)
            !--- from the ice restart file
            call ncdf_open(fid, nemo_ice_rs, "r")
            call ncdf_read_var(fid, "hicif", awrk2d, nt=1)
            call ncdf_read_var(fid,  "frld", bwrk2d, nt=1)
            call ncdf_close(fid)

            if ( nlon_o_with_olap /= size(awrk2d,dim=1) .or. nlat_o /= size(awrk2d,dim=2) ) then
              write(6,*)"read_nemo_restart: Dimension size mismatch for ",trim(name)
              write(6,*)"                   Reading hicif from file ",trim(nemo_ice_rs)
              write(6,*)"      read nx,ny: ",size(awrk2d,dim=1),size(awrk2d,dim=2)
              write(6,*)"  expected nx,ny: ",nlon_o_with_olap,nlat_o
              call xit("read_nemo_restart",-1)
            endif

            if ( nlon_o_with_olap /= size(bwrk2d,dim=1) .or. nlat_o /= size(bwrk2d,dim=2) ) then
              write(6,*)"read_nemo_restart: Dimension size mismatch for ",trim(name)
              write(6,*)"                   Reading frld from file ",trim(nemo_ice_rs)
              write(6,*)"      read nx,ny: ",size(bwrk2d,dim=1),size(bwrk2d,dim=2)
              write(6,*)"  expected nx,ny: ",nlon_o_with_olap,nlat_o
              call xit("read_nemo_restart",-1)
            endif

            !--- convert sea ice thickness, hicif (m), to sea ice water equivalent (kg m-2)
            !--- rhoic is the constant ice density that is used in LIM2
            awrk2d = rhoic * awrk2d * (1.0_8-bwrk2d)

            if ( associated(src_data) ) deallocate(src_data)
            allocate( src_data(nlon_o_with_olap*nlat_o) )
            !--- Assign frld to a 1D array
            src_data = reshape(awrk2d(1:nlon_o_with_olap,1:nlat_o), (/nlon_o_with_olap*nlat_o/))

            !--- Add this field to internal storage
            if ( trim(adjustl(name)) .eq. "SIC_atm" ) then
              !--- Interpolate 1-frld, read from the NEMO restart file, onto the agcm grid
              call regrid_field_cv("OIceTck", src_data, "SIC_atm", dst_data)

              !--- Store the interpolated field
              call store_AppendRecord("SIC_atm", gid, dst_data, create=.true.)
            else
              !--- Store 1-frld, as it was read from the NEMO restart file
              call store_AppendRecord("OIceTck", gid, src_data, create=.true.)
            endif

            found = .true.
          else
            write(6,*)"read_nemo_restart: Missing ice restart file ",trim(nemo_ice_rs)
          endif

        case("OSnwTck", "SNO_atm")
          !--- Snow Water Equivalent over Sea Ice (kg m-2)
          !--- This is found in the NEMO ice restart file
          inquire(file=trim(nemo_ice_rs), exist=exists)
          if ( exists ) then

            !--- Read the 2D snow thickness (hsnif) and lead fraction (frld)
            !--- from the ice restart file
            call ncdf_open(fid, nemo_ice_rs, "r")
            call ncdf_read_var(fid, "hsnif", awrk2d, nt=1)
            call ncdf_read_var(fid,  "frld", bwrk2d, nt=1)
            call ncdf_close(fid)

            if ( nlon_o_with_olap /= size(awrk2d,dim=1) .or. nlat_o /= size(awrk2d,dim=2) ) then
              write(6,*)"read_nemo_restart: Dimension size mismatch for ",trim(name)
              write(6,*)"                   Reading hsnif from file ",trim(nemo_ice_rs)
              write(6,*)"      read nx,ny: ",size(awrk2d,dim=1),size(awrk2d,dim=2)
              write(6,*)"  expected nx,ny: ",nlon_o_with_olap,nlat_o
              call xit("read_nemo_restart",-1)
            endif

            if ( nlon_o_with_olap /= size(bwrk2d,dim=1) .or. nlat_o /= size(bwrk2d,dim=2) ) then
              write(6,*)"read_nemo_restart: Dimension size mismatch for ",trim(name)
              write(6,*)"                   Reading frld from file ",trim(nemo_ice_rs)
              write(6,*)"      read nx,ny: ",size(bwrk2d,dim=1),size(bwrk2d,dim=2)
              write(6,*)"  expected nx,ny: ",nlon_o_with_olap,nlat_o
              call xit("read_nemo_restart",-1)
            endif

            !--- convert snow thickness, hsnif (m), to snow water equivalent (kg m-2)
            !--- rhosn is the constant snow density that is used in LIM2
            awrk2d = rhosn * awrk2d * (1.0_8-bwrk2d)

            if ( associated(src_data) ) deallocate(src_data)
            allocate( src_data(nlon_o_with_olap*nlat_o) )
            !--- Assign frld to a 1D array
            src_data = reshape(awrk2d(1:nlon_o_with_olap,1:nlat_o), (/nlon_o_with_olap*nlat_o/))

            !--- Add this field to internal storage
            if ( trim(adjustl(name)) .eq. "SNO_atm" ) then
              !--- Interpolate data read from the NEMO restart file, onto the agcm grid
              call regrid_field_cv("OSnwTck", src_data, "SNO_atm", dst_data)

              !--- Store the interpolated field
              call store_AppendRecord("SNO_atm", gid, dst_data, create=.true.)
            else
              !--- Store data read from the NEMO restart file on the NEMO grid
              call store_AppendRecord("OSnwTck", gid, src_data, create=.true.)
            endif

            found = .true.
          else
            write(6,*)"read_nemo_restart: Missing ice restart file ",trim(nemo_ice_rs)
          endif

      end select

      !--- Clean up
      if ( associated(src_data) ) deallocate(src_data)
      if ( associated(dst_data) ) deallocate(dst_data)
      if ( associated(awrk2d) ) deallocate(awrk2d)
      if ( associated(bwrk2d) ) deallocate(bwrk2d)
      if ( associated(wrk3d) ) deallocate(wrk3d)

    end subroutine read_nemo_restart

end module restart

