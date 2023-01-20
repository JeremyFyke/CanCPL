module restart
  !--- Restart related procedures for CanCPL
  ! TODO: expand the coupler list to include meta data, and initial values
  ! TODO: assessing using determine_restart_vars only once (i.e. populating module level vars with it)

  use com_cpl
  use ccc_esmf
  use ccc_netcdf
  use store
  use ccc_io

  implicit none

  private
  public :: restart_read
  public :: restart_write

  character(len=256), public :: rs_file_in  = " "
  character(len=256), public :: rs_file_out = " "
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
        do i = 1, num_restart_vars
            restart_vars(i)%var_name         = tmp_restart_vars(i)%var_name
            restart_vars(i)%group_id         = tmp_restart_vars(i)%group_id
            restart_vars(i)%short_grid_name  = tmp_restart_vars(i)%short_grid_name
        end do
        do i = 1, num_unique_grids
            uniq_short_grid_names(i) = tmp_uniq_short_grid_names(i)
        end do

        !~~~~~~~~~~
        ! Clean up
        !~~~~~~~~~~
        deallocate(method)
    end subroutine determine_restart_vars

    subroutine restart_read(rs_file, time_string)
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Read restart file
        !
        !   Notes:
        !       - the earlier version of this routine had the (likely)
        !           unused ability to read ocean variables directly
        !           from a nemo restart file (with hard coded name
        !           that we certainly don't use). This was ignored
        !           in the re-write
        !       - the earlier version of this routine also had the ability
        !           to overwrite the values of atmospheric ground
        !           temperature, to 273.15K, if it was below 10K. This
        !           was also ignored. If we have values this low in
        !           the coupler restart, it should be addressed, not
        !           forgotten
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        implicit none

        ! Inputs/Outputs
        !---------------
        character(*), intent(in) :: rs_file
        character(*), intent(out) :: time_string

        ! Local
        !------
        integer(kind=4) :: rs_fid, ncstat, var_id
        integer         :: i, j, nwrds, group_id, error_num
        integer         :: nlat, nlon, olap
        character(32)   :: var_name
        logical         :: exists
        character(:), allocatable :: method
        type(cpl_vinfo_t) :: tmp_vinfo

        ! information on what _should_ be in the restarts
        integer                                           :: num_restart_vars = 0
        type(restart_var_info), allocatable, dimension(:) :: restart_vars
        character(16),          allocatable, dimension(:) :: uniq_short_grid_names

        ! work space for var loading
        real(kind=8), allocatable :: vals(:)
        real(kind=8), allocatable :: vals2d(:,:)

        method = "restart_read"
        error_num = 1

        !~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Make sure the file exists
        !~~~~~~~~~~~~~~~~~~~~~~~~~~
        inquire( file = trim(rs_file), exist = exists )
        if ( .not. exists) then
            write(stderr,*) method, ": the given restart file, ", trim(rs_file), ", doesn't exist!"
            call err_exit(method, -1)
        end if

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Determine what _should_ be in the restart
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        call determine_restart_vars(restart_vars, uniq_short_grid_names)
        num_restart_vars = size(restart_vars)
        if ( num_restart_vars == 0 ) then
            write(stderr,*) method, ": failed to find ANY necessary restart files according to the transfer list!"
            call err_exit(method, -2)
        end if
        write(stdout,*) method, ": expecting ", num_restart_vars, "to be present in ", trim(rs_file)
        flush(stdout)

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Open the restart and get the restart time (within the file)
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ncstat = nf90_open(rs_file, NF90_NOWRITE, rs_fid)
        call nc_error_handler(rs_fid, ncstat, error_num, "Attempting to read "//trim(rs_file))
        error_num = error_num+1

        ncstat = nf90_get_att(rs_fid, NF90_GLOBAL, "restart_time", time_string)
        call nc_error_handler(rs_fid, ncstat, error_num, "Reading the restart_time from "//trim(rs_file))
        error_num = error_num+1

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Loop over each variable, read in the data, and dump into storage
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        do i = 1, num_restart_vars
            var_name = trim(restart_vars(i)%var_name)
            group_id = restart_vars(i)%group_id ! used in the storage system (not sure why..)

            ! get variable ID, making sure the variable is present
            ncstat = nf90_inq_varid(rs_fid, trim(var_name), var_id)
            call nc_error_handler(rs_fid, ncstat, error_num, "Looking for "//trim(var_name)//" in "//trim(rs_file))
            error_num = error_num+1

            ! make sure our work arrays are the right size
            tmp_vinfo = find_cpl_vinfo(name = trim(var_name))
            nlat  = tmp_vinfo%nlat
            nlon  = tmp_vinfo%nlon
            olap  = tmp_vinfo%olap
            nwrds = (nlon+olap)*nlat
            if (allocated(vals)) then
                if ( size(vals) /= nwrds ) then
                    deallocate(vals)
                    allocate(vals(nwrds))
                end if
            else
                allocate(vals(nwrds))
            end if
            if (allocated(vals2d)) then
                if ( ( size(vals2d, 1) /= (nlon+olap) ) .or. ( size(vals2d,2) /= nlat ) ) then
                    deallocate(vals2d)
                    allocate(vals2d((nlon+olap),nlat))
                end if
            else
                allocate(vals2d((nlon+olap),nlat))
            end if

            ! read in the 2d data
            ncstat = nf90_get_var(rs_fid, var_id, vals2d)
            call nc_error_handler(rs_fid, ncstat, error_num, "Reading "//trim(var_name)//" from "//trim(rs_file))

            ! reshape to 1d and put into storage
            vals(1:nwrds) = reshape( vals2d(1:(nlon+olap), 1:nlat), (/nwrds/) )
            call store_AppendRecord(var_name, group_id, vals, create = .true.)
        end do

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Close the netcdf file and clean up
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ncstat = nf90_close(rs_fid)
        call nc_error_handler(rs_fid, ncstat, 99)
        deallocate(method, restart_vars, uniq_short_grid_names, vals, vals2d)

    end subroutine restart_read

    subroutine restart_write(rs_file, time_string, initial)
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Write a restart
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

        ! Inputs/Ouputs
        character(*), intent(in) :: rs_file
        character(*), intent(in) :: time_string
        logical, intent(in), optional :: initial

        ! Local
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

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Close the restart file and cleanup
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ncstat = nf90_close(rs_fid)
        call nc_error_handler(rs_fid, ncstat, 99)
        if (allocated(vals2d)) deallocate(vals2d)
        if (associated(vals))  deallocate(vals)
        deallocate(restart_vars, uniq_short_grid_names)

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
        character(16) :: shrt_grid_name
        character(32) :: dim_var_name
        integer       :: num_restart_vars, num_uniq_grids
        integer       :: nlat, nlon, olap
        real, pointer, dimension(:,:) :: grid_lats => null() ! ugh these aren't used as pointers but we need to match
        real, pointer, dimension(:,:) :: grid_lons => null() !   the get_grid_coord interface..
        real, allocatable, dimension(:,:) :: lons_with_overlap
        real, allocatable, dimension(:,:) :: lats_with_overlap
        type(cpl_vinfo_t) :: tmp_vinfo
        character(:), allocatable :: method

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

        method = "restart_create"

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! get information on the necessary restart vars and determine
        !     how many grids need to be contained in the restart
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        num_restart_vars = 0
        call determine_restart_vars(restart_vars, uniq_short_grid_names)
        num_restart_vars = size(restart_vars)
        num_uniq_grids = size(uniq_short_grid_names)
        if ( num_restart_vars == 0 ) then
            write(stderr,*) method, ": Failed to determine ANY necessary restart files, from the transfer list"
            call err_exit(method,-1)
        end if
        write(stdout,*) method, ": creating a restart with ", num_restart_vars, " variables"
        write(stdout,*) "   on ", num_uniq_grids, " unique grids"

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
                write(stderr,*) method, " failed to figure out the number of overlaps used for ", &
                                    trim(shrt_grid_name)
                call err_exit(method,-2)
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
        write(stdout,*) trim(method), " : restart file initialized..."
        deallocate(grid_dim_var_ids, grid_lons, grid_lats, lons_with_overlap, lats_with_overlap, method)
    end subroutine restart_create
end module restart

