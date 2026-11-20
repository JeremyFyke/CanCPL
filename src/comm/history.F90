module history
    ! TODO: find a way to combine much of the technology here with the restart files.. we can probably
    !           have a single module for both (DRY)? One of the big difference is determining what needs to be
    !           present in the history file (which may not just be transfer variables) and accounting for
    !           the time dimension.
    ! TODO: assess if it would be better to only call determine_history_vars once, populating a module variable
    !           to avoid looping through the coupler var list multiple times
    ! TODO: assess if we will need to ability to add variables to the file dynamically. It might be necessary for
    !           serial coupling

    use com_cpl
    use ccc_netcdf
    use store
    use ccc_esmf, only: find_grid_id, cpl_grid, get_grid_coord

    implicit none

    private
    public :: history_write

    integer(kind=idp), parameter :: secs_per_day=86400
    integer(kind=idp), parameter :: secs_per_year=31536000

    !> Attach a grid name to each variable
    type history_var_info
        character(32)   :: var_name         = ""
        character(16)   :: short_grid_name  = "" ! short grid name (atm, atm_yin, atm_yang, ocn)
    end type history_var_info

    !> type/array to store information about grids when defining vars
    !   and accounting for lon overlap
    type grid_info
        character(16) :: short_grid_name
        integer(isp)  :: lons_id
        integer(isp)  :: lats_id
        integer(isp)  :: expected_lon_overlap
    end type grid_info
    type(grid_info), allocatable, dimension(:) :: grid_dim_info

    interface add_overlaps
        module procedure add_overlaps_sp
        module procedure add_overlaps_dp
    end interface

    character(100), public ::  cpl_heat_budget_file="cpl_heat_budget.nc"
    integer(kind=4),public,save :: nrec_heat_glb
    integer(kind=4),save :: fid, vid(20), dimid(10), ncstat
    public :: heat_budgets_write_yy

contains

    subroutine history_write(history_filename, days_since_sim_start, date_of_sim_start, write_variable_correction, &
                                write_srcdst_frac)
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Write coupler variables to the history file at the given timestep
        !
        !
        !   If write_variable_correction = .true., try to find a VARNAME_crctn field in the internal storage and add it to the
        !       history file, where the correction field is a correction that gets applied to the variable after regridding.
        !
        !       See the pertinent local_* regrid routines under the prepare_*
        !       routines in field_ops if these are applied.
        !
        !       In all cases, if VARNAME_crctn has already been added to the history file, don't do anything.
        !
        !   If write_srcdst_frac = .true., loop through regrid list and if the regrid method is conservative or
        !       conserve_2nd, extract the source and dest grid fractions from the coupler storage and write them
        !       to the history file, on the associated grid.
        !
        !       In all cases, if the src/dest fractions have already been added to the history file, don't do anything
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        implicit none

        !~~~~~~~~
        ! INPUTS
        !~~~~~~~~
        character(*),  intent(in)           :: history_filename
        real(kind=dp), intent(in)           :: days_since_sim_start
        character(*),  intent(in), optional :: date_of_sim_start
        logical,       intent(in)           :: write_variable_correction
        logical,       intent(in)           :: write_srcdst_frac

        !~~~~~~
        ! LOCAL
        !~~~~~~
        logical                     :: history_file_exists
        integer(isp)                :: history_file_id
        integer                     :: i, j, nwrds
        integer                     :: num_history_vars
        integer(isp)                :: ncstat
        integer                     :: num_uniq_grids
        integer                     :: error_num = 1
        integer(isp)                :: nlat, nlon, olap
        integer(isp)                :: time_dim_id, time_var_id, num_time_levels, new_time_level
        integer(isp)                :: var_id
        integer(isp)                :: crctn_id
        integer(isp), dimension(3)  :: dimids
        integer(kind=idp)           :: seconds_since_sim_start
        type(cpl_vinfo_t)           :: tmp_vinfo
        character(:), allocatable   :: method
        character(:), allocatable   :: crctn_varname
        type(history_var_info), allocatable, dimension(:) :: history_vars_to_write
        character(len=16),      allocatable, dimension(:) :: uniq_short_grid_names
        real(kind=dp), pointer,     dimension(:)          :: vals(:) ! ... needs to be a pointer to work with store_readRecord
        real(kind=dp), allocatable, dimension(:,:)        :: vals2d(:,:)

        method = "history_write"

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Determine what should be written to the history file
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        call determine_history_vars(history_vars_to_write, uniq_short_grid_names)

        num_history_vars = size(history_vars_to_write)
        num_uniq_grids   = size(uniq_short_grid_names)

        write(stdout,*) method, ": writing information on", num_uniq_grids, " grids to ", trim(history_filename)
        write(stdout,*) method, ": writing", num_history_vars, "variables to ", trim(history_filename)
        flush(stdout)

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Open existing or create new history file
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        inquire( file = trim(history_filename), exist = history_file_exists )
        if ( history_file_exists ) then
            ncstat = nf90_open(history_filename, NF90_WRITE, history_file_id)
            call nc_error_handler(history_file_id, ncstat, error_num, "opening "//trim(history_filename))
            error_num = error_num+1
        else
            if ( .not. present(date_of_sim_start) ) then
                write(stderr,*) method, ": date_of_sim_start must be given if a new history file is to be created!"
                call err_exit(method,-1)
            end if

            ! create new history file
            call history_create(history_filename, history_file_id, date_of_sim_start, &
                                    variable_list = history_vars_to_write, grid_list = uniq_short_grid_names)
        end if

        !~~~~~~~~~~~~~~~~~~~~~~
        ! Write new time level
        !~~~~~~~~~~~~~~~~~~~~~~
        ! figure out how many time levels exist
        ncstat = nf90_inq_dimid(history_file_id, "time", time_dim_id)
        call nc_error_handler(history_file_id, ncstat, error_num, &
                                "retrieving time dimension id from "//trim(history_filename))
        error_num = error_num+1

        ncstat = nf90_inquire_dimension(history_file_id, time_dim_id, len = num_time_levels)
        call nc_error_handler(history_file_id, ncstat, error_num, &
                                "determining number of existing time steps in "//trim(history_filename))
        error_num = error_num+1

        ! write new time value for step being written
        new_time_level = num_time_levels+1
        ncstat = nf90_inq_varid(history_file_id, "time", time_var_id)
        call nc_error_handler(history_file_id, ncstat, error_num, &
                                "retrieving time variable id from "//trim(history_filename))
        error_num = error_num+1

        ncstat = nf90_put_var(history_file_id, time_var_id, values = (/days_since_sim_start/), start = (/new_time_level/))
        call nc_error_handler(history_file_id, ncstat, error_num, &
                                "writing new time level to "//trim(history_filename))
        error_num = error_num+1

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Convert time since simulation start to seconds
        !   NOTE: this is needed to pull the exact time level from storage
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        seconds_since_sim_start = days_since_sim_start*secs_per_day

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Loop over all vars, get data and write it to history file
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        if (num_history_vars > 0) then
            do i = 1, num_history_vars
                ! Handle dimensions
                !-------------------
                ! figure out the expected size of this variable
                tmp_vinfo = find_cpl_vinfo(name = trim(history_vars_to_write(i)%var_name))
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

                ! Try get data from storage
                !--------------------------
                ! NOTE: we use anygid (from com_cpl) which means that it will return the first
                !       variable with the matching name.
                ! TODO: ASSESS THIS. We should really make the routine that determines the var
                !               be robust enough that it will only get variables we want.
                !               THEN if they aren't present, it'll mean there is a problem
                if ( store_GetIndex(history_vars_to_write(i)%var_name, anygid) > 0 ) then
                    ! only attempt to find records if the variable has been stored!
                    nwrds = store_readRecord(history_vars_to_write(i)%var_name, anygid, vals, &
                                                    time = seconds_since_sim_start)

                    if ( nwrds == -1 ) then
                        write(stderr,*) method, ": no record found for ", trim(history_vars_to_write(i)%var_name)
                        write(stderr,*) "   at time = ", seconds_since_sim_start
                        write(stderr,*) "   not including in history file"
                        flush(stderr)
                        cycle
                    end if
                else
                    ! no records found - skip it
                    write(stderr,*) method, ": no record found for ", trim(history_vars_to_write(i)%var_name)
                    write(stderr,*) "   not including in history file"
                    flush(stderr)
                    cycle
                end if

                ! make sure we get the right size of data
                if ( nwrds /= (nlon+olap)*nlat ) then
                    write(stderr,*) method, " Size mismatch when reading ", trim(history_vars_to_write(i)%var_name)
                    write(stderr,*) "   from storage! Expected ", (nlon+olap)*nlat, " but found", nwrds
                    flush(stderr)
                    call err_exit(method, -2)
                end if

                ! store retrieved 1d values into 2d array
                vals2d(:,:) = reshape( vals(1:nwrds), (/nlon+olap, nlat/))

                ! Write the data
                !----------------
                ! get the variable id
                ncstat = nf90_inq_varid(history_file_id, trim(history_vars_to_write(i)%var_name), var_id)
                call nc_error_handler(history_file_id, ncstat, error_num, &
                                        "finding "//trim(history_vars_to_write(i)%var_name)//" in "//trim(history_filename))
                error_num = error_num+1

                ! write the variable
                ncstat = nf90_put_var(history_file_id, var_id, vals2d,             &
                                        start = (/ 1_isp, 1_isp, new_time_level/), &
                                        count = (/nlon+olap, nlat, 1_isp/))
                call nc_error_handler(history_file_id, ncstat, error_num, &
                                        "writing "//trim(history_vars_to_write(i)%var_name)//" in "//trim(history_filename))
                error_num = error_num+1

                ! Potentially add a variable correction
                if ( write_variable_correction ) then
                    write(stdout,*) method, ": attempting to write variable corrections"
                    crctn_varname = trim(history_vars_to_write(i)%var_name)//"_crctn"

                    ! Check if the correction variable is already in the file.. if so.. don't do anything
                    ncstat = nf90_inq_varid(history_file_id, crctn_varname, crctn_id)
                    if ( ncstat /= NF90_NOERR ) then
                        ! Correction var isn't in the file, if its in storage, pull it and add to file
                        if ( store_GetIndex(crctn_varname, anygid) > 0 ) then
                            vals(:)     = 0
                            vals2d(:,:) = 0
                            nwrds       = store_readRecord(crctn_varname, anygid, vals, idx = -1)

                            ! make sure we get the right size of data
                            if ( nwrds /= (nlon+olap)*nlat ) then
                                write(stderr,*) method, " Size mismatch when reading the correction for", &
                                                        trim(history_vars_to_write(i)%var_name)
                                write(stderr,*) "   from storage! Expected ", (nlon+olap)*nlat, " but found", nwrds
                                flush(stderr)
                                call err_exit(method, -3)
                            end if

                            ! reshape into 2d field
                            vals2d(:,:) = reshape( vals(1:nwrds), (/nlon+olap, nlat/))

                            ! get the dimension ids for the parent variable
                            ncstat = nf90_inquire_variable(history_file_id, var_id, dimids = dimids)
                            call nc_error_handler(history_file_id, ncstat, error_num, &
                                        "Extracting dim ids for "//trim(history_vars_to_write(i)%var_name)// &
                                        " in "//trim(history_filename))
                            error_num = error_num + 1

                            ! add the correction variable!
                            call add_static_var(vals2d = vals2d, varname = crctn_varname, &
                                                file_id = history_file_id, dimids = dimids(1:2))

                        else
                            write(stderr,*) method, ": no correction found for ", trim(history_vars_to_write(i)%var_name)
                            write(stderr,*) "   not including in history file"
                            flush(stderr)
                        end if
                    end if
                end if
            end do
        end if
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Potentially write source/destination
        !   fraction fields (for conservative remaps)
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        if ( write_srcdst_frac ) then
            call add_regrid_source_dest_fracs(history_file_id)
        end if

        !~~~~~~~~~~~~~~~~~~~~
        ! Close and cleanup
        !~~~~~~~~~~~~~~~~~~~~
        ncstat = nf90_close(history_file_id)
        call nc_error_handler(history_file_id, ncstat, error_num, "closing "//trim(history_filename)//" after writing")
        if (allocated(crctn_varname)) deallocate(crctn_varname)
        if (allocated(method)) deallocate(method)
        if (allocated(history_vars_to_write)) deallocate(history_vars_to_write)
        if (allocated(uniq_short_grid_names)) deallocate(uniq_short_grid_names)
        if (allocated(vals2d)) deallocate(vals2d)
        if (associated(vals)) deallocate(vals)

    end subroutine history_write

    subroutine history_create(history_filename, history_file_id, date_of_sim_start, &
                                variable_list, grid_list)
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Initialize a history file's dimensions and variables
        !   and write the necessary grid coordinate variables
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        implicit none

        !~~~~~~~
        ! INPUTS
        !~~~~~~~
        character(*), intent(in ) :: history_filename
        character(*), intent(in ) :: date_of_sim_start ! used to define the time units via, "Days since date_of_sim_start"
        integer(isp), intent(out) :: history_file_id
        type(history_var_info), dimension(:), intent(in) :: variable_list
        character(16),          dimension(:), intent(in) :: grid_list

        !~~~~~~~
        ! LOCAL
        !~~~~~~~
        integer(isp)              :: ncstat, i, j, rc
        integer                   :: error_num
        integer                   :: num_vars, num_grids
        integer(isp)              :: nlon_id, nlat_id
        integer(isp)              :: time_dim_id, time_var_id
        integer(isp)              :: var_id
        integer                   :: grid_id
        integer(isp)              :: olap, nlat, nlon
        integer                   :: grid_info_ind
        character(:), allocatable :: method
        character(16)             :: short_grid_name
        character(16)             :: dim_var_name
        real, pointer, dimension(:,:) :: grid_lats => null() ! ugh these aren't used as pointers but we need to match
        real, pointer, dimension(:,:) :: grid_lons => null() !   the get_grid_coord interface..
        real, allocatable, dimension(:,:) :: lons_with_overlap
        real, allocatable, dimension(:,:) :: lats_with_overlap
        type(cpl_vinfo_t) :: tmp_vinfo

        method      = "history_create"
        error_num   = 1
        num_vars    = size(variable_list)
        num_grids   = size(grid_list)
        write(stdout,*) method, ": creating history file for ", num_vars, " across ", num_grids, " grids"

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Initiate history file and store meta data
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ncstat = nf90_create(history_filename, NF90_NETCDF4, history_file_id)
        call nc_error_handler(history_file_id, ncstat, error_num, "creating history file "//trim(history_filename))
        error_num = error_num+1

        ! runid
        ncstat = nf90_put_att(history_file_id, NF90_GLOBAL, "CCCma_runid", trim(env_runid) )
        call nc_error_handler(history_file_id, ncstat, error_num, "adding runid to "//trim(history_filename))
        error_num = error_num+1

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Define time dimension and variable
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ncstat = nf90_def_dim(history_file_id, "time", NF90_UNLIMITED, time_dim_id)
        call nc_error_handler(history_file_id, ncstat, error_num, "adding time dimension to "//trim(history_filename))
        error_num = error_num+1

        ncstat = nf90_def_var(history_file_id, "time", NF90_DOUBLE, (/time_dim_id/), time_var_id)
        call nc_error_handler(history_file_id, ncstat, error_num, "adding time variable to "//trim(history_filename))
        error_num = error_num+1

        ncstat = nf90_put_att(history_file_id, time_var_id, "units", "days since "//trim(date_of_sim_start))
        call nc_error_handler(history_file_id, ncstat, error_num, "add units to the time variable in "//trim(history_filename))
        error_num = error_num+1

        ncstat = nf90_put_att(history_file_id, time_var_id, "calendar", "365_day")
        call nc_error_handler(history_file_id, ncstat, error_num, "add calendar to the time variable in "//trim(history_filename))
        error_num = error_num+1

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Define each unique grid and store information for writing grid dim arrays
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

        if (num_grids > 0) then
            allocate(grid_dim_info(num_grids))
            flush(stdout)
            do i = 1, num_grids
                ! access grid params
                !--------------------
                ! grid name
                short_grid_name = grid_list(i)
                grid_dim_info(i)%short_grid_name = short_grid_name

                ! expected longitudinal overlap on housed variables
                !   (we need this because variable fields include overlaps and dimensions need to match)
                olap = -99
                do j = 1, num_vars
                    if ( trim(variable_list(j)%short_grid_name) == trim(short_grid_name) ) then
                        ! Pull overlap value from first variable on matching grid
                        ! ASSUMES THAT THE OVERLAP IS CONSISTENT FOR EACH GRID
                        tmp_vinfo = find_cpl_vinfo(name = variable_list(j)%var_name)
                        olap = tmp_vinfo%olap
                        exit
                    end if
                end do
                if ( olap < 0 ) then
                    write(stdout,*) method, ": note: due to lack of variables using  ", &
                                    trim(short_grid_name), ", overlap not determined - setting to 0."
                    olap = 0
                    flush(stdout)
                end if
                grid_dim_info(i)%expected_lon_overlap = olap

                ! set the lon/lat dims
                grid_id = find_grid_id(grid_name = short_grid_name)
                nlon = cpl_grid(grid_id)%nx + olap
                nlat = cpl_grid(grid_id)%ny

                ! define dimensions
                !-------------------
                ! extents
                dim_var_name = "nlon_"//trim(adjustl(short_grid_name))
                ncstat = nf90_def_dim(history_file_id, trim(dim_var_name), nlon, nlon_id)
                call nc_error_handler(history_file_id, ncstat, error_num, "defining "//trim(dim_var_name))
                error_num = error_num+1

                dim_var_name = "nlat_"//trim(adjustl(short_grid_name))
                ncstat = nf90_def_dim(history_file_id, trim(dim_var_name), nlat, nlat_id)
                call nc_error_handler(history_file_id, ncstat, error_num, "defining "//trim(dim_var_name))
                error_num = error_num+1

                ! coordinate variables
                dim_var_name = "lon_"//trim(adjustl(short_grid_name))
                ncstat = nf90_def_var(history_file_id, trim(dim_var_name), NF90_DOUBLE, &
                                        (/nlon_id, nlat_id/), grid_dim_info(i)%lons_id)
                call nc_error_handler(history_file_id, ncstat, error_num, "defining "//trim(dim_var_name))
                error_num = error_num+1

                dim_var_name = "lat_"//trim(adjustl(short_grid_name))
                ncstat = nf90_def_var(history_file_id, trim(dim_var_name), NF90_DOUBLE, &
                                        (/nlon_id, nlat_id/), grid_dim_info(i)%lats_id)
                call nc_error_handler(history_file_id, ncstat, error_num, "defining "//trim(dim_var_name))
                error_num = error_num+1
            end do
        end if

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! define each variable on the appropriate grid
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        if (num_vars > 0) then
            do i = 1, num_vars
                ! get the grid name, and extract the necessary index of the dimension id array
                short_grid_name = variable_list(i)%short_grid_name
                do j = 1, num_grids
                    if ( trim(adjustl(short_grid_name)) == trim(adjustl(grid_dim_info(j)%short_grid_name)) ) then
                        grid_info_ind = j
                        exit
                    end if
                end do
                ! get additional variable info (for meta data)
                tmp_vinfo = find_cpl_vinfo(name = variable_list(i)%var_name)

                ! define variable
                ncstat = nf90_def_var(history_file_id, trim(adjustl(variable_list(i)%var_name)), NF90_DOUBLE, &
                                      (/grid_dim_info(grid_info_ind)%lons_id, grid_dim_info(grid_info_ind)%lats_id, time_var_id/), &
                                      var_id)
                call nc_error_handler(history_file_id, ncstat, error_num, "defining "//trim(variable_list(i)%var_name))
                error_num = error_num+1

                ! add long name
                ncstat = nf90_put_att(history_file_id, var_id, "long_name", trim(tmp_vinfo%long_name))
                call nc_error_handler(history_file_id, ncstat, error_num, "adding long name to"//trim(variable_list(i)%var_name))
                error_num = error_num+1

                ! add units
                ncstat = nf90_put_att(history_file_id, var_id, "units", trim(tmp_vinfo%units))
                call nc_error_handler(history_file_id, ncstat, error_num, "adding units to"//trim(variable_list(i)%var_name))
                error_num = error_num+1
            end do
        end if
        !~~~~~~~~~~~~~~~~~~~~~~~~
        ! close definition state
        !~~~~~~~~~~~~~~~~~~~~~~~~
        ncstat = nf90_enddef(history_file_id)
        call nc_error_handler(history_file_id, ncstat, error_num, "exiting definition mode")
        error_num = error_num+1
        if (num_grids > 0) then
            do i = 1, num_grids
                short_grid_name = grid_dim_info(i)%short_grid_name
                grid_id = find_grid_id(grid_name = short_grid_name)
                if (grid_id .eq.0) cycle
                !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
                ! write lon/lat arrays, accounting for long overlap
                !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
                !   Note: there is a legacy, implicit convention used here
                !       olap = 1, means one overlap on one side of the lon grid,
                !       while olap = 2 means one overlap on each side on the lon grid

                ! get raw grid arrays
                call get_grid_coord(grid_lons, grid_id, "center", 1)
                call get_grid_coord(grid_lats, grid_id, "center", 2)
                ! add overlap columns
                olap = grid_dim_info(i)%expected_lon_overlap

                !-- lons
                if ( allocated(lons_with_overlap) ) then
                    deallocate(lons_with_overlap)
                end if
                call add_overlaps(lons_with_overlap, grid_lons, olap, rc)
                if ( rc /= 0 ) then
                    write(stderr,*) method, "Failed to produce a grid lon array with overlaps for "//trim(short_grid_name)//"!"
                    call err_exit(method,-3)
                end if

                !-- lats
                if ( allocated(lats_with_overlap) ) then
                    deallocate(lats_with_overlap)
                end if
                call add_overlaps(lats_with_overlap, grid_lats, olap, rc)
                if ( rc /= 0 ) then
                    write(stderr,*) method, "Failed to produce a grid lat array with overlaps for "//trim(short_grid_name)//"!"
                    call err_exit(method,-4)
                end if

                ! write lons
                ncstat = nf90_put_var(history_file_id, grid_dim_info(i)%lons_id, lons_with_overlap)
                call nc_error_handler(history_file_id, ncstat, error_num, "assigning lons for "//trim(short_grid_name))
                error_num = error_num+1

                ! write lats
                ncstat = nf90_put_var(history_file_id, grid_dim_info(i)%lats_id, lats_with_overlap)
                call nc_error_handler(history_file_id, ncstat, error_num, "assigning lats for "//trim(short_grid_name))
                error_num = error_num+1
                !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
                ! Add and write any grid specific fields
                !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
                call add_grid_specific_fields(grid_name = trim(short_grid_name), file_id = history_file_id,             &
                                                lons_id = grid_dim_info(i)%lons_id, lats_id = grid_dim_info(i)%lats_id, &
                                                olap = olap)
            end do
        end if

        !~~~~~~~~~~
        ! Clean up
        !~~~~~~~~~~
        deallocate(method)
    end subroutine history_create

    subroutine add_regrid_source_dest_fracs(file_id)
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Loop over all regrid operations and, if conservative, try to add the
        !   source and destination fractions to the history file
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        use ccc_esmf, only: regrid_list, regrid_t, n_regrid_list
        use ccc_esmf, only: id_river_grid
        implicit none

        !~~~~~~~~
        ! Inputs
        !~~~~~~~~
        integer(isp), intent(in) :: file_id      ! netcdf file id

        !~~~~~~~
        ! Local
        !~~~~~~~
        integer(isp) :: i, ncstat, rc
        integer      :: src_grid_id, dst_grid_id
        integer(isp) :: regrid_id, tmp_id
        integer(isp) :: src_grid_olap, dst_grid_olap
        integer(isp), dimension(2):: src_grid_dimids, dst_grid_dimids
        character(:), allocatable :: method
        character(:), allocatable :: src_grid_name
        character(:), allocatable :: dst_grid_name
        character(:), allocatable :: srcfrac_var_name
        character(:), allocatable :: dstfrac_var_name
        character(1) :: use_src_mask_str, use_dst_mask_str
        logical :: regrid_is_conservative
        logical :: srcfrac_present
        logical :: dstfrac_present
        real(kind = dp), allocatable, dimension(:,:) :: wrk_array

        method = "add_regrid_source_dest_fracs"

        do i = 1, n_regrid_list

            if (regrid_list(i)%src_grid_id.eq. id_river_grid) cycle
            if (regrid_list(i)%dst_grid_id.eq. id_river_grid) cycle

            ! Check if this method is conservative
            select case(trim(regrid_list(i)%regrid_method))
                case ('conservative', 'conserve', 'cv', 'conserve_2nd')
                    regrid_is_conservative = .true.
                case default
                    regrid_is_conservative = .false.
            end select

            ! If conservative, we want the source/dest fractions in the history file
            if ( regrid_is_conservative ) then

                ! determine associated grids
                src_grid_id = regrid_list(i)%src_grid_id
                src_grid_name = trim(find_grid_name(src_grid_id))
                dst_grid_id = regrid_list(i)%dst_grid_id
                dst_grid_name = trim(find_grid_name(dst_grid_id))
                if (trim(src_grid_name).eq.'riv') cycle
                if (trim(dst_grid_name).eq.'riv') cycle


                ! determine names
                write(use_src_mask_str,'(L1)') regrid_list(i)%use_src_mask
                write(use_dst_mask_str,'(L1)') regrid_list(i)%use_dst_mask
                srcfrac_var_name = trim(src_grid_name)//"2"//trim(dst_grid_name)//&
                                    "_srcmask"//use_src_mask_str//&
                                    "_dstmask"//use_dst_mask_str//&
                                    "_"//trim(regrid_list(i)%regrid_method)//&
                                    "_"//trim(regrid_list(i)%norm_type)//"_srcfrac"
                dstfrac_var_name = trim(src_grid_name)//"2"//trim(dst_grid_name)//&
                                    "_srcmask"//use_src_mask_str//&
                                    "_dstmask"//use_dst_mask_str//&
                                    "_"//trim(regrid_list(i)%regrid_method)//&
                                    "_"//trim(regrid_list(i)%norm_type)//"_dstfrac"

                ! check if vars are already in file
                !-- srcfrac
                ncstat = nf90_inq_varid(file_id, srcfrac_var_name, tmp_id)
                if ( ncstat == NF90_NOERR ) then
                    srcfrac_present = .true.
                else
                    srcfrac_present = .false.
                end if

                !-- dstfrac
                ncstat = nf90_inq_varid(file_id, dstfrac_var_name, tmp_id)
                if ( ncstat == NF90_NOERR ) then
                    dstfrac_present = .true.
                else
                    dstfrac_present = .false.
                end if

                ! add source fraction
                if ( .not. srcfrac_present ) then
                    call find_grid_info(src_grid_name, src_grid_dimids, src_grid_olap)

                    call add_overlaps(wrk_array, regrid_list(i)%src_frac, src_grid_olap, rc)
                    if ( rc /= 0 ) then
                        write(stderr,*) method//": failed to add overlaps to the source fraction!"
                        flush(stderr)
                        call err_exit(method,-1)
                    end if

                    call add_static_var(vals2d = wrk_array, varname = srcfrac_var_name, &
                                        file_id = file_id, dimids = src_grid_dimids)
                end if

                ! add dest fraction
                if ( .not. dstfrac_present ) then
                    call find_grid_info(dst_grid_name, dst_grid_dimids, dst_grid_olap)

                    call add_overlaps(wrk_array, regrid_list(i)%dst_frac, dst_grid_olap, rc)
                    if ( rc /= 0 ) then
                        write(stderr,*) method//": failed to add overlaps to the dest fraction!"
                        flush(stderr)
                        call err_exit(method,-2)
                    end if

                    call add_static_var(vals2d = wrk_array, varname = dstfrac_var_name, &
                                        file_id = file_id, dimids = dst_grid_dimids)
                end if

                deallocate(srcfrac_var_name, dstfrac_var_name, src_grid_name, dst_grid_name)
            end if
        end do

        deallocate(method)
        if ( allocated(wrk_array) ) then
            deallocate(wrk_array)
        end if
        contains
            function find_grid_name(grid_id) result(grid_name)
                use ccc_esmf, only: id_atm_grid, id_atm_yin_grid, id_atm_yang_grid
                use ccc_esmf, only: id_ocn_grid, id_river_grid
                implicit none
                integer, intent(in) :: grid_id
                character(12) :: grid_name

                if ( grid_id == id_atm_grid ) then
                    grid_name = "atm"
                else if ( grid_id == id_atm_yin_grid ) then
                    grid_name = "atm_yin"
                else if ( grid_id == id_atm_yang_grid ) then
                    grid_name = "atm_yang"
                else if ( grid_id == id_ocn_grid ) then
                    grid_name = "ocn"
                else if ( grid_id == id_river_grid ) then
                    grid_name = "riv"
                else
                    write(stdout,*) "find_grid_name: unsupported grid id! grid_id =",grid_id
                    flush(stdout)
                    call err_exit("find_grid_name",-1)
                end if
            end function find_grid_name
    end subroutine add_regrid_source_dest_fracs

    subroutine find_grid_info(grid_name, grid_dimids, grid_olap)
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! With the grid name, find the lat/lon ids within the history file
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        implicit none
        character(*),               intent(in ) :: grid_name
        integer(isp), dimension(2), intent(out) :: grid_dimids
        integer(isp),               intent(out) :: grid_olap
        integer :: i

        do i = 1, size(grid_dim_info)
            if ( trim(grid_dim_info(i)%short_grid_name) == trim(grid_name) ) then
                grid_dimids(1) = grid_dim_info(i)%lons_id
                grid_dimids(2) = grid_dim_info(i)%lats_id
                grid_olap = grid_dim_info(i)%expected_lon_overlap
                exit
            end if
        end do

    end subroutine find_grid_info

    subroutine add_static_var(vals2d, varname, file_id, dimids, long_name, units)
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Add a static variable to an existing netcdf file
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        implicit none

        !~~~~~~~~
        ! Inputs
        !~~~~~~~~
        real(kind = dp), dimension(:,:), intent(in) :: vals2d
        character(*),                    intent(in) :: varname
        integer(isp),                    intent(in) :: file_id
        integer(isp), dimension(2),      intent(in) :: dimids
        character(*),          optional, intent(in) :: long_name
        character(*),          optional, intent(in) :: units

        !~~~~~~~
        ! Local
        !~~~~~~~
        integer(isp) :: ncstat
        integer(isp) :: var_id
        integer      :: error_num
        integer(isp) :: lon_size, lat_size
        character(:), allocatable :: method

        method = "add_static_var"
        lon_size = size(vals2d,1)
        lat_size = size(vals2d,2)

        ! re-enter definition mode
        ncstat = nf90_redef(file_id)
        call nc_error_handler(file_id, ncstat, 1, method//": re-entering definition mode!")

        ! define new variable
        ncstat = nf90_def_var(file_id, varname, NF90_DOUBLE, dimids, var_id)
        call nc_error_handler(file_id, ncstat, 2, method//": defining new variable --> "//varname//" <--")

        ! (potentially) add long name
        if ( present(long_name) ) then
            ncstat = nf90_put_att(file_id, var_id, "long_name", long_name)
            call nc_error_handler(file_id, ncstat, 3, method//": adding 'long_name' for --> "//varname//" <--")
        end if

        ! (potentially) add units
        if ( present(units) ) then
            ncstat = nf90_put_att(file_id, var_id, "units", units)
            call nc_error_handler(file_id, ncstat, 4, method//": adding 'units' for --> "//varname//" <--")
        end if

        ! exit definition mode
        ncstat = nf90_enddef(file_id)
        call nc_error_handler(file_id, ncstat, 5, method//": exiting definition mode!")

        ! write the variable
        ncstat = nf90_put_var(file_id, var_id, vals2d, start = (/ 1_isp, 1_isp /), &
                                count = (/lon_size, lat_size/))
        call nc_error_handler(file_id, ncstat, 6, method//": writing values for"//varname)
        deallocate(method)
    end subroutine add_static_var

    subroutine add_grid_specific_fields(grid_name, file_id, lons_id, lats_id, olap)
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Add grid specific fields to the desired netcdf file
        !
        !   It would be better to try to define grids in such a
        !   way that we don't need this routine. However, as of now,
        !   the coupler does not support arbitrary grids. When work is
        !   done to do that, this routine should be removed.
        !
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        use com_cpl, only : nemo_tmask, ocn_grid_cell_area, nemo_tmask_yin, nemo_tmask_yang
        use com_cpl, only : atm_cell_areas_yin, atm_panel_weights_yin, atm_fland_yin, diff_flno_yin
        use com_cpl, only : atm_cell_areas_yang, atm_panel_weights_yang, atm_fland_yang, diff_flno_yang
        use com_cpl, only : atm_grid_cell_area, atm_flno_2d, nemo_tmask_spc, diff_flno_spc
        implicit none

        !~~~~~~~~
        ! Inputs
        !~~~~~~~~
        character(*), intent(in) :: grid_name
        integer(isp), intent(in) :: file_id
        integer(isp), intent(in) :: lons_id
        integer(isp), intent(in) :: lats_id
        integer(isp), intent(in) :: olap

        !~~~~~~~
        ! Local
        !~~~~~~~
        integer(isp) :: ncstat, rc
        real(kind=dp), allocatable, dimension(:,:) :: work_array
        character(:), allocatable :: method
        method = "add_grid_specific_fields for "//trim(grid_name)

        select case (trim(grid_name))
            case("riv")
                return
            case("ocn")
                ! the tmask already had the overlaps added
                call add_static_var(vals2d = nemo_tmask, varname = "nemo_tmask", &
                                    file_id = file_id, dimids = (/lons_id, lats_id/), &
                                    long_name = "nemo_tmask", units = "1")

                ! the ocean grid cell area was pulled right from the grid definition
                !   so it DOESN'T include overlaps. Need to add them
                call add_overlaps(work_array, ocn_grid_cell_area, olap, rc)
                if ( rc /= 0 ) then
                    call err_exit(method//": add overlaps for cell areas", -1)
                end if
                call add_static_var(vals2d = work_array, varname = "cell_area_ocn", &
                                    file_id = file_id, dimids = (/lons_id, lats_id/), &
                                    long_name = "Cell Areas Ocn", units = "m^2")

            case("atm")
                ! cell areas
                call add_overlaps(work_array, atm_grid_cell_area, olap, rc)
                if ( rc /= 0 ) then
                    call err_exit(method//": add overlaps for AGCM spectral cell areas", -1)
                end if
                call add_static_var(vals2d = work_array, varname = "atm_grid_cell_area", &
                                    file_id = file_id, dimids = (/lons_id, lats_id/), &
                                    long_name = "AGCM Spectral Grid Cell Area", units = "m^2")

                ! land fraction (non ocean)
                call add_overlaps(work_array, atm_flno_2d, olap, rc)
                if ( rc /= 0 ) then
                    call err_exit(method//": add overlaps for AGCM spectral land fraction", -1)
                end if
                call add_static_var(vals2d = work_array, varname = "fland_atm", &
                                    file_id = file_id, dimids = (/lons_id, lats_id/), &
                                    long_name = "AGCM Fractional Land Mask", units = "1" )

                                !--- add nemo_tmask on yin 
                call add_overlaps(work_array, nemo_tmask_spc, olap, rc)
                if ( rc /= 0 ) then
                    call err_exit(method//": add overlaps for spectral nemo tmask", -1)
                end if
                call add_static_var(vals2d = work_array, varname = "nemo_tmask_spc", &
                                    file_id = file_id, dimids = (/lons_id, lats_id/), &
                                    long_name = "NEMO tmask remapped onto spectral grid", units = "1" )

                !--- add difference in canam/nemo masks on yin
                call add_overlaps(work_array, diff_flno_spc, olap, rc)
                if ( rc /= 0 ) then
                    call err_exit(method//": add overlaps for spectral land fraction difference", -1)
                end if
                call add_static_var(vals2d = work_array, varname = "flno_tmask_diff_spc", &
                                    file_id = file_id, dimids = (/lons_id, lats_id/), &
                                    long_name = "Diff between atm fland and NEMO tmask remapped onto spectral grid", units = "1" )

            case("atm_yin")
                ! cell areas
                call add_overlaps(work_array, atm_cell_areas_yin, olap, rc)
                if ( rc /= 0 ) then
                    call err_exit(method//": add overlaps for yin cell areas", -1)
                end if
                call add_static_var(vals2d = work_array, varname = "cell_area_atm_yin", &
                                    file_id = file_id, dimids = (/lons_id, lats_id/), &
                                    long_name = "Cell Areas Yin", units = "m^2")

                ! goddard weights
                call add_overlaps(work_array, atm_panel_weights_yin, olap, rc)
                if ( rc /= 0 ) then
                    call err_exit(method//": add overlaps for yin goddard weights", -1)
                end if
                call add_static_var(vals2d = work_array, varname = "god_weights_atm_yin", &
                                    file_id = file_id, dimids = (/lons_id, lats_id/), &
                                    long_name = "Goddard Weights Yin", units = "1")

                ! land fraction (non ocean)
                call add_overlaps(work_array, atm_fland_yin, olap, rc)
                if ( rc /= 0 ) then
                    call err_exit(method//": add overlaps for yin land fraction", -1)
                end if
                call add_static_var(vals2d = work_array, varname = "flno_atm_yin", &
                                    file_id = file_id, dimids = (/lons_id, lats_id/), &
                                    long_name = "Land Fraction (non ocean)", units = "1" )

                !--- add nemo_tmask on yin 
                call add_overlaps(work_array, nemo_tmask_yin, olap, rc)
                if ( rc /= 0 ) then
                    call err_exit(method//": add overlaps for yin nemo tmask", -1)
                end if
                call add_static_var(vals2d = work_array, varname = "nemo_tmask_yin", &
                                    file_id = file_id, dimids = (/lons_id, lats_id/), &
                                    long_name = "NEMO tmask remapped onto yin grid", units = "1" )

                !--- add difference in canam/nemo masks on yin
                call add_overlaps(work_array, diff_flno_yin, olap, rc)
                if ( rc /= 0 ) then
                    call err_exit(method//": add overlaps for yin land fraction difference", -1)
                end if
                call add_static_var(vals2d = work_array, varname = "flno_tmask_diff_yin", &
                                    file_id = file_id, dimids = (/lons_id, lats_id/), &
                                    long_name = "Diff between atm fland and NEMO tmask remapped onto yin grid", units = "1" )

            case("atm_yang")
                ! cell areas
                call add_overlaps(work_array, atm_cell_areas_yang, olap, rc)
                if ( rc /= 0 ) then
                    call err_exit(method//": add overlaps for yang cell areas", -1)
                end if
                call add_static_var(vals2d = work_array, varname = "cell_area_atm_yang", &
                                    file_id = file_id, dimids = (/lons_id, lats_id/), &
                                    long_name = "Cell Areas Yang", units = "m^2")

                ! goddard weights
                call add_overlaps(work_array, atm_panel_weights_yang, olap, rc)
                if ( rc /= 0 ) then
                    call err_exit(method//": add overlaps for yang goddard weights", -1)
                end if
                call add_static_var(vals2d = work_array, varname = "god_weights_atm_yang", &
                                    file_id = file_id, dimids = (/lons_id, lats_id/), &
                                    long_name = "Goddard Weights Yang", units = "1")

                ! land fraction (non ocean)
                call add_overlaps(work_array, atm_fland_yang, olap, rc)
                if ( rc /= 0 ) then
                    call err_exit(method//": add overlaps for yang land fraction", -1)
                end if
                call add_static_var(vals2d = work_array, varname = "flno_atm_yang", &
                                    file_id = file_id, dimids = (/lons_id, lats_id/), &
                                    long_name = "Land Fraction (non ocean)", units = "1" )

                 !--- add nemo_tmask on yang 
                call add_overlaps(work_array, nemo_tmask_yang, olap, rc)
                if ( rc /= 0 ) then
                    call err_exit(method//": add overlaps for yin land fraction", -1)
                end if
                call add_static_var(vals2d = work_array, varname = "nemo_tmask_yang", &
                                    file_id = file_id, dimids = (/lons_id, lats_id/), &
                                    long_name = "NEMO tmask remapped onto yang grid", units = "1" )

                !--- add difference in canam/nemo masks on yang
                call add_overlaps(work_array, diff_flno_yang, olap, rc)
                if ( rc /= 0 ) then
                    call err_exit(method//": add overlaps for yang land fraction difference", -1)
                end if
                call add_static_var(vals2d = work_array, varname = "flno_tmask_diff_yang", &
                                    file_id = file_id, dimids = (/lons_id, lats_id/), &
                                    long_name = "Diff between atm fland and NEMO tmask remapped onto yang grid", units = "1" )

            case default
                ! no special consideration needed
                return
        end select

        deallocate(method)
        if ( allocated(work_array) ) then
            deallocate(work_array)
        end if
    end subroutine add_grid_specific_fields

    subroutine determine_history_vars(history_vars, uniq_short_grid_names)
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Determine the variables, from the global coupler variable list, that should
        !   be in the history file, and note how many unique grids should be considered
        !
        !   Notes:
        !       - TODO: at some point this will need to account for
        !           what timestep we are on (i.e. for serial coupling
        !           when we might not want every thing in the history file
        !           at every time step)
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        implicit none

        !~~~~~~~
        ! INPUTS
        !~~~~~~~
        type(history_var_info), allocatable, dimension(:), intent(out) :: history_vars
        character(len=16),      allocatable, dimension(:), intent(out) :: uniq_short_grid_names

        !~~~~~~~
        ! LOCAL
        !~~~~~~~
        integer                                :: i,j
        integer                                :: num_uniq_grids, num_history_vars
        character(:), allocatable              :: method
        type(history_var_info), dimension(100) :: tmp_history_vars          ! work space to hold var info as we the variable list
        character(len=16), dimension(10)       :: tmp_uniq_short_grid_names ! work space to hold short grid names
        character(len=16)                      :: short_grid_name
        logical                                :: grid_already_flagged

        method = "determine_history_vars"
        tmp_uniq_short_grid_names(:) = ""

        num_uniq_grids   = 0
        num_history_vars = 0
        do i = 1, size(cpl_var_list)
            ! add variable to output list, if variable is not screened to ignore 
            ! AND user defines variable-specific save_to_history=.true. (via namelist)
            if (.not. is_ignored_variable(cpl_var_list(i))) then
                short_grid_name = cpl_var_list(i)%grid
                if (cpl_var_list(i)%save_to_history) then 
                    num_history_vars = num_history_vars + 1
                    ! store the name
                    tmp_history_vars(num_history_vars)%var_name = cpl_var_list(i)%name
                    tmp_history_vars(num_history_vars)%short_grid_name = short_grid_name
                end if

                ! check if this is a new unique grid and add it to list of unique grids if it is
                grid_already_flagged = .false.
                do j = 1, size(tmp_uniq_short_grid_names)
                  if ( trim(adjustl(short_grid_name)) == trim(adjustl(tmp_uniq_short_grid_names(j))) ) then
                    grid_already_flagged = .true.
                    exit
                  end if
                end do
                if ( .not. grid_already_flagged ) then
                  num_uniq_grids = num_uniq_grids + 1
                  tmp_uniq_short_grid_names(num_uniq_grids) = short_grid_name
                end if
            end if
        end do

        !~~~~~~~~~~~~~~~~~~~~~~~~
        ! Store in output arrays
        !~~~~~~~~~~~~~~~~~~~~~~~~
        if (num_history_vars > 0) then
            allocate(history_vars(num_history_vars))
            do i = 1, num_history_vars
                history_vars(i)%var_name        = tmp_history_vars(i)%var_name
                history_vars(i)%short_grid_name = tmp_history_vars(i)%short_grid_name
            end do

        else
            if (write_fields_history) then
                write(stderr,*) method, ": Error: write_fields_history = .true. but 0 variables selected."
                call err_exit(method,-1)
            end if
        end if

        if  (num_uniq_grids > 0) then
            allocate(uniq_short_grid_names(num_uniq_grids))
            do i = 1, num_uniq_grids
                uniq_short_grid_names(i) = tmp_uniq_short_grid_names(i)
            end do
        end if

        !~~~~~~~~~~
        ! Clean up
        !~~~~~~~~~~
        deallocate(method)

        contains
            function is_ignored_variable(var_info)
                !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
                ! logical function to flag ignored variables
                !
                ! This is a hack to avoid message variables and temporary variables
                !   that the coupler infrastructure injects into the variable list.
                !   We should be wary of making this too complex. A refactor is probably
                !   necessary to more robustly decide what variables we want to write
                !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
                implicit none
                type(cpl_vinfo_t), intent(in) :: var_info
                logical :: is_ignored_variable

                is_ignored_variable = .false.

                ! check grid
                select case( trim(var_info%grid) )
                    case ("msg","area_grid","frac_grid")
                        is_ignored_variable = .true.
                end select

                ! check for specific names
                select case( trim(var_info%name) )
                    ! we don't want these defined with a time dimension
                    case ("FLND_atm_yin","FLND_atm_yang","GMSK_atm_yin","GMSK_atm_yang")
                        is_ignored_variable = .true.
                end select

                ! check for correction vars (they get added in a different place without time dimensions)
                if ( index(trim(var_info%name), "_crctn") > 0 ) then
                    is_ignored_variable = .true.
                end if

            end function is_ignored_variable


    end subroutine determine_history_vars

    subroutine add_overlaps_sp(array_with_olap, array, olap, return_code)
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Expand dimensions of the input array, to produce a new array
        !   with overlaps added
        !
        !   Currently, there is a legacy, implicit assumption, and convention
        !   used here:
        !       1. overlaps only apply to the longitudinal direction and
        !       2. if olap = 1, there is one overlap column at the END of
        !           the longitudinal direction
        !       3. if olap = 2, there is one overlap column added at BOTH
        !           the beginning and end of the longitudinal direction
        !
        !   If olap = 0, we just return the same size array.
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        implicit none

        !~~~~~~~~~
        ! Outputs
        !~~~~~~~~~
        real(sp), allocatable, dimension(:,:), intent(out) :: array_with_olap
        integer(isp),                          intent(out) :: return_code

        !~~~~~~~~
        ! Inputs
        !~~~~~~~~
        real(sp), dimension(:,:), intent(in) :: array
        integer(isp),             intent(in) :: olap

        !~~~~~~~
        ! Local
        !~~~~~~~
        integer :: nlon, nlat
        character(:), allocatable :: method

        method = "add_overlaps_defreals"
        return_code = -1

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Get dimensions of input array
        !   and allocate new array
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        nlon = size(array,1)
        nlat = size(array,2)
        allocate(array_with_olap(nlon+olap,nlat))

        !~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Populate overlap columns
        !~~~~~~~~~~~~~~~~~~~~~~~~~~
        select case (olap)
            case (0)
                array_with_olap(:,:) = array(:,:)
                return_code = 0
            case (1)
                array_with_olap(1:nlon,:) = array(:,:) ! interior points
                array_with_olap(nlon+1,:) = array(1,:) ! end of lon. direction
                return_code = 0
            case (2)
                array_with_olap(2:nlon+1,:) = array(1:nlon,:) ! interior points
                array_with_olap(1       ,:) = array(nlon  ,:) ! end of lon. direction
                array_with_olap(nlon+2  ,:) = array(1     ,:) ! start of lon. direction
                return_code = 0
            case default
                write(stderr,*) method, "unsupported overlap value! Must be 0,1,2"
                write(stderr,*) "   but got --->", olap, "<---"
                flush(stderr)
                deallocate(array_with_olap)
        end select

        !~~~~~~~~~
        ! Clean up
        !~~~~~~~~~
        deallocate(method)

    end subroutine add_overlaps_sp

    subroutine add_overlaps_dp(array_with_olap, array, olap, return_code)
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Expand dimensions of the input array, to produce a new array
        !   with overlaps added
        !
        !   Currently, there is a legacy, implicit assumption, and convention
        !   used here:
        !       1. overlaps only apply to the longitudinal direction and
        !       2. if olap = 1, there is one overlap column at the END of
        !           the longitudinal direction
        !       3. if olap = 2, there is one overlap column added at BOTH
        !           the beginning and end of the longitudinal direction
        !
        !   If olap = 0, we just return the same size array.
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        implicit none

        !~~~~~~~~~
        ! Outputs
        !~~~~~~~~~
        real(kind=dp), allocatable, dimension(:,:), intent(out) :: array_with_olap
        integer(isp),                               intent(out) :: return_code

        !~~~~~~~~
        ! Inputs
        !~~~~~~~~
        real(kind=dp), dimension(:,:), intent(in)    :: array
        integer(isp),                  intent(in)    :: olap

        !~~~~~~~
        ! Local
        !~~~~~~~
        integer :: nlon, nlat
        character(:), allocatable :: method

        method = "add_overlaps_dp"
        return_code = -1

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Get dimensions of input array
        !   and allocate new array
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        nlon = size(array,1)
        nlat = size(array,2)
        allocate(array_with_olap(nlon+olap,nlat))

        !~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Populate overlap columns
        !~~~~~~~~~~~~~~~~~~~~~~~~~~
        select case (olap)
            case (0)
                array_with_olap(:,:) = array(:,:)
                return_code = 0
            case (1)
                array_with_olap(1:nlon,:) = array(:,:) ! interior points
                array_with_olap(nlon+1,:) = array(1,:) ! end of lon. direction
                return_code = 0
            case (2)
                array_with_olap(2:nlon+1,:) = array(1:nlon,:) ! interior points
                array_with_olap(1       ,:) = array(nlon  ,:) ! end of lon. direction
                array_with_olap(nlon+2  ,:) = array(1     ,:) ! start of lon. direction
                return_code = 0
            case default
                write(stderr,*) method, "unsupported overlap value! Must be 0,1,2"
                write(stderr,*) "   but got --->", olap, "<---"
                flush(stderr)
                deallocate(array_with_olap)
        end select

        !~~~~~~~~~
        ! Clean up
        !~~~~~~~~~
        deallocate(method)

    end subroutine add_overlaps_dp

    subroutine heat_budgets_write_yy

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Write coupler heat budget file at every time step 
        !
        ! This is called by prepare_nemo_fields_from_yy_agcm_grid() when write_heat_budgets is true
        ! It is built when the Yin-Yang grids are used, the "mono grid" hasn't be coded yet.
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        
        real(kind = dp), pointer, dimension(:) :: tmp_target_field1 => null()
        real(kind = dp), pointer, dimension(:) :: tmp_target_field2 => null()
        real(kind = dp), pointer, dimension(:) :: tmp_target_field3 => null()
        real(kind = dp), pointer, dimension(:) :: tmp_yin_src_fld1  => null()
        real(kind = dp), pointer, dimension(:) :: tmp_yin_src_fld2  => null()
        real(kind = dp), pointer, dimension(:) :: tmp_yin_src_fld3  => null()
        real(kind = dp), pointer, dimension(:) :: tmp_yang_src_fld1 => null()
        real(kind = dp), pointer, dimension(:) :: tmp_yang_src_fld2 => null()
        real(kind = dp), pointer, dimension(:) :: tmp_yang_src_fld3 => null()
        real(kind=8), dimension(:)  , pointer :: area_data => null()
        real(kind=8), allocatable, dimension(:,:) :: glo_tmask 
        logical :: exist_file  
        character(64) :: msg
        real(kind = dp) :: value_YY_glb, value_ORCA_glb
        integer :: rec_size
        !--- Latent heat of fusion for fresh ice or snow (J/kg)
        real(kind=8), parameter :: Lfub = 0.334e6


          ! ATM and OCN constant
          allocate(tmp_yang_src_fld1(atm_nlon*atm_nlat) ,tmp_yin_src_fld1(atm_nlon*atm_nlat))
          tmp_yang_src_fld1 = reshape( atm_panel_weights_yang * atm_cell_areas_yang * (1 - atm_fland_yang),(/ atm_nlon*atm_nlat/))
          tmp_yin_src_fld1  = reshape( atm_panel_weights_yin  * atm_cell_areas_yin  * (1 - atm_fland_yin) ,(/ atm_nlon*atm_nlat/))
          value_YY_glb = sum( tmp_yang_src_fld1 + tmp_yin_src_fld1 ) * 1e-15

          allocate( tmp_target_field1(nemo_jpiglo*nemo_jpjglo) )
          allocate( glo_tmask(nemo_jpiglo,nemo_jpjglo) )
          glo_tmask=nemo_tmask
          if (olap_o.ne.0.) then !overlap column present, remove them from the global integral
             glo_tmask(int(olap_o/2),:)=0.
             glo_tmask(nlon_o+olap_o,:)=0.
          endif
          tmp_target_field1  = reshape (nemo_e1t * nemo_e2t * glo_tmask, (/nemo_jpiglo*nemo_jpjglo/))
          value_ORCA_glb = sum( tmp_target_field1 )

          ! Create the file and have the variables definition
          inquire(file =cpl_heat_budget_file, exist = exist_file)
          if (.not.exist_file) then

            ncstat = nf90_create(cpl_heat_budget_file, ior(NF90_NETCDF4,NF90_CLOBBER), fid)
            ncstat = nf90_def_dim(fid, "time", NF90_UNLIMITED, dimid(0))
            ncstat = nf90_def_var(fid, "time", NF90_INT, (/ dimid(0) /), vid(1) )
            write(msg,'(a, i4.4, a, i2.2, a, i2.2)'),"seconds since ",sim_start_year,"-",sim_start_month,"-",sim_start_day
            ncstat = nf90_put_att( fid, vid(1), "units", trim(msg))
            ncstat = nf90_put_att( fid, vid(1), "calendar", "noleap")
             ! atm 
            ncstat = nf90_def_var(fid, "Area_YY_glb", NF90_DOUBLE, vid(2) )
            ncstat = nf90_put_att( fid, vid(2), "units", "1e15 m²")
            ncstat = nf90_def_var(fid, "BEGO_glb", NF90_DOUBLE, (/ dimid(0) /), vid(3) )
            ncstat = nf90_put_att( fid, vid(3), "long_name", "Total heat flux over ocean")
            ncstat = nf90_put_att( fid, vid(3), "units", "PW")
            ncstat = nf90_def_var(fid, "BEGI_glb", NF90_DOUBLE, (/ dimid(0) /), vid(4) )
            ncstat = nf90_put_att( fid, vid(4), "long_name", "Total heat flux over Sea Ice")
            ncstat = nf90_put_att( fid, vid(4), "units", "PW")
            ncstat = nf90_def_var(fid, "FSGO_glb", NF90_DOUBLE, (/ dimid(0) /), vid(5) )
            ncstat = nf90_put_att( fid, vid(5), "long_name", "Solar Flux Over Ocean")
            ncstat = nf90_put_att( fid, vid(5), "units", "PW")
            ncstat = nf90_def_var(fid, "FGSI_glb", NF90_DOUBLE, (/ dimid(0) /), vid(6) )
            ncstat = nf90_put_att( fid, vid(6), "long_name", "Solar Flux Over Sea Ice")
            ncstat = nf90_put_att( fid, vid(6), "units", "PW")
            ncstat = nf90_def_var(fid, "PCPN_melt_glb", NF90_DOUBLE, (/ dimid(0) /), vid(7) )
            ncstat = nf90_put_att( fid, vid(7), "long_name", "Latent heat flux due to melting of snow")
            ncstat = nf90_put_att( fid, vid(7), "units", "PW")
             !
             ! ocn
            ncstat = nf90_def_var(fid, "Area_ORCA_glb", NF90_DOUBLE, vid(8) )
            ncstat = nf90_put_att( fid, vid(8), "units", "1e15 m²")
            ncstat = nf90_def_var(fid, "O_QnsMix_glb", NF90_DOUBLE, (/ dimid(0) /), vid(9) )
            ncstat = nf90_put_att( fid, vid(9), "long_name", "Non-Solar Heat Flux Over Ocean and Ice")
            ncstat = nf90_put_att( fid, vid(9), "units", "PW")
            ncstat = nf90_def_var(fid, "O_QnsIce_glb", NF90_DOUBLE, (/ dimid(0) /), vid(10) )
            ncstat = nf90_put_att( fid, vid(10), "long_name", "Non-Solar Heat Flux Over Ice")
            ncstat = nf90_put_att( fid, vid(10), "units", "PW")
            ncstat = nf90_def_var(fid, "O_QsrMix_glb", NF90_DOUBLE, (/ dimid(0) /), vid(11) )
            ncstat = nf90_put_att( fid, vid(11), "long_name", "Solar Heat Flux Over Ocean and Ice")
            ncstat = nf90_put_att( fid, vid(11), "units", "PW")
            ncstat = nf90_def_var(fid, "O_QsrIce_glb", NF90_DOUBLE, (/ dimid(0) /), vid(12) )
            ncstat = nf90_put_att( fid, vid(12), "long_name", "Solar Heat Flux Over Ice")
            ncstat = nf90_put_att( fid, vid(12), "units", "PW")
            ncstat = nf90_def_var(fid, "O_QmeltPCPN_glb", NF90_DOUBLE, (/ dimid(0) /), vid(13) )
            ncstat = nf90_put_att( fid, vid(13), "long_name", "Latent heat flux due to melting of snow")
            ncstat = nf90_put_att( fid, vid(13), "units", "PW")
            ncstat = nf90_def_var(fid, "hc_corr_glb", NF90_DOUBLE, (/ dimid(0) /), vid(14) )
            ncstat = nf90_put_att( fid, vid(14), "long_name", "Heat Flux correction due to Heat Content of the water mass fluxes")
            ncstat = nf90_put_att( fid, vid(14), "units", "PW")
            ncstat = nf90_enddef(fid)
            ncstat = nf90_put_var(fid, vid(2), value_YY_glb)
            ncstat = nf90_put_var(fid, vid(8), value_YY_glb)


            ncstat = nf90_close(fid)
            nrec_heat_glb=0
          endif

          nrec_heat_glb = nrec_heat_glb+1
          ncstat = nf90_open(cpl_heat_budget_file, NF90_WRITE, fid)
          ! remove cpl_time_step_secs/2 to have the time axis in the middle of the time step
          ncstat = nf90_put_var(fid, vid(1), cpl_elapsed_time_secs-int(cpl_time_step_secs/2), start=(/nrec_heat_glb/))
          ! atm ( panel_weights * area * ( 1 - fland ) )
          rec_size = store_readRecord(name = "SICN_atm_yang", gid = ocn_gid, fdata = tmp_yang_src_fld2, idx=-1 )
          rec_size = store_readRecord(name = "SICN_atm_yin" , gid = ocn_gid, fdata = tmp_yin_src_fld2,  idx=-1 )
          ! BEGO
          rec_size = store_readRecord(name = "BEGO_atm_yang", gid = atm_gid, fdata = tmp_yang_src_fld3, idx=-1 )
          rec_size = store_readRecord(name = "BEGO_atm_yin" , gid = atm_gid, fdata = tmp_yin_src_fld3,  idx=-1 )
          value_YY_glb = sum(tmp_yang_src_fld3 * ( 1 - tmp_yang_src_fld2 ) * tmp_yang_src_fld1 + &
                          tmp_yin_src_fld3  * ( 1 - tmp_yin_src_fld2 )  * tmp_yin_src_fld1 ) * 1e-15
          ncstat = nf90_put_var(fid, vid(3), value_YY_glb, start=(/nrec_heat_glb/))
          ! BEGI
          rec_size = store_readRecord(name = "BEGI_atm_yang", gid = atm_gid, fdata = tmp_yang_src_fld3, idx=-1 )
          rec_size = store_readRecord(name = "BEGI_atm_yin" , gid = atm_gid, fdata = tmp_yin_src_fld3,  idx=-1 )
          value_YY_glb = sum(tmp_yang_src_fld3 * tmp_yang_src_fld2 * tmp_yang_src_fld1 + &
                          tmp_yin_src_fld3  * tmp_yin_src_fld2 * tmp_yin_src_fld1 ) * 1e-15
          ncstat = nf90_put_var(fid, vid(4), value_YY_glb, start=(/nrec_heat_glb/))
          ! FSGO
          rec_size = store_readRecord(name = "FSGO_atm_yang", gid = atm_gid, fdata = tmp_yang_src_fld3, idx=-1 )
          rec_size = store_readRecord(name = "FSGO_atm_yin" , gid = atm_gid, fdata = tmp_yin_src_fld3,  idx=-1 )
          value_YY_glb = sum(tmp_yang_src_fld3 * ( 1 - tmp_yang_src_fld2 ) * tmp_yang_src_fld1 + &
                          tmp_yin_src_fld3  * ( 1 - tmp_yin_src_fld2 )  * tmp_yin_src_fld1 ) * 1e-15
          ncstat = nf90_put_var(fid, vid(5), value_YY_glb, start=(/nrec_heat_glb/))
          ! FSGI
          rec_size = store_readRecord(name = "FSGI_atm_yang", gid = atm_gid, fdata = tmp_yang_src_fld3, idx=-1 )
          rec_size = store_readRecord(name = "FSGI_atm_yin" , gid = atm_gid, fdata = tmp_yin_src_fld3,  idx=-1 )
          value_YY_glb = sum(tmp_yang_src_fld3 * tmp_yang_src_fld2 * tmp_yang_src_fld1 + &
                          tmp_yin_src_fld3  * tmp_yin_src_fld2 * tmp_yin_src_fld1 ) * 1e-15
          ncstat = nf90_put_var(fid, vid(6), value_YY_glb, start=(/nrec_heat_glb/))
          ! melt(PCPN)
          rec_size = store_readRecord(name = "SNOW_atm_yang", gid = atm_gid, fdata = tmp_yang_src_fld3, idx=-1 )
          rec_size = store_readRecord(name = "SNOW_atm_yin" , gid = atm_gid, fdata = tmp_yin_src_fld3,  idx=-1 )
          value_YY_glb = sum(tmp_yang_src_fld3 * ( 1 - tmp_yang_src_fld2 ) * tmp_yang_src_fld1 + &
                          tmp_yin_src_fld3  * ( 1 - tmp_yin_src_fld2 )  * tmp_yin_src_fld1 ) * 1e-15 * Lfub
          ncstat = nf90_put_var(fid, vid(7), value_YY_glb, start=(/nrec_heat_glb/))
          ! ocn
          rec_size = store_readRecord("OIceFrc", ocn_gid, tmp_target_field2, idx=-1)
          ! O_QnsMix * nemo_tmask * ( nemo_e1t * nemo_e2t )
          rec_size = store_readRecord("O_QnsMix", atm_gid, tmp_target_field3, idx=-1)
          value_ORCA_glb = sum( tmp_target_field1 * tmp_target_field3) * 1e-15
          ncstat = nf90_put_var(fid, vid(9), value_ORCA_glb, start=(/nrec_heat_glb/))
          rec_size = store_readRecord("O_QnsIce", atm_gid, tmp_target_field3, idx=-1)
          value_ORCA_glb = sum( tmp_target_field1 * tmp_target_field2 * tmp_target_field3) * 1e-15
          ncstat = nf90_put_var(fid, vid(10), value_ORCA_glb, start=(/nrec_heat_glb/))
          rec_size = store_readRecord("O_QsrMix", atm_gid, tmp_target_field3, idx=-1)
          value_ORCA_glb = sum( tmp_target_field1 * tmp_target_field3) * 1e-15
          ncstat = nf90_put_var(fid, vid(11), value_ORCA_glb, start=(/nrec_heat_glb/))
          rec_size = store_readRecord("O_QsrIce", atm_gid, tmp_target_field3, idx=-1)
          value_ORCA_glb = sum( tmp_target_field1 * tmp_target_field2 * tmp_target_field3) * 1e-15
          ncstat = nf90_put_var(fid, vid(12), value_ORCA_glb, start=(/nrec_heat_glb/))
          rec_size = store_readRecord("OTotSnow", atm_gid, tmp_target_field3, idx=-1)
          value_ORCA_glb = sum( tmp_target_field1 * (1-tmp_target_field2) * tmp_target_field3) * 1e-15 * Lfub
          ncstat = nf90_put_var(fid, vid(13), value_ORCA_glb, start=(/nrec_heat_glb/))
          !
          ncstat = nf90_close(fid)

          if ( associated(tmp_yin_src_fld1) )     deallocate(tmp_yin_src_fld1)
          if ( associated(tmp_yin_src_fld2) )     deallocate(tmp_yin_src_fld2)
          if ( associated(tmp_yin_src_fld3) )     deallocate(tmp_yin_src_fld3)
          if ( associated(tmp_yang_src_fld1) )    deallocate(tmp_yang_src_fld1)
          if ( associated(tmp_yang_src_fld2) )    deallocate(tmp_yang_src_fld2)
          if ( associated(tmp_yang_src_fld3) )    deallocate(tmp_yang_src_fld3)
          if ( associated(tmp_target_field1) ) deallocate(tmp_target_field1)
          if ( associated(tmp_target_field2) ) deallocate(tmp_target_field2)
          if ( associated(tmp_target_field3) ) deallocate(tmp_target_field3)
          if ( associated(area_data) ) deallocate(area_data)
          if ( allocated(glo_tmask) ) deallocate(glo_tmask)

    end subroutine heat_budgets_write_yy

end module history
