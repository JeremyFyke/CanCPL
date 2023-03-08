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

    !> Define all variable info needed for restart
    type history_var_info
        character(32)   :: var_name         = ""
        character(16)   :: short_grid_name  = "" ! short grid name (atm, atm_yin, atm_yang, ocn)
    end type history_var_info

contains

    subroutine history_write(history_filename, days_since_sim_start, date_of_sim_start)
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Write coupler variables to the history file at the given timestep
        !
        !   TODO: make date_of_sim_start be optional, as its only necessary
        !           when the file is created
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        implicit none

        !~~~~~~~~
        ! INPUTS
        !~~~~~~~~
        character(*),  intent(in)           :: history_filename
        real(kind=dp), intent(in)           :: days_since_sim_start
        character(*),  intent(in), optional :: date_of_sim_start

        !~~~~~~
        ! LOCAL
        !~~~~~~
        logical                     :: history_file_exists
        integer                     :: history_file_id
        integer                     :: i, j, nwrds
        integer                     :: ncstat
        integer                     :: num_history_vars
        integer                     :: num_uniq_grids
        integer                     :: error_num = 1
        integer                     :: nlat, nlon, olap
        integer                     :: time_dim_id, time_var_id, num_time_levels, new_time_level
        integer                     :: var_id
        integer(kind=idp)           :: seconds_since_sim_start
        type(cpl_vinfo_t)           :: tmp_vinfo
        character(:), allocatable   :: method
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
        write(stdout,*) method, ": writing", num_history_vars, "variables to ", trim(history_filename)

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
            if ( store_GetIndex(history_vars_to_write(i)%var_name, anygid) > 0 ) then
                nwrds = store_readRecord(history_vars_to_write(i)%var_name, anygid, vals, &
                                                time = seconds_since_sim_start)
            else
                ! no records found - skip it
                ! TODO: ASSESS THIS. We should really make the routine that determines the var
                !               be robust enough that it will only get variables we want. 
                !               THEN if they aren't present, it'll mean there is a problem
                write(stdout,*) method, ": no record found for ", trim(history_vars_to_write(i)%var_name)
                write(stdout,*) "   not including in history file"
                cycle
            end if

            ! make sure we get the right size of data
            if ( nwrds /= (nlon+olap)*nlat ) then
                write(stderr,*) method, " Size mismatch when reading ", trim(history_vars_to_write(i)%var_name)
                write(stderr,*) "   from storage! Expected ", (nlon+olap)*nlat, " but found", nwrds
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
            ncstat = nf90_put_var(history_file_id, var_id, vals2d,     &
                                    start = (/ 1, 1, new_time_level/), &
                                    count = (/nlon+olap, nlat, 1/))
            call nc_error_handler(history_file_id, ncstat, error_num, &
                                    "writing "//trim(history_vars_to_write(i)%var_name)//" in "//trim(history_filename))
            error_num = error_num+1
        end do

        !~~~~~~~~~~~~~~~~~~~~
        ! Close and cleanup
        !~~~~~~~~~~~~~~~~~~~~
        ncstat = nf90_close(history_file_id)
        call nc_error_handler(history_file_id, ncstat, error_num, "closing "//trim(history_filename)//" after writing")
        deallocate(method, history_vars_to_write, uniq_short_grid_names, vals2d, vals)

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
        integer,      intent(out) :: history_file_id
        type(history_var_info), dimension(:), intent(in) :: variable_list
        character(16),          dimension(:), intent(in) :: grid_list

        !~~~~~~~
        ! LOCAL
        !~~~~~~~
        integer                   :: ncstat, error_num, i, j
        integer                   :: num_vars, num_grids
        integer                   :: nlon_id, nlat_id
        integer                   :: time_dim_id, time_var_id
        integer                   :: var_id
        integer                   :: grid_id
        integer                   :: olap, nlat, nlon
        character(:), allocatable :: method
        character(16)             :: short_grid_name
        character(16)             :: dim_var_name
        real, pointer, dimension(:,:) :: grid_lats => null() ! ugh these aren't used as pointers but we need to match
        real, pointer, dimension(:,:) :: grid_lons => null() !   the get_grid_coord interface..
        real, allocatable, dimension(:,:) :: lons_with_overlap
        real, allocatable, dimension(:,:) :: lats_with_overlap
        type(cpl_vinfo_t) :: tmp_vinfo

        ! type/array to store information about grids when defining vars
        !   and accounting for lon overlap
        type grid_info
            character(16) :: short_grid_name
            integer       :: lons_id
            integer       :: lats_id
            integer       :: expected_lon_overlap
        end type grid_info
        type(grid_info), allocatable, dimension(:) :: grid_dim_info
        integer :: grid_info_ind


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

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Define each unique grid and store information for writing grid dim arrays
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        allocate(grid_dim_info(num_grids))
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
                write(stderr,*) method, " failed to figure out the number of overlaps used for ", &
                                    trim(short_grid_name)
                call err_exit(method,-2)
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

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! define each variable on the appropriate grid
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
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

        !~~~~~~~~~~~~~~~~~~~~~~~~
        ! close definition state
        !~~~~~~~~~~~~~~~~~~~~~~~~
        ncstat = nf90_enddef(history_file_id)
        call nc_error_handler(history_file_id, ncstat, error_num, "exitting definition mode")
        error_num = error_num+1

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! write lon/lat arrays, accounting for long overlap
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        !   Note: there is a legacy, implicit convention used here
        !       olap = 1, means one overlap on one side of the lon grid,
        !       while olap = 2 means one overlap on each side on the lon grid
        do i = 1, num_grids
            short_grid_name = grid_dim_info(i)%short_grid_name
            grid_id = find_grid_id(grid_name = short_grid_name)

            ! get raw grid arrays
            call get_grid_coord(grid_lons, grid_id, "center", 1)
            call get_grid_coord(grid_lats, grid_id, "center", 2)

            ! account for longitudinal overlap
            olap = grid_dim_info(i)%expected_lon_overlap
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
            if ( olap == 0 ) then
                lons_with_overlap(:,:) = grid_lons(:,:)
                lats_with_overlap(:,:) = grid_lats(:,:)
            else if ( olap == 1 ) then
                lons_with_overlap(1:nlon,:) = grid_lons(:,:)
                lons_with_overlap(nlon+1,:) = grid_lons(1,:)
                lats_with_overlap(1:nlon,:) = grid_lats(:,:)
                lats_with_overlap(nlon+1,:) = grid_lats(1,:)
            else if ( olap == 2 ) then
                lons_with_overlap(2:nlon+1,:) = grid_lons(1:nlon,:)
                lons_with_overlap(1       ,:) = grid_lons(nlon  ,:)
                lons_with_overlap(nlon+2  ,:) = grid_lons(1     ,:)
                lats_with_overlap(2:nlon+1,:) = grid_lats(1:nlon,:)
                lats_with_overlap(1       ,:) = grid_lats(nlon  ,:)
                lats_with_overlap(nlon+2  ,:) = grid_lats(1     ,:)
            else
                write(stderr,*) method, ": Unsupported overlap value for ", trim(short_grid_name)
                write(stderr,*) "   --->", olap, "<---"
                flush(stderr)
                call err_exit(method,-3)
            end if

            ! write lons
            ncstat = nf90_put_var(history_file_id, grid_dim_info(i)%lons_id, lons_with_overlap)
            call nc_error_handler(history_file_id, ncstat, error_num, "assigning lons for "//trim(short_grid_name))
            error_num = error_num+1

            ! write lats
            ncstat = nf90_put_var(history_file_id, grid_dim_info(i)%lats_id, lats_with_overlap)
            call nc_error_handler(history_file_id, ncstat, error_num, "assigning lats for "//trim(short_grid_name))
            error_num = error_num+1
        end do

        !~~~~~~~~~~
        ! Clean up
        !~~~~~~~~~~
        deallocate(method)
    end subroutine history_create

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
            ! Check if this is a skipped variable (messages, tmp grid variables that also get included in the var list)
            if ( is_ignored_variable(cpl_var_list(i)) ) then
                cycle
            end if

            num_history_vars = num_history_vars + 1

            ! store the name
            tmp_history_vars(num_history_vars)%var_name = cpl_var_list(i)%name

            ! store the grid name its on
            short_grid_name = cpl_var_list(i)%grid
            tmp_history_vars(num_history_vars)%short_grid_name = short_grid_name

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
                tmp_uniq_short_grid_names(num_uniq_grids) = tmp_history_vars(num_history_vars)%short_grid_name
            end if
        end do

        !~~~~~~~~~~~~~~~~~~~~~~~~
        ! Store in output arrays
        !~~~~~~~~~~~~~~~~~~~~~~~~
        allocate(history_vars(num_history_vars), uniq_short_grid_names(num_uniq_grids))
        do i = 1, num_history_vars
            history_vars(i)%var_name        = tmp_history_vars(i)%var_name
            history_vars(i)%short_grid_name = tmp_history_vars(i)%short_grid_name
        end do
        do i = 1, num_uniq_grids
            uniq_short_grid_names(i) = tmp_uniq_short_grid_names(i)
        end do
        write(stdout,*) uniq_short_grid_names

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

                select case( trim(var_info%grid) )
                    case ("msg","area_grid","frac_grid")
                        is_ignored_variable = .true.
                    case default
                        is_ignored_variable = .false.
                end select
            end function is_ignored_variable

    end subroutine determine_history_vars
end module history

