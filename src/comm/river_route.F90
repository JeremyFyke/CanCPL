module river_route
    ! NOTES:
    !   - I (Clint) would've preferred to be able to define the 'river_state' object
    !       closer to the driver level. However, CanCPL has been developed such that com_cpl
    !       is expected to be the location where these types of things are contained. As such
    !       if we want to use a derived type to track the river state, com_cpl would need to use
    !       this module, which means BOTH THE OCEAN AND AGCM would have a dependence on this module.
    !
    !       As such, I elected to go with a module level state variable. But we should re-assess this.
    use netcdf
    use, intrinsic :: iso_fortran_env, only : REAL64, INT64, REAL32, INT32, &
                                              stdin  => input_unit,         &
                                              stdout => output_unit,        &
                                              stderr => error_unit
    implicit none
    private
    public :: river_routing
    public :: river_routing_init
    public :: write_river_route_restart
    public :: river_state
    public :: river_grid_flno_mask
    public :: river_grid_land_mask
    public :: total_runoff
    public :: overland_runoff
    public :: output_ocean_flux

    ! Define module level precision types
    integer, parameter :: dp  = REAL64
    integer, parameter :: sp  = REAL32
    integer, parameter :: idp = INT64
    integer, parameter :: isp = INT32

    ! Define dimensions
    ! TODO: assess if these can be inferred from the parameter file (they probably shouldn't be hard coded)
    !   but this will have knock on effects due to the need to allocate arrays
    !
    ! We should aim to allocate the arrays here
    integer(kind=isp), parameter :: nlons = 720 ! 0.5 degrees
    integer(kind=isp), parameter :: nlats = 360 ! 0.5 degrees

    ! Define fractional/binary land (non-ocean) mask
    real(kind=dp),     dimension(nlons,nlats) :: river_grid_flno_mask
    integer(kind=isp), dimension(nlons,nlats) :: river_grid_land_mask

    ! Define fields that will store input/output arrays from the river-routing routine
    real(kind=dp), dimension(nlons,nlats) :: total_runoff       ! total runoff per unit grid cell area (kg/m2/s)
    real(kind=dp), dimension(nlons,nlats) :: overland_runoff    ! overland runoff per unit grid cell area (kg/m2/s)
    real(kind=dp), dimension(nlons,nlats) :: output_ocean_flux  ! output ocean flux at (kg/m2/s)

    ! Define names of dynamic state variables to allow for consistent use in restarts
    character(len=25) :: gw_storage_name  = "ground_water_storage"
    character(len=25) :: gw_output_name   = "ground_water_outflow"
    character(len=25) :: sw_storage_name  = "surface_water_storage"
    character(len=25) :: sw_outflow_name  = "surface_water_outflow"
    character(len=25) :: sw_inflow_name   = "surface_water_inflow"
    character(len=25) :: river_depth_name = "river_depth"

    ! Define type that will contain the river state
    type river_state_obj
        ! Dynamic Variables (updated throughout the run)
        real(kind=dp), dimension(nlons, nlats) :: gw_storage     ! ground water storage  (m^3)
        real(kind=dp), dimension(nlons, nlats) :: gw_output      ! ground water outflow  (m^3/s)
        real(kind=dp), dimension(nlons, nlats) :: sw_storage     ! surface water storage (m^3)
        real(kind=dp), dimension(nlons, nlats) :: sw_outflow     ! surface water outflow (m^3/s)
        real(kind=dp), dimension(nlons, nlats) :: sw_inflow      ! surface water inflow  (m^3/s)
        real(kind=dp), dimension(nlons, nlats) :: river_depth    ! river depth           (m)

        ! Static Variables
        real(kind=dp), dimension(nlons, nlats)   :: lake_frac_mask      ! fraction of lake in a cell (1)
        real(kind=dp), dimension(nlons, nlats)   :: slope               ! elev. change/distance (1)
        real(kind=dp), dimension(nlons, nlats)   :: width               ! river width (m)
        real(kind=dp), dimension(nlons, nlats)   :: geodesic_distance   ! geodesic dist to downstream cell (m)
        real(kind=dp), dimension(nlons, nlats)   :: flow_direction      ! (unitless)
        real(kind=dp), dimension(nlons, nlats)   :: gw_delay            ! ground water delay (days)
        real(kind=dp), dimension(nlons, nlats)   :: cell_area           ! (m^2)
        real(kind=dp), dimension(nlons, nlats)   :: lons                ! center longitudes (degrees)
        real(kind=dp), dimension(nlons, nlats)   :: lats                ! center latitutdes (degress)
        real(kind=dp), dimension(nlons+1, nlats+1) :: corn_lons         ! corner longitudes (degrees)
        real(kind=dp), dimension(nlons+1, nlats+1) :: corn_lats         ! corner latitutdes (degress)
        real(kind=dp), dimension(8,nlons, nlats)   :: neighbour_lat     ! relative inflow position based on the neighbors of lat (unitless)
        real(kind=dp), dimension(8,nlons, nlats)   :: neighbour_lon     ! relative inflow position based on the neighbors of lon (unitless)
        integer(kind=isp), dimension(nlons, nlats) :: basin_num         ! basin number based on trip data set (unitless)
    end type river_state_obj

    ! Define module level state variable that will contain the evolving river state and
    !   and its geometry
    type(river_state_obj) :: river_state

contains
    subroutine river_routing_init(static_param_file, dynamic_restart_file, init_dyn_fields)
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Initialize the river routing state
        !
        !   TODO: We will ultimately require some sort of restart capability for this
        !       scheme. Clint's goal for this would be to be able to get EVERYTHING from
        !       the restart file, including the static params. However we should have
        !       the ability to provide the static param file as an optional variable,
        !       so these could be overwritten.
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        implicit none

        !~~~~~~~~~
        ! Inputs
        !~~~~~~~~~
        character(len=*), intent(in) :: static_param_file
        character(len=*), intent(in) :: dynamic_restart_file
        logical,          intent(in) :: init_dyn_fields

        ! Load static state
        call init_static_params( param_file_name = static_param_file, slope = river_state%slope, width = river_state%width, &
                                    geodesic_distance = river_state%geodesic_distance,  &
                                    flow_direction = river_state%flow_direction,        &
                                    gw_delay = river_state%gw_delay,                    &
                                    grid_area = river_state%cell_area,                  &
                                    lake_fraction_mask = river_state%lake_frac_mask,    &
                                    basin = river_state%basin_num,                      &
                                    neighbour_lon = river_state%neighbour_lon,          &
                                    neighbour_lat = river_state%neighbour_lat,          &
                                    lons = river_state%lons,                            &
                                    lats = river_state%lats,                            &
                                    corn_lons = river_state%corn_lons,                  &
                                    corn_lats = river_state%corn_lats,                  &
                                    deg_05_lon = nlons, deg_05_lat = nlats )

        ! Load dynamic state
        call init_dynamic_params(dynamic_restart_file, river_state, init_dyn_fields)

        return
    end subroutine river_routing_init

    subroutine init_static_params(param_file_name,slope,width,geodesic_distance, flow_direction,&
                            gw_delay, grid_area, lake_fraction_mask, basin, &
                            neighbour_lon, neighbour_lat, lons, lats, corn_lons, corn_lats, deg_05_lon, deg_05_lat)
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Extract river parameters from the given parameter file
        !
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        implicit none

        !~~~~~~~~~
        ! Inputs
        !~~~~~~~~~
        integer(kind=isp), intent(in) :: deg_05_lat
        integer(kind=isp), intent(in) :: deg_05_lon
        character(len=*),  intent(in) :: param_file_name

        !~~~~~~~~~
        ! Outputs
        !~~~~~~~~~
        real(kind=dp), intent(inout), dimension(deg_05_lon,deg_05_lat) :: flow_direction       ! (unitless)
        real(kind=dp), intent(inout), dimension(deg_05_lon,deg_05_lat) :: slope                ! elev. change/distance (1)
        real(kind=dp), intent(inout), dimension(deg_05_lon,deg_05_lat) :: geodesic_distance    ! geodesic dist to downstream to cell (m)
        real(kind=dp), intent(inout), dimension(deg_05_lon,deg_05_lat) :: gw_delay             ! ground water delay (days)
        real(kind=dp), intent(inout), dimension(deg_05_lon,deg_05_lat) :: width                ! river width (m)
        real(kind=dp), intent(inout), dimension(deg_05_lon,deg_05_lat) :: grid_area            ! (m^2)
        real(kind=dp), intent(inout), dimension(deg_05_lon,deg_05_lat) :: lake_fraction_mask   ! fraction of lake in a cell (1)
        real(kind=dp), intent(inout), dimension(deg_05_lon,deg_05_lat) :: lons
        real(kind=dp), intent(inout), dimension(deg_05_lon,deg_05_lat) :: lats
        real(kind=dp), intent(inout), dimension(deg_05_lon+1,deg_05_lat+1) :: corn_lons
        real(kind=dp), intent(inout), dimension(deg_05_lon+1,deg_05_lat+1) :: corn_lats
        real(kind=dp), intent(inout), dimension(8,deg_05_lon,deg_05_lat) :: neighbour_lon      ! relative inflow position based on the neighbors of lat (unitless)
        real(kind=dp), intent(inout), dimension(8,deg_05_lon,deg_05_lat) :: neighbour_lat      ! relative inflow position based on the neighbors of lon (unitless)
        integer(kind=isp), intent(inout), dimension(deg_05_lon,deg_05_lat) :: basin            ! basin number (unitless)

        !~~~~~~~
        ! Local
        !~~~~~~~
        character(len=17) :: read_var
        integer(kind=isp) :: file_id, read_varid
        integer :: neighbour
        integer :: i
        logical :: input_file_exists
        character(len=56) :: method
        real :: assumed_resolution
        real, dimension(deg_05_lon, deg_05_lat) :: relative_matrix
        real(kind=dp), dimension(deg_05_lon)   :: lons_1d
        real(kind=dp), dimension(deg_05_lon+1) :: corn_lons_1d
        real(kind=dp), dimension(deg_05_lat)   :: lats_1d
        real(kind=dp), dimension(deg_05_lat+1) :: corn_lats_1d

        method = "init_static_params"
        assumed_resolution = 0.5 ! degrees

        ! Check for presence of input file
        inquire(file = trim(param_file_name), exist = input_file_exists)
        if ( .not. input_file_exists ) then
            write(stderr,*) trim(method), ": input file --> ", trim(param_file_name), " <-- doesn't exist!"
            flush(stderr)
            call xit(trim(method), -1)
        end if

        ! Open the file. NF90_NOWRITE tells netCDF we want read-only access to the file.
        call nc_check(nf90_open(param_file_name, NF90_NOWRITE, file_id))

        read_var = "slope"
        ! Get the varid of the data variable, based on its name.
        call nc_check( nf90_inq_varid(file_id, read_var, read_varid) )
        call nc_check( nf90_get_var(file_id, read_varid, slope) )

        read_var = "river_width"
        call nc_check( nf90_inq_varid(file_id, read_var, read_varid) )
        call nc_check( nf90_get_var(file_id, read_varid, width) )

        read_var = "geodesic_distance"
        call nc_check( nf90_inq_varid(file_id, read_var, read_varid) )
        call nc_check( nf90_get_var(file_id, read_varid, geodesic_distance) )

        read_var = "flow_direction"
        call nc_check( nf90_inq_varid(file_id, read_var, read_varid) )
        call nc_check( nf90_get_var(file_id, read_varid, flow_direction) )

        read_var = "groundwaterdelay"
        call nc_check( nf90_inq_varid(file_id, read_var, read_varid) )
        call nc_check( nf90_get_var(file_id, read_varid, gw_delay) )

        read_var = "lake_fraction"
        call nc_check( nf90_inq_varid(file_id, read_var, read_varid) )
        call nc_check( nf90_get_var(file_id, read_varid, lake_fraction_mask) )

        read_var = "rbasin"
        call nc_check( nf90_inq_varid(file_id, read_var, read_varid) )
        call nc_check( nf90_get_var(file_id, read_varid, basin) )

        read_var = "cell_area"
        call nc_check( nf90_inq_varid(file_id, read_var, read_varid) )
        call nc_check( nf90_get_var(file_id, read_varid, grid_area) )

        read_var = "lon"
        call nc_check( nf90_inq_varid(file_id, read_var, read_varid) )
        call nc_check( nf90_get_var(file_id, read_varid, lons_1d) )
        corn_lons_1d(1:deg_05_lon) = lons_1d - assumed_resolution/2
        corn_lons_1d(deg_05_lon+1) = lons_1d(deg_05_lon) + assumed_resolution/2
        do i = 1, deg_05_lat
            lons(:,i)       = lons_1d(:)
            corn_lons(:,i)  = corn_lons_1d(:)
        end do
        corn_lons(:,deg_05_lat+1) = corn_lons_1d(:)

        read_var = "lat"
        call nc_check( nf90_inq_varid(file_id, read_var, read_varid) )
        call nc_check( nf90_get_var(file_id, read_varid, lats_1d) )
        corn_lats_1d(1:deg_05_lat) = lats_1d + assumed_resolution/2
        corn_lats_1d(deg_05_lat+1) = lats_1d(deg_05_lat) - assumed_resolution/2
        do i = 1, deg_05_lon
            lats(i,:)       = lats_1d(:)
            corn_lats(i,:)  = corn_lats_1d(:)
        end do
        corn_lats(deg_05_lon+1,:) = corn_lats_1d(:)

        ! read relative neighbors LAT1..LAT8 (LON1..)
        do neighbour = 1,8
          relative_matrix(:,:) = 0
          write(read_var, '(A,I0)') 'lat', neighbour
          call nc_check( nf90_inq_varid(file_id, read_var, read_varid) )
          call nc_check( nf90_get_var(file_id, read_varid, relative_matrix) )
          neighbour_lat(neighbour,:,:) = relative_matrix(:,:)

          relative_matrix(:,:) = 0
          write(read_var, '(A,I0)') 'lng', neighbour
          call nc_check( nf90_inq_varid(file_id, read_var, read_varid) )
          call nc_check( nf90_get_var(file_id, read_varid, relative_matrix) )
          neighbour_lon(neighbour,:,:) = relative_matrix(:,:)
        end do

        call nc_check(nf90_close(file_id))
        return
    end subroutine init_static_params

    subroutine init_dynamic_params(restart_filename, river_state, init_fields)
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Load dynamic state of the river routing scheme (ground/surface water storage, etc)
        !
        !   TODO: implement dimension check
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        implicit none

        !~~~~~~~~
        ! Inputs
        !~~~~~~~~
        character(len=*), intent(in)    :: restart_filename
        logical, intent(in), optional   :: init_fields

        !~~~~~~~~~~~
        ! Modified
        !~~~~~~~~~~~
        type(river_state_obj), intent(inout) :: river_state

        !~~~~~~
        ! Local
        !~~~~~~
        logical :: init_fields_local    ! if true, will re-init the dynamic vars to 0
        logical :: restart_file_exists
        character(len=56) :: method
        integer(kind=isp) :: file_id, var_id

        method = "init_dynamic_params"

        ! check if we are initiating the fields from scratch
        if (present(init_fields)) then
            init_fields_local = init_fields
        else
            init_fields_local = .false.
        end if

        if (init_fields_local) then
            write(stdout,*) trim(method), ": initiating river route dynamic state vars to 0"
            flush(stdout)
            river_state%gw_storage(:,:) = 0.0
            river_state%gw_output(:,:)  = 0.0
            river_state%sw_storage(:,:) = 0.0
            river_state%sw_outflow(:,:) = 0.0
            river_state%sw_inflow(:,:)  = 0.0
            river_state%river_depth(:,:)= 0.0
        else
            ! we need a restart file, check if it exists
            inquire(file = trim(restart_filename), exist = restart_file_exists)
            if ( .not. restart_file_exists ) then
                write(stderr,*) trim(method), ": river route dyn restart file --> ", trim(restart_filename), " <-- doesn't exist!"
                flush(stderr)
                call xit(trim(method),-1)
            end if

            ! file exists.. proceed
            write(stdout,*) trim(method), ": initiating river route dynamic state from --> ", trim(restart_filename), " <--"
            flush(stdout)

            ! open restart file
            call nc_check(nf90_open(restart_filename, NF90_NOWRITE, file_id))

            ! get variables
            !-- ground water storage
            call nc_check( nf90_inq_varid(file_id, gw_storage_name, var_id) )
            call nc_check( nf90_get_var(file_id, var_id, river_state%gw_storage(:,:)) )

            !-- ground water output
            call nc_check( nf90_inq_varid(file_id, gw_output_name, var_id) )
            call nc_check( nf90_get_var(file_id, var_id, river_state%gw_output(:,:)) )

            !-- surface water storage
            call nc_check( nf90_inq_varid(file_id, sw_storage_name, var_id) )
            call nc_check( nf90_get_var(file_id, var_id, river_state%sw_storage(:,:)) )

            !-- surface water output
            call nc_check( nf90_inq_varid(file_id, sw_outflow_name, var_id) )
            call nc_check( nf90_get_var(file_id, var_id, river_state%sw_outflow(:,:)) )

            !-- surface water inflow
            call nc_check( nf90_inq_varid(file_id, sw_inflow_name, var_id) )
            call nc_check( nf90_get_var(file_id, var_id, river_state%sw_inflow(:,:)) )

            !-- river depth
            call nc_check( nf90_inq_varid(file_id, river_depth_name, var_id) )
            call nc_check( nf90_get_var(file_id, var_id, river_state%river_depth(:,:)) )

            ! close file
            call nc_check(nf90_close(file_id))
        end if
        return
    end subroutine init_dynamic_params

    subroutine write_river_route_restart(restart_filename, date_string)
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Output the current river routing scheme prognostic state to a
        !   river routing specific restart file
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        implicit none

        !~~~~~~~~
        ! Inputs
        !~~~~~~~~
        character(len=*), intent(in) :: restart_filename
        character(len=*), intent(in) :: date_string

        !~~~~~~~
        ! Local
        !~~~~~~~
        character(len=32) :: method
        integer           :: i
        integer(kind=isp) :: file_id, var_id, lon_dim_id, lat_dim_id
        integer(kind=isp) :: lons_id, lats_id
        logical           :: restart_file_exists

        ! type/array of type to help with treating vars consistently
        integer(kind=isp), parameter :: num_restart_vars = 6
        type var2write
            real(kind=dp), dimension(nlons,nlats) :: vals
            character(len=25) :: var_name
            character(len=10) :: units
        end type var2write
        type(var2write), dimension(num_restart_vars) :: vars2write

        method = "write_river_route_restart"

        ! check if file exists before trying to open a new one
        inquire(file = trim(restart_filename), exist = restart_file_exists)
        if ( restart_file_exists ) then
            write(stderr,*) method, ": restart file already exists! --> ", trim(restart_filename), " <--"
            flush(stderr)
            call xit(trim(method),-1)
        end if

        ! define which vars we want to write (note that the array size needs to
        !   be adjusted if vars are added/removed)
        vars2write(1) = var2write( river_state%gw_storage,  trim(gw_storage_name),  "m^3" )
        vars2write(2) = var2write( river_state%gw_output,   trim(gw_output_name),   "m^3/s" )
        vars2write(3) = var2write( river_state%sw_storage,  trim(sw_storage_name),  "m^3" )
        vars2write(4) = var2write( river_state%sw_outflow,  trim(sw_outflow_name),  "m^3/s" )
        vars2write(5) = var2write( river_state%sw_inflow,   trim(sw_inflow_name),   "m^3/s" )
        vars2write(6) = var2write( river_state%river_depth, trim(river_depth_name), "m" )

        ! create the file
        call nc_check( nf90_create(trim(restart_filename), NF90_NETCDF4, file_id) )

        ! add the stop time
        call nc_check( nf90_put_att(file_id, NF90_GLOBAL, "restart_time", trim(date_string)) )

        ! define lat/lon
        !-- number of lat/lons
        call nc_check( nf90_def_dim(file_id, "nlat", nlats, lat_dim_id) )
        call nc_check( nf90_def_dim(file_id, "nlon", nlons, lon_dim_id) )

        !-- actual coords
        call nc_check( nf90_def_var(file_id, "lats", NF90_DOUBLE, (/lon_dim_id,lat_dim_id/), lats_id) )
        call nc_check( nf90_def_var(file_id, "lons", NF90_DOUBLE, (/lon_dim_id,lat_dim_id/), lons_id) )

        ! define variables
        do i = 1, num_restart_vars
            call nc_check( nf90_def_var(file_id, trim(vars2write(i)%var_name), NF90_DOUBLE, &
                            (/lons_id, lats_id/), var_id) )
            call nc_check( nf90_put_att(file_id, var_id, "units",  trim(vars2write(i)%units)) )
        end do

        ! end definition state
        call nc_check( nf90_enddef(file_id) )

        ! write variables
        do i = 1, num_restart_vars
            call nc_check( nf90_inq_varid(file_id, trim(vars2write(i)%var_name), var_id) )
            call nc_check( nf90_put_var(  file_id, var_id, vars2write(i)%vals) )
        end do

        ! close netcdf file and return!
        call nc_check( nf90_close(file_id) )
        return

    end subroutine write_river_route_restart

    subroutine river_routing(fout, previous_gw_store, previous_sw_store, previous_sw_outflow, &
                                previous_sw_inflow, previous_depth, previous_gw_outflow, &
                                rof, rofo, ocean_fraction_mask, lake_fraction_mask, &
                                slope, width, geodesic_distance, flow_direction,gw_delay, &
                                neighbour_lat, neighbour_lon, &
                                cell_area_05deg, basin_number, coupling_freq, day_of_the_year)

    ! c=======================================================================
    ! c     * river routing algorithm - Vivek Arora, Aranildo Lima
    !
    !       The code was tested using  the coordinate system based on
          ! -180 to 180 (starting on Pacific) and 90 to -90 (starting north pole).
          ! The code should also work with other coordnate systems
          ! (e.g. 0 to 360 stating on Greenwich) but tests are necessary.

    !      * input rof - total runoff per unit grid cell area
    !       (NOT per unit land area) at 0.5 degree resolution (kg/m2.s)
    !      * input rofo - overland runoff per unit grid cell area
    !       (NOT per unit land area) at 0.5 degree resolution (kg/m2.s)
    !      * input ocean_fraction_mask - fraction of ocean in each grid cell at 0.5 degree resolution
    !      * output fout flux in kg/m^2.s, at the mouth of rivers all along
    !      * the continental edges and over inland water bodies.
    !
    !      * fout_land - output flux in  m^3/s over land, using this we
    !      * can see what does the river discharge looks like at any point within
    !      * a river basin, as well as find the outflow into the ocean cells
    !      * along the continental edges, but fout_land cannot be used to find
    !      * fresh water flux (p-e) over ocean cells. thus this quantity is
    !      * essentially for diagnostics. the actual freshwater flux which
    !      * affects salinity is given by fout
    !
    !      * details of river routing parameters
          !  (read from the river parameters file put together by Aranildo L and Vivek A).
    !       * input lake_fraction_mask - fraction of inland lake fraction
          !  (this doesn't necessarily need to be the same as in CanESM)

    !      * slope - the slope between the grid cells found using the mean
    !      *         elevations
    !
    !      * width - width of the river along the various sections of the
    !      *          digital river network at the gcm resolution parameterized
    !      *          using a width-mean annual discharge relationship
    !
    !      * geodesic_distance - distance between the upstream and downstream cell in km.
    !
    !      * flow_direction - direction of river flow
    !      *             1 - north, 2 - ne, 3 - east, 4 - se,
    !      *             5 - south, 6 - sw, 7 - west, 8 - nw
    !      *             0 - ocean
    !      *             9 - drained river mouth
    !       *             12 - internally drained cell

    !      * gw_delay - ground water delay factor for the gcm cell, function
    !      *            of major soil type in the grid cell
    !
    !       * neighbour_lat, neighbour_lon - 3d matrix of latitude and longitude of
    !       *                                neighbouring cell which
    !       *                                drains its water into the given gcm cell
    !       *                                there are upto 8 neighbouring upstream cells

    !       * cell_area_05deg - areas of gcm cells in m^2
    !
    !       * coupling_freq - Frequency in seconds of the coupler. For example, for a 3h=10800.
    ! =======================================================================

      implicit none
      integer :: lon
      parameter(lon=720)

      integer :: lat
      parameter(lat=360)

      integer(kind=idp), intent(inout) :: coupling_freq !Frequency in seconds of the coupler

    ! c     * output.
      real(kind=dp), intent(inout), dimension(lon,lat) :: fout !<output flux at the mouth of rivers \f$[kgm/m^2/s]\f$

    ! c     * input/output.
      real(kind=dp), intent(inout), dimension(lon,lat) :: previous_sw_inflow !<previous surface water inflow \f$[m^3/s]\f$
      real(kind=dp), intent(inout), dimension(lon,lat) :: previous_depth     !<previous river depth \f$[m]\f$
      real(kind=dp), intent(inout), dimension(lon,lat) :: previous_sw_store   !<previous surface water stored \f$[m^3/s]\f$
      real(kind=dp), intent(inout), dimension(lon,lat) :: previous_sw_outflow       !<previous surface water outflow \f$[m^3/s]\f$
      real(kind=dp), intent(inout), dimension(lon,lat) :: previous_gw_outflow       !<previous ground water outflow \f$[m^3/s]\f$
      real(kind=dp), intent(inout), dimension(lon,lat) :: previous_gw_store       !<previous ground water stored \f$[m^3/s]\f$

    ! c     * input.
      real(kind=dp), intent(in), dimension(lon,lat) ::  rof                 !<variable description\f$[kg m^-2/s]\f$
      real(kind=dp), intent(in), dimension(lon,lat) :: rofo               !<variable description\f$[kg m^-2/s]\f$

      real(kind=dp), intent(in), dimension(lon,lat) :: ocean_fraction_mask      !<fraction of land \f$[unitiless]\f$
      real(kind=dp), intent(in), dimension(lon,lat) :: lake_fraction_mask    !<fraction of land in a lake \f$[unitless]\f$
      real(kind=dp), intent(in), dimension(lon,lat) :: slope       !<(elev. change/distance) to downstream cell \f$[unitless]\f$
      real(kind=dp), intent(in), dimension(lon,lat) :: width        !<river width \f$[m]\f$
      real(kind=dp), intent(in), dimension(lon,lat) :: geodesic_distance        !<geodesic distance to downstream cell \f$[m]\f$
      real(kind=dp), intent(in), dimension(lon,lat) :: flow_direction  !<flow direction to downstream cell \f$[unitless]\f$
      real(kind=dp), intent(inout), dimension(lon,lat) :: gw_delay          !<ground water delay \f$[days]\f$

      real(kind=dp), intent(in), dimension(8,lon,lat) :: neighbour_lat !<relative inflow position based on the neighbors of lat \f$[unitless]\f$
      real(kind=dp), intent(in), dimension(8,lon,lat) :: neighbour_lon !<relative inflow position based on the neighbors of lon \f$[unitless]\f$

      real(kind=dp), intent(in), dimension(lon,lat) :: cell_area_05deg !<cell area of a grid cell \f$[m^2]\f$
      integer(kind=isp), intent(in), dimension(lon,lat) :: basin_number !<basin number based on TRIP dataset \f$[unitless]\f$
      integer(kind=isp), intent(in) :: day_of_the_year

    ! ==================================================================
    !  physical (adjustable) parameters
    !
    !  define and document here any adjustable parameters.
    ! ==================================================================
    !
    !      * internal.
      real, dimension(lon,lat) :: velocity         !< river velocity \f$[m/s]\f$
      real, dimension(lon,lat) :: fout_land        !< flux in over land \f$[m^3/s]\f$
      real, dimension(lon,lat) :: percolation
      real, dimension(lon,lat) :: surface_runoff
      real, dimension(lon,lat) :: neighbour_inflow

      real, dimension(lon,lat) :: sw_inflow
      real, dimension(lon,lat) :: depth
      real, dimension(lon,lat) :: sw_store
      real, dimension(lon,lat) :: sw_outflow
      real, dimension(lon,lat) :: gw_outflow
      real, dimension(lon,lat) :: gw_store
      real, dimension(lon,lat) :: gw_inflow

      real :: cc

      real :: prev_depth
      real :: prev_going_in
      real :: cur_slope
      real :: cur_distance
      real :: cur_width
      real :: vel
      real :: cur_depth
      real :: going_in
      real :: coming_out
      real :: dtcoup

      integer :: i
      integer :: j
      integer :: dir
      integer :: n
      integer :: n_lat
      integer :: n_lon
      integer :: a
      integer :: b
      integer :: step_search
      integer :: land_fraction_mask(lon, lat)

      integer :: num_of_time_routing_called_in_day

      real :: manningsn
      parameter(manningsn=0.04)

      real :: ice_jam
      parameter(ice_jam=0.04)

      real :: lake_delay
      parameter(lake_delay=300.0)

      real :: lake_fraction_threshold
      parameter(lake_fraction_threshold=0.6)

    ! -----------------------------------------------------------------------
    !     calculate coupling time frequency in seconds
      num_of_time_routing_called_in_day= 24/(coupling_freq/3600)
      dtcoup= 86400/num_of_time_routing_called_in_day

    !     first, initialize velocity, fout and fout_land to zero
      fout(:,:)=0.0
      fout_land(:,:)=0.0
      velocity(:,:)=0.0
      percolation(:,:) = 0.
      sw_inflow(:,:)=0.

      ! The land_fraction_mask has values 0 to land and 1 to ocean.
      ! It is necessary to change the mask because the scheme uses the opposite (1 to land 0 to ocean)
      ! land_fraction_mask = merge(1, 0, ocean_fraction_mask < 0.5)
      ! land_fraction_mask = merge(1.0 - land_fraction_mask, land_fraction_mask, land_fraction_mask<=1.0)

      ! TODO: The mask from the river parameters file is the one being used to define land and
      ! perform the routing.The previous code used fractional land to calculate the surface runoff
      ! so we kept the format. However the actucal mask is binary so the code can be optimized to
      ! take advantage of this.
      land_fraction_mask = merge(1, 0, flow_direction > 0.0)

    ! do the routing bit cell by cell for each land cell & add p-e for ocean cells
      do j = 1,lat
        do i = 1,lon
          prev_depth = 0.
          prev_going_in = 0.
          cur_slope = 0.
          cur_distance = 0.
          cur_width = 0.
          vel = 0.
          cur_depth = 0.
          going_in = 0.
          coming_out = 0.

    ! do routing calculation for land cells based on TRIP dataset
          dir = nint(flow_direction(i,j))
          if(dir > 0) then
          ! ordinary land grid cells
            if(dir >= 1 .and. dir <= 8) then
              ! if lake fraction is greater than some threshold then we
              ! increase the gw_delay to some relatively larger number than our max.
              if(lake_fraction_mask(i,j) < lake_fraction_threshold) then
                ! the land surface scheme saves rof - total runoff and rofo - the overland runoff.
                ! so we have to find deep soil percolation/base flow ourselves for land cells only.
                percolation(i,j) = rof(i,j) - rofo(i,j)
                if(percolation(i,j) < 0.0)then
                  percolation(i,j) = 0.0
                endif

                ! convert kg/m^2/s into m^3/s; the conversion formula is:
                ! flow(m^3/s) = flux(kg/m^2/s)*land_fraction_mask*area(m^2)/density(=1000 kg/m^3)
                surface_runoff(i,j) = rofo(i,j)*land_fraction_mask(i,j)*cell_area_05deg(i,j)/1000.0
                gw_inflow(i,j)=percolation(i,j)*land_fraction_mask(i,j)*cell_area_05deg(i,j)/1000.0
              else
                ! to deal with great lakes, and any large lakes for that matter, which affect river
                ! flow we need a simple mechanism to increase the residence time of water. e.g. the
                ! residence time of water in lake superior (the largest great lake is ~200 yrs) and
                ! in lake erie is around 2-3 yrs. residence time in inland lakes depends on lake volume
                ! (which, of course, depends on lake depth and area). we do have lake depth, but area
                ! is tricky because a lake maybe spread across multiple grid cells.

                ! note that since for this case all rof is assumed to contribute to gw store, there is
                ! no sw store and as a result no velocity and water depth in the river channel

                sw_store(i,j)=0.0
                sw_inflow(i,j)=0.0
                depth(i,j)=0.0
                gw_delay(i,j)=lake_delay

                ! treat land cells with lakes similar to internally drained cells in that
                ! all rof contributes to gw store with a big delay
                gw_inflow(i,j) = rof(i,j)*land_fraction_mask(i,j)*cell_area_05deg(i,j)/1000.0
              endif !lake fraction

              ! so far we know what is the surface runoff and gw_inflow, now we find the inflow
              ! from neighbouring cells, which could even be a little far located internally drained cells
              neighbour_inflow(i,j) = 0.0
              do n = 1,8
                n_lat = int(neighbour_lat(n,i,j))
                n_lon = int(neighbour_lon(n,i,j))
                if(n_lat /= 0 .and. n_lon /= 0) then
                  neighbour_inflow(i,j)=neighbour_inflow(i,j)+ &
                  previous_sw_outflow(n_lon,n_lat)
                endif
              enddo

              ! find the gw factor using the gw delay factor
              if(gw_delay(i,j) == 0.0)call        xit('river_routing',-1)

              if(lake_fraction_mask(i,j) >= lake_fraction_threshold) then
                ! add neighbour inflow to gw inflow
                gw_inflow(i,j) = gw_inflow(i,j) + neighbour_inflow(i,j)
              endif

              ! find the gw outflow  and update the gw store
              cc = exp(-1.0/(gw_delay(i,j)*num_of_time_routing_called_in_day))
              gw_outflow(i,j)=cc*previous_gw_outflow(i,j)+(1.0-cc)*gw_inflow(i,j)
              gw_store(i,j)=previous_gw_store(i,j)+gw_inflow(i,j)*dtcoup &
              -gw_outflow(i,j)*dtcoup

              ! TODO create a subrouting for this check
              ! check if gw store goes below zero and correct accordingly
              if(gw_store(i,j) < 0.0) then
                if(previous_gw_store(i,j) > 0.0) then
                  gw_outflow(i,j)=previous_gw_store(i,j)/dtcoup+&
                  gw_inflow(i,j)-0.05
                if(gw_outflow(i,j) < 0.0)gw_outflow(i,j)=0.0
                  gw_store(i,j)=previous_gw_store(i,j)+&
                  gw_inflow(i,j)*dtcoup - gw_outflow(i,j)*dtcoup
                endif
              endif

              if(lake_fraction_mask(i,j) < lake_fraction_threshold) then
                ! now we are ready to route the water thru the river channel
                ! so we find what goes into the river channel
                sw_inflow(i,j) = surface_runoff(i,j) + gw_outflow(i,j) + &
                neighbour_inflow(i,j)

                ! prepare to call the surface routing subroutine
                going_in = sw_inflow(i,j)
                prev_going_in = previous_sw_inflow(i,j)
                prev_depth = previous_depth(i,j)
                cur_slope = slope(i,j)
                cur_distance = geodesic_distance(i,j)
                cur_width = width(i,j)

                ! check for -ve inflow
                if(going_in < 0.0) then
                  write(*,*)'for cell (long,lat) [',i,',',j,']'
                  write(*,*)'-ve flow going in for surface routing = ',going_in
                  write(*,*)'rofo              = ',rofo(i,j)
                  write(*,*)'surface runoff    = ',surface_runoff(i,j)
                  write(*,*)'gw_outflow        = ',gw_outflow(i,j)
                  write(*,*)'neighbour_inflow  = ',neighbour_inflow(i,j)
                  call                  xit('river_routing',-2)
                endif

                ! call the surface routing subroutine
                if ((basin_number(i,j) == 12 .or. basin_number(i,j) == 26) .and. day_of_the_year < 150) then
                  call do_surface_routing(going_in,coming_out,prev_depth,&
                  cur_slope,cur_distance,prev_going_in,cur_depth,vel,&
                  cur_width,dtcoup, (manningsn+ice_jam))
                else
                  call do_surface_routing(going_in,coming_out,prev_depth,&
                    cur_slope,cur_distance,prev_going_in,cur_depth,vel,&
                    cur_width,dtcoup, manningsn)
                endif

                ! check for -ve outflow
                if(coming_out < 0.0) then
                  write(*,*)'for cell (long,lat) [',i,',',j,']'
                  write(*,*)'-ve flow coming out of surface routing = '&
                  ,coming_out
                  write(*,*)'coming out= ',coming_out
                  call                  xit('river_routing',-3)
                endif

                sw_outflow(i,j) = coming_out
                sw_store(i,j) = previous_sw_store(i,j)+(sw_inflow(i,j)-sw_outflow(i,j))*dtcoup

                ! if sw store goes below zero, correct sw_outflow and adjust the flow
                ! depth accordingly
                if(sw_store(i,j) < 0.0) then
                  if(previous_sw_store(i,j) > 0.0) then
                    sw_outflow(i,j)=previous_sw_store(i,j)/dtcoup+&
                    sw_inflow(i,j)-0.1
                    if(sw_outflow(i,j) < 0.0) then
                      sw_outflow(i,j)=0.0
                    endif
                    sw_store(i,j)=previous_sw_store(i,j)+&
                    sw_inflow(i,j)*dtcoup - sw_outflow(i,j)*dtcoup

                    ! also adjust the flow depth to match the corrected outflow
                    if ((basin_number(i,j) == 12 .or. basin_number(i,j) == 26) .and. day_of_the_year < 150) then
                      cur_depth = ((sw_outflow(i,j)*(manningsn+ice_jam))/&
                    (width(i,j)*slope(i,j)**0.5))**(3./5.)
                    else
                      cur_depth = ((sw_outflow(i,j)*manningsn)/&
                      (width(i,j)*slope(i,j)**0.5))**(3./5.)
                    endif
                    ! save the new velocity as well
                    if ((basin_number(i,j) == 12 .or. basin_number(i,j) == 26) .and. day_of_the_year < 150) then
                      vel=(1./(manningsn+ice_jam))*((cur_depth)**(2./3.))*(slope(i,j)**0.5)
                    else
                      vel=(1./manningsn)*((cur_depth)**(2./3.))*(slope(i,j)**0.5)
                    endif
                  endif ! previous_sw_store(i,j).gt.0.0
                endif ! (sw_store(i,j).lt.0.0)

                velocity(i,j) = vel
                depth(i,j) = cur_depth
                fout_land(i,j) = sw_outflow(i,j)
              else
                ! finally gw outflow is treated same as sw outflow so that it becomes
                ! neighbour inflow for the downstream cell
                sw_outflow(i,j) = gw_outflow(i,j)
                fout_land(i,j) = sw_outflow(i,j)
              endif !lake fraction
            endif                                ! if dir is between 1 and 8 ie ordinary cells

            ! if internally drained cell everything goes into the groundwater store (time delay of 100 days)
            if(dir == 12) then
              gw_inflow(i,j) = rof(i,j)*land_fraction_mask(i,j)*cell_area_05deg(i,j)/1000.0
              neighbour_inflow(i,j) = 0.0
              do n = 1,8
                n_lat = int(neighbour_lat(n,i,j))
                n_lon = int(neighbour_lon(n,i,j))
                if(n_lat /= 0 .and. n_lon /= 0) then
                  neighbour_inflow(i,j)=neighbour_inflow(i,j)+previous_sw_outflow(n_lon,n_lat)
                endif
              enddo

    ! add neighbour inflow to gw inflow as well and find the gw outflow and update the gw store
              gw_inflow(i,j) = gw_inflow(i,j) + neighbour_inflow(i,j)
              cc = exp(-1./100.)
              gw_outflow(i,j)=cc*previous_gw_outflow(i,j)+(1.0-cc)*gw_inflow(i,j)
              gw_store(i,j)=previous_gw_store(i,j)+gw_inflow(i,j)*dtcoup &
              -gw_outflow(i,j)*dtcoup

    ! check if gw store goes below zero and correct accordingly
              if(gw_store(i,j) < 0.0)then
                if(previous_gw_store(i,j) > 0.0)then
                  gw_outflow(i,j)=previous_gw_store(i,j)/dtcoup+&
                  gw_inflow(i,j)-0.05
                if(gw_outflow(i,j) < 0.0)gw_outflow(i,j)=0.0
                  gw_store(i,j)=previous_gw_store(i,j)+&
                  gw_inflow(i,j)*dtcoup - gw_outflow(i,j)*dtcoup
                endif
              endif

    ! and thus surface water outflow for a internally drained cell is nothing but its gw outflow and
    ! this will be moved to nearest outlet  cell (number 9).
    ! this is taken account of when relative neighbours (lat1..lat8) are created
              sw_outflow(i,j) = gw_outflow(i,j)
              fout_land(i,j) = sw_outflow(i,j)
            endif                                ! if dir is 12 ie internally drained cells

    ! these grid cells receive freshwaster from routed runoff at the continental
    ! edges, plus their own rof without any routing.
    ! it's runoff contributes to freshwater to the ocean in the same grid cell.
    ! these cells may also receive routed runoff from from nearby internally drained cells.

    ! note that when routed runoff (m3/s) is moved to an ocean cell it needs to be converted to kg/(m^2.s)
    ! by division with agcm grid cell area into which this routed runoff is being dumped.
            if(dir == 9)then
              neighbour_inflow(i,j) = 0.0
              do n = 1,8
                n_lat = int(neighbour_lat(n,i,j))
                n_lon = int(neighbour_lon(n,i,j))
                if(n_lat /= 0 .and. n_lon /= 0) then
                  neighbour_inflow(i,j)=neighbour_inflow(i,j)+ previous_sw_outflow(n_lon,n_lat)
                endif
              enddo

    ! this takes care of everything that drains into the given ocean cell, now convert this into
    ! kg/m^2/s by dividing by the gcm cell area, and this is what the agcm grid cell finally needs.
    ! note that this water needs to be spread over the water area

    ! add this grid cell's own runoff without any routing or groudwater
              fout_land(i,j) = neighbour_inflow(i,j) + (rof(i,j)*cell_area_05deg(i,j)/1000.0)
              fout(i,j) = (fout_land(i,j)*1000.0)/cell_area_05deg(i,j)
            endif                                ! this is if dir=9
          else
    !check for cells that has fractional land (thus also rof) but has flow_direction 0
            if (rof(i,j) > 0.0) then
                fout(i,j) = rof(i,j)
            endif
          endif                                ! if dir > 0
        enddo                                ! this is the do i = 1,lon loop
      enddo                                 ! this is the do j = 1,lat loop


    ! now we update all previous stores and flows
      do j = 1,lat
        do i = 1,lon
          dir = nint(flow_direction(i,j))
          if(dir > 0) then               !for land cells
            if(dir >= 1 .and. dir <= 8)then        ! ordinary land grid cells
              previous_gw_outflow(i,j) = gw_outflow(i,j)
              previous_gw_store(i,j) = gw_store(i,j)
              previous_sw_store(i,j) = sw_store(i,j)
              previous_sw_outflow(i,j) = sw_outflow(i,j)
              previous_sw_inflow(i,j) = sw_inflow(i,j)
              previous_depth(i,j) = depth(i,j)
            endif                                ! ordinary land grid cells

            if(dir == 12)then                     ! if internally drained cells
              previous_gw_outflow(i,j) = gw_outflow(i,j)
              previous_gw_store(i,j) = gw_store(i,j)
              previous_sw_outflow(i,j) = sw_outflow(i,j)
            endif
          endif                                 !if land

          ! and slinshot the FOUT to ocean cells only
          ! This guarantees that fout wil be dumped only on ocean cells.
          ! If the cell is not an ocean cell then it searches for the closest ocean cell and adds fout there.
          if (fout(i,j) > 0.0) then
            if (ocean_fraction_mask(i,j) < 0.5) then
              step_search = 0
              do while (step_search >= 0)
                step_search = step_search +1
                if (ANY(ocean_fraction_mask(i-step_search:i+step_search,j-step_search:j+step_search) >= 0.5)) then
                  do a = -step_search,step_search
                    do b = -step_search,step_search
                      if ((step_search > 0) .and. (ocean_fraction_mask(i+a,j+b) >= 0.5)) then
                        fout(i+a,j+b) = fout(i+a,j+b) + ((fout(i,j)*cell_area_05deg(i,j))/cell_area_05deg(i+a,j+b))
                        fout(i,j) = 0.0
                        step_search = -1
                      end if
                    enddo  ! this is the do b = step
                  enddo ! this is the do a = step
                endif ! any ocean cell
              enddo ! this is the do step_search
            endif ! if ocean fraction < 0.5
          endif ! if fout > 0
        enddo                                ! this is the do i = 1,lon loop
      enddo                                 ! this is the do j = 1,lat loop

    return
    end subroutine river_routing

    subroutine do_surface_routing(going_in,coming_out,previous_depth, &
                                  cur_slope,cur_distance,previous_going_in, &
                                  cur_depth, vel,cur_width,dtcoup, manningsn)

        implicit none

        real, intent(in) :: going_in !< Variable description\f$[units]\f$
        real, intent(inout) :: coming_out !< Variable description\f$[units]\f$
        real, intent(in) :: previous_depth !< Variable description\f$[units]\f$
        real, intent(in) :: cur_slope !< Variable description\f$[units]\f$
        real, intent(in) :: cur_distance !< Variable description\f$[units]\f$
        real, intent(in) :: previous_going_in !< Variable description\f$[units]\f$
        real, intent(inout) :: cur_depth !< Variable description\f$[units]\f$
        real, intent(inout) :: vel !< Variable description\f$[units]\f$
        real, intent(in) :: cur_width !< Variable description\f$[units]\f$
        real, intent(in) :: dtcoup !< Variable description\f$[units]\f$
        real, intent(in) :: manningsn
        !==================================================================
        ! physical (adjustable) parameters
        !==================================================================

        real :: width
        real :: time_step
        real :: multiplier
        real, dimension(5000) :: inflow
        real, dimension(5000) :: depth
        real :: d1
        real :: d2
        real :: rhs
        real :: rhs2
        real :: river_distance

        integer :: nsteps
        integer :: n
        real :: meandering
        parameter(meandering=1.4)

        width = cur_width
        if(width.lt.10.0)width=10.0

        !  TAKE INTO ACCOUNT THE MEANDERING OF THE RIVER CHANNEL
        river_distance = cur_distance *1.40

        ! TODO: This part of the code was the old one using the T63 resolution.
        ! It is here as a reference.
        ! For now the value of nsteps is fixed to 20 which was found to be stable
        !  with the offline scheme.
        ! This fixed step should be changed in the future.

        !  FOR STABLE SOLUTION OF THE FORWARD DIFF. EXPLICIT EQN.
        !  DELTAT/(DISTANCE.WIDTH) MUST BE LESS THAN ABOUT 0.0004 (I FOUND THIS)
        !  AND THEREFORE WE CAN USE THIS TO DETERMINE THE TIME STEPS WE
        !  WILL USE OVER A PERIOD OF A DAY
        ! time_step = 0.0004*river_distance*width
        ! nsteps = (nint(dtcoup/time_step) + 1)

        ! !  HOWEVER, JUST TO BE ON THE SAFER SIDE LETS FIX THE NSTEPS
        ! !  TO A MINIMUM OF 10
        ! if(nsteps.lt.10)nsteps=10

        ! !  BUT DO NOT LET THE NSTEPS INCREASE BEYOND 300
        ! if(nsteps.gt.300)nsteps = 300

        nsteps = 20
        time_step = dtcoup/real(nsteps)
        multiplier = time_step/(river_distance*width)

        !  INTERPOLATE INFLOW FOR ALL TIME STEPS BETWEEN GOING_IN AND
        !  PREVIOUS_GOING_IN. IF WE HAVE 5 TIME STEPS IN A COUPLING FREQUENCY, THAT
        !  MEANS WE NEED TO INTERPOLATE 4 VALUES IN BETWEEN PREVIOUS_GOING_IN AND
        !  GOING_IN
        inflow(1) = previous_going_in
        inflow(nsteps+1) = going_in

        do n = 2,nsteps
              inflow(n)=((going_in-previous_going_in)*((n-1.)/ nsteps))+previous_going_in
        enddo

        !  NOW WE GO THRU ALL THE TIME STEPS AND FIND THE DEPTH
        !  OF FLOW AT NSTEPS+1 TIME STEP, WHICH IS THE
        !  DEPTH WE WILL USE TO FIND OUTFLOW

        depth(1) = previous_depth

        do n = 2,(nsteps+1)
              d1 = depth(n-1)

              if (d1 .lt. 1.e-20) d1 = 0.
                    rhs2 = ((width**(5./3.))*(d1**(5./3.))* &
                    (cur_slope**(0.5)))/(manningsn*((width+2*d1)**(2./3.)))
                    rhs = multiplier*(inflow(n-1)-rhs2)
                    depth(n) = depth(n-1) + rhs

              if (depth(n).lt.0.0)then
              !   WRITE(*,'(A,I0,A,I0)', advance='no') ' Grid:', I,'-', J

                    write(*,*)' -VE FLOW DEPTH'
                    call           XIT('DO_SURFACE_ROUTING',-1)
              endif
        enddo

        !  NOW WE USE THE FINAL DEPTH TO FIND OUTFLOW
        d2 = depth(nsteps+1)
        cur_depth = d2

        vel = (1/manningsn)*(cur_slope**0.5)*(((width*d2)/(width+2*d2))**(2./3.))
        coming_out = vel*(width*d2)

        !  D2 SHOULD NOT BE -VE, DEPTH CANNOT BE -VE, IF THAT HAPPENS
        !  THEN EXIT

        if (d2.lt.0.0) call                  XIT('DO_SURFACE_ROUTING',-2)
        return
    end subroutine do_surface_routing

    subroutine nc_check(status)
        ! module level check for netcdf reading so we can avoid dependency on other netcdf module
        implicit none
        integer(kind=isp), intent (in) :: status

        if(status /= nf90_noerr) then
            write(stderr,*), trim(nf90_strerror(status))
            flush(stderr)
            stop "Stopped"
        end if
  end subroutine nc_check
end module river_route
