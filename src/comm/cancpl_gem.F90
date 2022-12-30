! Cap for coupling to GEM
!   Gets compiled into the physics interface within GEM
module cancpl_gem

    use mpi
    use, intrinsic :: iso_fortran_env, only: REAL64, INT64, REAL32, INT32, &
                                             stdin => input_unit,   &
                                             stdout => output_unit, &
                                             stderr => error_unit
    use com_cpl, only: err_exit

    implicit none
    private
    public cpl_cancpl_init
    public cpl_cancpl_send_fields
    public cpl_cancpl_recv_fields
    public cancpl_send_fld
    public cancpl_recv_fld

    ! set precision params
    integer, parameter :: dp  = REAL64
    integer, parameter :: sp  = REAL32
    integer, parameter :: idp = INT64
    integer, parameter :: isp = INT32

    contains

    subroutine cpl_cancpl_init( number_of_longitudes, number_of_latitudes, yinyang_center_lats, &
                                yinyang_center_lons, yinyang_corner_lats, yinyang_corner_lons,  &
                                yinyang_cell_areas, earths_radius, agcm_timestep,               &
                                number_of_steps_between_coupling, with_biogeochem, model_comm)
        !====================================================================================
        !> @author
        !> Clint Seinen
        !
        !> Initialize CanCPL variables/fields to support CanCPL communication with CanAM-GEM
        !
        ! TODO:
        !       - remove setting/communication of spectral grid spec arrays:
        !           - atm_lat
        !           - atm_lon
        !           - atm_grid_cell_area
        !       - set atm_nlon and atm_nlat properly once ready to turn on the yin/yang transfer
        !
        !====================================================================================
        ! VARIABLE IMPORT
        use com_cpl, only: model_communicator, atm_master, cpl_master
        use com_cpl, only: atm_earth_radius, atm_nlon, atm_nlat, atm_delt, atm_ksteps
        use com_cpl, only: atm_lat, atm_lon, atm_grid_cell_area
        use com_cpl, only: atm_n_send_var, atm_send_var, atm_n_recv_var, atm_recv_var
        use com_cpl, only: atm_forcing_from_file
        use com_cpl, only: cpl_time_string

        ! SUBROUTINE/FUNCTION IMPORT
        use com_cpl, only: init_common_coupler_parameters, cpl_initialize_events
        use com_cpl, only: send_data_rec, bcastGroup
        implicit none

        ! ARGS
        integer,                         intent(in   ) :: number_of_longitudes, number_of_latitudes
        integer,                         intent(in   ) :: number_of_steps_between_coupling
        real,                            intent(in   ) :: earths_radius, agcm_timestep
        logical,                         intent(in   ) :: with_biogeochem
        integer,                         intent(  out) :: model_comm
        real(kind = sp), dimension(:,:), intent(in   ) :: yinyang_center_lons, yinyang_center_lats
        real(kind = sp), dimension(:,:), intent(in   ) :: yinyang_corner_lons, yinyang_corner_lats
        real(kind = sp), dimension(:,:), intent(in   ) :: yinyang_cell_areas

        ! LOCAL
        integer :: myrank, ierror, i, j, indx
        character(32) :: method

        ! TEMPORARY FRACTIONAL LAND MASK
        real(REAL64), allocatable, dimension(:)   :: temp_frac_land_mask

        model_comm = model_communicator ! kick this out to be used in the interface
        call MPI_COMM_RANK(model_communicator, myrank, ierror)

        !~~~~~~~~~~~~~~~~~
        ! Set timing info
        !~~~~~~~~~~~~~~~~~
        ! Timing info
        atm_delt = agcm_timestep
        atm_ksteps = number_of_steps_between_coupling
        write(stdout,*) "Setting up GEM coupling communication for every", atm_ksteps, "steps"
        write(stdout,*) "   at ", atm_delt, " seconds for every step"

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! load common coupler namelist params
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        call init_common_coupler_parameters()

        if ( myrank == atm_master) then
            !~~~~~~~~~~~~~~~~~~
            ! init grid arrays
            !~~~~~~~~~~~~~~~~~~
            call cpl_init_yinyang_grid_coords(  yinyang_center_lons = yinyang_center_lons, &
                                                yinyang_center_lats = yinyang_center_lats, &
                                                yinyang_corner_lons = yinyang_corner_lons, &
                                                yinyang_corner_lats = yinyang_corner_lats, &
                                                yinyang_cell_areas  = yinyang_cell_areas,  &
                                                num_lats_per_grid   = number_of_latitudes, &
                                                num_lons_per_grid   = number_of_longitudes,&
                                                earths_radius       = earths_radius)

            !call cpl_init_uniform_grid_coords(  number_of_longitudes = atm_nlon,    &
            !                                    number_of_latitudes = atm_nlat,     &
            !                                    latitudes = atm_lat,                &
            !                                    longitudes = atm_lon,               &
            !                                    cell_areas = atm_grid_cell_area,    &
            !                                    earths_radius = atm_earth_radius)
        end if

        !~~~~~~~~~~~~~~~~~~~~~~~
        ! Define transfer lists
        !~~~~~~~~~~~~~~~~~~~~~~~
        ! TODO: how should the send list be handled for AMIP runs (where we send nothing)
        call define_atm_send_list(n_vars = atm_n_send_var, send_list = atm_send_var, &
                                    with_biogeochem = with_biogeochem)
        call define_atm_recv_list(n_vars = atm_n_recv_var, recv_list = atm_recv_var, &
                                    with_biogeochem = with_biogeochem,               &
                                    from_file = atm_forcing_from_file)

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Initialize the events list
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~
        call cpl_initialize_events()

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Transfer fractional land mask to coupler
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! HERE WE CREATE BS FRACTIONAL LAND MASK ARRAYS - once we have the real one, we will send that
        if ( myrank == atm_master ) then
            allocate(temp_frac_land_mask(atm_nlon*atm_nlat))
            temp_frac_land_mask = 0
            do i = 1,atm_nlon
                do j = 1,atm_nlat
                    indx = atm_nlon*(j-1) + i
                    if ( i == j ) then
                        temp_frac_land_mask(indx) = 1
                    end if
                end do
            end do
            call send_data_rec(rdata=temp_frac_land_mask, dest=cpl_master, rec_name="FLND_atm", dbg=1)
            deallocate(temp_frac_land_mask)
        endif

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Receive intialized time information from the coupler
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        call bcastGroup(cpl_time_string, cpl_master, model_communicator)
        write(stdout,*) "CANCPL time string intializted to: ", cpl_time_string
        return
    end subroutine cpl_cancpl_init

    subroutine cpl_init_yinyang_grid_coords(yinyang_center_lons, yinyang_center_lats, yinyang_corner_lons,  &
                                                yinyang_corner_lats, yinyang_cell_areas, num_lats_per_grid, &
                                                num_lons_per_grid, earths_radius)
        !============================================================================================
        !> @author
        !> Clint Seinen
        !
        !> Initialize AGCM Yin-Yang grid information,
        !   within com_cpl.F90 that are necessary
        !   for CanCPL to know the dimensions
        !
        ! This routine assumes that each yinyang_* array contains the info for BOTH the yin and yang
        !   grids, with the first (1:num_lons_per_grid,1:num_lats_per_grid) being the Yin grid and
        !   the next (1:num_lons_per_grid,num_lats_per_grid+1:(2*num_lats_per_grid)) being the Yang
        !   grid.
        !
        !   Note that for the corners there will be one more element in each direction.
        !
        !   PS: I don't like needing to copy the input arrays here, but note that the yinyang_ arrays
        !       aren't module level variables, so their space will be freed up when they leave scope.
        !       However, at some point we hope to refactor the coupler so we don't need to set
        !       com_cpl variables, but this would require a new communication paradigm for the
        !       initialization
        !=============================================================================================
        ! VARIABLE IMPORT
        use com_cpl, only: atm_corner_lats_yin, atm_corner_lons_yin, atm_corner_lats_yang, atm_corner_lons_yang
        use com_cpl, only: atm_center_lats_yin, atm_center_lons_yin, atm_center_lats_yang, atm_center_lons_yang
        use com_cpl, only: atm_cell_areas_yin, atm_cell_areas_yang
        use com_cpl, only: atm_nlon, atm_nlat
        use com_cpl, only: atm_earth_radius

        ! ROUTINE IMPORT
        use com_cpl, only: err_exit
        implicit none

        ! ARGS
        real(kind = sp), dimension(:,:), intent(in) :: yinyang_center_lons, yinyang_center_lats
        real(kind = sp), dimension(:,:), intent(in) :: yinyang_corner_lons, yinyang_corner_lats
        real(kind = sp), dimension(:,:), intent(in) :: yinyang_cell_areas
        real,                            intent(in) :: earths_radius
        integer(kind = isp),             intent(in) :: num_lons_per_grid, num_lats_per_grid ! within each local area model(LAM)

        ! LOCAL
        character(32) :: method
        method = "cpl_init_yinyang_grid_coords"

        ! Set trivial scalars
        atm_earth_radius = earths_radius
        atm_nlon = num_lons_per_grid
        atm_nlat = num_lats_per_grid

        ! verify that we have right, stacked, lat/lon array sizes
        if ( size(yinyang_center_lons,1) /= atm_nlon .or. size(yinyang_center_lons,2) /= 2*atm_nlat ) then
            write(stderr,*) "size mismatch!"
            write(stderr,*) "   expected yinyang center lons as ", atm_nlon, "x", 2*atm_nlat
            write(stderr,*) "                           but got ", size(yinyang_center_lons,1), "x", size(yinyang_center_lons,2)
            call err_exit(method, -1)
        endif
        if ( size(yinyang_center_lats,1) /= atm_nlon .or. size(yinyang_center_lats,2) /= 2*atm_nlat ) then
            write(stderr,*) "Size mismatch!"
            write(stderr,*) "   Expected yinyang center lats as ", atm_nlon, "x", 2*atm_nlat
            write(stderr,*) "                           but got ", size(yinyang_center_lats,1), "x", size(yinyang_center_lats,2)
            call err_exit(method, -2)
        endif
        if ( size(yinyang_corner_lons,1) /= atm_nlon+1 .or. size(yinyang_corner_lons,2) /= 2*(atm_nlat+1) ) then
            write(stderr,*) "size mismatch!"
            write(stderr,*) "   expected yinyang corner lons as ", atm_nlon+1, "x", 2*(atm_nlat+1)
            write(stderr,*) "                           but got ", size(yinyang_corner_lons,1), "x", size(yinyang_corner_lons,2)
            call err_exit(method, -3)
        endif
        if ( size(yinyang_corner_lats,1) /= atm_nlon+1 .or. size(yinyang_corner_lats,2) /= 2*(atm_nlat+1) ) then
            write(stderr,*) "size mismatch!"
            write(stderr,*) "   expected yinyang corner lats as ", atm_nlon+1, "x", 2*(atm_nlat+1)
            write(stderr,*) "                           but got ", size(yinyang_corner_lats,1), "x", size(yinyang_corner_lats,2)
            call err_exit(method, -4)
        endif
        if ( size(yinyang_cell_areas,1) /= atm_nlon .or. size(yinyang_cell_areas,2) /= 2*atm_nlat ) then
            write(stderr,*) "size mismatch!"
            write(stderr,*) "   expected yinyang cell areas as ", atm_nlon, "x", 2*atm_nlat
            write(stderr,*) "                          but got ", size(yinyang_cell_areas,1), "x", size(yinyang_cell_areas,2)
            call err_exit(method, -5)
        endif

        ! allocate the yin/yang grid arrays
        allocate(atm_center_lats_yin(atm_nlon  ,atm_nlat  ), &
                 atm_center_lons_yin(atm_nlon  ,atm_nlat  ), &
                 atm_corner_lats_yin(atm_nlon+1,atm_nlat+1), &
                 atm_corner_lons_yin(atm_nlon+1,atm_nlat+1), &
                 atm_cell_areas_yin (atm_nlon  ,atm_nlat  ))

        allocate(atm_center_lats_yang(atm_nlon  ,atm_nlat  ), &
                 atm_center_lons_yang(atm_nlon  ,atm_nlat  ), &
                 atm_corner_lats_yang(atm_nlon+1,atm_nlat+1), &
                 atm_corner_lons_yang(atm_nlon+1,atm_nlat+1), &
                 atm_cell_areas_yang (atm_nlon  ,atm_nlat  ))

        ! set values!
        atm_center_lats_yin = yinyang_center_lats(:,1:atm_nlat  )
        atm_center_lons_yin = yinyang_center_lons(:,1:atm_nlat  )
        atm_corner_lats_yin = yinyang_corner_lats(:,1:atm_nlat+1)
        atm_corner_lons_yin = yinyang_corner_lons(:,1:atm_nlat+1)
        atm_cell_areas_yin  = yinyang_cell_areas (:,1:atm_nlat  )

        atm_center_lats_yang = yinyang_center_lats(:,atm_nlat+1:2* atm_nlat   )
        atm_center_lons_yang = yinyang_center_lons(:,atm_nlat+1:2* atm_nlat   )
        atm_corner_lats_yang = yinyang_corner_lats(:,atm_nlat+2:2*(atm_nlat+1))
        atm_corner_lons_yang = yinyang_corner_lons(:,atm_nlat+2:2*(atm_nlat+1))
        atm_cell_areas_yang  = yinyang_cell_areas (:,atm_nlat+1:2* atm_nlat   )
    end subroutine cpl_init_yinyang_grid_coords

    subroutine cpl_init_uniform_grid_coords(number_of_longitudes, number_of_latitudes, &
                                                latitudes, longitudes, cell_areas, &
                                                earths_radius, usr_long_offset, usr_lat_offset)
        !============================================================
        !> @author
        !> Clint Seinen
        !
        !> Initialize the AGCM grid coordinates
        !
        !
        ! Define the fundamental grid coordinate/parameter arrays,
        ! where the longitudes and latitudes are defined at the
        ! grid centers.
        !
        ! The optional parameters long_offset, and lat_offset can
        ! be used to offset the starting values. If not given,
        ! defaults to half the resolution (i.e. 0.5 degrees for a 1 degree grid)
        !
        ! Grid Area Calculation:
        !
        !  To calculate the grid area, we rely on the standard integral for surface
        !      area on a sphere, in spherical coordinates:
        !
        !      A = \int_{theta1}^{theta2} \int_{phi1}^{phi2} R^2 sin(phi) dphi dtheta
        !
        !  where theta is longitude in radians, and phi = (pi/2 - latitude), if latitude
        !  is in radians, and R is the radius of the earth.
        !
        !  Evaluating the integral in terms of theta and phi, you get:
        !
        !      A = R^2 * ( -cos(phi2) + cos(phi1) ) * ( theta2 - theta2 )
        !
        !  Then calling long/lat in radians, rlon, and rlat, respectively, write it as
        !
        !      A = R^2 * ( -cos(pi/2 - rlat2) + cos(pi/2 - rlat1) ) * (rlon2 - rlon1)
        !
        !  and finally, noting the following:
        !      * cos(pi/2 - theta) = sin(theta)
        !      * that area is always positive
        !  and converting to degrees, we get
        !
        !      A = R^2 * (pi/180) * abs[ ( -sin(lat2 * pi/180) + sin(lat1 * pi/180) ) * (lon2 - lon1) ]
        !
        ! TODO: CHANGE THIS SO THE GRID AREA CALCULATION DOESN'T USE THE
        !       SPHERICAL SURFACE AREA CALCULATION AND INSTEAD USES ARC-LENGTHS
        !       AND ASSUMES A FLAT QUADRILATERAL (trapezoid in the context of a
        !       uniform lat/lon grid)
        !============================================================
        implicit none

        ! INPUTS
        integer(INT64), intent(in) :: number_of_longitudes
        integer(INT64), intent(in) :: number_of_latitudes
        real(REAL64), intent(in) :: earths_radius
        real(REAL64), intent(in), optional :: usr_long_offset
        real(REAL64), intent(in), optional :: usr_lat_offset

        ! OUTPUTS
        !   TO DO: refactor the coupler to not use pointers like this. They're just
        !           being used as inefficient allocatable arrays
        real(REAL64), intent(out), pointer, dimension(:)   :: longitudes
        real(REAL64), intent(out), pointer, dimension(:)   :: latitudes
        real(REAL64), intent(out), pointer, dimension(:,:) :: cell_areas

        ! LOCAL
        integer :: i,j
        real :: longitude_resolution
        real :: latitude_resolution
        real :: half_latitude_resolution
        real :: long_offset
        real :: lat_offset
        real :: degrees_to_radians
        real :: area_calc_constant
        real(REAL64) :: pi

        ! define pi
        pi = 4*atan(1.0_8)

        ! check that the given number of long/lats divides the globe up evenly
        !if ( modulo(360_INT64, number_of_longitudes) /= 0 ) then
        !  write(6,*) "The given number of longitudes ", number_of_longitudes
        !  write(6,*) "  does not divide evenly into 360!"
        !  call err_exit("cpl_init_uniform_grid_coords", -1)
        !end if
        !if ( modulo(180_INT64, number_of_latitudes) /= 0 ) then
        !  write(6,*) "The given number of latitudes ", number_of_latitudes
        !  write(6,*) "  does not divide evenly into 180!"
        !  call err_exit("cpl_init_uniform_grid_coords", -2)
        !end if

        ! determine the longitude/latitude resolutions
        longitude_resolution = 360/number_of_longitudes
        latitude_resolution  = 180/number_of_latitudes
        half_latitude_resolution = latitude_resolution/2

        ! set the starting offsets
        if ( present(usr_long_offset) ) then
          long_offset = usr_long_offset
        else
          long_offset = longitude_resolution*0.5
        end if
        if ( present(usr_lat_offset) ) then
          lat_offset = usr_lat_offset
        else
          lat_offset = latitude_resolution*0.5
        end if

        ! allocate arrays
        allocate(longitudes(number_of_longitudes),  &
                 latitudes(number_of_latitudes),    &
                 cell_areas(number_of_longitudes, number_of_latitudes))

        ! populate lon/lat arrays
        !   where long is [0,360], and lat is [-90,90]
        do i = 1,number_of_longitudes
          longitudes(i) = (i-1)*longitude_resolution + long_offset
        end do
        do i = 1,number_of_latitudes
          latitudes(i) = (i-1)*latitude_resolution + lat_offset - 90
        end do

        ! calculate cell areas
        degrees_to_radians = pi/180
        area_calc_constant = (earths_radius**2) * ( longitude_resolution * degrees_to_radians )
        do i = 1,number_of_latitudes
          ! areas across for each latitude band
          cell_areas(:,i) = area_calc_constant * &
                            abs( - sin( (latitudes(i) + half_latitude_resolution)*degrees_to_radians ) &
                                 + sin( (latitudes(i) - half_latitude_resolution)*degrees_to_radians ))
        end do
      end subroutine cpl_init_uniform_grid_coords

      subroutine define_atm_send_list(n_vars, send_list, with_biogeochem)
        !==========================================================
        !> @author
        !> Clint Seinen
        !
        !> Define the list of variables to be sent to the coupler
        !   from CanAM-GEM
        !
        ! TODO: asses defining this in a config file instead of
        !       hard coding
        !==========================================================
        implicit none
        logical,                 intent(in)  :: with_biogeochem
        integer(INT32),          intent(out) :: n_vars
        character(32), pointer,  intent(out) :: send_list(:)        ! ugh.. this shouldn't be a pointer

        ! local vars
        integer :: i
        character(32), dimension(50) :: tmp_var ! temporary space to define transfer vars

        n_vars = 0

        !--- Atmosphere-Ocean wind stress (X component)
        n_vars = n_vars + 1
        tmp_var(n_vars) = "UFSO_atm"

        !--- Atmosphere-Ocean wind stress (Y component)
        n_vars = n_vars + 1
        tmp_var(n_vars) = "VFSO_atm"

        !--- Atmosphere-Ice wind stress (X component)
        n_vars = n_vars + 1
        tmp_var(n_vars) = "UFSI_atm"

        !--- Atmosphere-Ocean wind stress (Y component)
        n_vars = n_vars + 1
        tmp_var(n_vars) = "VFSI_atm"

        !--- Runoff
        n_vars = n_vars + 1
        tmp_var(n_vars) = "RIVO_atm"

        !--- Solar heat flux over open ocean
        n_vars = n_vars + 1
        tmp_var(n_vars) = "FSGO_atm"

        !--- Solar heat flux over ice
        n_vars = n_vars + 1
        tmp_var(n_vars) = "FSGI_atm"

        if ( with_biogeochem ) then
          !--- Mean sea level pressure
          n_vars = n_vars + 1
          tmp_var(n_vars) = "PMSL_atm"
        endif

        !--- 10 meter wind
        n_vars = n_vars + 1
        tmp_var(n_vars) = "SWMX_atm"

        if ( with_biogeochem ) then
          !--- Atmospheric CO2
          n_vars = n_vars + 1
          tmp_var(n_vars) = "CO2_atm"
        endif

        !--- Total heat flux over ocean
        n_vars = n_vars + 1
        tmp_var(n_vars) = "BEGO_atm"

        !--- P-E over ocean
        n_vars = n_vars + 1
        tmp_var(n_vars) = "BWGO_atm"

        !--- Total liquid precipitation
        n_vars = n_vars + 1
        tmp_var(n_vars) = "RAIN_atm"

        !--- Total solid precipitation
        n_vars = n_vars + 1
        tmp_var(n_vars) = "SNOW_atm"

        !--- P-E over ice
        n_vars = n_vars + 1
        tmp_var(n_vars) = "BWGI_atm"

        !--- Total heat flux over sea ice
        n_vars = n_vars + 1
        tmp_var(n_vars) = "BEGI_atm"

        !--- Non-solar sensitivity to temperature (dQns/dT)
        n_vars = n_vars + 1
        tmp_var(n_vars) = "SLIM_atm"

        !--- Allocate array to hold the list
        allocate( send_list(n_vars) )
        do i=1,n_vars
          send_list(i) = tmp_var(i)
        enddo

      end subroutine define_atm_send_list

      subroutine define_atm_recv_list(n_vars, recv_list, with_biogeochem, from_file)
        !==========================================================
        !> @author
        !> Clint Seinen
        !
        !> Define the list of variables to be received by CanAM-GEM
        !   from the coupler
        !
        ! TODO: asses defining this in a config file instead of
        !       hard coding
        !==========================================================
        implicit none
        logical,                 intent(in)  :: with_biogeochem
        logical,                 intent(in)  :: from_file           ! switch specifying if we're receiving from a file or an ocean model
        integer(INT32),          intent(out) :: n_vars
        character(32), pointer,  intent(out) :: recv_list(:)        ! ugh.. this shouldn't be a pointer

        ! local vars
        integer :: i
        character(32), dimension(50) :: tmp_var ! temp space to define transfer vars

        n_vars = 0

        if ( from_file ) then
            !--- Ground temperature
            n_vars = n_vars + 1
            tmp_var(n_vars) = "GT_atm"

            !--- Sea ice thickness
            n_vars = n_vars + 1
            tmp_var(n_vars) = "SIC_atm"

            !--- Sea ice fraction
            n_vars = n_vars + 1
            tmp_var(n_vars) = "SICN_atm"
        else
            !--- Ground temperature
            n_vars = n_vars + 1
            tmp_var(n_vars) = "GT_atm"

            !--- Sea ice thickness
            n_vars = n_vars + 1
            tmp_var(n_vars) = "SIC_atm"

            !--- Sea ice fraction
            n_vars = n_vars + 1
            tmp_var(n_vars) = "SICN_atm"

            !--- Snow thickness
            n_vars = n_vars + 1
            tmp_var(n_vars) = "SNO_atm"

            if ( with_biogeochem ) then
              n_vars = n_vars + 1
              tmp_var(n_vars) = "CO2flx_atm"
            endif
        endif

        allocate( recv_list(n_vars) )
        do i=1,n_vars
          recv_list(i) = tmp_var(i)
        enddo

      end subroutine define_atm_recv_list

      subroutine cancpl_send_fld(fld, fld_name)
            !============================================================
            !> @author
            !> Clint Seinen
            !
            !> Wrapper routine to fundamental send routine within CanCPL
            !============================================================
            use com_cpl, only: send_data_rec, cpl_master
            implicit none

            ! INPUTS
            real, dimension(:,:),   intent(in) :: fld
            character(16),          intent(in) :: fld_name

            ! LOCAL
            real(kind = REAL64), dimension(:,:), allocatable :: send_buffer
            integer :: size_dim1, size_dim2

            ! create double precision transfer buffer
            size_dim1 = size(fld, dim=1)
            size_dim2 = size(fld, dim=2)
            allocate(send_buffer(size_dim1,size_dim2))
            send_buffer = fld

            ! send
            call send_data_rec(r_data = send_buffer, dest = cpl_master, &
                                rec_name = trim(fld_name))

            ! cleanup
            deallocate(send_buffer)
      end subroutine cancpl_send_fld

      subroutine cancpl_recv_fld(fld, fld_name)
            !==============================================================
            !> @author
            !> Clint Seinen
            !
            !> Wrapper routine to fundamental receive routine within CanCPL
            !==============================================================
            use com_cpl, only: recv_data_rec, cpl_master
            implicit none

            ! INPUTS/OUTPUTS
            real, dimension(:,:),   intent(inout) :: fld
            character(16),          intent(in)    :: fld_name

            ! LOCAL
            real(kind = REAL64), dimension(:,:), allocatable :: recv_buffer
            integer :: size_dim1, size_dim2
            integer(kind = INT64), dimension(8) :: ibuf

            ! create the double precision recv buffer
            size_dim1 = size(fld, dim=1)
            size_dim2 = size(fld, dim=2)
            allocate(recv_buffer(size_dim1, size_dim2))

            ! receive
            call recv_data_rec(r_data = recv_buffer, ibuf = ibuf, origin = cpl_master, &
                                rec_name = trim(fld_name))

            ! place in output
            fld = recv_buffer

            ! cleanup
            deallocate(recv_buffer)

      end subroutine cancpl_recv_fld

      subroutine cpl_cancpl_recv_fields()
            !======================================================================================
            !> @author
            !> Clint Seinen
            !
            !> Recieve fields from the coupler
            !
            !   Fields received:
            !
            !       SICN    -> sea ice fraction
            !       SIC     -> ice water equivalent of sea ice (avg over ocn and ice)
            !       SNO     -> snow water equivalent over sea ice
            !       GT      -> sea surface temperatures
            !       CO2flx  -> CO2 flux
            !
            !   For now, we'll just be using local arrays to catch the communication from the coupler.
            !   Once we are able to access the proper arrays in the bus, we will get the data
            !   and store them there.
            !
            !   Note that ibuf is just used here to satisfy the coupler interfaces
            !
            !   TODO: assess if there is there is a cleaner way to split communication between
            !           root only coms, and ALL agcm task comms. For instance we need to use
            !           bcast_inter for the cpl_time_string/cpl_elapsed_time_secs
            !
            !======================================================================================
            use com_cpl, only: atm_nlon, atm_nlat, atm_n_recv_var, atm_recv_var
            use com_cpl, only: bcast_inter, recv_data_rec, cpl_master, atm_master, model_communicator
            use com_cpl, only: cpl_time_string, cpl_elapsed_time_secs
            implicit none
            real(kind = REAL64), dimension(:,:), allocatable :: sicn, sic, sno, gt, co2flx ! WE SHOULDN'T NEED TO ALLOCATE THESE
            integer :: i, myrank, ierr
            integer(kind = INT64), dimension(8) :: ibuf, msg

            call MPI_COMM_RANK(model_communicator, myrank, ierr)

            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            ! TEMPORARY: allocate the space for the catcher arrays
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            if ( myrank == atm_master ) then
                allocate(sicn(atm_nlon, atm_nlat), sic(atm_nlon, atm_nlat), sno(atm_nlon, atm_nlat),&
                         gt(atm_nlon, atm_nlat), co2flx(atm_nlon, atm_nlat))
            endif

            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            ! Receive first message event from the coupler
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            !TODO: assess this further.. it seems superfluous, but it necessary to satisfy the coupler
            !   events array. It MIGHT serve a functional purpose. Historically,
            !   this looks like it was used to help decide about shutting down the agcm or not? If this
            !   is truly needed, it needs to be made MUCH MORE CLEAR.
            if ( myrank == atm_master ) then
                call recv_data_rec(msg, cpl_master, "MSG")
            endif

            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            ! Get time information from the coupler
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            call bcast_inter(cpl_time_string, cpl_master, "atm")
            call bcast_inter(cpl_elapsed_time_secs, cpl_master, "atm")

            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            ! Loop through receive list and get data!
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            ! TODO: SURELY we dont really need a case statement here? I feel like we can loop
            !       over a derived type of some kind..
            ! TODO: is there a better way to trim leading and trailing spaces in fortran?
            if ( myrank == atm_master ) then
                write(stdout,*) "Receiving coupler fields at ", trim(cpl_time_string)
                do i = 1, atm_n_recv_var
                    select case ( trim(adjustl(atm_recv_var(i))) )
                        case ("GT_atm")
                            call recv_data_rec(r_data = gt, ibuf = ibuf, &
                                                origin = cpl_master, &
                                                rec_name = "GT_atm")
                        case ("SIC_atm")
                            call recv_data_rec(r_data = sic, ibuf = ibuf, &
                                                origin = cpl_master, &
                                                rec_name = "SIC_atm")
                        case ("SICN_atm")
                            call recv_data_rec(r_data = sicn, ibuf = ibuf, &
                                                origin = cpl_master, &
                                                rec_name = "SICN_atm")
                        case ("SNO_atm")
                            call recv_data_rec(r_data = sno, ibuf = ibuf, &
                                                origin = cpl_master, &
                                                rec_name = "SNO_atm")
                        case ("CO2flx_atm")
                            call recv_data_rec(r_data = co2flx, ibuf = ibuf, &
                                                origin = cpl_master, &
                                                rec_name = "CO2flx_atm")
                        case default
                            write(stderr,*) "Receiving of ", trim(adjustl(atm_recv_var(i))), &
                                            " not supported!"
                            call err_exit("cpl_recv_fields", -1)
                    end select
                end do
                write(stdout,*) "Fields received!"
                deallocate(sicn, sic, sno, gt, co2flx)
            endif

            !
            ! ONCE READY WE SHOULD UNPACK THE YIN/YANG ARRAYS HERE INTO THE PROPER LOCATIONS
            !
      end subroutine cpl_cancpl_recv_fields

      subroutine cpl_cancpl_send_fields()
            !====================================================
            !> @author
            !> Clint Seinen
            !
            !> Send fields to the coupler
            !
            !   Fields sent:
            !
            !       UFSO_atm    -> atm-ocn wind stress (x)
            !       VFSO_atm    -> atm-ocn wind stress (y)
            !       UFSI_atm    -> atm-ice wind stress (x)
            !       VFSI_atm    -> atm-ice wind stress (y)
            !       FSGO_atm    -> solar heat flux over ocean
            !       FSGI_atm    -> solar heat flux over ice
            !       BEGO_atm    -> total heat flux over ocean
            !       BEGI_atm    -> total heat flux over sea ice
            !       RAIN_atm    -> total liquid precipitation
            !       SNOW_atm    -> total solid precipitation
            !       BWGO_atm    -> ocean freshwater budge (P-E)
            !       BWGI_atm    -> sea ice fresh water budget
            !       SLIM_atm    -> non-solar sensitivity to temperature over sea ice
            !       RIVO_atm    -> river discharge
            !       SWMX_atm    -> mixed 10 meter wind
            !       PMSL_atm    -> mean sea level pressure
            !       CO2_atm     -> atm co2 concentration
            !
            !====================================================
            use com_cpl, only: atm_nlon, atm_nlat, atm_n_send_var, atm_send_var
            use com_cpl, only: send_data_rec, cpl_master, model_communicator, atm_master
            use com_cpl, only: err_exit
            implicit none
            integer :: i, myrank, ierr
            integer(kind = INT64) :: msg(8)

            ! TEMPORARY BS ARRAYS
            !   currently alloctable so we can set them to atm_nlat/atm_nlon
            real(kind = REAL64), dimension(:,:), allocatable :: ufso, vfso, ufsi, vfsi, &
                                                 rivo, fsgo, fsgi, swmx, &
                                                 bego, bwgo, rain, snow, &
                                                 bwgi, begi, slim, pmsl, co2

            call MPI_COMM_RANK(model_communicator, myrank, ierr)
            if ( myrank == atm_master) then
                !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
                ! Create BS arrays for transfer tests
                !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
                ! TEMPORARY AND TO BE REPLACED BY THE REAL GATHERING OF AGCM ARRAYS
                !   ONCE AVAILABLE, WE CAN GATHER THE REALY AGCM ARRAYS INTO THESE ARRAYS
                !   AND SEND THEM. Note that 'send_data_rec' has 3D so it might work to simply
                !   stack the yin/yang grids and then unpack them in the coupler. Or we can chain
                !   them as 2d/1d arrays
                allocate( ufso(atm_nlon,atm_nlat), vfso(atm_nlon,atm_nlat), ufsi(atm_nlon,atm_nlat), &
                          vfsi(atm_nlon,atm_nlat), rivo(atm_nlon,atm_nlat), fsgo(atm_nlon,atm_nlat), &
                          fsgi(atm_nlon,atm_nlat), swmx(atm_nlon,atm_nlat), bego(atm_nlon,atm_nlat), &
                          bwgo(atm_nlon,atm_nlat), rain(atm_nlon,atm_nlat), snow(atm_nlon,atm_nlat), &
                          bwgi(atm_nlon,atm_nlat), begi(atm_nlon,atm_nlat), slim(atm_nlon,atm_nlat), &
                          pmsl(atm_nlon,atm_nlat), co2(atm_nlon,atm_nlat) )
                ufso = 0; vfso = 0; ufsi = 0; vfsi = 0
                rivo = 0; fsgo = 0; fsgi = 0; swmx = 0
                bego = 0; bwgo = 0; rain = 0; snow = 0
                bwgi = 0; begi = 0; slim = 0; pmsl = 0
                co2 = 0

                !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
                ! Loop over send list and send to coupler!
                !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
                ! TODO: surely there is a better way to handle this than a case statement...we can
                !       likely use a derived type that contains the record_name and a pointer to its
                !       array.
                do i = 1, atm_n_send_var
                    select case ( trim(adjustl(atm_send_var(i))) )
                        case ("UFSO_atm")
                            call send_data_rec(r_data = ufso, dest = cpl_master, rec_name = "UFSO_atm")
                        case ("VFSO_atm")
                            call send_data_rec(r_data = vfso, dest = cpl_master, rec_name = "VFSO_atm")
                        case ("UFSI_atm")
                            call send_data_rec(r_data = ufsi, dest = cpl_master, rec_name = "UFSI_atm")
                        case ("VFSI_atm")
                            call send_data_rec(r_data = vfsi, dest = cpl_master, rec_name = "VFSI_atm")
                        case ("RIVO_atm")
                            call send_data_rec(r_data = rivo, dest = cpl_master, rec_name = "RIVO_atm")
                        case ("FSGO_atm")
                            call send_data_rec(r_data = fsgo, dest = cpl_master, rec_name = "FSGO_atm")
                        case ("FSGI_atm")
                            call send_data_rec(r_data = fsgi, dest = cpl_master, rec_name = "FSGI_atm")
                        case ("SWMX_atm")
                            call send_data_rec(r_data = swmx, dest = cpl_master, rec_name = "SWMX_atm")
                        case ("BEGO_atm")
                            call send_data_rec(r_data = bego, dest = cpl_master, rec_name = "BEGO_atm")
                        case ("BWGO_atm")
                            call send_data_rec(r_data = bwgo, dest = cpl_master, rec_name = "BWGO_atm")
                        case ("RAIN_atm")
                            call send_data_rec(r_data = rain, dest = cpl_master, rec_name = "RAIN_atm")
                        case ("SNOW_atm")
                            call send_data_rec(r_data = snow, dest = cpl_master, rec_name = "SNOW_atm")
                        case ("BWGI_atm")
                            call send_data_rec(r_data = bwgi, dest = cpl_master, rec_name = "BWGI_atm")
                        case ("BEGI_atm")
                            call send_data_rec(r_data = begi, dest = cpl_master, rec_name = "BEGI_atm")
                        case ("SLIM_atm")
                            call send_data_rec(r_data = slim, dest = cpl_master, rec_name = "SLIM_atm")
                        case ("PMSL_atm")
                            call send_data_rec(r_data = pmsl, dest = cpl_master, rec_name = "PMSL_atm")
                        case ("CO2_atm")
                            call send_data_rec(r_data = co2, dest = cpl_master, rec_name = "CO2_atm")
                        case default
                            write(stderr,*) "Sending of ", trim(adjustl(atm_send_var(i))), &
                                            " not supported!"
                            call err_exit("cpl_send_fields", -1)
                    end select
                enddo

                deallocate(ufso, vfso, ufsi, vfsi, rivo, fsgo, fsgi, swmx, bego, bwgo, rain, snow, &
                            bwgi, begi, slim, pmsl, co2)
                !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
                ! Send message that is expected by the coupler
                !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
                ! TODO: assess if we can remove this.. or at least make this much more clear
                !
                !   In the coupler it expects a message array with (see execute_event):
                !       msg(1) : day of year
                !       msg(2) : num days since start of sim
                !       msg(3) : present month
                !       msg(4) : some integer representation of "DONE" if the simulation is done?
                !       msg(5) : time step
                !       msg(6) : DELT
                !       msg(7) : time step
                !   but for now just spoof it and see if it makes any difference
                msg(:) = 1
                call send_data_rec(msg, cpl_master, "MSG")

                write(stdout,*) "Fields sent!"
            end if
      end subroutine cpl_cancpl_send_fields
end module cancpl_gem
