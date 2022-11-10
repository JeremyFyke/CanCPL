! Cap for coupling to GEM
!   Gets compiled into the physics interface within GEM
module cpl_gem

    use mpi
    use, intrinsic :: iso_fortran_env, only: REAL64, INT64, REAL32, INT32

    implicit none
    private
    public cpl_init_uniform_grid_coords
    public define_atm_send_list
    public define_atm_recv_list
    public agcm_options_type
    public agcm_options

    ! FUTURE PROOFING FOR MAJOR CONFIGURATION UPDATE IN CANAM
    !   REMOVE ONCE THE CANAM CODE IS UPDATED AND GET FROM agcm_config_mod
    !   DIRECTLY
    !       - currently options are set to match a piControl
    type :: agcm_options_type
        logical :: agcm_river_routing
        logical :: biogeochem
    end type
    type(agcm_options_type) :: agcm_options

    contains

    subroutine cpl_init_uniform_grid_coords(number_of_longitudes, number_of_latitudes, &
                                                latitudes, longitudes, cell_areas, &
                                                pi, earths_radius, usr_long_offset, usr_lat_offset)
        !============================================================
        !> @author
        !> Clint Seinen
        !
        !> Initialize the AGCM grid coordinates
        !
        !!
        !! Define the fundamental grid coordinate/parameter arrays,
        !! where the longitudes and latitudes are defined at the
        !! grid centers.
        !!
        !! The optional parameters long_offset, and lat_offset can
        !! be used to offset the starting values. If not given,
        !! defaults to half the resolution (i.e. 0.5 degrees for a 1 degree grid)
        !!
        !! Grid Area Calculation:
        !!
        !!  To calculate the grid area, we rely on the standard integral for surface
        !!      area on a sphere, in spherical coordinates:
        !!
        !!      A = \int_{theta1}^{theta2} \int_{phi1}^{phi2} R^2 sin(phi) dphi dtheta
        !!
        !!  where theta is longitude in radians, and phi = (pi/2 - latitude), if latitude
        !!  is in radians, and R is the radius of the earth.
        !!
        !!  Evaluating the integral in terms of theta and phi, you get:
        !!
        !!      A = R^2 * ( -cos(phi2) + cos(phi1) ) * ( theta2 - theta2 )
        !!
        !!  Then calling long/lat in radians, rlon, and rlat, respectively, write it as
        !!
        !!      A = R^2 * ( -cos(pi/2 - rlat2) + cos(pi/2 - rlat1) ) * (rlon2 - rlon1)
        !!
        !!  and finally, noting the following:
        !!      * cos(pi/2 - theta) = sin(theta)
        !!      * that area is always positive
        !!  and converting to degrees, we get
        !!
        !!      A = R^2 * (pi/180) * abs[ ( -sin(lat2 * pi/180) + sin(lat1 * pi/180) ) * (lon2 - lon1) ]
        !!
        !! TODO: assess if we could make a grid info derived type
        !============================================================
        implicit none

        ! INPUTS
        integer(INT64), intent(in) :: number_of_longitudes
        integer(INT64), intent(in) :: number_of_latitudes
        real(REAL64), intent(in) :: pi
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

        ! check that the given number of long/lats divides the globe up evenly
        if ( modulo(360, number_of_longitudes) /= 0 ) then
          write(6,*) "The given number of longitudes ", number_of_longitudes
          write(6,*) "  does not divide evenly into 360!"
          call xit("cpl_init_uniform_grid_coords", -1)
        end if
        if ( modulo(180, number_of_latitudes) /= 0 ) then
          write(6,*) "The given number of latitudes ", number_of_latitudes
          write(6,*) "  does not divide evenly into 180!"
          call xit("cpl_init_uniform_grid_coords", -2)
        end if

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

      subroutine define_atm_send_list(n_vars, send_list, agcm_config_options)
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
        type(agcm_options_type), intent(in)  :: agcm_config_options ! agcm configuration options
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

        if ( agcm_config_options%biogeochem ) then
          !--- Mean sea level pressure
          n_vars = n_vars + 1
          tmp_var(n_vars) = "PMSL_atm"
        endif

        !--- 10 meter wind
        n_vars = n_vars + 1
        tmp_var(n_vars) = "SWMX_atm"

        if ( agcm_config_options%biogeochem ) then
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

        !--- Surface temperature over sea ice
        n_vars = n_vars + 1
        tmp_var(n_vars) = "GTICE_atm"

        !--- Allocate array to hold the list
        allocate( send_list(n_vars) )
        do i=1,n_vars
          send_list(i) = tmp_var(i)
        enddo

      end subroutine define_atm_send_list

      subroutine define_atm_recv_list(n_vars, recv_list, agcm_config_options, from_file)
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
        type(agcm_options_type), intent(in)  :: agcm_config_options ! AGCM configuration options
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

            if ( agcm_config_options%biogeochem) then
              n_vars = n_vars + 1
              tmp_var(n_vars) = "CO2flx_atm"
            endif
        endif

        allocate( recv_list(n_vars) )
        do i=1,n_vars
          recv_list(i) = tmp_var(i)
        enddo

      end subroutine define_atm_recv_list
end module cpl_gem
