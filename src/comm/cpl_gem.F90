! Cap for coupling to GEM
!   Gets compiled into the physics interface within GEM
module cpl_gem

    use mpi
    use, intrinsic :: iso_fortran_env, only: REAL64, INT64

    implicit none
    private
    public cpl_init_uniform_grid_coords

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
end module cpl_gem
