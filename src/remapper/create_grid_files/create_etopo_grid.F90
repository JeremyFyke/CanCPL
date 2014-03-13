!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||

 program Create_ETOPO_grid

! !PROGRAM: create_etopo_grid
!
! !DESCRIPTION:
!  This program creates a global grid with equally-spaced longitude
!  and latitude points at 10 minute (1/6 of a degree) resolution.
!
   use SCRIP_KindsMod
   use SCRIP_IOUnitsMod
   use SCRIP_NetcdfMod
   use netcdf

!-----------------------------------------------------------------------
!
!  variables that describe the grid
!
!-----------------------------------------------------------------------

   integer (SCRIP_i4), parameter :: &
      nx = 2160, ny = 1081, &! size in each direction (x is longitude)
      gridSize = nx*ny,     &! total size of grid
      gridRank = 2,         &! number of dimensions in grid arrays
      numCorners = 4         ! number of corners for each grid cell

   !--- A descriptive name for this grid
   character (SCRIP_charLength), parameter :: gridName = 'Lat/lon 1/6 degree Grid'

   !--- file where grid is written
   character (SCRIP_charLength) ::  gridFilename = 'LL10min_ETOPO_grid.nc'

   integer (SCRIP_i4), dimension(gridRank) :: &
      gridDims

!-----------------------------------------------------------------------
!
!  grid coordinates and masks
!
!-----------------------------------------------------------------------

   integer (SCRIP_i4), dimension(gridSize) :: &
      gridMask

   real (SCRIP_r8), dimension(gridSize) :: &
      centerLat,     &! lat/lon coordinates for
      centerLon       ! each grid center in degrees

   real (SCRIP_r8), dimension(numCorners,gridSize) :: &
      cornerLat,     &! lat/lon coordinates for
      cornerLon       ! each grid corner in degrees

!-----------------------------------------------------------------------
!
!  other local variables
!
!-----------------------------------------------------------------------

   integer (SCRIP_i4) :: &
      i,j,               &! loop indices
      errorCode,         &! error code for SCRIP error handling
      nCell               ! cell number in linear storage 

   integer (SCRIP_i4) :: &
      ncstat,            &! general netCDF status variable
      ncFileID,          &! netCDF grid dataset id
      ncGridSizeID,      &! netCDF grid size dim id
      ncGridCornerID,    &! netCDF grid corner dim id
      ncGridRankID,      &! netCDF grid rank dim id
      ncGridDimsID,      &! netCDF grid dimension size id
      ncCenterLatID,     &! netCDF grid center lat id
      ncCenterLonID,     &! netCDF grid center lon id
      ncGridMaskID,      &! netCDF grid mask id
      ncCornerLatID,     &! netCDF grid corner lat id
      ncCornerLonID       ! netCDF grid corner lon id

   integer (SCRIP_i4), dimension(2) :: &
      ncDims2dID          ! netCDF dim id array for 2-d arrays

   real (SCRIP_r8) ::    &
      dLon, dLat,        &! grid spacing in lat, lon
      minLon, maxLon,    &! lon range for each cell
      minLat, maxLat,    &! lat range for each cell
      midLat, midLon      ! latitude,longitude of cell center

   character (17), parameter :: &
      rtnName = 'Create_ETOPO_grid'

!-----------------------------------------------------------------------
!
!  more local variables
!
!-----------------------------------------------------------------------

   real (SCRIP_r8) :: spLat, npLat, rlat, rlon, rtopo
   logical :: ok, no_mask
   integer :: ios

   no_mask = .true.

!-----------------------------------------------------------------------
!
!  compute longitudes and latitudes of cell centers and corners.
!
!-----------------------------------------------------------------------

   gridDims(1) = nx
   gridDims(2) = ny

   !--- Create a regular grid in both lat and lon
   !--- center lat = -90, -89.833333, ... ,89.833333, 90   ( 1081 values )
   !--- center lon = 0, 0.166666, ... ,359.83333           ( 2160 values )
   dLon = 360.0_SCRIP_r8/nx
   dLat = 180.0_SCRIP_r8/(ny-1)

   !--- The grid box nearest to the south pole and to the north pole will
   !--- be half the size (in lat) of all other grid boxes
   !--- spLat is the latitude of the center of the grid box nearest to the SP
   !--- npLat is the latitude of the center of the grid box nearest to the NP
   spLat = -90.0_SCRIP_r8 + 0.5_SCRIP_r8*dLat
   npLat =  90.0_SCRIP_r8 - 0.5_SCRIP_r8*dLat

   write(6,*)'dLon = ',dLon,'   dLon/2 = ',dLon/2.d0
   write(6,*)'dLat = ',dLat,'   dLat/2 = ',dLat/2.d0

   write(6,'(4(a,g22.15),a)')'SP: lat = ',spLat,', ', &
     -90.0_SCRIP_r8 + dLat,', ',-90.0_SCRIP_r8 + 2*dLat,', ',-90.0_SCRIP_r8 + 3*dLat,', ... '
   write(6,'(4(a,g22.15),a)')'NP: lat = ',npLat,', ', &
      90.0_SCRIP_r8 - dLat,', ', 90.0_SCRIP_r8 - 2*dLat,', ', 90.0_SCRIP_r8 - 3*dLat,', ... '

   CREATE_GRID: do j=1,ny
      !--- The grid box at either pole is 1/2 the size (in lat) of all others
      if (j.eq.1) then
        !--- SP
        minLat = -90.0_SCRIP_r8
        maxLat = -90.0_SCRIP_r8 + dLat
        midLat = spLat
      else if (j.eq.ny) then
        !--- NP
        minLat = 90.0_SCRIP_r8 - dLat
        maxLat = 90.0_SCRIP_r8
        midLat = npLat
      else
        midLat = -90.0_SCRIP_r8 + (j-1)*dLat
        minLat = midLat - 0.5_SCRIP_r8*dLat
        maxLat = midLat + 0.5_SCRIP_r8*dLat
      endif

!xxx      minLat = -90.0_SCRIP_r8 + (j-1)*dLat
!xxx      maxLat = -90.0_SCRIP_r8 +  j   *dLat
!xxx      midLat = minLat + 0.5_SCRIP_r8*dLat

      do i=1,nx
         midLon = (i-1)*dLon
         minLon = midLon - 0.5_SCRIP_r8*dLon
         maxLon = midLon + 0.5_SCRIP_r8*dLon

         nCell = (j-1)*nx + i

         centerLat(nCell  ) = midLat
         cornerLat(1,nCell) = minLat
         cornerLat(2,nCell) = minLat
         cornerLat(3,nCell) = maxLat
         cornerLat(4,nCell) = maxLat

         centerLon(nCell  ) = midLon
         cornerLon(1,nCell) = minLon
         cornerLon(2,nCell) = maxLon
         cornerLon(3,nCell) = maxLon
         cornerLon(4,nCell) = minLon
      end do
   end do CREATE_GRID

!-----------------------------------------------------------------------
!
!  define mask
!
!-----------------------------------------------------------------------

   if (no_mask) then
     !--- Define a constant grid mask

     gridFilename = 'LL10min_ETOPO_nomask_grid.nc'

     gridMask = 1

   else
     !--- Define a grid mask that differentiates between land and ocean

     gridFilename = 'LL10min_ETOPO_grid.nc'

     gridMask = -1

     open(1,file="ETOPO11_10min_0.1meter",form="formatted")
       ok = .true.
       do while (ok)
         read(1,*,iostat=ios)rlon,rlat,rtopo
         if (ios.ne.0) exit

         !--- rlon in the ETOPO data ranges from -180 to 180
         !--- change this range to 0 to 360
         if (rlon.lt.0) rlon = rlon + 360.0_SCRIP_r8

         !--- Determine lat/lon indicies equivalent to those used in the
         !--- CREATE_GRID loop above
         j = 1 + nint((rlat + 90.0_SCRIP_r8)/dLat, SCRIP_r8)
         i = 1 + nint(rlon/dLon, SCRIP_r8)

         !--- rlat read from the ETOPO data ranges from -90 to 90
         !--- The land/ocean mask for grid cells at either pole should be mapped
         !--- to the half size (in lat) grid box defined in the CREATE_GRID loop
         if (rlat .lt. spLat) j=1
         if (rlat .gt. npLat) j=ny
         nCell = (j-1)*nx + i
         if (rtopo.le.0) then
           !--- Ocean point
           gridMask(nCell) = 1
         else
           !--- Land point
           gridMask(nCell) = 0
         endif
       enddo
     close(1)

     if ( any(gridMask.eq.-1) ) then
       write(6,*)'Missing grid mask points:'
       do i=1,gridSize
         if (gridMask(i).eq.-1) write(6,*)'missing index ',i
       enddo
     endif
  endif

!-----------------------------------------------------------------------
!
!  set up attributes for netCDF file
!
!-----------------------------------------------------------------------

   !***
   !*** create netCDF dataset for this grid
   !***

   ncstat = nf90_create (trim(gridFilename), NF_CLOBBER, ncFileID)
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
            'error opening file')) call Handle_SCRIP_error(errorCode)

   ncstat = nf90_put_att(ncFileID, NF_GLOBAL, 'title', trim(gridName))
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
            'error writing grid name')) call Handle_SCRIP_error(errorCode)

   !***
   !*** define grid size dimension
   !***

   ncstat = nf90_def_dim(ncFileID, 'grid_size', gridSize, ncGridSizeID)
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
            'error defining grid size')) call Handle_SCRIP_error(errorCode)

   !***
   !*** define grid corner dimension
   !***

   ncstat = nf90_def_dim(ncFileID, 'grid_corners', numCorners, ncGridCornerID)
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
            'error defining num corners')) call Handle_SCRIP_error(errorCode)

   !***
   !*** define grid rank dimension
   !***

   ncstat = nf90_def_dim(ncFileID, 'grid_rank', gridRank, ncGridRankID)
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
            'error defining grid rank')) call Handle_SCRIP_error(errorCode)

   !***
   !*** define grid dimension size array
   !***

   ncstat = nf90_def_var(ncFileID, 'grid_dims', nf90_int, &
                         ncGridRankID, ncGridDimsID)
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
            'error defining grid dims')) call Handle_SCRIP_error(errorCode)

   !***
   !*** define grid center latitude array
   !***

   ncstat = nf90_def_var(ncFileID, 'grid_center_lat', nf90_double, &
                         ncGridSizeID, ncCenterLatID)
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
       'error defining grid center lats')) call Handle_SCRIP_error(errorCode)

   ncstat = nf90_put_att(ncFileID, ncCenterLatID, 'units', 'degrees')
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
       'error writing grid units')) call Handle_SCRIP_error(errorCode)

   !***
   !*** define grid center longitude array
   !***

   ncstat = nf90_def_var(ncFileID, 'grid_center_lon', nf90_double, &
                         ncGridSizeID, ncCenterLonID)
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
       'error defining grid center lons')) call Handle_SCRIP_error(errorCode)

   ncstat = nf90_put_att(ncFileID, ncCenterLonID, 'units', 'degrees')
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
       'error writing grid units')) call Handle_SCRIP_error(errorCode)

   !***
   !*** define grid mask
   !***

   ncstat = nf90_def_var (ncFileID, 'grid_imask', nf90_int, &
                          ncGridSizeID, ncGridMaskID)
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
       'error defining grid mask')) call Handle_SCRIP_error(errorCode)

   ncstat = nf90_put_att(ncFileID, ncGridMaskID, 'units', 'unitless')
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
       'error writing mask units')) call Handle_SCRIP_error(errorCode)

   !***
   !*** define grid corner latitude array
   !***

   ncDims2dID(1) = ncGridCornerID
   ncDims2dID(2) = ncGridSizeID

   ncstat = nf90_def_var(ncFileID, 'grid_corner_lat', nf90_double, &
                         ncDims2dID, ncCornerLatID)
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
       'error defining corner lats')) call Handle_SCRIP_error(errorCode)

   ncstat = nf90_put_att(ncFileID, ncCornerLatID, 'units', 'degrees')
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
       'error writing corner lat units')) call Handle_SCRIP_error(errorCode)

   !***
   !*** define grid corner longitude array
   !***

   ncstat = nf90_def_var(ncFileID, 'grid_corner_lon', nf90_double, &
                         ncDims2dID, ncCornerLonID)
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
       'error defining corner lons')) call Handle_SCRIP_error(errorCode)

   ncstat = nf90_put_att(ncFileID, ncCornerLonID, 'units', 'degrees')
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
       'error writing corner lon units')) call Handle_SCRIP_error(errorCode)

   !***
   !*** end definition stage
   !***

   ncstat = nf90_enddef(ncFileID)
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
       'error ending define stage')) call Handle_SCRIP_error(errorCode)

!-----------------------------------------------------------------------
!
!  write grid data
!
!-----------------------------------------------------------------------

   ncstat = nf90_put_var(ncFileID, ncGridDimsID, gridDims)
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
       'error writing grid dims')) call Handle_SCRIP_error(errorCode)

   ncstat = nf90_put_var(ncFileID, ncGridMaskID, gridMask)
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
       'error writing grid mask')) call Handle_SCRIP_error(errorCode)

   ncstat = nf90_put_var(ncFileID, ncCenterLatID, centerLat)
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
       'error writing center lats')) call Handle_SCRIP_error(errorCode)

   ncstat = nf90_put_var(ncFileID, ncCenterLonID, centerLon)
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
       'error writing center lons')) call Handle_SCRIP_error(errorCode)

   ncstat = nf90_put_var(ncFileID, ncCornerLatID, cornerLat)
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
       'error writing corner lats')) call Handle_SCRIP_error(errorCode)

   ncstat = nf90_put_var(ncFileID, ncCornerLonID, cornerLon)
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
       'error writing corner lons')) call Handle_SCRIP_error(errorCode)

   ncstat = nf90_close(ncFileID)
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
       'error closing file')) call Handle_SCRIP_error(errorCode)

 end program Create_ETOPO_grid

  subroutine Handle_SCRIP_error(errorCode)

    use SCRIP_KindsMod
    use SCRIP_ErrorMod

    integer (SCRIP_i4), intent(in) :: &
       errorCode        ! error flag to detect any errors encountered

    !--- Call the SCRIP error print function to output any logged errors
    !--- that were encountered during execution

    call SCRIP_ErrorPrint(errorCode)

    stop

  end subroutine Handle_SCRIP_error
