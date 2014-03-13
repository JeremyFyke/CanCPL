!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||

 program create_ocn_grid

!  Create a grid file using info from a CCCma ocean data decription section

   use SCRIP_KindsMod
   use SCRIP_IOUnitsMod
   use SCRIP_NetcdfMod
   use netcdf

   interface
      subroutine ccopen(iu,cccfile,remote,verbose)
        implicit none
        integer :: iu
        character*(*) :: cccfile
        logical, intent(out), optional :: remote
        integer,  intent(in), optional :: verbose
      end subroutine ccopen
   end interface

!-----------------------------------------------------------------------
!
!  variables that describe the grid
!
!-----------------------------------------------------------------------

   integer (SCRIP_i4), parameter :: &
      nx = 256, ny = 192, &! size in each direction (x is longitude)
      gridSize = nx*ny,   &! total size of grid
      gridRank = 2,       &! number of dimensions in grid arrays
      numCorners = 4       ! number of corners for each grid cell

   character (SCRIP_charLength) :: gridName      ! name for this grid
   character (SCRIP_charLength) :: gridFilename  ! file containing output grid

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

   character (12), parameter :: &
      rtnName = 'create_ocn_grid'

!-----------------------------------------------------------------------
!
!     CCCma specific variables
!
!-----------------------------------------------------------------------

   !--- CCCma I/O buffer
   integer, parameter :: maxx=2099200  !--- 2048x1025
   integer :: ibuf(8),idat(2*maxx)
   common /icom/ ibuf,idat

   real :: wrk(maxx)
   logical :: ok, remote_file, vel_grid
   logical :: usr_set_gridFilename, usr_set_gridName
   logical :: mask_land
   integer :: nc4to8
   integer :: ix,iy,idx1,idx2
   integer :: verbose=1
   character( 64) :: ocn_datadesc
   character(512) :: strng

   integer :: ocn_nx, ocn_ny, ocn_nz
   real (SCRIP_r8), allocatable :: ocn_lat(:), ocn_lath(:), ocn_lon(:), ocn_lonh(:)
   real, allocatable :: ocn_z(:), ocn_zh(:), ocn_zbot(:), ocn_beta_t(:), ocn_beta_v(:)

   !--- machine word size
   integer :: me32o64,inteflt,machine,intsize
   external   me32o64,inteflt
   common /machtyp/ machine,intsize

   !--- Command line arguments
   integer*4 iargc,iarg
   external iargc
   integer nargs
   character(256) :: clarg,clargs(200)
   character(256) :: pname,pval,pvalx

!-----------------------------------------------------------------------
! Start executable statements
!-----------------------------------------------------------------------

   !--- Initialize machine and intsize
   machine = me32o64(i)
   intsize = inteflt(i)

   !--- vel_grid = T implies creation of an ocean velocity grid
   !--- vel_grid = F implies creation of an ocean tracer grid
   vel_grid=.false.

   !--- mask_land = T implies that grid_imask will contain zeros over land points
   !--- mask_land = F implies that grid_imask will contain 1 everywhere
   !--- grid_imask is the name of variable written to the output netcdf file
   !--- which is used to mask any points that are not used in the remapping
   mask_land = .true.

   !--- ocn_datadesc is the name of a CCCma format file contianing the ocean grid
   !--- description. SPecifically this file must contain the variables
   !---    LON, LONH, LAT, LATH, Z, ZH, ZBOT
   ocn_datadesc = ' '

   !--- gridFilename is the name of the netcdf file containing the output grid
   gridFilename = 'scrip_input_grid_ocnt_256x192.nc'
   usr_set_gridFilename = .false.

   !--- gridName is used as a title in the output netcdf file
   gridName = 'CCCma Ocean Tracer Grid -- 256x192'
   usr_set_gridName = .false.

!-----------------------------------------------------------------------
! Process command line args
!-----------------------------------------------------------------------

   nargs=iargc()
   if (nargs.gt.0) then
     !--- populate clargs with all command line arguments
     do idx1=1,nargs
       iarg=idx1
       call getarg(iarg,clargs(idx1))
     enddo
     idx1=0
     PROCESS_CMDL: do while (idx1.lt.nargs)
       idx1=idx1+1
       clarg=' '
       clarg=clargs(idx1)

       if (clarg(1:1).eq.'-') then
         !--- This is an option
         if (clarg(1:2).eq.'-h' .and. len_trim(clarg).eq.2) then
           call usage(0)
         endif
         if (clarg(1:4).eq.'-vel' .and. len_trim(clarg).eq.4) then
           !--- Create an ocean velocity grid (default is a tracer grid)
           vel_grid = .true.
         endif
         if (clarg(1:7).eq.'-nomask' .and. len_trim(clarg).eq.7) then
           !--- Do not mask land points
           mask_land = .false.
         endif
       else if (index(clarg,'=').gt.0) then
         !--- This argument is of the form vname=value
         idx2=index(clarg,'=')
         pname = trim(adjustl(clarg(1:idx2-1)))
         pval  = trim(clarg(idx2+1:))
         if (len_trim(pval) .le. 0) then
           write(6,'(3a)')'ERROR: ',trim(pname),'= was supplied with a missing value'
           call usage(-1)
         endif
         !--- Set user supplied variable definitions
         select case (trim(adjustl(pname)))
           case ('desc')
             !--- Set the name of a file containing the ocean grid description
             ocn_datadesc = ' '
             ocn_datadesc = trim(adjustl(pval))
           case ('out')
             !--- Set the name of the output grid file
             !--- This will be netcdf format and so should end with ".nc"
             gridFilename = ' '
             gridFilename = trim(adjustl(pval))
             usr_set_gridFilename = .true.
           case ('title')
             !--- Set the "title" meta data added to the output grid file
             gridName = ' '
             gridName = trim(adjustl(pval))
             usr_set_gridName = .true.
           case default
             write(6,'(3a)')'ERROR: Invalid command line option  --> ',trim(clarg),' <--'
             call usage(-2)
         end select
       else
         !--- This is assumed to be an output grid file name
         !--- This will be netcdf format and so should end with ".nc"
         !--- Note that if multiple names appear on the command line then
         !--- only the last name will be used here
         gridFilename = ' '
         gridFilename = trim(clarg)
         usr_set_gridFilename = .true.
       endif
     enddo PROCESS_CMDL
   endif

   if ( len_trim(ocn_datadesc).le.0 ) then
     write(6,*)'ERROR: An ocean data description file is required.'
     call usage(-3)
   endif

   if ( .not.usr_set_gridFilename ) then
     if (vel_grid) then
       if (mask_land) then
         gridFilename = 'scrip_input_grid_ocnv_256x192.nc'
       else
         gridFilename = 'scrip_input_grid_ocnv_256x192_nomask.nc'
       endif
     else
       if (mask_land) then
         gridFilename = 'scrip_input_grid_ocnt_256x192.nc'
       else
         gridFilename = 'scrip_input_grid_ocnt_256x192_nomask.nc'
       endif
     endif
   endif
   if ( .not.usr_set_gridName ) then
     if (vel_grid) then
       if (mask_land) then
         gridName = 'CCCma Ocean Velocity Grid -- 256x192'
       else
         gridName = 'CCCma Ocean Velocity Grid -- 256x192 nomask'
       endif
     else
       if (mask_land) then
         gridName = 'CCCma Ocean Tracer Grid -- 256x192'
       else
         gridName = 'CCCma Ocean Tracer Grid -- 256x192 nomask'
       endif
     endif
   endif

!-----------------------------------------------------------------------
!
!  compute longitudes and latitudes of cell centers and corners.
!
!-----------------------------------------------------------------------

   gridDims(1) = nx
   gridDims(2) = ny

   call ccopen( 1, trim(ocn_datadesc), remote=remote_file, verbose=verbose )

   !--- Read LAT from ocean data description file
   rewind(1)
   call getfld2(1,wrk,-1,-1,nc4to8(" LAT"),-1,ibuf,maxx,ok)
   if (.not.ok) then
     write(6,*)'Error reading ocean LAT'
     call usage(-4)
   endif

   !--- After reading the first 2d record set ocn_nx and ocn_ny
   !--- and allocate 2d fields
   ocn_nx=ibuf(5)
   ocn_ny=ibuf(6)
   if (ocn_nx.ne.nx+1 .or. ocn_ny.ne.ny) then
     write(6,*)'Grid size mismatch for ocean LAT.'
     write(6,*)' ibuf(5),ibuf(6): ',ibuf(5),ibuf(6)
     write(6,*)' ocn_nx ,ocn_ny : ',ocn_nx,ocn_ny
     call usage(-5)
   endif
   allocate( ocn_lat(ocn_nx*ocn_ny), ocn_lath(ocn_nx*ocn_ny), &
             ocn_lon(ocn_nx*ocn_ny), ocn_lonh(ocn_nx*ocn_ny), &
             ocn_zbot(ocn_nx*ocn_ny) )
   allocate( ocn_beta_t(ocn_nx*ocn_ny), ocn_beta_v(ocn_nx*ocn_ny) )

   !--- Assign the first field
   ocn_lat(1:ocn_nx*ocn_ny) = wrk(1:ocn_nx*ocn_ny)

   !--- Read LATH from ocean data description file
   rewind(1)
   call getfld2(1,wrk,-1,-1,nc4to8("LATH"),-1,ibuf,maxx,ok)
   if (.not.ok) then
     write(6,*)'Error reading ocean LATH'
     call usage(-6)
   endif
   if (ibuf(5).ne.ocn_nx .or. ibuf(6).ne.ocn_ny) then
     write(6,*)'Grid size mismatch for ocean LATH.'
     write(6,*)' ibuf(5),ibuf(6): ',ibuf(5),ibuf(6)
     write(6,*)' ocn_nx ,ocn_ny : ',ocn_nx,ocn_ny
     call usage(-7)
   endif
   ocn_lath(1:ocn_nx*ocn_ny) = wrk(1:ocn_nx*ocn_ny)

   !--- Read LON from ocean data description file
   rewind(1)
   call getfld2(1,wrk,-1,-1,nc4to8(" LON"),-1,ibuf,maxx,ok)
   if (.not.ok) then
     write(6,*)'Error reading ocean LON'
     call usage(-8)
   endif
   if (ibuf(5).ne.ocn_nx .or. ibuf(6).ne.ocn_ny) then
     write(6,*)'Grid size mismatch for ocean LON.'
     write(6,*)' ibuf(5),ibuf(6): ',ibuf(5),ibuf(6)
     write(6,*)' ocn_nx ,ocn_ny : ',ocn_nx,ocn_ny
     call usage(-9)
   endif
   ocn_lon(1:ocn_nx*ocn_ny) = wrk(1:ocn_nx*ocn_ny)

   !--- Read LONH from ocean data description file
   rewind(1)
   call getfld2(1,wrk,-1,-1,nc4to8("LONH"),-1,ibuf,maxx,ok)
   if (.not.ok) then
     write(6,*)'Error reading ocean LONH'
     call usage(-10)
   endif
   if (ibuf(5).ne.ocn_nx .or. ibuf(6).ne.ocn_ny) then
     write(6,*)'Grid size mismatch for ocean LONH.'
     write(6,*)' ibuf(5),ibuf(6): ',ibuf(5),ibuf(6)
     write(6,*)' ocn_nx ,ocn_ny : ',ocn_nx,ocn_ny
     call usage(-11)
   endif
   ocn_lonh(1:ocn_nx*ocn_ny) = wrk(1:ocn_nx*ocn_ny)

   !--- Read Z from ocean data description file
   rewind(1)
   call getfld2(1,wrk,-1,-1,nc4to8("   Z"),-1,ibuf,maxx,ok)
   if (.not.ok) then
     write(6,*)'Error reading ocean Z'
     call usage(-12)
   endif

   !--- After reading the first 1d record set ocn_nz and allocate 1d fields
   ocn_nz = ibuf(5)
   allocate( ocn_z(ocn_nz), ocn_zh(ocn_nz) )
   ocn_z(1:ocn_nz) = wrk(1:ocn_nz)

   !--- Read ZH from ocean data description file
   rewind(1)
   call getfld2(1,wrk,-1,-1,nc4to8("  ZH"),-1,ibuf,maxx,ok)
   if (.not.ok) then
     write(6,*)'Error reading ocean ZH'
     call usage(-13)
   endif
   if (ibuf(5).ne.ocn_nz) then
     write(6,*)'Grid size mismatch for ocean ZH.'
     write(6,*)' ibuf(5),ibuf(6): ',ibuf(5),ibuf(6)
     write(6,*)' ocn_nz : ',ocn_nz
     call usage(-14)
   endif
   ocn_zh(1:ocn_nz) = wrk(1:ocn_nz)

   !--- Read ZBOT from ocean data description file
   rewind(1)
   call getfld2(1,wrk,-1,-1,nc4to8("ZBOT"),-1,ibuf,maxx,ok)
   if (.not.ok) then
     write(6,*)'Error reading ocean ZBOT'
     call usage(-15)
   endif
   if (ibuf(5).ne.ocn_nx .or. ibuf(6).ne.ocn_ny) then
     write(6,*)'Grid size mismatch for ocean ZBOT.'
     write(6,*)' ibuf(5),ibuf(6): ',ibuf(5),ibuf(6)
     write(6,*)' ocn_nx ,ocn_ny : ',ocn_nx,ocn_ny
     call usage(-16)
   endif
   ocn_zbot(1:ocn_nx*ocn_ny) = wrk(1:ocn_nx*ocn_ny)

   if (remote_file) then
     strng=' '
     strng="release "//trim(ocn_datadesc)
     call system(trim(strng))
     if (verbose.gt.0) then
       write(6,'(1x,2a)')'Released remote file: ',trim(ocn_datadesc)
     endif
   endif
   close(1)

   !--- Determine ocean surface beta mask on tracer grid (1 for ocean, 0 for land)
   call betainf(ocn_nx,ocn_ny,0.0,ocn_zh(1),ocn_zbot,ocn_beta_t)

   !--- Determine ocean surface beta mask on velocity grid (1 for ocean, 0 for land)
   call ocn_betau(ocn_beta_t,ocn_beta_v,ocn_nx,ocn_ny)

   !--- Remove the overlap longitude from the 2d CCCma fields
   idx2=0
   do iy=1,ocn_ny
     do ix=1,ocn_nx
       idx1 = (iy-1)*ocn_nx + ix
       if (mod(idx1,ocn_nx).eq.0) then
         !--- This is the overlap longitude ...ignore it
         cycle
       endif
       idx2=idx2+1
       ocn_lat (idx2) = ocn_lat (idx1)
       ocn_lath(idx2) = ocn_lath(idx1)
       ocn_lon (idx2) = ocn_lon (idx1)
       ocn_lonh(idx2) = ocn_lonh(idx1)
       ocn_zbot(idx2) = ocn_zbot(idx1)
       ocn_beta_t(idx2) = ocn_beta_t(idx1)
       ocn_beta_v(idx2) = ocn_beta_v(idx1)
     end do
   end do

   if (idx2 .ne. gridSize) then
     write(6,*)'Grid size mismatch. gridSize,idx2: ',gridSize,idx2
     call usage(-17)
   endif

   !--- Assign lat/lon values using info read from the data description file
   !---
   !--- ocn_lon  represents grid centers for the ocean tracer grid
   !--- ocn_lonh represents grid centers for the ocean velocity grid
   !--- Velocity grid centers are tracer grid cell boundaries and visa versa.
   !--- The ocean tracer grid at the south pole starts with the southern
   !--- edge of the first cell at -90 degrees
   !--- The ocean velocity grid starts with its cell center at northern
   !--- edge of the first tracer grid cell.
   !---
   do j=1,ny

      !--- lat/lath have the slowest varying dimension so the first nx elements
      !--- of the ocn_lat/ocn_lath all contain the first latitude values.
      !--- These lat values increment every (j-1)*nx + 1 elements.

      if (vel_grid) then
        !--- Define an ocean velocity grid
        idx1 = (j-1)*nx + 1
        if (j.eq.ny) then
          !--- This is the grid cell closest to the north pole
          maxLat = 90.0_SCRIP_r8
          minLat = ocn_lat (idx1)
          ! midLat = ocn_lath(idx1)
          midLat = 0.5_SCRIP_r8*(minLat+maxLat)
        else
          !--- Otherwise use the previous lat value for the southern edge
          idx2 = j*nx + 1
          maxLat = ocn_lat(idx2)
          midLat = ocn_lath(idx1)
          minLat = ocn_lat (idx1)
        endif
      else
        !--- Define an ocean tracer grid
        idx1 = (j-1)*nx + 1
        if (j.eq.1) then
          !--- This is the grid cell closest to the south pole
          minLat = -90.0_SCRIP_r8
        else
          !--- Otherwise use the previous lath value for the southern edge
          idx2 = (j-2)*nx + 1
          minLat = ocn_lath(idx2)
        endif
        maxLat = ocn_lath(idx1)
        midLat = ocn_lat (idx1)
      endif

!  write(6,'(i6,a,3g16.10)')j,' Lat min,center,max: ',minLat,midLat,maxLat

      do i=1,nx
        !--- lon/lonh have the fastest varying dimension so the ocn_lon/ocn_lonh
        !--- values increment in sequence but repeat every nx elements

        if (vel_grid) then
          !--- Define an ocean velocity grid
          idx1 = (j-1)*nx + i
          if (i.eq.nx) then
            !--- This is the grid cell nearest to the last longitude
            idx2 = (j-1)*nx + 1
            maxLon = ocn_lon(idx2)
          else
            idx2 = (j-1)*nx + i + 1
            maxLon = ocn_lon(idx2)
          endif
          minLon = ocn_lon (idx1)
          midLon = ocn_lonh(idx1)
        else
          !--- Define an ocean tracer grid
          idx1 = (j-1)*nx + i
          if (i.eq.1) then
            !--- This is the grid cell nearest to the first longitude
            minLon = ocn_lonh(gridSize)
          else
            idx2 = (j-1)*nx + i - 1
            minLon = ocn_lonh(idx2)
          endif
          maxLon = ocn_lonh(idx1)
          midLon = ocn_lon (idx1)
        endif

        !--- Convert negative longitudes to longitudes in the range 0-360
        if (minLon.lt.0.0_SCRIP_r8 .and. minLon.ge.-360.0_SCRIP_r8) then
          minLon = 360.0_SCRIP_r8 + minLon
        endif
        if (maxLon.lt.0.0_SCRIP_r8 .and. maxLon.ge.-360.0_SCRIP_r8) then
          maxLon = 360.0_SCRIP_r8 + maxLon
        endif
        if (midLon.lt.0.0_SCRIP_r8 .and. midLon.ge.-360.0_SCRIP_r8) then
          midLon = 360.0_SCRIP_r8 + midLon
        endif

        nCell = (j-1)*nx + i

! if (j.le.2 .or. j.eq.ny) then
!   write(6,'(3i6,a,3g16.10)')j,i,nCell,' Lon min,center,max: ',minLon,midLon,maxLon
! endif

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

   end do

!-----------------------------------------------------------------------
!
!  define mask
!
!-----------------------------------------------------------------------

   !--- gridMask = 1 means the grid cell will be used in the remapping
   !--- gridMask = 0 means the grid cell will not be used in the remapping
   gridMask = 1

   if (mask_land) then
     !--- mask land points with a zero imask value
     write(6,*)'Land points are masked.'
     if (vel_grid) then
       !--- Use ocean velocity grid mask
       where (ocn_beta_v(1:gridSize).lt.0.5) gridMask = 0
     else
       !--- Use ocean tracer grid mask
       where (ocn_beta_t(1:gridSize).lt.0.5) gridMask = 0
     endif
   else
     write(6,*)'Land points are not masked.'
   endif

   if (vel_grid) then
     !--- Mask the northern most velocity grid cell
     do i=1,nx
       idx1 = (ny-1)*nx + i
       gridMask(idx1) = 0
     enddo
   endif

!-----------------------------------------------------------------------
!  Clean up temporary arrays
!-----------------------------------------------------------------------
   deallocate( ocn_lat, ocn_lath, ocn_lon, ocn_lonh, &
                ocn_z, ocn_zh, ocn_zbot, ocn_beta_t, ocn_beta_v )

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
            'error opening file')) call create_ocn_gridExit(errorCode)

   ncstat = nf90_put_att(ncFileID, NF_GLOBAL, 'title', trim(gridName))
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
            'error writing grid name')) call create_ocn_gridExit(errorCode)

   !***
   !*** define grid size dimension
   !***

   ncstat = nf90_def_dim(ncFileID, 'grid_size', gridSize, ncGridSizeID)
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
            'error defining grid size')) call create_ocn_gridExit(errorCode)

   !***
   !*** define grid corner dimension
   !***

   ncstat = nf90_def_dim(ncFileID, 'grid_corners', numCorners, ncGridCornerID)
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
            'error defining num corners')) call create_ocn_gridExit(errorCode)

   !***
   !*** define grid rank dimension
   !***

   ncstat = nf90_def_dim(ncFileID, 'grid_rank', gridRank, ncGridRankID)
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
            'error defining grid rank')) call create_ocn_gridExit(errorCode)

   !***
   !*** define grid dimension size array
   !***

   ncstat = nf90_def_var(ncFileID, 'grid_dims', nf90_int, &
                         ncGridRankID, ncGridDimsID)
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
            'error defining grid dims')) call create_ocn_gridExit(errorCode)

   !***
   !*** define grid center latitude array
   !***

   ncstat = nf90_def_var(ncFileID, 'grid_center_lat', nf90_double, &
                         ncGridSizeID, ncCenterLatID)
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
       'error defining grid center lats')) call create_ocn_gridExit(errorCode)

   ncstat = nf90_put_att(ncFileID, ncCenterLatID, 'units', 'degrees')
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
       'error writing grid units')) call create_ocn_gridExit(errorCode)

   !***
   !*** define grid center longitude array
   !***

   ncstat = nf90_def_var(ncFileID, 'grid_center_lon', nf90_double, &
                         ncGridSizeID, ncCenterLonID)
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
       'error defining grid center lons')) call create_ocn_gridExit(errorCode)

   ncstat = nf90_put_att(ncFileID, ncCenterLonID, 'units', 'degrees')
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
       'error writing grid units')) call create_ocn_gridExit(errorCode)

   !***
   !*** define grid mask
   !***

   ncstat = nf90_def_var (ncFileID, 'grid_imask', nf90_int, &
                          ncGridSizeID, ncGridMaskID)
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
       'error defining grid mask')) call create_ocn_gridExit(errorCode)

   ncstat = nf90_put_att(ncFileID, ncGridMaskID, 'units', 'unitless')
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
       'error writing mask units')) call create_ocn_gridExit(errorCode)

   !***
   !*** define grid corner latitude array
   !***

   ncDims2dID(1) = ncGridCornerID
   ncDims2dID(2) = ncGridSizeID

   ncstat = nf90_def_var(ncFileID, 'grid_corner_lat', nf90_double, &
                         ncDims2dID, ncCornerLatID)
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
       'error defining corner lats')) call create_ocn_gridExit(errorCode)

   ncstat = nf90_put_att(ncFileID, ncCornerLatID, 'units', 'degrees')
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
       'error writing corner lat units')) call create_ocn_gridExit(errorCode)

   !***
   !*** define grid corner longitude array
   !***

   ncstat = nf90_def_var(ncFileID, 'grid_corner_lon', nf90_double, &
                         ncDims2dID, ncCornerLonID)
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
       'error defining corner lons')) call create_ocn_gridExit(errorCode)

   ncstat = nf90_put_att(ncFileID, ncCornerLonID, 'units', 'degrees')
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
       'error writing corner lon units')) call create_ocn_gridExit(errorCode)

   !***
   !*** end definition stage
   !***

   ncstat = nf90_enddef(ncFileID)
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
       'error ending define stage')) call create_ocn_gridExit(errorCode)

!-----------------------------------------------------------------------
!
!  write grid data
!
!-----------------------------------------------------------------------

   ncstat = nf90_put_var(ncFileID, ncGridDimsID, gridDims)
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
       'error writing grid dims')) call create_ocn_gridExit(errorCode)

   ncstat = nf90_put_var(ncFileID, ncGridMaskID, gridMask)
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
       'error writing grid mask')) call create_ocn_gridExit(errorCode)

   ncstat = nf90_put_var(ncFileID, ncCenterLatID, centerLat)
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
       'error writing center lats')) call create_ocn_gridExit(errorCode)

   ncstat = nf90_put_var(ncFileID, ncCenterLonID, centerLon)
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
       'error writing center lons')) call create_ocn_gridExit(errorCode)

   ncstat = nf90_put_var(ncFileID, ncCornerLatID, cornerLat)
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
       'error writing corner lats')) call create_ocn_gridExit(errorCode)

   ncstat = nf90_put_var(ncFileID, ncCornerLonID, cornerLon)
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
       'error writing corner lons')) call create_ocn_gridExit(errorCode)

   ncstat = nf90_close(ncFileID)
   if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
       'error closing file')) call create_ocn_gridExit(errorCode)

   write(6,'(2a)')' Created ocean grid file ',trim(gridFilename)

!-----------------------------------------------------------------------
   contains

      subroutine usage(mode)

        implicit none

        integer :: mode

        !--- local
        character(120) :: lines(500)
        integer        :: k,nlines

        nlines=1
        lines(nlines)='  Usage: create_ocn_grid [options] desc=ocn_data_desc_file [out.nc]'

        nlines=nlines+1
        lines(nlines)='Purpose: Using info in a user supplied ocean data description file create'
        nlines=nlines+1
        lines(nlines)='         a netcdf file, suitable as input for SCRIP, describing this grid.'

        nlines=nlines+1
        lines(nlines)='Required:'

        nlines=nlines+1
        lines(nlines)=' desc=FILE   ...FILE is the name of a CCCma format file that contains ocean'
        nlines=nlines+1
        lines(nlines)='               grid information. The following variables are expected'
        nlines=nlines+1
        lines(nlines)='                   LON, LONH, LAT, LATH, Z, ZH, ZBOT'

        nlines=nlines+1
        lines(nlines)='Options:'

        nlines=1
        lines(nlines)='  -vel       ...Create an ocean velocity grid (default is tracer grid)'

        nlines=1
        lines(nlines)='  FILE       ...FILE will be used as the output file name. Since this is'
        nlines=1
        lines(nlines)='                a netcdf file this name should end with ".nc"'
        nlines=1
        lines(nlines)='title=STRING ...STRING will be used as the title (meta data) in the output file'

        do k=1,nlines
          write(6,*)trim(lines(k))
        enddo
        if (mode.eq.0) then
          stop
        else
          call xit("USAGE",mode)
        endif

      end subroutine usage

!-----------------------------------------------------------------------

 end program create_ocn_grid

!***********************************************************************
!BOP
! !IROUTINE: create_ocn_gridExit
! !INTERFACE:

   subroutine create_ocn_gridExit(errorCode)

! !DESCRIPTION:
!  This program exits the CreateLatLon program. It first calls the 
!  SCRIP error print function to print any errors encountered and then
!  stops the execution.
!
! !REVISION HISTORY:
!  SVN:$Id: $

! !USES:

   use SCRIP_KindsMod
   use SCRIP_ErrorMod

! !INPUT PARAMETERS:

   integer (SCRIP_i4), intent(in) :: &
      errorCode        ! error flag to detect any errors encountered

!EOP
!BOC
!-----------------------------------------------------------------------
!
!  call SCRIP error print function to output any logged errors that
!  were encountered during execution.  Then stop.
!
!-----------------------------------------------------------------------

   call SCRIP_ErrorPrint(errorCode)

   stop

!-----------------------------------------------------------------------
!EOC

   end subroutine create_ocn_gridExit

      subroutine ocn_betau(beta,betau,imc,jmc)

        implicit none

        real :: beta(*), betau(*)
        integer :: imc,jmc,imcm1,jmcm1,ij,i,j,j1,jm1 

!       WGL July 14, 2010
!       B2BUV takes 1D version of OGCM beta mask (1=ocean,0=land)
!       and returns the beta mask for the UV grid.


!   Figure 1: Assumed below is that FORTRAN variable BETA(IJ) =  B(IJ)
!             and output BETAU(IJ) = BUV(IJ) in this figure, where
!             IJ = I+(J-1)*IMC
                                                                      
!              |              |              |              | 
!          ----+--------------+--------------+--------------+-----------
!              |              |              |              | 
!              |              |              |              | 
!              |              |              |              | 
!              |              |              |              | 
!              |              |              |              | 
!              |              |              |              | 
!              |                                            | 
!          ----+--------  BUV(IJ-1) ----  BUV(IJ)  ---------+-----------
!              |                                            | 
!              |              |              |              | 
!              |              |              |              | 
!              |              |    B(IJ)     |   B(IJ+1)    | 
!              |              |              |              | 
!              |              |              |              | 
!              |                                            | 
!          ----+-------  BUV(IJ-IMC-1)   BUV(IJ-IMC)   -----+-----------
!              |                                            | 
!              |              |              |              | 
!              |              |              |              | 
!              |              |  B(IJ-IMC)   | B(IJ-IMC+1)  | 
!              |              |              |              | 
!              |              |              |              | 
!              |              |              |              | 
!          ----+--------------+--------------+--------------+-----------

        IMCM1 = IMC - 1
        JMCM1 = JMC - 1

!       First do all latitudes except for the north pole

        DO ij = 1,IMC*JMC
           betau(IJ) = 2
        ENDDO

        DO J   = 1, JMCM1
           JM1 = J - 1
           DO I = 1, IMCM1
              IJ = JM1*IMC + I
              BETAU(IJ)=BETA(IJ)*BETA(IJ+1)*BETA(IJ+IMC)*BETA(IJ+IMC+1)
           ENDDO
           BETAU(JM1*IMC+IMC) = BETAU(JM1*IMC+1)
        ENDDO

!       Ensure all North Pole points are considered ocean

        DO I = 1,IMC
           BETAU(JMCM1*IMC+I) = 1.0
        ENDDO

        RETURN
        end subroutine ocn_betau

!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
