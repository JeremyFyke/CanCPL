      program remap_etopo_grid

!-----------------------------------------------------------------------

      use SCRIP_KindsMod   ! defines common data types
      use SCRIP_CommMod    ! for SCRIP parallel environment
      use SCRIP_ErrorMod   ! SCRIP error checking and logging
      use SCRIP_IOUnitsMod ! manages I/O units
      use SCRIP_InitMod    ! initialize SCRIP
      use SCRIP_NetcdfMod  ! netcdf error handler
      use netcdf
      use constants    ! defines common constants
      use grids        ! module containing grid info
      use remap_vars   ! module containing remapping info
      use remap_mod    ! module containing remapping routines
      use remap_read   ! routines for reading remap files

      implicit none

!-----------------------------------------------------------------------
!
!     input namelist variables
!
!-----------------------------------------------------------------------

      !--- filename containing remap data (map1)
      !--- filename for test results
      character (SCRIP_charLength) :: interp_file, output_file

      namelist /remap_inputs/ interp_file, output_file

!-----------------------------------------------------------------------
!
!     local variables
!
!-----------------------------------------------------------------------

      integer (SCRIP_i4) :: errorCode

      !--- name for mapping from grid1 to grid2
      character (SCRIP_charLength) :: map_name

      !--- netCDF ids for files and arrays
      integer (SCRIP_i4) :: &
             ncstat, nc_outfile_id,  &
             nc_srcgrdcntrlat_id, nc_srcgrdcntrlon_id, &
             nc_dstgrdcntrlat_id, nc_dstgrdcntrlon_id, &
             nc_srcgrdimask_id, nc_dstgrdimask_id, &
             nc_srcgrdarea_id, nc_dstgrdarea_id, &
             nc_srcgrdfrac_id, nc_dstgrdfrac_id, &
             nc_srcarray_id, nc_dstarray_id, &
             nc_srcgradlat_id, nc_srcgradlon_id, &
             nc_dstarray1_id, nc_dstarray1a_id, nc_dstarray2_id, &
             nc_dsterror1_id, nc_dsterror1a_id, nc_dsterror2_id

      integer (SCRIP_i4), dimension(:), allocatable :: &
             nc_grid1size_id, nc_grid2size_id

!-----------------------------------------------------------------------

      character (SCRIP_charLength) :: dim_name    ! netCDF dimension name

      integer (SCRIP_i4) :: i,j,n,imin,imax,idiff, &
         ip1,im1,jp1,jm1,nx,ny, &  ! for computing bicub gradients
         in,is,ie,iw,ine,inw,ise,isw, &
         iunit                  ! unit number for namelist file

      integer (SCRIP_i4), dimension(:), allocatable :: &
         grid1_imask, grid2_imask

      real (SCRIP_r8) :: &
         delew, delns, &     ! variables for computing bicub gradients
         length            ! length scale for cosine hill test field

      real (SCRIP_r8), dimension(:), allocatable :: &
         grid1_array,  &
         grad1_lat,  &
         grad1_lon,  &
         grad1_latlon,  &
         grid2_array

      real (SCRIP_i4), dimension(:,:), allocatable :: &
         grid1itmp2d, grid2itmp2d

      real (SCRIP_r8), dimension(:,:), allocatable :: &
         grid1tmp2d, grid2tmp2d

      character (16) :: rtnName = 'remap_etopo_grid'

  real (SCRIP_r8) :: dLon, dLat, spLat, npLat, rlat, rlon, rtopo
  logical :: ok, mask_land
  integer :: ios, idx1, idx2
  logical :: usr_set_interp_file, usr_set_output_file

  !--- Command line arguments
  integer*4 :: iargc,iarg
  external iargc
  integer :: nargs, nfile
  character(256) :: clarg, clargs(200)
  character(256) :: pname, pval

!-----------------------------------------------------------------------
! Process command line args
!-----------------------------------------------------------------------

      interp_file = " "
      usr_set_interp_file = .false.

      output_file = ' '
      usr_set_output_file = .false.

      mask_land = .true.

      nfile = 0
      nargs = iargc()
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
              write(6,*)'No help yet available'
              stop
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
              write(6,'(3a)')'ERROR: ',trim(pname), &
                '= was supplied with a missing value'
              stop
            endif
            !--- Set user supplied variable definitions
            select case (trim(adjustl(pname)))
              case ('out')
                !--- Set the name of the output file
                !--- This will be netcdf format and so should end with ".nc"
                output_file = ' '
                output_file = trim(adjustl(pval))
                usr_set_output_file = .true.
              case ('in')
                !--- Set the name of the input (interp) file
                !--- This will be netcdf format and so should end with ".nc"
                interp_file = ' '
                interp_file = trim(adjustl(pval))
                usr_set_interp_file = .true.
              case default
                write(6,'(3a)') &
                  'ERROR: Invalid command line option  --> ', &
                  trim(clarg),' <--'
                stop
            end select
          else
            !--- This is assumed to be a file name
            nfile=nfile+1
            if (nfile.eq.1) then
              !--- The first file name to appear must be for the interp file
              interp_file = ' '
              interp_file = trim(clarg)
              usr_set_interp_file = .true.
            else if (nfile.eq.2) then
              !--- The second file name to appear must be for the output file
              output_file = ' '
              output_file = trim(clarg)
              usr_set_output_file = .true.
            else
              write(6,*)'ERROR: Invalid command line option  --> ',trim(clarg),' <--'
            endif
          endif
        enddo PROCESS_CMDL
      endif

!-----------------------------------------------------------------------
!
!     initialize SCRIP
!
!-----------------------------------------------------------------------

  errorCode = SCRIP_Success
  call SCRIP_CommInitMessageEnvironment
  call SCRIP_Initialize(errorCode)
  if (SCRIP_errorCheck(errorCode, rtnName,'error initializing SCRIP')) then 
    call remap_etopo_grid_exit(errorCode)
  endif

!-----------------------------------------------------------------------
!
!     read namelist for file and mapping info
!
!-----------------------------------------------------------------------

  if ( usr_set_interp_file .and. usr_set_output_file ) then
    !--- The user has supplied input and output file names on the commmand line
    write(6,*)'interp file ',trim(interp_file),'  output file ',trim(output_file)
  else
    !--- Read both names from the namelist file
    call SCRIP_IOUnitsGet(iunit)
    open(iunit, file='remap_etopo_in', status='old', form='formatted')
    read(iunit, nml=remap_inputs)
    close(iunit)
    call SCRIP_IOUnitsRelease(iunit)
    write(*,nml=remap_inputs)
  endif

!-----------------------------------------------------------------------
!
!     read remapping data
!
!-----------------------------------------------------------------------

  !--- interp_file is input to read_remap
  !--- map_name and errorCode are returned from read_remap
  !--- read_remap will read and internalize all grid info found in the
  !--- input file, e.g. grid1_size, grid2_size, ...
  call read_remap(map_name, interp_file, errorCode)
  if (SCRIP_ErrorCheck(errorCode, rtnName, 'error reading remap file')) then
    call remap_etopo_grid_exit(errorCode)
  endif

!-----------------------------------------------------------------------
!
!     allocate arrays
!
!-----------------------------------------------------------------------

  allocate (grid1_array    (grid1_size),  &
             grid1_imask    (grid1_size),  &
             grad1_lat      (grid1_size),  &
             grad1_lon      (grid1_size),  &
             grad1_latlon   (grid1_size),  &
             grid2_array    (grid2_size),  &
             grid2_imask    (grid2_size) )

  !--- Use logical masks to create integer masks
  where (grid1_mask)
    grid1_imask = 1
  elsewhere
    grid1_imask = 0
  endwhere

  where (grid2_mask)
    grid2_imask = 1
  elsewhere
    grid2_imask = 0
  endwhere

!-----------------------------------------------------------------------
!
!     setup a NetCDF file for output
!
!-----------------------------------------------------------------------

      !***
      !*** create netCDF dataset 
      !***

      ncstat = nf90_create (output_file, NF90_CLOBBER, nc_outfile_id)
      if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
         'error opening output file')) call remap_etopo_grid_exit(errorCode)


      ncstat = nf90_put_att(nc_outfile_id, NF90_GLOBAL, 'title', &
                           map_name)
      if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
                                'error writing output file title'))  &
         call remap_etopo_grid_exit(errorCode)

      !***
      !*** define grid size dimensions
      !***

      allocate( nc_grid1size_id(grid1_rank), nc_grid2size_id(grid2_rank))


      do n=1,grid1_rank
        write(dim_name,'(a9,i1)') 'grid1_dim',n
        ncstat = nf90_def_dim(nc_outfile_id, dim_name,  &
                             grid1_dims(n), nc_grid1size_id(n))
        if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
           'error defining grid1 dims')) call remap_etopo_grid_exit(errorCode)
      end do

      do n=1,grid2_rank
        write(dim_name,'(a9,i1)') 'grid2_dim',n
        ncstat = nf90_def_dim(nc_outfile_id, dim_name,  &
                             grid2_dims(n), nc_grid2size_id(n))
        if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
           'error defining grid2 dims')) call remap_etopo_grid_exit(errorCode)
      end do

      !***
      !*** define grid center latitude array
      !***

      ncstat = nf90_def_var(nc_outfile_id, 'src_grid_center_lat',  &
                           NF90_DOUBLE, nc_grid1size_id,  &
                           nc_srcgrdcntrlat_id)
      if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
         'error defining src grid center lat'))  &
         call remap_etopo_grid_exit(errorCode)

      ncstat = nf90_put_att(nc_outfile_id, nc_srcgrdcntrlat_id,  &
                           'units', 'radians')
      if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
         'error adding units src grid center lat'))  &
         call remap_etopo_grid_exit(errorCode)

      ncstat = nf90_def_var(nc_outfile_id, 'dst_grid_center_lat',  &
                           NF90_DOUBLE, nc_grid2size_id,  &
                           nc_dstgrdcntrlat_id)
      if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
         'error defining dst grid center lat'))  &
         call remap_etopo_grid_exit(errorCode)

      ncstat = nf90_put_att(nc_outfile_id, nc_dstgrdcntrlat_id,  &
                           'units', 'radians')
      if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
                   'error adding units dst grid center lon'))  &
         call remap_etopo_grid_exit(errorCode)

      !***
      !*** define grid center longitude array
      !***

      ncstat = nf90_def_var(nc_outfile_id, 'src_grid_center_lon',  &
                           NF90_DOUBLE, nc_grid1size_id,  &
                           nc_srcgrdcntrlon_id)
      if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
                       'error defining src grid center lon'))  &
         call remap_etopo_grid_exit(errorCode)

      ncstat = nf90_put_att(nc_outfile_id, nc_srcgrdcntrlon_id,  &
                           'units', 'radians')
      if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
                   'error adding units src grid center lon'))  &
         call remap_etopo_grid_exit(errorCode)

      ncstat = nf90_def_var(nc_outfile_id, 'dst_grid_center_lon',  &
                           NF90_DOUBLE, nc_grid2size_id,  &
                           nc_dstgrdcntrlon_id)
      if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
                       'error defining dst grid center lon'))  &
         call remap_etopo_grid_exit(errorCode)

      ncstat = nf90_put_att(nc_outfile_id, nc_dstgrdcntrlon_id,  &
                           'units', 'radians')
      if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
                   'error adding units dst grid center lon'))  &
         call remap_etopo_grid_exit(errorCode)

      !***
      !*** define grid mask
      !***

      ncstat = nf90_def_var(nc_outfile_id, 'src_grid_imask', NF90_INT, &
                           nc_grid1size_id, nc_srcgrdimask_id)
      if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
                            'error defining src grid mask'))  &
         call remap_etopo_grid_exit(errorCode)

      ncstat = nf90_put_att(nc_outfile_id, nc_srcgrdimask_id,  &
                           'units', 'unitless')
      if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
                            'error adding units to src mask'))  &
         call remap_etopo_grid_exit(errorCode)

      ncstat = nf90_def_var(nc_outfile_id, 'dst_grid_imask', NF90_INT, &
                           nc_grid2size_id, nc_dstgrdimask_id)
      if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
                           'error defining dst mask'))  &
         call remap_etopo_grid_exit(errorCode)

      ncstat = nf90_put_att(nc_outfile_id, nc_dstgrdimask_id,  &
                           'units', 'unitless')
      if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
                           'error adding units to dst mask'))  &
         call remap_etopo_grid_exit(errorCode)

      !***
      !*** define grid area arrays
      !***

      ncstat = nf90_def_var(nc_outfile_id, 'src_grid_area',  &
                           NF90_DOUBLE, nc_grid1size_id,  &
                           nc_srcgrdarea_id)
      if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
                           'error defining src area'))  &
         call remap_etopo_grid_exit(errorCode)

      ncstat = nf90_def_var(nc_outfile_id, 'dst_grid_area',  &
                           NF90_DOUBLE, nc_grid2size_id,  &
                           nc_dstgrdarea_id)
      if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
                           'error defining dst area'))  &
         call remap_etopo_grid_exit(errorCode)

      !***
      !*** define grid fraction arrays
      !***

      ncstat = nf90_def_var(nc_outfile_id, 'src_grid_frac',  &
                           NF90_DOUBLE, nc_grid1size_id,  &
                           nc_srcgrdfrac_id)
      if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
                           'error defining src grid frac'))  &
         call remap_etopo_grid_exit(errorCode)

      ncstat = nf90_def_var(nc_outfile_id, 'dst_grid_frac',  &
                           NF90_DOUBLE, nc_grid2size_id,  &
                           nc_dstgrdfrac_id)
      if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
                           'error defining dst grid frac'))  &
         call remap_etopo_grid_exit(errorCode)

      !***
      !*** define source array
      !***

      ncstat = nf90_def_var(nc_outfile_id, 'src_array',  &
                           NF90_DOUBLE, nc_grid1size_id,  &
                           nc_srcarray_id)
      if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
                           'error defining src field'))  &
         call remap_etopo_grid_exit(errorCode)

      !***
      !*** define destination arrays
      !***

      ncstat = nf90_def_var(nc_outfile_id, 'dst_array',  &
                           NF90_DOUBLE, nc_grid2size_id,  &
                           nc_dstarray_id)
      if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
                      'error defining 1st order dst field'))  &
         call remap_etopo_grid_exit(errorCode)

      !***
      !*** end definition stage
      !***

      ncstat = nf90_enddef(nc_outfile_id)
      if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
                      'error ending netCDF definition phase'))  &
         call remap_etopo_grid_exit(errorCode)

!-----------------------------------------------------------------------
!
!     write grid info to the output file
!
!-----------------------------------------------------------------------

      !***
      !*** write grid center latitude array
      !***

      allocate(grid1tmp2d(grid1_dims(1),grid1_dims(2)), &
              grid2tmp2d(grid2_dims(1),grid2_dims(2)))
      n = 0
      do j=1,grid1_dims(2)
      do i=1,grid1_dims(1)
         n = n+1
         grid1tmp2d(i,j) = grid1_center_lat(n)
      end do
      end do
      ncstat = nf90_put_var(nc_outfile_id, nc_srcgrdcntrlat_id, &
                           grid1tmp2d)
      if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
                      'error writing src grid center lat'))  &
         call remap_etopo_grid_exit(errorCode)

      n = 0
      do j=1,grid2_dims(2)
      do i=1,grid2_dims(1)
         n = n+1
         grid2tmp2d(i,j) = grid2_center_lat(n)
      end do
      end do
      ncstat = nf90_put_var(nc_outfile_id, nc_dstgrdcntrlat_id, &
                           grid2tmp2d)
      if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
                      'error writing dst grid center lat'))  &
         call remap_etopo_grid_exit(errorCode)

      !***
      !*** write grid center longitude array
      !***

      n = 0
      do j=1,grid1_dims(2)
      do i=1,grid1_dims(1)
         n = n+1
         grid1tmp2d(i,j) = grid1_center_lon(n)
      end do
      end do
      ncstat = nf90_put_var(nc_outfile_id, nc_srcgrdcntrlon_id, &
                           grid1tmp2d)
      if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
                           'error writing src grid lon'))  &
         call remap_etopo_grid_exit(errorCode)

      n = 0
      do j=1,grid2_dims(2)
      do i=1,grid2_dims(1)
         n = n+1
         grid2tmp2d(i,j) = grid2_center_lon(n)
      end do
      end do
      ncstat = nf90_put_var(nc_outfile_id, nc_dstgrdcntrlon_id, &
                           grid2tmp2d)
      if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
                           'error writing dst grid lon'))  &
         call remap_etopo_grid_exit(errorCode)

      !***
      !*** write grid mask
      !***

      allocate(grid1itmp2d(grid1_dims(1),grid1_dims(2)), &
              grid2itmp2d(grid2_dims(1),grid2_dims(2)))
      n = 0
      do j=1,grid1_dims(2)
      do i=1,grid1_dims(1)
         n = n+1
         grid1itmp2d(i,j) = grid1_imask(n)
      end do
      end do
      ncstat = nf90_put_var(nc_outfile_id, nc_srcgrdimask_id, &
                           grid1itmp2d)
      if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
                           'error writing src grid mask'))  &
         call remap_etopo_grid_exit(errorCode)

      n = 0
      do j=1,grid2_dims(2)
      do i=1,grid2_dims(1)
         n = n+1
         grid2itmp2d(i,j) = grid2_imask(n)
      end do
      end do
      ncstat = nf90_put_var(nc_outfile_id, nc_dstgrdimask_id, &
                           grid2itmp2d)
      if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
                           'error writing dst grid mask'))  &
         call remap_etopo_grid_exit(errorCode)

      !***
      !*** define grid area arrays
      !***

      n = 0
      do j=1,grid1_dims(2)
      do i=1,grid1_dims(1)
         n = n+1
         grid1tmp2d(i,j) = grid1_area(n)
      end do
      end do
      ncstat = nf90_put_var(nc_outfile_id, nc_srcgrdarea_id, &
                           grid1tmp2d)
      if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
                           'error writing src grid area'))  &
         call remap_etopo_grid_exit(errorCode)

      n = 0
      do j=1,grid2_dims(2)
      do i=1,grid2_dims(1)
         n = n+1
         grid2tmp2d(i,j) = grid2_area(n)
      end do
      end do
      ncstat = nf90_put_var(nc_outfile_id, nc_dstgrdarea_id, &
                           grid2tmp2d)
      if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
                           'error writing dst grid area'))  &
         call remap_etopo_grid_exit(errorCode)

      !***
      !*** define grid fraction arrays
      !***

      n = 0
      do j=1,grid1_dims(2)
      do i=1,grid1_dims(1)
         n = n+1
         grid1tmp2d(i,j) = grid1_frac(n)
      end do
      end do
      ncstat = nf90_put_var(nc_outfile_id, nc_srcgrdfrac_id, &
                           grid1tmp2d)
      if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
                           'error writing src grid frac'))  &
         call remap_etopo_grid_exit(errorCode)

      n = 0
      do j=1,grid2_dims(2)
      do i=1,grid2_dims(1)
         n = n+1
         grid2tmp2d(i,j) = grid2_frac(n)
      end do
      end do
      ncstat = nf90_put_var(nc_outfile_id, nc_dstgrdfrac_id, &
                           grid2tmp2d)
      if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
                           'error writing dst grid frac'))  &
         call remap_etopo_grid_exit(errorCode)

!-----------------------------------------------------------------------
!
!    Read ETOPO data from a file
!
!-----------------------------------------------------------------------

  nx = grid1_dims(1)
  ny = grid1_dims(2)
  dLon = 360.0_SCRIP_r8/nx
  dLat = 180.0_SCRIP_r8/(ny-1)

  !--- The grid box nearest to the south pole and to the north pole will
  !--- be half the size (in lat) of all other grid boxes
  !--- spLat is the latitude of the center of the grid box nearest to the SP
  !--- npLat is the latitude of the center of the grid box nearest to the NP
  spLat = -90.0_SCRIP_r8 + 0.5_SCRIP_r8*dLat
  npLat =  90.0_SCRIP_r8 - 0.5_SCRIP_r8*dLat

  write(6,*)'nx=',nx,'  dLon = ',dLon,'   dLon/2 = ',dLon/2.d0
  write(6,*)'ny=',ny,'  dLat = ',dLat,'   dLat/2 = ',dLat/2.d0

  grid1_array = zero
  grid2_array = zero

  call SCRIP_IOUnitsGet(iunit)
  open(iunit, file="ETOPO11_10min_0.1meter", form="formatted", status="old")
    ok = .true.
    do while (ok)
      read(iunit,*,iostat=ios)rlon,rlat,rtopo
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
      n = (j-1)*nx + i

      ! write(6,'(a,3i8,g16.7)')'i,j,n,rtopo: ',i,j,n,rtopo

      if (rtopo.le.0) then
        !--- Ocean point
        grid1_array(n) = 1
      else
        !--- Land point
        grid1_array(n) = 0
      endif
    enddo
  close(iunit)

!-----------------------------------------------------------------------
!
!     Remap
!
!-----------------------------------------------------------------------

      if (map_type /= map_type_bicubic) then
        call remap(grid2_array, wts_map1, grid2_add_map1, grid1_add_map1, &
                  grid1_array)
      else
        call remap(grid2_array, wts_map1, grid2_add_map1, grid1_add_map1, &
                  grid1_array, src_grad1=grad1_lat, &
                               src_grad2=grad1_lon, &
                               src_grad3=grad1_latlon)
      endif

!-----------------------------------------------------------------------
!
!     Write to output file
!
!-----------------------------------------------------------------------

      n = 0
      do j=1,grid1_dims(2)
      do i=1,grid1_dims(1)
         n = n+1
         grid1tmp2d(i,j) = grid1_array(n)
      end do
      end do
      ncstat = nf90_put_var(nc_outfile_id, nc_srcarray_id, &
                           grid1tmp2d)
      if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
                                'error writing src field'))  &
         call remap_etopo_grid_exit(errorCode)

      n = 0
      do j=1,grid2_dims(2)
      do i=1,grid2_dims(1)
         n = n+1
         grid2tmp2d(i,j) = grid2_array(n)
      end do
      end do
      ncstat = nf90_put_var(nc_outfile_id, nc_dstarray_id, &
                           grid2tmp2d  )
      if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
                           'error writing remapped field'))  &
         call remap_etopo_grid_exit(errorCode)

!-----------------------------------------------------------------------
!
!     close netCDF file
!
!-----------------------------------------------------------------------

      ncstat = nf90_close(nc_outfile_id)
      if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
                                'error closing output file'))  &
         call remap_etopo_grid_exit(errorCode)

      write(6,'(2a)')'Created ',trim(output_file)


!xxx!-----------------------------------------------------------------------
!xxx!
!xxx!     if bicubic, we need 3 gradients in logical space
!xxx!
!xxx!-----------------------------------------------------------------------
!xxx
!xxx      if (map_type == map_type_bicubic) then
!xxx        allocate (grad1_latlon (grid1_size)) 
!xxx
!xxx        nx = grid1_dims(1)
!xxx        ny = grid1_dims(2)
!xxx
!xxx        do n=1,grid1_size
!xxx
!xxx          grad1_lat(n) = zero
!xxx          grad1_lon(n) = zero
!xxx          grad1_latlon(n) = zero
!xxx
!xxx          if (grid1_mask(n)) then
!xxx
!xxx            delew = half
!xxx            delns = half
!xxx
!xxx            j = (n-1)/nx + 1
!xxx            i = n - (j-1)*nx
!xxx
!xxx            ip1 = i+1
!xxx            im1 = i-1
!xxx            jp1 = j+1
!xxx            jm1 = j-1
!xxx
!xxx            if (ip1 > nx) ip1 = ip1 - nx
!xxx            if (im1 < 1 ) im1 = nx
!xxx            if (jp1 > ny) then
!xxx              jp1 = j
!xxx              delns = one
!xxx            endif
!xxx            if (jm1 < 1 ) then
!xxx              jm1 = j
!xxx              delns = one
!xxx            endif
!xxx
!xxx            in  = (jp1-1)*nx + i
!xxx            is  = (jm1-1)*nx + i
!xxx            ie  = (j  -1)*nx + ip1
!xxx            iw  = (j  -1)*nx + im1
!xxx
!xxx            ine = (jp1-1)*nx + ip1
!xxx            inw = (jp1-1)*nx + im1
!xxx            ise = (jm1-1)*nx + ip1
!xxx            isw = (jm1-1)*nx + im1
!xxx
!xxx            !*** compute i-gradient
!xxx
!xxx            if (.not. grid1_mask(ie)) then
!xxx              ie = n
!xxx              delew = one
!xxx            endif
!xxx            if (.not. grid1_mask(iw)) then
!xxx              iw = n
!xxx              delew = one
!xxx            endif
!xxx 
!xxx            grad1_lat(n) = delew*(grid1_array(ie) - grid1_array(iw))
!xxx
!xxx            !*** compute j-gradient
!xxx
!xxx            if (.not. grid1_mask(in)) then
!xxx              in = n
!xxx              delns = one
!xxx            endif
!xxx            if (.not. grid1_mask(is)) then
!xxx              is = n
!xxx              delns = one
!xxx            endif
!xxx 
!xxx            grad1_lon(n) = delns*(grid1_array(in) - grid1_array(is))
!xxx
!xxx            !*** compute ij-gradient
!xxx
!xxx            delew = half
!xxx            if (jp1 == j .or. jm1 == j) then
!xxx              delns = one
!xxx            else 
!xxx              delns = half
!xxx            endif
!xxx
!xxx            if (.not. grid1_mask(ine)) then
!xxx              if (in /= n) then
!xxx                ine = in
!xxx                delew = one
!xxx              else if (ie /= n) then
!xxx                ine = ie
!xxx                inw = iw
!xxx                if (inw == n) delew = one
!xxx                delns = one
!xxx              else
!xxx                ine = n
!xxx                inw = iw
!xxx                delew = one
!xxx                delns = one
!xxx              endif
!xxx            endif
!xxx
!xxx            if (.not. grid1_mask(inw)) then
!xxx              if (in /= n) then
!xxx                inw = in
!xxx                delew = one
!xxx              else if (iw /= n) then
!xxx                inw = iw
!xxx                ine = ie
!xxx                if (ie == n) delew = one
!xxx                delns = one
!xxx              else
!xxx                inw = n
!xxx                ine = ie
!xxx                delew = one
!xxx                delns = one
!xxx              endif
!xxx            endif
!xxx
!xxx            grad1_lat_zero(n) = delew*(grid1_array(ine) - &
!xxx                                      grid1_array(inw))
!xxx
!xxx            if (.not. grid1_mask(ise)) then
!xxx              if (is /= n) then
!xxx                ise = is
!xxx                delew = one
!xxx              else if (ie /= n) then
!xxx                ise = ie
!xxx                isw = iw
!xxx                if (isw == n) delew = one
!xxx                delns = one
!xxx              else
!xxx                ise = n
!xxx                isw = iw
!xxx                delew = one
!xxx                delns = one
!xxx              endif
!xxx            endif
!xxx
!xxx            if (.not. grid1_mask(isw)) then
!xxx              if (is /= n) then
!xxx                isw = is
!xxx                delew = one
!xxx              else if (iw /= n) then
!xxx                isw = iw
!xxx                ise = ie
!xxx                if (ie == n) delew = one
!xxx                delns = one
!xxx              else
!xxx                isw = n
!xxx                ise = ie
!xxx                delew = one
!xxx                delns = one
!xxx              endif
!xxx            endif
!xxx
!xxx            grad1_lon_zero(n) = delew*(grid1_array(ise) - &
!xxx                                      grid1_array(isw))
!xxx
!xxx            grad1_latlon(n) = delns*(grad1_lat_zero(n) - &
!xxx                                    grad1_lon_zero(n))
!xxx
!xxx          endif
!xxx        enddo
!xxx      endif
!xxx
!xxx!-----------------------------------------------------------------------
!xxx!
!xxx!     test a first-order map from grid1 to grid2
!xxx!
!xxx!-----------------------------------------------------------------------
!xxx
!xxx      grad1_lat_zero = zero
!xxx      grad1_lon_zero = zero
!xxx
!xxx      if (map_type /= map_type_bicubic) then
!xxx        call remap(grid2_tmp, wts_map1, grid2_add_map1, grid1_add_map1, &
!xxx                  grid1_array)
!xxx      else
!xxx        call remap(grid2_tmp, wts_map1, grid2_add_map1, grid1_add_map1, &
!xxx                  grid1_array, src_grad1=grad1_lat, &
!xxx                               src_grad2=grad1_lon, &
!xxx                               src_grad3=grad1_latlon)
!xxx      endif
!xxx
!xxx      if (map_type == map_type_conserv .or.  &
!xxx         map_type == map_type_particle) then
!xxx        select case (norm_opt)
!xxx        case (norm_opt_none)
!xxx          grid2_err = grid2_frac*grid2_area
!xxx          where (grid2_err /= zero)
!xxx            grid2_tmp = grid2_tmp/grid2_err
!xxx          elsewhere
!xxx            grid2_tmp = zero
!xxx          end where
!xxx        case (norm_opt_frcarea)
!xxx        case (norm_opt_dstarea)
!xxx          where (grid2_frac /= zero)
!xxx            grid2_tmp = grid2_tmp/grid2_frac
!xxx          elsewhere
!xxx            grid2_tmp = zero
!xxx          end where
!xxx        end select
!xxx      end if
!xxx
!xxx      where (grid2_frac > .999)
!xxx        grid2_err = (grid2_tmp - grid2_array)/grid2_array
!xxx      elsewhere 
!xxx        grid2_err = zero
!xxx      end where
!xxx
!xxx      print *,'First order mapping from grid1 to grid2:'
!xxx      print *,'----------------------------------------'
!xxx      print *,'Grid1 min,max: ',minval(grid1_array),maxval(grid1_array)
!xxx      print *,'Grid2 min,max: ',minval(grid2_tmp  ),maxval(grid2_tmp  )
!xxx      print *,' Err2 min,max: ',minval(grid2_err),maxval(grid2_err)
!xxx      print *,' Err2    mean: ',sum(abs(grid2_err))/ &
!xxx                               count(grid2_frac > .999)
!xxx
!xxx      !***
!xxx      !*** Conservation Test
!xxx      !***
!xxx
!xxx      print *,'Conservation:'
!xxx      print *,'Grid1 Integral = ',sum(grid1_array*grid1_area*grid1_frac)
!xxx      print *,'Grid2 Integral = ',sum(grid2_tmp  *grid2_area*grid2_frac)
!xxx
!xxx!-----------------------------------------------------------------------
!xxx!
!xxx!     write results to NetCDF file
!xxx!
!xxx!-----------------------------------------------------------------------
!xxx
!xxx      n = 0
!xxx      do j=1,grid1_dims(2)
!xxx      do i=1,grid1_dims(1)
!xxx         n = n+1
!xxx         grid1tmp2d(i,j) = grid1_array(n)
!xxx      end do
!xxx      end do
!xxx      ncstat = nf90_put_var(nc_outfile_id, nc_srcarray_id, &
!xxx                           grid1tmp2d)
!xxx      if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
!xxx                                'error writing src field'))  &
!xxx         call SCRIP_TestExit(errorCode)
!xxx
!xxx      n = 0
!xxx      do j=1,grid2_dims(2)
!xxx      do i=1,grid2_dims(1)
!xxx         n = n+1
!xxx         grid2tmp2d(i,j) = grid2_tmp(n)
!xxx      end do
!xxx      end do
!xxx      ncstat = nf90_put_var(nc_outfile_id, nc_dstarray1_id, &
!xxx                           grid2tmp2d  )
!xxx      if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
!xxx                           'error writing remapped field'))  &
!xxx         call SCRIP_TestExit(errorCode)
!xxx
!xxx      n = 0
!xxx      do j=1,grid2_dims(2)
!xxx      do i=1,grid2_dims(1)
!xxx         n = n+1
!xxx         grid2tmp2d(i,j) = grid2_err(n)
!xxx      end do
!xxx      end do
!xxx      ncstat = nf90_put_var(nc_outfile_id, nc_dsterror1_id, &
!xxx                           grid2tmp2d)
!xxx      if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
!xxx                           'error writing 1st order error'))  &
!xxx         call SCRIP_TestExit(errorCode)
!xxx
!xxx!-----------------------------------------------------------------------
!xxx!
!xxx!     for conservative mappings:
!xxx!     test a second-order map from grid1 to grid2 with only lat grads
!xxx!
!xxx!-----------------------------------------------------------------------
!xxx
!xxx      if (map_type == map_type_conserv) then
!xxx
!xxx        call remap(grid2_tmp, wts_map1, grid2_add_map1, grid1_add_map1, &
!xxx                  grid1_array, src_grad1=grad1_lat, &
!xxx                               src_grad2=grad1_lon_zero) 
!xxx
!xxx        select case (norm_opt)
!xxx        case (norm_opt_none)
!xxx          grid2_err = grid2_frac*grid2_area
!xxx          where (grid2_err /= zero)
!xxx            grid2_tmp = grid2_tmp/grid2_err
!xxx          elsewhere
!xxx            grid2_tmp = zero
!xxx          end where
!xxx        case (norm_opt_frcarea)
!xxx        case (norm_opt_dstarea)
!xxx          where (grid2_frac /= zero)
!xxx            grid2_tmp = grid2_tmp/grid2_frac
!xxx          elsewhere
!xxx            grid2_tmp = zero
!xxx          end where
!xxx        end select
!xxx
!xxx        where (grid2_frac > .999)
!xxx          grid2_err = (grid2_tmp - grid2_array)/grid2_array
!xxx        elsewhere 
!xxx          grid2_err = zero
!xxx        end where
!xxx
!xxx        print *,'Second order mapping from grid1 to grid2 (lat only):'
!xxx        print *,'----------------------------------------'
!xxx        print *,'Grid1 min,max: ',minval(grid1_array), &
!xxx                                 maxval(grid1_array)
!xxx        print *,'Grid2 min,max: ',minval(grid2_tmp  ), &
!xxx                                 maxval(grid2_tmp  )
!xxx        print *,' Err2 min,max: ',minval(grid2_err),maxval(grid2_err)
!xxx        print *,' Err2    mean: ',sum(abs(grid2_err))/ &
!xxx                                 count(grid2_frac > .999)
!xxx
!xxx        !***
!xxx        !*** Conservation Test
!xxx        !***
!xxx
!xxx        print *,'Conservation:'
!xxx        print *,'Grid1 Integral = ', &
!xxx               sum(grid1_array*grid1_area*grid1_frac)
!xxx        print *,'Grid2 Integral = ', &
!xxx               sum(grid2_tmp  *grid2_area*grid2_frac)
!xxx
!xxx!-----------------------------------------------------------------------
!xxx!
!xxx!       write results to NetCDF file
!xxx!
!xxx!-----------------------------------------------------------------------
!xxx
!xxx      n = 0
!xxx      do j=1,grid1_dims(2)
!xxx      do i=1,grid1_dims(1)
!xxx         n = n+1
!xxx         grid1tmp2d(i,j) = grad1_lat(n)
!xxx      end do
!xxx      end do
!xxx        ncstat = nf90_put_var(nc_outfile_id, nc_srcgradlat_id, &
!xxx                             grid1tmp2d)
!xxx        if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
!xxx                           'error writing src lat gradient'))  &
!xxx         call SCRIP_TestExit(errorCode)
!xxx
!xxx      n = 0
!xxx      do j=1,grid2_dims(2)
!xxx      do i=1,grid2_dims(1)
!xxx         n = n+1
!xxx         grid2tmp2d(i,j) = grid2_tmp(n)
!xxx      end do
!xxx      end do
!xxx        ncstat = nf90_put_var(nc_outfile_id, nc_dstarray1a_id, &
!xxx                             grid2tmp2d  )
!xxx        if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
!xxx                          'error writing 1.5 order field'))  &
!xxx         call SCRIP_TestExit(errorCode)
!xxx
!xxx      n = 0
!xxx      do j=1,grid2_dims(2)
!xxx      do i=1,grid2_dims(1)
!xxx         n = n+1
!xxx         grid2tmp2d(i,j) = grid2_err(n)
!xxx      end do
!xxx      end do
!xxx        ncstat = nf90_put_var(nc_outfile_id, nc_dsterror1a_id, &
!xxx                             grid2tmp2d)
!xxx        if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
!xxx                             'error writing 1.5 order error'))  &
!xxx         call SCRIP_TestExit(errorCode)
!xxx
!xxx!-----------------------------------------------------------------------
!xxx!
!xxx!     for conservative mappings:
!xxx!     test a second-order map from grid1 to grid2
!xxx!
!xxx!-----------------------------------------------------------------------
!xxx
!xxx        call remap(grid2_tmp,wts_map1,grid2_add_map1,grid1_add_map1, &
!xxx                  grid1_array, src_grad1=grad1_lat, &
!xxx                               src_grad2=grad1_lon) 
!xxx
!xxx        select case (norm_opt)
!xxx        case (norm_opt_none)
!xxx          grid2_err = grid2_frac*grid2_area
!xxx          where (grid2_err /= zero)
!xxx            grid2_tmp = grid2_tmp/grid2_err
!xxx          elsewhere
!xxx            grid2_tmp = zero
!xxx          end where
!xxx        case (norm_opt_frcarea)
!xxx        case (norm_opt_dstarea)
!xxx          where (grid2_frac /= zero)
!xxx            grid2_tmp = grid2_tmp/grid2_frac
!xxx          elsewhere
!xxx            grid2_tmp = zero
!xxx          end where
!xxx        end select
!xxx
!xxx        where (grid2_frac > .999)
!xxx          grid2_err = (grid2_tmp - grid2_array)/grid2_array
!xxx        elsewhere 
!xxx          grid2_err = zero
!xxx        end where
!xxx
!xxx        print *,'Second order mapping from grid1 to grid2:'
!xxx        print *,'-----------------------------------------'
!xxx        print *,'Grid1 min,max: ',minval(grid1_array), &
!xxx                                 maxval(grid1_array)
!xxx        print *,'Grid2 min,max: ',minval(grid2_tmp  ), &
!xxx                                 maxval(grid2_tmp  )
!xxx        print *,' Err2 min,max: ',minval(grid2_err),maxval(grid2_err)
!xxx        print *,' Err2    mean: ',sum(abs(grid2_err))/ &
!xxx                                 count(grid2_frac > .999)
!xxx
!xxx        !***
!xxx        !*** Conservation Test
!xxx        !***
!xxx
!xxx        print *,'Conservation:'
!xxx        print *,'Grid1 Integral = ', &
!xxx                sum(grid1_array*grid1_area*grid1_frac)
!xxx        print *,'Grid2 Integral = ', &
!xxx                sum(grid2_tmp  *grid2_area*grid2_frac)
!xxx
!xxx!-----------------------------------------------------------------------
!xxx!
!xxx!       write results to NetCDF file
!xxx!
!xxx!-----------------------------------------------------------------------
!xxx
!xxx      n = 0
!xxx      do j=1,grid1_dims(2)
!xxx      do i=1,grid1_dims(1)
!xxx         n = n+1
!xxx         grid1tmp2d(i,j) = grad1_lon(n)
!xxx      end do
!xxx      end do
!xxx        ncstat = nf90_put_var(nc_outfile_id, nc_srcgradlon_id, &
!xxx                             grid1tmp2d)
!xxx        if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
!xxx                           'error writing src lon gradient'))  &
!xxx         call SCRIP_TestExit(errorCode)
!xxx
!xxx      n = 0
!xxx      do j=1,grid2_dims(2)
!xxx      do i=1,grid2_dims(1)
!xxx         n = n+1
!xxx         grid2tmp2d(i,j) = grid2_tmp(n)
!xxx      end do
!xxx      end do
!xxx        ncstat = nf90_put_var(nc_outfile_id, nc_dstarray2_id, &
!xxx                             grid2tmp2d  )
!xxx        if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
!xxx                             'error writing 2nd order field'))  &
!xxx         call SCRIP_TestExit(errorCode)
!xxx
!xxx      n = 0
!xxx      do j=1,grid2_dims(2)
!xxx      do i=1,grid2_dims(1)
!xxx         n = n+1
!xxx         grid2tmp2d(i,j) = grid2_err(n)
!xxx      end do
!xxx      end do
!xxx        ncstat = nf90_put_var(nc_outfile_id, nc_dsterror2_id, &
!xxx                             grid2tmp2d)
!xxx        if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
!xxx                             'error writing 2nd order error'))  &
!xxx         call SCRIP_TestExit(errorCode)
!xxx
!xxx      endif
!xxx
!xxx!-----------------------------------------------------------------------
!xxx!
!xxx!     close netCDF file
!xxx!
!xxx!-----------------------------------------------------------------------
!xxx
!xxx      ncstat = nf90_close(nc_outfile_id)
!xxx      if (SCRIP_NetcdfErrorCheck(ncstat, errorCode, rtnName, &
!xxx                                'error closing output file'))  &
!xxx         call SCRIP_TestExit(errorCode)
!xxx
!xxx!-----------------------------------------------------------------------
!xxx!
!xxx!     calculate some statistics
!xxx!
!xxx!-----------------------------------------------------------------------
!xxx
!xxx      grid2_count = zero
!xxx      grid2_tmp   = zero
!xxx      grid2_err   = zero
!xxx
!xxx      print *,'number of sparse matrix entries ',num_links_map1
!xxx      do n=1,num_links_map1
!xxx        grid2_count(grid2_add_map1(n)) =  &
!xxx       grid2_count(grid2_add_map1(n)) + 1
!xxx        if (wts_map1(1,n) > one .or. wts_map1(1,n) < zero) then
!xxx          grid2_tmp(grid2_add_map1(n)) =  &
!xxx         grid2_tmp(grid2_add_map1(n)) + 1
!xxx          grid2_err(grid2_add_map1(n)) = max(abs(wts_map1(1,n)), &
!xxx         grid2_err(grid2_add_map1(n)) )
!xxx        endif
!xxx      end do
!xxx
!xxx      do n=1,grid2_size
!xxx        if (grid2_tmp(n) > zero) print *,n,nint(grid2_tmp(n)), &
!xxx                                          grid2_err(n)
!xxx      end do
!xxx
!xxx      imin = minval(grid2_count, mask=(grid2_count > 0))
!xxx      imax = maxval(grid2_count)
!xxx      idiff =  (imax - imin)/10 + 1
!xxx      print *,'total number of dest cells ',grid2_size
!xxx      print *,'number of cells participating in remap ', &
!xxx        count(grid2_count > zero)
!xxx      print *,'min no of entries/row = ',imin
!xxx      print *,'max no of entries/row = ',imax
!xxx
!xxx      imax = imin + idiff
!xxx      do n=1,10
!xxx        print *,'num of rows with entries between ',imin,' - ',imax-1, &
!xxx          count(grid2_count >= imin .and. grid2_count < imax)
!xxx        imin = imin + idiff
!xxx        imax = imax + idiff
!xxx      end do
!xxx
!xxx!-----------------------------------------------------------------------

      end program remap_etopo_grid

!***********************************************************************

      subroutine remap_etopo_grid_exit(errorCode)

        use SCRIP_KindsMod   ! for SCRIP data types
        use SCRIP_CommMod    ! for SCRIP parallel environment
        use SCRIP_ErrorMod   ! SCRIP error checking and logging

        integer (SCRIP_i4), intent(in) :: errorCode

        call SCRIP_ErrorPrint(errorCode, masterTask)
        call SCRIP_CommExitMessageEnvironment

        stop

      end subroutine remap_etopo_grid_exit

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
