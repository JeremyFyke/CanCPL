!|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
! usage:  create_nemo_orca input_namelist
!
! input_namelist may define:
!   nemo_coord_file_in  ... input netcdf file
!                           grid description used by NEMO defining
!                             glamt, gphit, tmask :: T grid coords and land mask
!                             glamu, gphiu, umask :: U grid coords and land mask
!                             glamv, gphiv, vmask :: V grid coords and land mask
!                             glamf, gphif, fmask :: F grid coords and land mask
!   nemo_scrip_file_out ... output netcdf files
!                           grid description used by SCRIP defining
!                             grid_imask(grid_size)
!                             grid_center_lat(grid_size)
!                             grid_center_lon(grid_size)
!                             grid_corner_lat(grid_size, grid_corners)
!                             grid_corner_lon(grid_size, grid_corners)
!   nemo_lon            ... name of netcdf variable containing longitudes (e.g. glamt)
!   nemo_lat            ... name of netcdf variable containing latitudes (e.g. gphit)
!   nemo_mask_file      ... name of netcdf file containing the mask variable
!                           if the mask variable is not found in nemo_coord_file_in
!   nemo_mask_vname     ... name of the netcdf mask variable in nemo_mask_file
!   grid_name           ... a string used for the "title" meta data written to
!                           nemo_scrip_file_out
!
! Examples of the input namelist:
!
! 2 degree ORCA2 grid with land masked
! &grid_inputs
!     nemo_coord_file_in  = 'orca2_mesh_mask.nc'
!     nemo_scrip_file_out = 'scrip_input_grid_nemo_orca2.nc'
!     grid_name = 'NEMO ORCA2 T grid -- 182x149'
!     nemo_mask_vname = 'tmask'
!     nemo_lon = 'glamt'
!     nemo_lat = 'gphit'
! /
!
! 2 degree ORCA2 grid without land masked
! &grid_inputs
!     nemo_coord_file_in  = 'orca2_mesh_mask.nc'
!     nemo_scrip_file_out = 'scrip_input_grid_nemo_orca2_nomask.nc'
!     grid_name = 'NEMO ORCA2 T grid -- 182x149 nomask'
!     nemo_mask_vname = 'none'
!     nemo_lon = 'glamt'
!     nemo_lat = 'gphit'
! /
!
! 1 degree ORCA1 grid with land masked
! &grid_inputs
!     nemo_coord_file_in  = 'orca1_mesh_mask.nc'
!     nemo_scrip_file_out = 'scrip_input_grid_nemo_orca1.nc'
!     grid_name = 'NEMO ORCA1 T grid -- 362x292'
!     nemo_mask_vname = 'tmask'
!     nemo_lon = 'glamt'
!     nemo_lat = 'gphit'
! /
!
! 1 degree ORCA1 grid without land masked
! &grid_inputs
!     nemo_coord_file_in  = 'orca1_mesh_mask.nc'
!     nemo_scrip_file_out = 'scrip_input_grid_nemo_orca1.nc'
!     grid_name = 'NEMO ORCA1 T grid -- 362x292 nomask'
!     nemo_mask_vname = 'none'
!     nemo_lon = 'glamt'
!     nemo_lat = 'gphit'
! /
!
! 1/4 degree ORCA025 grid with land masked
! &grid_inputs
!     nemo_coord_file_in  = 'orca025_mesh_mask.nc'
!     nemo_scrip_file_out = 'scrip_input_grid_nemo_orca025.nc'
!     grid_name = 'NEMO ORCA025 T grid -- 1442x1021'
!     nemo_mask_vname = 'tmask'
!     nemo_lon = 'glamt'
!     nemo_lat = 'gphit'
! /
!
! 1/4 degree ORCA025 grid without land masked
! &grid_inputs
!     nemo_coord_file_in  = 'orca025_mesh_mask.nc'
!     nemo_scrip_file_out = 'scrip_input_grid_nemo_orca025_nomask.nc'
!     grid_name = 'NEMO ORCA025 T grid -- 1442x1021 nomask'
!     nemo_mask_vname = 'none'
!     nemo_lon = 'glamt'
!     nemo_lat = 'gphit'
! /


module create_nemo_orca

  use netcdf

  use SCRIP_KindsMod
  use constants
  use SCRIP_IOUnitsMod
  use SCRIP_NetcdfMod
  use SCRIP_ErrorMod

  IMPLICIT none

  !-----------------------------------------------------------------------
  !     module variables that describe the grid

  INTEGER (kind=SCRIP_i4), parameter :: &
       grid_rank = 2,         &
       grid_corners = 4
  INTEGER (kind=SCRIP_i4) :: nx, ny, grid_size
  INTEGER (kind=SCRIP_i4), dimension(2) :: &
       grid_dims,    &  ! size of x, y dimensions
       grid_dim_ids     ! ids of the x, y dimensions
  INTEGER (kind=SCRIP_i4), ALLOCATABLE, DIMENSION(:) :: &
       grid_imask          ! land-sea mask
  REAL (kind=SCRIP_i4), ALLOCATABLE, DIMENSION(:) :: &
       grid_center_lat, &  ! lat/lon coordinates for
       grid_center_lon     ! each grid center in degrees
  REAL (kind=SCRIP_r8), ALLOCATABLE, DIMENSION(:,:) :: &
       grid_corner_lat, &  ! lat/lon coordinates for
       grid_corner_lon     ! each grid corner in degrees
  REAL (kind=SCRIP_r8), ALLOCATABLE, DIMENSION(:,:,:) :: &
       corner_lon, &
       corner_lat
  REAL (kind=SCRIP_r8), PARAMETER :: circle = 360.0

  INTEGER (kind=SCRIP_i4), dimension(4) :: start, count

  !-----------------------------------------------------------------------
  !     module variables that describe the netcdf file

  INTEGER (kind=SCRIP_i4) :: &
       ncstat,           &   ! general netCDF status variable
       ncid_in

  !-----------------------------------------------------------------------
  !     module variables that describe the grid

  CHARACTER(SCRIP_charLength) :: grid_name_out = 'Remapped NEMO grid for SCRIP'

  !-----------------------------------------------------------------------
  !--- land/ocean mask related variables
  REAL (kind=SCRIP_r4), ALLOCATABLE, DIMENSION(:,:) :: land_mask
  INTEGER (kind=SCRIP_i4) :: ncid_mask, varid_mask, ndims_mask, nx_mask, ny_mask

contains

  ! ==============================================================================
  
  SUBROUTINE convert(nm_in)
  
    ! -----------------------------------------------------------------------------
    ! - input variables
  
    CHARACTER(SCRIP_charLength), INTENT(in) ::  &
      nm_in
  
    ! -----------------------------------------------------------------------------
    ! - local variables

    CHARACTER(SCRIP_charLength) :: nemo_coord_file_in, nemo_scrip_file_out, &
        nemo_lon, nemo_lat, corn_lon, corn_lat, grid_name, &
        nemo_mask_file, nemo_mask_vname
    INTEGER (kind=SCRIP_i4), dimension(2) :: offset
    INTEGER (kind=SCRIP_i4) :: iunit

    namelist /grid_inputs/ nemo_coord_file_in, nemo_scrip_file_out, &
      nemo_lon, nemo_lat, nemo_mask_file, nemo_mask_vname, grid_name
  
    !-----------------------------------------------------------------------
    ! - namelist describing the processing
    !   note that mask_value is the minimum good value,
    !   so that where the mask is less than the value is masked

    nemo_coord_file_in = "orca1_mesh_mask.nc"
    nemo_lon = "glamt"
    nemo_lat = "gphit"
    nemo_mask_file  = "none"
    nemo_mask_vname = "tmask"
    nemo_scrip_file_out = 'scrip_input_grid_nemo_orca1.nc'
    grid_name = "NEMO ORCA1 T grid -- 362x292"

    !--- Read the namelist file
    call SCRIP_IOUnitsGet(iunit)
    open(iunit, file=nm_in, status='old', form='formatted')
    read(iunit, nml=grid_inputs) 
    call SCRIP_IOUnitsRelease(iunit)

    if (nemo_lon(1:4) .ne. 'glam' .or. nemo_lat(1:4) .ne. 'gphi') then
      write(6,*) 'lon name does not start with "glam" or lat name does not start with "gphi"'
      stop
    endif

    if ( trim(adjustl(nemo_mask_vname)) == "none" ) then
      grid_name_out = 'NEMO ORCA1 T grid -- 362x292 nomask'
    else
      grid_name_out = 'NEMO ORCA1 T grid -- 362x292'
    endif
    if (len_trim(grid_name) > 0) grid_name_out = grid_name

    ! set up the names of the corner variables for a given input
    ! the offset represents what needs to be added to (i,j) to get to the correct 
    ! element in the corner arrays to correspond to the point northeast of the center
    if (nemo_lon(5:5) == "t") then
      corn_lon = "glamf"
      corn_lat = "gphif"
      offset = (/ 0,0 /)
    else if (nemo_lon(5:5) == "u") then
      corn_lon = "glamv"
      corn_lat = "gphiv"
      offset = (/ 1,0 /)
    else if (nemo_lon(5:5) == "v") then
      corn_lon = "glamu"
      corn_lat = "gphiu"
      offset = (/ 0,1 /)
    else
      write(6,*) 'unknown nemo_lon name'
      stop
    endif

    write(6,'(a)') "Processing " // trim(nemo_coord_file_in)
    call convertNEMO(nemo_coord_file_in, nemo_lon, nemo_lat, corn_lon, corn_lat, &
                     offset, nemo_mask_file, nemo_mask_vname, nemo_scrip_file_out)

  END SUBROUTINE convert

  ! ==============================================================================
  
  SUBROUTINE convertNEMO(grid_file_in, cent_lon, cent_lat, corn_lon, corn_lat, &
                         offset, nemo_mask_file, nemo_mask_vname, grid_file_out)
  
    !-----------------------------------------------------------------------
    !
    !     This routine converts a NEMO coordinates.nc file to a remapping grid file.
    !

    CHARACTER(SCRIP_charLength), INTENT(in) :: cent_lon, cent_lat, corn_lon, corn_lat
    INTEGER (kind=SCRIP_i4), INTENT(in), DIMENSION(2) :: offset
    CHARACTER(SCRIP_charLength), INTENT(in) :: grid_file_out
    CHARACTER(SCRIP_charLength), INTENT(in) :: grid_file_in
    CHARACTER(SCRIP_charLength), INTENT(in) :: nemo_mask_file, nemo_mask_vname
  
    !-----------------------------------------------------------------------
    !     grid coordinates and masks
  
    REAL (kind=SCRIP_r8), ALLOCATABLE, DIMENSION(:,:) :: &
         clon, clat, &             ! expanded corner arrays
         glam, &                   ! center longitude
         gphi, &                   ! center latitude
         glamc, &                  ! corner longitude
         gphic                     ! corner latitude
  
    !-----------------------------------------------------------------------
    !     other local variables
  
    INTEGER (kind=SCRIP_i4) :: i, j, n, iunit, im1, jm1, imid, isame, ic, jc
    INTEGER (kind=SCRIP_i4) :: varid_lam, varid_phi, varid_lamc, varid_phic
    INTEGER (kind=SCRIP_i4) :: jdim
    INTEGER (kind=SCRIP_i4), dimension(4) :: grid_dimids  ! input fields have 4 dims
    REAL (kind=SCRIP_r8) :: tmplon, dxt, dyt
    logical :: mask_found
  
    !-----------------------------------------------------------------------
    !     read in grid info
    !
    !     For NEMO input grids, assume that variable names are glam, glamc etc.
    !     Assume that 1st 2 dimensions of these variables are x and y directions.
    !     These assumptions are made by NEMO, so should be valid for coordinates.nc.
    !
    ! write in nf90 calls (without error handling) and then think about 
    ! making more readable by taking chunks into ncutil
    !
  
    ncstat = nf90_open( grid_file_in, NF90_NOWRITE, ncid_in )
    call netcdf_error_handler(ncstat)
  
    ! find dimids for 'glam'
    ! use dimids to get dimlengths
    ! allocate glam array
    ! get glam from file 
  
    ncstat = nf90_inq_varid( ncid_in, cent_lon, varid_lam )
    call netcdf_error_handler(ncstat)
    ncstat = nf90_inq_varid( ncid_in, corn_lon, varid_lamc )
    call netcdf_error_handler(ncstat)
    ncstat = nf90_inq_varid( ncid_in, cent_lat, varid_phi )
    call netcdf_error_handler(ncstat)
    ncstat = nf90_inq_varid( ncid_in, corn_lat, varid_phic )
    call netcdf_error_handler(ncstat)
  
    ncstat = nf90_inquire_variable( ncid_in, varid_lam, dimids=grid_dimids(:) )
    call netcdf_error_handler(ncstat)
    DO jdim = 1, SIZE(grid_dims)
       ncstat = nf90_inquire_dimension( ncid_in, grid_dimids(jdim),  &
                                        len=grid_dims(jdim) )
       call netcdf_error_handler(ncstat)
    END DO
    nx = grid_dims(1)
    ny = grid_dims(2)
    grid_size = nx * ny
    WRITE(*,FMT='("Input grid dimensions are:",2i6)') nx, ny
    
    ! assume that dimensions are all the same as glam
    ALLOCATE( glam(nx,ny), glamc(nx,ny), gphi(nx,ny), gphic(nx,ny) )
    ncstat = nf90_get_var( ncid_in, varid_lam, glam(:,:) )
    call netcdf_error_handler(ncstat)
    ncstat = nf90_get_var( ncid_in, varid_lamc, glamc(:,:) )
    call netcdf_error_handler(ncstat)
    ncstat = nf90_get_var( ncid_in, varid_phi, gphi(:,:) )
    call netcdf_error_handler(ncstat)
    ncstat = nf90_get_var( ncid_in, varid_phic, gphic(:,:) )
    call netcdf_error_handler(ncstat)
    
    !-----------------------------------------------------------------------
    !--- Define the land/ocean mask (land=0, ocean=1)
  
    ALLOCATE( grid_imask(grid_size) )

    !--- Default mask is all ocean
    grid_imask(:) = 1

    mask_found = .false.
    if ( len_trim(nemo_mask_file) > 0 ) then
      if ( trim(adjustl(nemo_mask_file)) /= 'none' ) then
        !--- If the user has supplied a land mask file (nemo_mask_file) then read
        !--- nemo_mask_vname from nemo_mask_file and use it to define the land mask
        ncstat = nf90_open( nemo_mask_file, NF90_NOWRITE, ncid_mask )
        call netcdf_error_handler(ncstat)

        ncstat = nf90_inq_varid( ncid_mask, trim(nemo_mask_vname), varid_mask )
        call netcdf_error_handler(ncstat)

        ncstat = nf90_inquire_variable( ncid_mask, varid_mask, &
                                        ndims=ndims_mask, dimids=grid_dimids(:) )
        call netcdf_error_handler(ncstat)

        if ( trim(adjustl(nemo_mask_vname)) == 'tmask' .or. &
             trim(adjustl(nemo_mask_vname)) == 'umask' .or. &
             trim(adjustl(nemo_mask_vname)) == 'vmask' .or. &
             trim(adjustl(nemo_mask_vname)) == 'fmask' ) then
          !--- This will be dimensioned (t, z, y, x) in the netcdf file
          if ( ndims_mask /= 4 ) then
            write(6,'(a,i3,a)') &
              'convertNEMO: mask variable has ',ndims_mask,' dimensions.'
            write(6,'(a)')'             Expecting 4 dimensions'
            stop
          endif
          ncstat = nf90_inquire_dimension( ncid_mask, grid_dimids(1), len=nx_mask )
          call netcdf_error_handler(ncstat)
          ncstat = nf90_inquire_dimension( ncid_mask, grid_dimids(2), len=ny_mask )
          call netcdf_error_handler(ncstat)
          if ( nx /= nx_mask .or. ny /= ny_mask ) then
            write(6,*)'convertNEMO: Land_mask dimensions do not match NEMO grid'
            write(6,'(a,i4,a,i4)')'  nx_mask = ',nx_mask,'  ny_mask = ',ny_mask
            write(6,'(a,i4,a,i4)')'  nx_nemo = ',nx,'  ny_nemo = ',ny
            stop
          endif
          !--- Define the portion of the netcdf mask variable to be read below
          start(:) = 1
          count(:) = (/ nx_mask, ny_mask, 1, 1 /)
        else
          write(6,*)'convertNEMO: Unrecognized mask variable ',trim(nemo_mask_vname)
          stop
        endif

        !--- Read land_mask from the user supplied file
        allocate( land_mask(nx_mask,ny_mask) )
        ncstat = nf90_get_var( ncid_mask, varid_mask, land_mask(:,:), start=start, count=count )
        call netcdf_error_handler(ncstat)

        !--- Where the land_mask is 0 assume land
        n=0
        do j=1,ny_mask
          do i=1,nx_mask
            n=n+1
            if (land_mask(i,j) == 0) grid_imask(n) = 0
          enddo
        enddo

        deallocate( land_mask )
  
        ncstat = nf90_close(ncid_mask)
        call netcdf_error_handler(ncstat)

        mask_found = .true.
      endif
    endif

    if (.not. mask_found .and. trim(adjustl(nemo_mask_vname)) /= "none" ) then
      !--- No land mask has been read yet
      !--- look for a mask in the input nemo coord description file
      ncstat = nf90_inq_varid( ncid_in, trim(nemo_mask_vname), varid_mask )
      call netcdf_error_handler(ncstat)
      if (varid_mask > 0) then
        !--- Use the mask found in this file
        ncstat = nf90_inquire_variable( ncid_in, varid_mask, &
                                        ndims=ndims_mask, dimids=grid_dimids(:) )
        call netcdf_error_handler(ncstat)

        if ( trim(adjustl(nemo_mask_vname)) == 'tmask' .or. &
             trim(adjustl(nemo_mask_vname)) == 'umask' .or. &
             trim(adjustl(nemo_mask_vname)) == 'vmask' .or. &
             trim(adjustl(nemo_mask_vname)) == 'fmask' ) then
          !--- This will be dimensioned (t, z, y, x) in the netcdf file
          if ( ndims_mask /= 4 ) then
            write(6,'(a,i3,a)') &
              'convertNEMO: mask variable has ',ndims_mask,' dimensions.'
            write(6,'(a)')'             Expecting 4 dimensions'
            stop
          endif
          ncstat = nf90_inquire_dimension( ncid_in, grid_dimids(1), len=nx_mask )
          call netcdf_error_handler(ncstat)
          ncstat = nf90_inquire_dimension( ncid_in, grid_dimids(2), len=ny_mask )
          call netcdf_error_handler(ncstat)
          if ( nx /= nx_mask .or. ny /= ny_mask ) then
            write(6,*)'convertNEMO: Land_mask dimensions do not match NEMO grid'
            write(6,'(a,i4,a,i4)')'  nx_mask = ',nx_mask,'  ny_mask = ',ny_mask
            write(6,'(a,i4,a,i4)')'  nx_nemo = ',nx,'  ny_nemo = ',ny
            stop
          endif
          !--- Define the portion of the netcdf mask variable to be read below
          start(:) = 1
          count(:) = (/ nx_mask, ny_mask, 1, 1 /)
        else
          write(6,*)'convertNEMO: Unrecognized mask variable ',trim(nemo_mask_vname)
          stop
        endif

        !--- Read land_mask from the user supplied file
        allocate( land_mask(nx_mask,ny_mask) )
        ncstat = nf90_get_var( ncid_in, varid_mask, land_mask(:,:), start=start, count=count )
        call netcdf_error_handler(ncstat)

        !--- Where the land_mask is 0 assume land
        n=0
        do j=1,ny_mask
          do i=1,nx_mask
            n=n+1
            if (land_mask(i,j) == 0) grid_imask(n) = 0
          enddo
        enddo

        deallocate( land_mask )
  
        ncstat = nf90_close(ncid_in)
        call netcdf_error_handler(ncstat)

        mask_found = .true.
      endif
    endif
  
    !-----------------------------------------------------------------------
    ! corners are arranged as follows:    4 3
    !                                     1 2
    !
    ! Assume that cyclic grids have 2 wrap columns in coordinates.nc
    !  (this is the case for ORCA grids)
    !
  
    ! -----------------------------------------------------------------------------
    ! create a single pair of arrays for the corners where clon(1,1) corresponds
    ! to the south west corner of a box containing glam(1,1)
    ! various special cases then apply
    !   bottom row:  assume clon(:,j) = clon(:,j+1)
  
    ALLOCATE ( clon(nx+1,ny+1), clat(nx+1,ny+1) )

    ! first the easy internal points
    DO j = 2,ny
      DO i = 2,nx
        ic = i + offset(1) - 1
        jc = j + offset(2) - 1
        clon(i,j) = glamc(ic,jc)
        clat(i,j) = gphic(ic,jc)
      ENDDO
    ENDDO

    ! then the tricky boundary points
    imid = (nx-1)/2 + 1
    DO j = 1,ny+1,ny
      DO i = 1,nx+1,nx
        ic = i + offset(1) - 1
        jc = j + offset(2) - 1
        if (ic == 0 .and. jc == 0) then
          clon(i,j) = glamc(nx,1)
          clat(i,j) = gphic(nx,1) - (gphic(nx,2)-gphic(nx,1))
        else if (ic == nx+1 .and. jc == 0) then
          clon(i,j) = glamc(1,1)
          clat(i,j) = gphic(1,1) - (gphic(1,2)-gphic(1,1))
        else if (ic == 0 .and. jc == ny+1) then
          isame = 2*imid - nx + 1
          clon(i,j) = glamc(isame,jc-1)
          clat(i,j) = gphic(isame,jc-1)
        else if (ic == nx+1 .and. jc == ny+1) then
          isame = 2*imid
          clon(i,j) = glamc(isame,jc-1)
          clat(i,j) = gphic(isame,jc-1)
        else if (ic == 0) then
          clon(i,j) = glamc(nx,jc)
          clat(i,j) = gphic(nx,jc)
        else if (jc == 0) then
          clon(i,j) = glamc(ic,1)
          clat(i,j) = gphic(ic,1) - (gphic(ic,2)-gphic(ic,1))
        else if (ic == nx+1) then
          clon(i,j) = glamc(1,jc)
          clat(i,j) = gphic(1,jc)
        else if (jc == ny+1) then
          isame = 2*imid - ic + 1
          clon(i,j) = glamc(isame,jc-1)
          clat(i,j) = gphic(isame,jc-1)
        endif
      ENDDO
    ENDDO

    ALLOCATE ( corner_lon(4,nx,ny), corner_lat(4,nx,ny) )
  
    ! top-right corner
    corner_lon(3,:,:) = clon(2:nx+1,2:ny+1)
    corner_lat(3,:,:) = clat(2:nx+1,2:ny+1)
  
    ! top-left corner
    corner_lon(4,:,:) = clon(1:nx,2:ny+1)
    corner_lat(4,:,:) = clat(1:nx,2:ny+1)
  
    ! bottom-right corner 
    corner_lon(2,:,:) = clon(2:nx+1,1:ny)
    corner_lat(2,:,:) = clat(2:nx+1,1:ny)
  
    ! bottom-left corner
    corner_lon(1,:,:) = clon(1:nx,1:ny)
    corner_lat(1,:,:) = clat(1:nx,1:ny)
  
  ! For [N, E, W]-ward extrapolation near the poles, should we use stereographic (or
  ! similar) projection?  This issue will come for V,F interpolation, and for all
  ! grids with non-cyclic grids.
  
    ! -----------------------------------------------------------------------------
    !     correct for 0,2pi longitude crossings
    !      (In practice this means putting all corners into 0,2pi range
    !       and ensuring that no box corners are miles from each other.
    !       3pi/2 is used as threshold - I think this is quite arbitrary.)
  
    corner_lon(:,:,:) = MODULO( corner_lon(:,:,:), circle )
    DO n = 2, grid_corners
       WHERE    ( corner_lon(n,:,:) - corner_lon(n-1,:,:) < -three*circle*0.25 )
          corner_lon(n,:,:) = corner_lon(n,:,:) + circle
       ELSEWHERE( corner_lon(n,:,:) - corner_lon(n-1,:,:) >  three*circle*0.25 )
          corner_lon(n,:,:) = corner_lon(n,:,:) - circle
       END WHERE
    END DO
  
    ! -----------------------------------------------------------------------------
    ! - put longitudes on smooth grid 
  
 !  call mouldlon(glam,nx,ny)
 !  call mouldlon(corner_lon(1,:,:),nx,ny)
 !  call mouldlon(corner_lon(2,:,:),nx,ny)
 !  call mouldlon(corner_lon(3,:,:),nx,ny)
 !  call mouldlon(corner_lon(4,:,:),nx,ny)

    ! -----------------------------------------------------------------------------
    ! - reshape for SCRIP input format
  
    ALLOCATE( grid_center_lon(grid_size), grid_center_lat(grid_size) )
    
    grid_center_lon(:) = RESHAPE( glam(:,:), (/ grid_size /) )
    grid_center_lat(:) = RESHAPE( gphi(:,:), (/ grid_size /) )
  
    DEALLOCATE( glam, gphi, glamc, gphic )
  
    ALLOCATE( grid_corner_lon(4, grid_size), grid_corner_lat(4, grid_size) )
  
    grid_corner_lon(:,:) = RESHAPE( corner_lon(:,:,:), (/ 4, grid_size /) )
    grid_corner_lat(:,:) = RESHAPE( corner_lat(:,:,:), (/ 4, grid_size /) )
  
    DEALLOCATE( corner_lon, corner_lat )
  
    CALL createSCRIPgrid(grid_file_out)
  
  END SUBROUTINE convertNEMO

  ! ==============================================================================

  SUBROUTINE createSCRIPgrid(grid_file_out)
  
    ! -----------------------------------------------------------------------------
    ! - input variables
  
    CHARACTER(SCRIP_charLength), INTENT(in) :: grid_file_out
  
    ! -----------------------------------------------------------------------------
    ! - local variables that describe the netcdf file
  
    INTEGER (kind=SCRIP_i4) :: &
         nc_grid_id,       &   ! netCDF grid dataset id
         nc_gridsize_id,   &   ! netCDF grid size dim id
         nc_gridcorn_id,   &   ! netCDF grid corner dim id
         nc_gridrank_id,   &   ! netCDF grid rank dim id
         nc_griddims_id,   &   ! netCDF grid dimensions id
         nc_grdcntrlat_id, &   ! netCDF grid center lat id
         nc_grdcntrlon_id, &   ! netCDF grid center lon id
         nc_grdimask_id,   &   ! netCDF grid mask id
         nc_gridarea_id,   &   ! netCDF grid area id
         nc_grdcrnrlat_id, &   ! netCDF grid corner lat id
         nc_grdcrnrlon_id      ! netCDF grid corner lon id
  
    ! -----------------------------------------------------------------------------
    ! - create netCDF dataset for this grid
    ! - rewrite in nf90 
    ! - (bring out functional blocks into ncclear for readability)
  
    ncstat = nf90_create (grid_file_out, NF90_CLOBBER, nc_grid_id)
    call netcdf_error_handler(ncstat)
    ncstat = nf90_put_att (nc_grid_id, NF90_GLOBAL, 'title', grid_name_out)
    call netcdf_error_handler(ncstat)
  
    ! -----------------------------------------------------------------------------
    ! - define grid size dimension
  
    ncstat = nf90_def_dim (nc_grid_id, 'grid_size', grid_size, nc_gridsize_id)
    call netcdf_error_handler(ncstat)
  
    ! -----------------------------------------------------------------------------
    ! - define grid rank dimension
  
    ncstat = nf90_def_dim (nc_grid_id, 'grid_rank', grid_rank, nc_gridrank_id)
    call netcdf_error_handler(ncstat)
  
    ! -----------------------------------------------------------------------------
    ! - define grid corner dimension
  
    ncstat = nf90_def_dim (nc_grid_id, 'grid_corners', grid_corners, nc_gridcorn_id)
    call netcdf_error_handler(ncstat)
  
    ! -----------------------------------------------------------------------------
    ! - define grid dim size array
  
    ncstat = nf90_def_var(nc_grid_id, 'grid_dims', NF90_INT, nc_gridrank_id, nc_griddims_id)
    call netcdf_error_handler(ncstat)
  
    ! -----------------------------------------------------------------------------
    ! - define grid mask
  
    ncstat = nf90_def_var(nc_grid_id, 'grid_imask', NF90_INT, &
                          nc_gridsize_id, nc_grdimask_id)
    call netcdf_error_handler(ncstat)
    ncstat = nf90_put_att(nc_grid_id, nc_grdimask_id, 'units', 'unitless')
    call netcdf_error_handler(ncstat)
  
    ! -----------------------------------------------------------------------------
    ! - define grid center latitude array
  
    ncstat = nf90_def_var(nc_grid_id, 'grid_center_lat', NF90_DOUBLE, &
                          nc_gridsize_id, nc_grdcntrlat_id)
    call netcdf_error_handler(ncstat)
    ncstat = nf90_put_att(nc_grid_id, nc_grdcntrlat_id, 'units', 'degrees')
    call netcdf_error_handler(ncstat)
  
    ! -----------------------------------------------------------------------------
    ! - define grid center longitude array
  
    ncstat = nf90_def_var(nc_grid_id, 'grid_center_lon', NF90_DOUBLE, &
                          nc_gridsize_id, nc_grdcntrlon_id)
    call netcdf_error_handler(ncstat)
    ncstat = nf90_put_att(nc_grid_id, nc_grdcntrlon_id, 'units', 'degrees')
    call netcdf_error_handler(ncstat)
  
    ! -----------------------------------------------------------------------------
    ! - define grid corner latitude array
  
    grid_dim_ids = (/ nc_gridcorn_id, nc_gridsize_id /)
    ncstat = nf90_def_var(nc_grid_id, 'grid_corner_lat', NF90_DOUBLE, &
                          grid_dim_ids, nc_grdcrnrlat_id)
    call netcdf_error_handler(ncstat)
    ncstat = nf90_put_att(nc_grid_id, nc_grdcrnrlat_id, 'units', 'degrees')
    call netcdf_error_handler(ncstat)
  
    ! -----------------------------------------------------------------------------
    ! - define grid corner longitude array
  
    ncstat = nf90_def_var(nc_grid_id, 'grid_corner_lon', NF90_DOUBLE, &
                          grid_dim_ids, nc_grdcrnrlon_id)
    call netcdf_error_handler(ncstat)
    ncstat = nf90_put_att(nc_grid_id, nc_grdcrnrlon_id, 'units', 'degrees')
    call netcdf_error_handler(ncstat)
  
    ! -----------------------------------------------------------------------------
    ! end definition stage
  
    ncstat = nf90_enddef(nc_grid_id)
    call netcdf_error_handler(ncstat)
  
    ! -----------------------------------------------------------------------------
    ! write grid data
  
    ncstat = nf90_put_var(nc_grid_id, nc_griddims_id, grid_dims)
    call netcdf_error_handler(ncstat)
    ncstat = nf90_put_var(nc_grid_id, nc_grdimask_id, grid_imask)
    call netcdf_error_handler(ncstat)
    ncstat = nf90_put_var(nc_grid_id, nc_grdcntrlat_id, grid_center_lat)
    call netcdf_error_handler(ncstat)
    ncstat = nf90_put_var(nc_grid_id, nc_grdcntrlon_id, grid_center_lon)
    call netcdf_error_handler(ncstat)
    ncstat = nf90_put_var(nc_grid_id, nc_grdcrnrlat_id, grid_corner_lat)
    call netcdf_error_handler(ncstat)
    ncstat = nf90_put_var(nc_grid_id, nc_grdcrnrlon_id, grid_corner_lon)
    call netcdf_error_handler(ncstat)
  
    ncstat = nf90_close(nc_grid_id)
    call netcdf_error_handler(ncstat)
  
    DEALLOCATE( grid_imask, grid_center_lon, grid_center_lat, &
                grid_corner_lon, grid_corner_lat )

    write(6,'(2a)')'Created file: ',trim(grid_file_out)
    write(6,'(2a)')'   grid name: ',trim(grid_name_out)


  END SUBROUTINE createSCRIPgrid

  subroutine netcdf_error_handler(status)
    !======================================================================
    ! Handle error conditions returned from calls to netcdf routines.
    !======================================================================

    implicit none

    !--- Input
    integer(kind=SCRIP_i4) :: status ! return code from nf* call

    !--- Local
    integer(kind=SCRIP_i4) :: errorCode ! SCRIP error flag
    logical(kind=SCRIP_Logical) :: nc_error
    character (SCRIP_charLength) :: errorMsg ! error message for logging

    !----- If no error, do nothing
    if (status.eq.NF90_NOERR) return

    !--- Determine a value for the SCRIP error flag
    nc_error = SCRIP_NetcdfErrorCheck(status, errorCode, &
                   'netcdf_error_handler', errorMsg)

    if (.not. nc_error) return

    !--- Call the SCRIP error print function to output any logged errors
    !--- that were encountered during execution
    call SCRIP_ErrorPrint(errorCode)

    stop

  end subroutine netcdf_error_handler

end module create_nemo_orca

program create_nemo_orca_grid

  !--- This program creates a NEMO ORCA grid using info from a NEMO
  !--- "coordinates.nc" file

  use create_nemo_orca

  integer(SCRIP_i4) :: iargc, iarg
  external iargc

  character(SCRIP_charLength) :: infile

  iarg = iargc()
  if (iarg == 1) then
    call getarg(iarg, infile)
    call convert( infile )
  else
    write(6,*)'create_nemo_orca_grid: A namelist file name is required on the command line'
  endif

end program create_nemo_orca_grid
