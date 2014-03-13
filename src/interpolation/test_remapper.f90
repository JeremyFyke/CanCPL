program test_remapper
  use remapper
  implicit none

  character(256) :: atm_data_file, ocn_data_file
  character(256) :: src_grid, dst_grid, fout
  logical :: ok, src_overlap, dst_overlap, use_file_mask
  integer :: nx, ny, nwrds, nx1, ny1, nx2, ny2, ttype
  integer, allocatable :: src_imask(:), dst_imask(:)
  real, allocatable :: fld_in(:,:), fld_out(:,:)
  real(8), allocatable :: src_lon(:), src_lat(:), wrk2d(:,:)
  real(8), allocatable :: dst_lon(:), dst_lat(:)
  real, allocatable :: mask_in(:,:), mask_out(:,:)
  real :: den

  !--- Buffer and work space used by CCCma io routines
  integer, parameter :: maxx=8392704  !---2049x4096
  real               :: wrk(maxx)
  real               :: atm_in (maxx), ocn_in (maxx)
  real               :: atm_out(maxx), ocn_out(maxx)
  integer            :: ibuf(8)
  integer            :: idat(2*maxx)
  common /icom/ ibuf, idat

  !--- CCCma io specific
  integer :: machine, me32o64
  integer :: intsize, inteflt
  external me32o64, inteflt
  common /machtyp/ machine,intsize

  ! Initialize machine and intsize (required for CCCma io routines)
  machine = me32o64(nx)
  intsize = inteflt(nx)

  !--- use_file_mask determines whether or not the land mask found in the
  !--- grid description files is to be used
  use_file_mask = .true.

  !--- Output file name
  fout = 'test1_out'

  !--- Identify files containing descriptions of the source and destination grids
  src_grid=" "
  dst_grid=" "

  ttype = 2
  select case (ttype)
    case (1)
      !--- agcm t63 grid to 256x192 ogcm tracer grid (no land mask)
      src_grid="/home/rls/src/coupler/data/scrip_input_grid_atm_t63_nomask.nc"
      dst_grid="/home/rls/src/coupler/data/scrip_input_grid_ocnt_256x192_nomask.nc"
    case (2)
      !--- agcm t63 grid to 256x192 ogcm tracer grid (with land mask)
      src_grid="/home/rls/src/coupler/data/scrip_input_grid_atm_t63.nc"
      dst_grid="/home/rls/src/coupler/data/scrip_input_grid_ocnt_256x192.nc"
    case (3)
      !--- agcm t63 grid to orca1 grid
      src_grid="/home/rls/src/coupler/data/scrip_input_grid_atm_t63_nomask.nc"
      dst_grid="/home/rls/src/coupler/data/scrip_input_grid_nemo_orca1_nomask.nc"
    case default
      write(6,*)'Invalid test type ',ttype
      call xit("test_remap",-1)
  end select

  !--- Read X and Y dimensions from the grid description files and
  !--- assign imask values (which may be imask == 1 everywhere)
  call read_grid_dims(nx1, ny1, src_grid)
  allocate( src_imask(nx1*ny1), src_lat(nx1*ny1), src_lon(nx1*ny1) )
  call read_grid_dims(nx1, ny1, src_grid, &
                      imask=src_imask, lat=src_lat, lon=src_lon)

  allocate( wrk2d(nx1,ny1) )
  wrk2d(1:nx1,1:ny1) = reshape( src_lat, (/ nx1, ny1 /) )
  src_lat(1:ny1) = wrk2d(1,1:ny1)
  wrk2d(1:nx1,1:ny1) = reshape( src_lon, (/ nx1, ny1 /) )
  src_lon(1:nx1) = wrk2d(1:nx1,1)
  deallocate( wrk2d )

  call read_grid_dims(nx2, ny2, dst_grid)
  allocate( dst_imask(nx2*ny2), dst_lat(nx2*ny2), dst_lon(nx2*ny2) )
  call read_grid_dims(nx2, ny2, dst_grid, &
                      imask=dst_imask, lat=dst_lat, lon=dst_lon)

  allocate( wrk2d(nx2,ny2) )
  wrk2d(1:nx2,1:ny2) = reshape( dst_lat, (/ nx2, ny2 /) )
  dst_lat(1:ny2) = wrk2d(1,1:ny2)
  wrk2d(1:nx2,1:ny2) = reshape( dst_lon, (/ nx2, ny2 /) )
  dst_lon(1:nx2) = wrk2d(1:nx2,1)
  deallocate( wrk2d )

  !--- Allocate input and output arrays and assign the input array
  !--- increment nx1 to use overlap longitude
  nx1 = 1 + nx1
  allocate( fld_in(nx1,ny1) , fld_out(nx2,ny2) )
  call def_input(2, fld_in, src_lat, src_lon, nx1, ny1, .true., src_imask )
  fld_out(:,:) = 0.0

  !--- Attach a new CCCma binary file to hold output data
  open(1,file=trim(fout),form='unformatted')

  !--------------------------------
  !--- ATM to OCN interpolation ---
  !--------------------------------

  !--- Dump the input atm field to a CCCma binary file
  nwrds = nx1*ny1
  wrk(1:nwrds) = reshape( fld_in, (/ nwrds /) )
  ibuf(1) = transfer("GRID", 1)
  ibuf(2) = 1
  ibuf(3) = transfer("ATM0", 1)
  ibuf(4) = 1
  ibuf(5) = nx1
  ibuf(6) = ny1
  ibuf(7) = 0
  ibuf(8) = 1
  call putfld2(1,wrk,ibuf,maxx)

  !--- Save a copy of the atm input field
  atm_in(1:nwrds) = wrk(1:nwrds)

  !--- Interpolate atm - ocn
  call remap2d(fld_in, src_grid, fld_out, dst_grid, map_type_in='bilinear', &
               src_overlap=src_overlap, dst_overlap=dst_overlap, masked=.false. )
  write(6,'(2(a,l1))')'src_overlap = ',src_overlap,'  dst_overlap = ',dst_overlap
  write(6,'(a,2g14.6)')'source min,max: ',minval(fld_in),maxval(fld_in)
  write(6,'(a,2g14.6)')'  dest min,max: ',minval(fld_out),maxval(fld_out)

  !--- Dump interpolated ocean field to a CCCma binary file
  nwrds = nx2*ny2
  wrk(1:nwrds) = reshape( fld_out, (/ nwrds /) )
  ibuf(3) = transfer("OCN1", 1)
  ibuf(5) = nx2
  ibuf(6) = ny2
  call putfld2(1,wrk,ibuf,maxx)

  !--- Save a copy of the ocn output field
  ocn_out(1:nwrds) = wrk(1:nwrds)

  !--------------------------------
  !--- OCN to ATM interpolation ---
  !--------------------------------

  !--- Assign fld_out
  call def_input(2, fld_out, dst_lat, dst_lon, nx2, ny2, .false., dst_imask)
  fld_in(:,:) = 0.0

  !--- Dump the ocean input field to a CCCma binary file
  nwrds = nx2*ny2
  wrk(1:nwrds) = reshape( fld_out, (/ nwrds /) )
  ibuf(1) = transfer("GRID", 1)
  ibuf(2) = 1
  ibuf(3) = transfer("OCN0", 1)
  ibuf(4) = 1
  ibuf(5) = nx2
  ibuf(6) = ny2
  ibuf(7) = 0
  ibuf(8) = 1
  call putfld2(1,wrk,ibuf,maxx)

  !--- Save a copy of the ocean input field
  ocn_in(1:nwrds) = wrk(1:nwrds)
  
  !--- Interpolate ocn - atm
  call remap2d(fld_out, dst_grid, fld_in, src_grid, map_type_in='bilinear', &
               src_overlap=src_overlap, dst_overlap=dst_overlap, masked=.true. )
  write(6,'(2(a,l1))')'src_overlap = ',src_overlap,'  dst_overlap = ',dst_overlap
  write(6,'(a,2g14.6)')'source min,max: ',minval(fld_out),maxval(fld_out)
  write(6,'(a,2g14.6)')'  dest min,max: ',minval(fld_in),maxval(fld_in)

  !--- Dump interpolated atm field to a CCCma binary file
  nwrds = nx1*ny1
  wrk(1:nwrds) = reshape( fld_in, (/ nwrds /) )
  ibuf(1) = transfer("GRID", 1)
  ibuf(2) = 1
  ibuf(3) = transfer("ATM1", 1)
  ibuf(4) = 1
  ibuf(5) = nx1
  ibuf(6) = ny1
  ibuf(7) = 0
  ibuf(8) = 1
  call putfld2(1,wrk,ibuf,maxx)

  !--- Save a copy of the atm output field
  atm_out(1:nwrds) = wrk(1:nwrds)

  !--- Dump error in atm field to a CCCma binary file
  nwrds = nx1*ny1
  wrk(1:nwrds) = atm_out(1:nwrds) - atm_in(1:nwrds)
  ibuf(3) = transfer("ERRA", 1)
  ibuf(5) = nx1
  ibuf(6) = ny1
  call putfld2(1,wrk,ibuf,maxx)

  !--- Dump error in ocn field to a CCCma binary file
  nwrds = nx2*ny2
  wrk(1:nwrds) = ocn_out(1:nwrds) - ocn_in(1:nwrds)
  ibuf(3) = transfer("ERRO", 1)
  ibuf(5) = nx2
  ibuf(6) = ny2
  call putfld2(1,wrk,ibuf,maxx)

  if (.false.) then
    !--- Now interpolate back to the original grid
    call remap2d(fld_out, dst_grid, fld_in, src_grid, map_type_in='bilinear', &
                 src_overlap=src_overlap, dst_overlap=dst_overlap, masked=.true. )
    write(6,'(2(a,l1))')'src_overlap = ',src_overlap,'  dst_overlap = ',dst_overlap
    write(6,'(a,2g14.6)')'source min,max: ',minval(fld_in),maxval(fld_in)
    write(6,'(a,2g14.6)')'  dest min,max: ',minval(fld_out),maxval(fld_out)

    !--- Dump the input field after being interpolated back from dst field
    nwrds = nx1*ny1
    wrk(1:nwrds) = reshape( fld_in, (/ nwrds /) )
    ibuf(1) = transfer("GRID", 1)
    ibuf(2) = 1
    ibuf(3) = transfer("ATM1", 1)
    ibuf(4) = 1
    ibuf(5) = nx1
    ibuf(6) = ny1
    ibuf(7) = 0
    ibuf(8) = 1
    call putfld2(1,wrk,ibuf,maxx)

    !--- Also write the difference between the input field before and after interpolation
    ibuf(3) = transfer("ATMD", 1)
    wrk(1:nwrds) = atm_in(1:nwrds) - wrk(1:nwrds)
    call putfld2(1,wrk,ibuf,maxx)
  endif

  close(1)
  write(6,*)"Create output file ",trim(fout)

  deallocate( fld_in, fld_out, src_imask, dst_imask )

contains

  subroutine def_input(iopt, fin, lat, lon, nx, ny, overlap, imask)

    implicit none

    real :: fin(nx,ny)
    real(8) :: lat(:), lon(:)
    integer :: iopt, nx, ny
    logical :: overlap
    integer, optional :: imask(:)

    !--- local
    integer :: nxx, ix, iy, tic, toc
    integer, allocatable :: imask2d(:,:)

    !xxx write(6,*)'lat:'
    !xxx write(6,'(10f10.4)')lat(1:ny)
    !xxx write(6,*)'lon:'
    !xxx write(6,'(10f10.4)')lon(1:nx)

    if (overlap) then
      nxx = nx-1
    else
      nxx = nx
    endif

    !--- imask will always be defined on a non-overlapping grid
    allocate( imask2d(nxx,ny) )

    if ( present(imask) ) then
      !--- assign imask to a local 2d array
      imask2d = reshape( imask, (/ nxx, ny /) )
    else
      imask2d = 1
    endif

    select case (iopt)
      case (1)
        !--- Create a checker board pattern of 1's and 3's
        !--- Apply the input integer mask to these values
        tic=1
        do iy=1,ny
          tic=-tic
          toc=tic
          do ix=1,nxx
            toc=-toc
            if (toc.gt.0) then
              fin(ix,iy) = 1.0 * imask2d(ix,iy)
            else
              fin(ix,iy) = 3.0 * imask2d(ix,iy)
            endif
          enddo
        enddo

      case (2)
        !--- pseudo-spherical harmonic l=2,m=2
        do iy=1,ny
          do ix=1,nxx
            fin(ix,iy) = imask2d(ix,iy) * &
              (2.d0 + cos(lat(iy))**2 * cos(2.d0*lon(ix)))
          enddo
        enddo

      case default
        write(6,'(2a,i3)')'def_input: Invalid iopt = ',iopt
        call xit("def_input",-1)
    end select

    if (overlap) then
      do iy=1,ny
        fin(nx,iy) = fin(1,iy)
      enddo
    endif

    deallocate( imask2d )

  end subroutine def_input

  subroutine read_grid_dims(nx, ny, fname, imask, lat, lon)

    use netcdf

    integer, intent(out) :: nx, ny
    !--- Name of file containing the grid info
    character(*), intent(in) :: fname
    integer, intent(out), optional :: imask(:)
    real(8), intent(out), optional :: lat(:)
    real(8), intent(out), optional :: lon(:)

    !--- local

    character(128) :: title

    integer (4) :: ncstat, ncfid, ncvid, grid_rank, grid_size
    integer (4), allocatable, dimension(:) :: grid_dims

    !---------------------------------------------------------------

    !--- Open the grid info file
    ncstat = nf90_open(fname, NF90_NOWRITE, ncfid)
    call nc_error_handler(ncfid, ncstat, 1)

    !--- Read and assign the "title" attribute
    title = ' '
    ncstat = nf90_get_att(ncfid,NF90_GLOBAL,'title',title)
    call nc_error_handler(ncfid, ncstat, 2)

    !--- Read number of dims in this grid
    ncstat = nf90_inq_dimid(ncfid, 'grid_rank', ncvid)
    call nc_error_handler(ncfid, ncstat, 3)
    ncstat = nf90_inquire_dimension(ncfid, ncvid, len=grid_rank)
    call nc_error_handler(ncfid, ncstat, 4)

    allocate( grid_dims( grid_rank ) )

    !--- Read the shape of the source grid
    ncstat = nf90_inq_varid(ncfid, 'grid_dims', ncvid)
    call nc_error_handler(ncfid, ncstat, 5)
    ncstat = nf90_get_var(ncfid, ncvid, grid_dims)
    call nc_error_handler(ncfid, ncstat, 6)

    nx = grid_dims(1)
    ny = grid_dims(2)

    deallocate( grid_dims )

    if ( present(imask) ) then
      !--- Also read the integer mask
      ncstat = nf90_inq_varid(ncfid, 'grid_imask', ncvid)
      call nc_error_handler(ncfid, ncstat, 7)
      ncstat = nf90_get_var(ncfid, ncvid, imask)
      call nc_error_handler(ncfid, ncstat, 8)
    endif

    if ( present(lat) ) then
      !--- Also read grid center latitude
      ncstat = nf90_inq_varid(ncfid, 'grid_center_lat', ncvid)
      call nc_error_handler(ncfid, ncstat, 9)
      ncstat = nf90_get_var(ncfid, ncvid, lat)
      call nc_error_handler(ncfid, ncstat, 10)
    endif

    if ( present(lon) ) then
      !--- Also read grid center longitude
      ncstat = nf90_inq_varid(ncfid, 'grid_center_lon', ncvid)
      call nc_error_handler(ncfid, ncstat, 11)
      ncstat = nf90_get_var(ncfid, ncvid, lon)
      call nc_error_handler(ncfid, ncstat, 12)
    endif

    !--- Close the netcdf file
    ncstat = nf90_close(ncfid)
    call nc_error_handler(ncfid, ncstat, 13)

    write(6,'(a,2i6,2a)'),'shape: ',nx,ny,'   GRID: ',trim(title)

  end subroutine read_grid_dims

end program test_remapper
