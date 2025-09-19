module regrid_mod

  use ccc_esmf
  use grid_desc

  public

  !--- used to store command line arguments
  integer*4 iargc,iarg
  integer nargs
  character(256) :: clarg, pname, pval
  character(256), allocatable :: clargs(:)

  integer :: idx1, idx2, verbose=2
  integer :: nrec, kfile, nfiles=0
  integer(4) :: nx, ny
  integer :: nwrds, nx1, ny1, nx2, ny2

  character(256) :: curr_file, files(100)
  character(256) :: fout, forig
  logical :: usr_def_fout
  character(256) :: mask_gg, ocn_desc, nemo_coords

  character(len=32) :: overwrite_with = " "

  logical :: use_timers = .true.

  integer :: start_ibuf2, stop_ibuf2

  !--- Flag the interpolastion of a test function rather than user supplied data
  logical :: check_remap = .false.

  !--- Flags the creation of grid description files only
  logical :: grid_desc_only = .false.

  !--- Mask or don't mask interpolation
  logical :: src_masked=.true.
  logical :: dst_masked=.true.
  integer :: curr_mask_type = 0

  logical :: write_orig_fld = .false.
  logical :: write_reinterp_diff = .false.
  logical :: add_overlap_lon = .false.

  !--- olaplon determine if the grid description files created here will
  !--- contain overlap longitudes (atm and old ocn grids only)
  !--- NOTE: grids retrieved from these files may or may not contain the overlap lon
  logical :: olaplon = .true.

  !--- The maximum number of records that may be read from a single input file
  integer(4) :: max_rec_read = 9999999

  integer :: nvlist=0
  character(256) :: vlist(100)

  !--- Netcdf related
  character(128) :: nc_file, nc_name
  integer(kind=8) :: curr_time
  logical :: nc_out = .false.
  logical :: nc_in  = .false.

  character(64) :: method = "regrid"
  integer(ESMF_KIND_I) :: lnum
  integer(ESMF_KIND_I) :: rc

  !--- Name/alias of src and dst grid and grid description files
  character(256) :: src_grid, dst_grid

  !--- The type of interpolation to be done
  character(64) :: regrid_method = 'bilinear'

  !--- The type of normalization to be done for a conservative remap
  character(64) :: this_norm_opt = 'fracarea'

  real(ESMF_KIND_R8), pointer :: src_data(:)
  real(ESMF_KIND_R8), pointer :: dst_data(:)

  integer(kind=8), pointer :: itmp_data(:)
  real(kind=8), pointer    :: rtmp_data(:)

  !--- For grid definition calls
  integer :: id_src_grid, id_dst_grid
  logical :: use_src_mask, use_dst_mask

  integer :: src_grid_dims(2), dst_grid_dims(2)
  integer :: src_grid_edges(2,2), dst_grid_edges(2,2)
  integer :: src_grid_size, dst_grid_size
  integer(ESMF_KIND_I4), pointer :: src_grid_mask(:,:)
  integer(ESMF_KIND_I4), pointer :: dst_grid_mask(:,:)
  real(ESMF_KIND_R8), pointer :: src_grid_area(:,:)
  real(ESMF_KIND_R8), pointer :: dst_grid_area(:,:)

  real(ESMF_KIND_R8), pointer :: src_cent_lon(:,:)
  real(ESMF_KIND_R8), pointer :: src_cent_lat(:,:)
  real(ESMF_KIND_R8), pointer :: dst_cent_lon(:,:)
  real(ESMF_KIND_R8), pointer :: dst_cent_lat(:,:)
  real(ESMF_KIND_R8), pointer :: src_corn_lon(:,:)
  real(ESMF_KIND_R8), pointer :: src_corn_lat(:,:)
  real(ESMF_KIND_R8), pointer :: dst_corn_lon(:,:)
  real(ESMF_KIND_R8), pointer :: dst_corn_lat(:,:)

  !--- Some constants of default ESMF integer type
  integer(ESMF_KIND_I), parameter :: zero=0
  integer(ESMF_KIND_I), parameter ::  one=1
  integer(ESMF_KIND_I), parameter ::  two=2

  character(512) :: strng

  integer :: regrid_id

  real(ESMF_KIND_R8), pointer, dimension(:,:) :: src_area_data => null()
  real(ESMF_KIND_R8), pointer, dimension(:,:) :: dst_area_data => null()

  logical :: create_frac_land_mask = .false.
  logical :: frac_land_mask_add_olap = .false.
  real(ESMF_KIND_R8), pointer :: src_fld(:), dst_fld(:)

  real(ESMF_KIND_R8), pointer :: src_frac(:), dst_frac(:), src_area(:), dst_area(:)
  integer :: nx_sfrac, ny_sfrac, nx_dfrac, ny_dfrac
  integer :: nx_sarea, ny_sarea, nx_darea, ny_darea

  type(cpl_vinfo_t), pointer :: src_vinfo, dst_vinfo

  integer, pointer :: src_mask_values(:), dst_mask_values(:)

  !--- Hard code the min/max values used in test_function
  real(ESMF_KIND_R8), parameter :: test_func_xmin=0.0_8, test_func_xmax=6.0_8
  real(ESMF_KIND_R8), parameter :: test_func_ymin=0.0_8, test_func_ymax=6.0_8

  !--- Used by test_function
  logical, save :: interp_mask=.false., interp_sicn=.false.

  !--- Buffer and work space used by CCCma io routines
  integer, parameter :: maxx=8392704  !---2049x4096
  real               :: wrk(maxx)
  integer            :: ibuf(8)
  integer            :: idat(2*maxx)
  common /icom/ ibuf, idat

contains

  subroutine process_clg()
    !--- Determine the number of command line arguments
    nargs=command_argument_count()

    !--- If there were no command line args then print
    !--- complete usage info to stdout and quit
    if (nargs.eq.0) call usage(0)

    if (nargs.lt.0) then
      !--- This should never happen, but ...
      write(6,'(a,i8)')'regrid: nargs is out of range. nargs = ',nargs
      call usage(-1)
    endif

    if (nargs.gt.0) then
      allocate ( clargs(nargs) )

      !--- Populate clargs with all command line arguments
      do iarg=1,nargs
        call get_command_argument(iarg,clargs(iarg))
      enddo

      !--- Process command line arguments
      do idx1=1,nargs
        clarg=' '
        clarg=clargs(idx1)
        if (clarg(1:1).eq.'-') then
          !--- This is an option
          if (len_trim(clarg).eq.2 .and. clarg(1:2).eq.'-v') then
            verbose = verbose + 1
          else if (len_trim(clarg).eq.2 .and. clarg(1:2).eq.'-c') then
            grid_desc_only = .true.
          else if (len_trim(clarg).eq.3 .and. clarg(1:3).eq.'-wo') then
            write_orig_fld = .true.
          else if (len_trim(clarg).eq.3 .and. clarg(1:3).eq.'-w2') then
            write_reinterp_diff = .true.
          else if (len_trim(clarg).eq.3 .and. clarg(1:3).eq.'-go') then
            add_overlap_lon = .true.
          else if (len_trim(clarg).eq.6 .and. clarg(1:6).eq.'-nolap') then
            olaplon = .false.
          else if (len_trim(clarg).eq.3 .and. clarg(1:3).eq.'-nc') then
            nc_out = .true.
            nc_in  = .true.
          else if (len_trim(clarg).eq.11 .and. clarg(1:11).eq.'-nosrc_mask') then
            !--- Do not use any mask on the source grid during interpolation
            src_masked = .false.
          else if (len_trim(clarg).eq.11 .and. clarg(1:11).eq.'-nodst_mask') then
            !--- Do not use any mask on the destination grid during interpolation
            dst_masked = .false.
          else if (len_trim(clarg).eq.6 .and. clarg(1:6).eq.'-check') then
            !--- Interpolate a test function rather than the data supplied
            check_remap = .true.
          else if (len_trim(clarg).eq.12 .and. clarg(1:12).eq.'-interp_mask') then
            !--- Interpolate an example land mask in the subroutine test_grid
            interp_mask = .true.
          else if (len_trim(clarg).eq.12 .and. clarg(1:12).eq.'-interp_sicn') then
            !--- Interpolate an example SICN in the subroutine test_grid
            interp_sicn = .true.
          else if (len_trim(clarg).eq.7 .and. clarg(1:7).eq.'-flmask') then
            !--- Create the AGCM fractional land mask from the ORCA1 land mask
            !--- and add an ovelap longitude to the output file
            create_frac_land_mask   = .true.
            frac_land_mask_add_olap = .true.
          else if (len_trim(clarg).eq.15 .and. clarg(1:15).eq.'-flmask_no_olap') then
            !--- Create the AGCM fractional land mask from the ORCA1 land mask
            !--- but do not add an ovelap longitude to the output file
            create_frac_land_mask   = .true.
            frac_land_mask_add_olap = .false.
          else
            write(6,*)'regrid: Unknown command line option ',trim(clarg)
            call usage(-2)
          endif

        else if (index(clarg,'=').gt.0) then
          !--- This argument is of the form vname=value
          idx2=index(clarg,'=')
          pname = " "
          pval  = " "
          pname = trim(clarg(1:idx2-1))
          pval  = trim(clarg(idx2+1:))
          if (len_trim(pval).le.0) then
            write(6,'(3a)')'regrid: Command line parameter ',trim(pname),' requres a value.'
            call usage(-3)
          endif

          select case (trim(adjustl(pname)))
            case ('verbose')
              !--- Set verbosity level
              pval=trim(adjustl(pval))
              if (verify(trim(pval),'0123456789') .ne. 0) then
                !--- Verify that pval is an integer
                write(6,*)'regrid: ',trim(pval),' is not an integer.'
                call usage(-3)
              endif
              read(pval,*,iostat=ios)verbose
              if (ios.ne.0) then
                write(6,*)'regrid: Error ',ios,' reading internal file ',trim(pval)
                call usage(-3)
              endif

            case ('max_read')
              !--- Set the maximum number of records that may be read from a single input file
              pval=trim(adjustl(pval))
              if (verify(trim(pval),'0123456789') .ne. 0) then
                !--- Verify that pval is an integer
                write(6,*)'regrid: ',trim(pval),' is not an integer.'
                call usage(-3)
              endif
              read(pval,*,iostat=ios)max_rec_read
              if (ios.ne.0) then
                write(6,*)'regrid: Error ',ios,' reading internal file ',trim(pval)
                call usage(-3)
              endif

            case ('start')
              !--- Set the starting value for ibuf2 in records read from the input file
              pval=trim(adjustl(pval))
              if (verify(trim(pval),'0123456789') .ne. 0) then
                !--- Verify that pval is an integer
                write(6,*)'regrid: ',trim(pval),' is not an integer.'
                call usage(-3)
              endif
              read(pval,*,iostat=ios)start_ibuf2
              if (ios.ne.0) then
                write(6,*)'regrid: Error ',ios,' reading internal file ',trim(pval)
                call usage(-3)
              endif

            case ('stop')
              !--- Set the stopping value for ibuf2 in records read from the input file
              pval=trim(adjustl(pval))
              if (verify(trim(pval),'0123456789') .ne. 0) then
                !--- Verify that pval is an integer
                write(6,*)'regrid: ',trim(pval),' is not an integer.'
                call usage(-3)
              endif
              read(pval,*,iostat=ios)stop_ibuf2
              if (ios.ne.0) then
                write(6,*)'regrid: Error ',ios,' reading internal file ',trim(pval)
                call usage(-3)
              endif

            case ('var', 'vars')
              !--- This should be a white space separated list of CCCma variable names
              !--- Any name longer than 4 chars will be silently truncated
              call split_on_delim(vlist,nvlist,trim(adjustl(pval))," ")

            case ('src_grid', 'src')
              !--- The name of file containing a description of the source grid
              !--- or a valid grid id (see below for a description of valid grid ids)
              src_grid = " "
              src_grid = trim(adjustl(pval))

            case ('dst_grid', 'dst')
              !--- The name of file containing a description of the destination grid
              !--- or a valid grid id (see below for a description of valid grid ids)
              dst_grid = " "
              dst_grid = trim(adjustl(pval))

            case ('ocn_desc')
              !--- The name of a CCCma binary file containing ocean data description info
              !--- This file must define: LON, LONH, LAT, LATH, Z, ZH, ZBOT
              ocn_desc = " "
              ocn_desc = trim(adjustl(pval))

            case ('mask_gg')
              !--- The name of a CCCma binary file containing a gaussian grid land mask
              !---   -1 for land, anything else is not-land
              !--- This file must be consistent with the gaussian grid to be created
              mask_gg = " "
              mask_gg = trim(adjustl(pval))

            case ('nemo_coords')
              !--- nemo_coords is the name of an existing NEMO netcdf file containing
              !--- ORCA coordinate values and land mask in variables named as follows
              !---     glamt, gphit, tmask :: T grid coords and land mask
              !---     glamu, gphiu, umask :: U grid coords and land mask
              !---     glamv, gphiv, vmask :: V grid coords and land mask
              !---     glamf, gphif, fmask :: F grid coords and land mask
              !--- The glam* variables are longitudes
              !--- The gphi* variables are latitudes
              !--- The *mask variable is optional and will default to mask == 1
              !--- if not present in the file
              nemo_coords = " "
              nemo_coords = trim(adjustl(pval))

            case ('map_type', 'method' )
              !--- The type of interpolation to be done
              regrid_method = " "
              regrid_method = lowerc( trim(adjustl(pval)) )

            case ('norm_opt')
              !--- The type of normalization to be done for a conservative mapping
              !--- Valid values are: fracarea, destarea, none (case is ignored)
              this_norm_opt = " "
              this_norm_opt = lowerc( trim(adjustl(pval)) )

            case ('overwrite')
              !--- Identify a field that will overwrite the output array from new_map
              !--- Valid values are: grid_frac, grid_area
              overwrite_with = " "
              overwrite_with = lowerc( trim(adjustl(pval)) )
              select case ( trim(adjustl(overwrite_with)) )
                case ("grid_frac")
                case ("grid_area")
                case default
                  write(6,*)'regrid: Invalid value for overwrite = ',trim(overwrite_with)
                  call usage(-3)
              end select

            case ('out')
              !--- The output file name
              fout = " "
              fout = trim(adjustl(pval))
              usr_def_fout = .true.

            case default
              !--- Unknown variable definition
              write(6,*)'regrid: Invalid command line arg ',trim(clarg)
              call usage(-3)

          end select

        else
          !--- This is assumed to be a file name
          nfiles = nfiles+1
          files(nfiles) = trim(adjustl(clarg))

        endif
      enddo

      deallocate ( clargs )
    endif

  end subroutine process_clg

  subroutine usage(mode)

    implicit none

    integer, intent(in) :: mode

    !--- local
    character(120) :: lines(500), strng
    integer        :: k,nlines,nlines_out

    !--- Define a usage message
    nlines=1
    lines(nlines) = 'Usage: regrid [options|defs] src_grid=FILE dst_grid=FILE data_file ...'
    nlines=nlines+1
    lines(nlines) = '  Interpolate input data onto another grid.'
    nlines=nlines+1
    lines(nlines) = ' '
    nlines=nlines+1
    lines(nlines) = 'Options:'
    nlines=nlines+1
    lines(nlines) = '  -nosrc_mask ..Do not mask source grid points'
    nlines=nlines+1
    lines(nlines) = '  -nodst_mask ..Do not mask destination grid points'
    nlines=nlines+1
    lines(nlines) = '               By default the mask supplied in the input grid description files is used'
    nlines=nlines+1
    lines(nlines) = '  -nolap     ..grid description files created here will not contain overlap longitude'
    nlines=nlines+1
    lines(nlines) = '  -wo        ..Write original fields to a second output file'
    nlines=nlines+1
    lines(nlines) = '  -w2        ..Write a second field to the output file containing the difference'
    nlines=nlines+1
    lines(nlines) = '               between the original field and a twice interpolated field (onto'
    nlines=nlines+1
    lines(nlines) = '               the target grid then back onto the original grid)'
    nlines=nlines+1
    lines(nlines) = '  -c         ..Create the src grid description file and exit'
    nlines=nlines+1
    lines(nlines) = '  -flmask     ..Create a CCCma binary file containing a fractional land mask, then exit'
    nlines=nlines+1
    lines(nlines) = '  -flmask_no_olap ..Same as above but without any cyclic longitude'
    nlines=nlines+1
    lines(nlines) = '               By default the 2 grids involved are T63 gaussian and ORCA1 but this can'
    nlines=nlines+1
    lines(nlines) = '               be changed by adding either src=FILE or dst=FILE to the command line.'
    nlines=nlines+1
    lines(nlines) = '  -check     ..Interpolate a test function rather than the supplied data'
    nlines=nlines+1
    lines(nlines) = '               The output will be the error in the interpolation'
    nlines=nlines+1
    lines(nlines) = '  -nc        ..Output is to a netcdf file (default is to a CCCma binary file)'
    nlines=nlines+1
    lines(nlines) = '  -v         ..Increment verbosity'
    nlines=nlines+1
    lines(nlines) = ' '
    nlines=nlines+1
    lines(nlines) = 'Definitions:'
    nlines=nlines+1
    lines(nlines) = '  src=FILE         ..A netcdf file containing a description of the source grid'
    nlines=nlines+1
    lines(nlines) = '  dst=FILE         ..A netcdf file containing a description of the destination grid'
    nlines=nlines+1
    lines(nlines) = '                     src and dst may also contain a grid ID, in which'
    nlines=nlines+1
    lines(nlines) = '                     case the grid description file will be created at run time.'
    nlines=nlines+1
    lines(nlines) = '                     Valid IDs: t31, t47, t63, t95, t127, orca1, ocnt_256x192, ocnv_256x192'
    nlines=nlines+1
    lines(nlines) = '  mask_gg=FILE     ..A CCCma binary file containing a gaussian grid land mask'
    nlines=nlines+1
    lines(nlines) = '                     The mask will contain -1 for land, anything else is not-land'
    nlines=nlines+1
    lines(nlines) = '  ocn_desc=FILE    ..A CCCma binary file containing ocean data description info'
    nlines=nlines+1
    lines(nlines) = '                     This file must define: LON, LONH, LAT, LATH, Z, ZH, ZBOT'
    nlines=nlines+1
    lines(nlines) = '  nemo_coords=FILE ..A netcdf file containing a NEMO ORCA grid description'
    nlines=nlines+1
    lines(nlines) = '                     This file must define: glam_, gphi_, _mask where _ = t,u,v,f'
    nlines=nlines+1
    lines(nlines) = '  method=STRING    ..The type of interpolation to be done. Valid values are:'
    nlines=nlines+1
    lines(nlines) = '                     conservative|cv, bilinear|bl, patch, nearest_stod|stod, nearest_dtos|dtos'
    nlines=nlines+1
    lines(nlines) = '  norm_opt=STRING  ..The type of normalization to be done for a conservative remap'
    nlines=nlines+1
    lines(nlines) = '                     Valid values are: fracarea, destarea, none'
    nlines=nlines+1
    lines(nlines) = '  var[s]=LIST      ..A whitespace separated list of CCCma variable names (ibuf3 values)'
    nlines=nlines+1
    lines(nlines) = '                     to extract from input files. All other records are ignored.'
    nlines=nlines+1
    lines(nlines) = '  start=INT        ..Records with ibuf2 values less than start will be ignored'
    nlines=nlines+1
    lines(nlines) = '  stop=INT         ..Records with ibuf2 values greater than stop will be ignored'

    nlines_out = 0

    if (mode.ge.0) nlines_out = nlines

    do k=1,nlines_out
      write(6,*)trim(lines(k))
    enddo
    if (mode.ge.0) then
      stop
    else
      call xit("regrid",mode)
    endif
  end subroutine usage

  !====================================================================================
  !--- Given src_grid and dst_grid containing grid description file names,
  !--- add definitions for the source grid and for the destination grid
  !--- This will also allocate and assign the associated mask and area arrays
  !---    src_grid_mask, dst_grid_mask, src_grid_area, dst_grid_area
  !====================================================================================
  subroutine define_grids()

    if ( len_trim(src_grid) < 1 .or. len_trim(dst_grid) < 1 ) then
      write(6,*)"define_grids: Both src_grid and dst_grid must be defined."
      call xit("define_grids",-1)
    endif

    !---------------------------------------------------------------------------------
    !--- Source Grid
    !---------------------------------------------------------------------------------

    !--- Add a definition for the source grid (internal to ccc_esmf)
    !--- This will define id_src_grid as well as
    !--- src_grid_dims, src_grid_edges, src_grid_size
    call add_grid(id_src_grid, src_grid, &
                  grid_dims=src_grid_dims, &
                  grid_edges=src_grid_edges, &
                  grid_size=src_grid_size)

    !--- Retrieve a pointer to the src grid mask
    !--- Note that reassigning src_grid_mask here will change the mask that is used in
    !--- the remap calculation below, since src_grid_mask is a pointer to that mask
    if ( associated(src_grid_mask) ) deallocate(src_grid_mask)
    call ESMF_GridGetItem(grid_list(id_src_grid), &
                          staggerloc=ESMF_STAGGERLOC_CENTER, &
                          itemflag=ESMF_GRIDITEM_MASK, &
                          farrayPtr=src_grid_mask, rc=rc)
    if (rc /= ESMF_SUCCESS) then
      write(6,*)'define_grids: Unable to retrive a pointer to the source grid mask.'
      call ESMF_Finalize(endflag=ESMF_END_ABORT)
      call xit("define_grids",-2)
    endif
    if ( .not. associated(src_grid_mask) ) then
      write(6,*)'define_grids: Pointer to the source grid mask is not associated.'
      call ESMF_Finalize(endflag=ESMF_END_ABORT)
      call xit("define_grids",-2)
    endif

    !--- Retrieve a pointer to the src grid area
    !--- Note that reassigning src_grid_area here will change the area internal to ccc_esmf
    if ( associated(src_grid_area) ) deallocate(src_grid_area)
    call ESMF_GridGetItem(grid_list(id_src_grid), &
                          staggerloc=ESMF_STAGGERLOC_CENTER, &
                          itemflag=ESMF_GRIDITEM_AREA, &
                          farrayPtr=src_grid_area, rc=rc)
    if (rc /= ESMF_SUCCESS) then
      write(6,*)'define_grids: Unable to retrive a pointer to the source grid area.'
      call ESMF_Finalize(endflag=ESMF_END_ABORT)
      call xit("define_grids",-2)
    endif
    if ( .not. associated(src_grid_area) ) then
      write(6,*)'define_grids: Pointer to the source grid area is not associated.'
      call ESMF_Finalize(endflag=ESMF_END_ABORT)
      call xit("define_grids",-2)
    endif

    !--- Retrieve a pointer to the src cell center lon (dim 1) coordinate values
    if ( associated(src_cent_lon) ) deallocate(src_cent_lon)
    call ESMF_GridGetCoord(grid_list(id_src_grid), coordDim=one, localDE=zero, &
                           staggerloc=ESMF_STAGGERLOC_CENTER, &
                           farrayPtr=src_cent_lon, rc=rc)
    if (rc /= ESMF_SUCCESS) then
      write(6,*)'define_grids: Unable to retrive a pointer to the source grid center lon.'
      call ESMF_Finalize(endflag=ESMF_END_ABORT)
      call xit("define_grids",-2)
    endif
    if ( .not. associated(src_cent_lon) ) then
      write(6,*)'define_grids: Pointer to the source grid center lon is not associated.'
      call ESMF_Finalize(endflag=ESMF_END_ABORT)
      call xit("define_grids",-2)
    endif

    !--- Retrieve a pointer to the src cell center lat (dim 2) coordinate values
    if ( associated(src_cent_lat) ) deallocate(src_cent_lat)
    call ESMF_GridGetCoord(grid_list(id_src_grid), coordDim=two, localDE=zero, &
                           staggerloc=ESMF_STAGGERLOC_CENTER, &
                           farrayPtr=src_cent_lat, rc=rc)
    if (rc /= ESMF_SUCCESS) then
      write(6,*)'define_grids: Unable to retrive a pointer to the source grid center lat.'
      call ESMF_Finalize(endflag=ESMF_END_ABORT)
      call xit("define_grids",-2)
    endif
    if ( .not. associated(src_cent_lat) ) then
      write(6,*)'define_grids: Pointer to the source grid center lat is not associated.'
      call ESMF_Finalize(endflag=ESMF_END_ABORT)
      call xit("define_grids",-2)
    endif

    !--- Retrieve a pointer to the src cell corner lon (dim 1) coordinate values
    if ( associated(src_corn_lon) ) deallocate(src_corn_lon)
    call ESMF_GridGetCoord(grid_list(id_src_grid), coordDim=one, localDE=zero, &
                           staggerloc=ESMF_STAGGERLOC_CORNER, &
                           farrayPtr=src_corn_lon, rc=rc)
    if (rc /= ESMF_SUCCESS) then
      write(6,*)'define_grids: Unable to retrive a pointer to the source grid corner lon.'
      call ESMF_Finalize(endflag=ESMF_END_ABORT)
      call xit("define_grids",-2)
    endif
    if ( .not. associated(src_corn_lon) ) then
      write(6,*)'define_grids: Pointer to the source grid corner lon is not associated.'
      call ESMF_Finalize(endflag=ESMF_END_ABORT)
      call xit("define_grids",-2)
    endif

    !--- Retrieve a pointer to the src cell corner lat (dim 2) coordinate values
    if ( associated(src_corn_lat) ) deallocate(src_corn_lat)
    call ESMF_GridGetCoord(grid_list(id_src_grid), coordDim=two, localDE=zero, &
                           staggerloc=ESMF_STAGGERLOC_CORNER, &
                           farrayPtr=src_corn_lat, rc=rc)
    if (rc /= ESMF_SUCCESS) then
      write(6,*)'define_grids: Unable to retrive a pointer to the source grid corner lat.'
      call ESMF_Finalize(endflag=ESMF_END_ABORT)
      call xit("define_grids",-2)
    endif
    if ( .not. associated(src_corn_lat) ) then
      write(6,*)'define_grids: Pointer to the source grid corner lat is not associated.'
      call ESMF_Finalize(endflag=ESMF_END_ABORT)
      call xit("define_grids",-2)
    endif

    write(6,*)'define_grids: Added grid ',trim(src_grid)

    !---------------------------------------------------------------------------------
    !--- Destination Grid
    !---------------------------------------------------------------------------------

    !--- Add a definition for the destination grid (internal to ccc_esmf)
    !--- This will define id_dst_grid as well as
    !--- dst_grid_dims, dst_grid_edges, dst_grid_size
    call add_grid(id_dst_grid, dst_grid, &
                  grid_dims=dst_grid_dims, &
                  grid_edges=dst_grid_edges, &
                  grid_size=dst_grid_size)

    !--- Retrieve a pointer to the dst grid mask
    !--- Note that reassigning dst_grid_mask here will change the mask that is used in
    !--- the remap calculation below, since dst_grid_mask is a pointer to that mask
    call ESMF_GridGetItem(grid_list(id_dst_grid), &
                          staggerloc=ESMF_STAGGERLOC_CENTER, &
                          itemflag=ESMF_GRIDITEM_MASK, &
                          farrayPtr=dst_grid_mask, rc=rc)
    if (rc /= ESMF_SUCCESS) then
      write(6,*)'define_grids: Unable to retrive a pointer to the source grid mask.'
      call ESMF_Finalize(endflag=ESMF_END_ABORT)
      call xit("define_grids",-2)
    endif
    if ( .not. associated(dst_grid_mask) ) then
      write(6,*)'define_grids: Pointer to the source grid mask is not associated.'
      call ESMF_Finalize(endflag=ESMF_END_ABORT)
      call xit("define_grids",-2)
    endif
    if ( size(dst_grid_mask,1) /= dst_grid_dims(1) ) then
      write(6,*)"define_grids: First dim of dst grid does not match dst_grid_dims."
      write(6,*)"   mask_dim(1),dst_grid_dims(1) = ",size(dst_grid_mask,1),dst_grid_dims(1)
      call xit("define_grids",-1)
    endif
    if ( size(dst_grid_mask,2) /= dst_grid_dims(2) ) then
      write(6,*)"define_grids: Second dim of dst grid does not match dst_grid_dims."
      write(6,*)"   mask_dim(2),dst_grid_dims(2) = ",size(dst_grid_mask,2),dst_grid_dims(2)
      call xit("define_grids",-1)
    endif

    !--- Retrieve a pointer to the dst grid area
    !--- Note that reassigning dst_grid_area here will change the area internal to ccc_esmf
    call ESMF_GridGetItem(grid_list(id_dst_grid), &
                          staggerloc=ESMF_STAGGERLOC_CENTER, &
                          itemflag=ESMF_GRIDITEM_AREA, &
                          farrayPtr=dst_grid_area, rc=rc)
    if (rc /= ESMF_SUCCESS) then
      write(6,*)'define_grids: Unable to retrive a pointer to the destination grid area.'
      call ESMF_Finalize(endflag=ESMF_END_ABORT)
      call xit("define_grids",-2)
    endif
    if ( .not. associated(dst_grid_area) ) then
      write(6,*)'define_grids: Pointer to the destination grid area is not associated.'
      call ESMF_Finalize(endflag=ESMF_END_ABORT)
      call xit("define_grids",-2)
    endif

    !--- Retrieve a pointer to the dst cell center lon (dim 1) coordinate values
    if ( associated(dst_cent_lon) ) deallocate(dst_cent_lon)
    call ESMF_GridGetCoord(grid_list(id_dst_grid), coordDim=one, localDE=zero, &
                           staggerloc=ESMF_STAGGERLOC_CENTER, &
                           farrayPtr=dst_cent_lon, rc=rc)
    if (rc /= ESMF_SUCCESS) then
      write(6,*)'define_grids: Unable to retrive a pointer to the destination grid center lon.'
      call ESMF_Finalize(endflag=ESMF_END_ABORT)
      call xit("define_grids",-2)
    endif
    if ( .not. associated(dst_cent_lon) ) then
      write(6,*)'define_grids: Pointer to the destination grid center lon is not associated.'
      call ESMF_Finalize(endflag=ESMF_END_ABORT)
      call xit("define_grids",-2)
    endif

    !--- Retrieve a pointer to the dst cell center lat (dim 2) coordinate values
    if ( associated(dst_cent_lat) ) deallocate(dst_cent_lat)
    call ESMF_GridGetCoord(grid_list(id_dst_grid), coordDim=two, localDE=zero, &
                           staggerloc=ESMF_STAGGERLOC_CENTER, &
                           farrayPtr=dst_cent_lat, rc=rc)
    if (rc /= ESMF_SUCCESS) then
      write(6,*)'define_grids: Unable to retrive a pointer to the destination grid center lat.'
      call ESMF_Finalize(endflag=ESMF_END_ABORT)
      call xit("define_grids",-2)
    endif
    if ( .not. associated(dst_cent_lat) ) then
      write(6,*)'define_grids: Pointer to the destination grid center lat is not associated.'
      call ESMF_Finalize(endflag=ESMF_END_ABORT)
      call xit("define_grids",-2)
    endif

    !--- Retrieve a pointer to the dst cell corner lon (dim 1) coordinate values
    if ( associated(dst_corn_lon) ) deallocate(dst_corn_lon)
    call ESMF_GridGetCoord(grid_list(id_dst_grid), coordDim=one, localDE=zero, &
                           staggerloc=ESMF_STAGGERLOC_CORNER, &
                           farrayPtr=dst_corn_lon, rc=rc)
    if (rc /= ESMF_SUCCESS) then
      write(6,*)'define_grids: Unable to retrive a pointer to the destination grid corner lon.'
      call ESMF_Finalize(endflag=ESMF_END_ABORT)
      call xit("define_grids",-2)
    endif
    if ( .not. associated(dst_corn_lon) ) then
      write(6,*)'define_grids: Pointer to the destination grid corner lon is not associated.'
      call ESMF_Finalize(endflag=ESMF_END_ABORT)
      call xit("define_grids",-2)
    endif

    !--- Retrieve a pointer to the dst cell corner lat (dim 2) coordinate values
    if ( associated(dst_corn_lat) ) deallocate(dst_corn_lat)
    call ESMF_GridGetCoord(grid_list(id_dst_grid), coordDim=two, localDE=zero, &
                           staggerloc=ESMF_STAGGERLOC_CORNER, &
                           farrayPtr=dst_corn_lat, rc=rc)
    if (rc /= ESMF_SUCCESS) then
      write(6,*)'define_grids: Unable to retrive a pointer to the destination grid corner lat.'
      call ESMF_Finalize(endflag=ESMF_END_ABORT)
      call xit("define_grids",-2)
    endif
    if ( .not. associated(dst_corn_lat) ) then
      write(6,*)'define_grids: Pointer to the destination grid corner lat is not associated.'
      call ESMF_Finalize(endflag=ESMF_END_ABORT)
      call xit("define_grids",-2)
    endif

    write(6,*)'define_grids: Added grid ',trim(dst_grid)

  end subroutine define_grids

  !====================================================================================
  !--- Create fractional land mask on AGCM grid from NEMO land mask
  !====================================================================================
  subroutine create_fractional_land_mask()

    !--- Local
    integer :: idx1, ix, iy
    integer :: regridID1, regridID2
    real(ESMF_KIND_R8), pointer :: cell_frac(:,:)
    character(256) :: out_file = " "

    !--- Define source and destination grids
    call define_grids()

    !--- Determine which grid masks are to be used
    if ( associated(src_mask_values) ) deallocate(src_mask_values)
    allocate( src_mask_values(1) )
    src_mask_values = 0
    if ( associated(dst_mask_values) ) deallocate(dst_mask_values)
    allocate( dst_mask_values(1) )
    dst_mask_values = 0

    !--- Set regrid method and normalization option here
    regrid_method = "conservative"
    this_norm_opt = "fracarea"

    !--- This invocation of find_regrid_id will cause weights to be generated
    !--- and a new regrid operation defined in regrid_list(regridID1)
    use_src_mask=.false.
    use_dst_mask=.true.
    call find_regrid_id(regridID1, src_grid, dst_grid, regrid_method,  &
                        use_src_mask, use_dst_mask, &
                        src_mask_values, dst_mask_values, &
                        norm_type=this_norm_opt, create=.true., &
                        verbosity=cpl_verbosity)

    !--- This call to find_regrid_id will assign the fraction of each source
    !--- and destination grid cell that participates in the regridding to
    !---    regrid_list(regridID1)%src_frac(:,:)
    !---    regrid_list(regridID1)%dst_frac(:,:)
    if ( .not. associated(regrid_list(regridID1)%src_frac) ) then
      write(6,*)"create_fractional_land_mask: src_frac is not defined."
      call xit("create_fractional_land_mask",-1)
    endif
    if ( .not. associated(regrid_list(regridID1)%dst_frac) ) then
      write(6,*)"create_fractional_land_mask: dst_frac is not defined."
      call xit("create_fractional_land_mask",-1)
    endif

    !--- This invocation of find_regrid_id will cause weights to be generated
    !--- and a new regrid operation defined in regrid_list(regridID2)
    use_src_mask=.true.
    use_dst_mask=.false.
    call find_regrid_id(regridID2, dst_grid, src_grid, regrid_method,  &
                        use_src_mask, use_dst_mask, &
                        src_mask_values, dst_mask_values, &
                        norm_type=this_norm_opt, create=.true., &
                        verbosity=cpl_verbosity)

    !--- This call to find_regrid_id will assign the fraction of each source
    !--- and destination grid cell that participates in the regridding to
    !---    regrid_list(regridID2)%src_frac(:,:)
    !---    regrid_list(regridID2)%dst_frac(:,:)
    if ( .not. associated(regrid_list(regridID2)%src_frac) ) then
      write(6,*)"create_fractional_land_mask: src_frac is not defined."
      call xit("create_fractional_land_mask",-1)
    endif
    if ( .not. associated(regrid_list(regridID2)%dst_frac) ) then
      write(6,*)"create_fractional_land_mask: dst_frac is not defined."
      call xit("create_fractional_land_mask",-1)
    endif

    !--- Print coordinate values where src_frac > 1
    !--- This happens along the north fold where src_frac could be as much a 2.0
    do ix=1,size(regrid_list(regridID1)%src_frac, dim=1)
      do iy=1,size(regrid_list(regridID1)%src_frac, dim=2)
        if ( regrid_list(regridID1)%src_frac(ix,iy) > 1.00000000001 ) then
          write(6,*)"ix,iy: ",ix,iy, &
                    " lon,lat: ",src_cent_lon(ix,iy),src_cent_lat(ix,iy), &
                    " src_frac: ",regrid_list(regridID1)%src_frac(ix,iy)
        endif
      enddo
    enddo

    !--- Write the src fraction stored in regrid_list(regridID1)%src_frac(:,:) to disk
    open(701, file="frac_land_mask_file_all", form='unformatted')
      ibuf(1:8) = 1
      ibuf(1) = transfer("GRID", 1)
      ibuf(3) = transfer("SRCF", 1)
      ibuf(5) = src_grid_dims(1)
      ibuf(6) = src_grid_dims(2)
      ibuf(7) = 0

      !--- The regrid operation T63 to ORCA1
      wrk(1:ibuf(5)*ibuf(6)) = reshape(regrid_list(regridID1)%src_frac, (/ibuf(5)*ibuf(6)/))
      !--- In the first version of this fractional land mask data, all cell fractions
      !--- that were greater than 1 were set to 1
      where( wrk(1:ibuf(5)*ibuf(6)) > 1.0 ) wrk(1:ibuf(5)*ibuf(6)) = 1.0
      call putfld2(701,wrk,ibuf,maxx)

      !--- The inverse regrid operation ORCA1 to T63
      ibuf(3) = transfer("DSTF", 1)
      wrk(1:ibuf(5)*ibuf(6)) = reshape(regrid_list(regridID2)%dst_frac, (/ibuf(5)*ibuf(6)/))
      !--- Set all cell fractions > 1 to 1
      where( wrk(1:ibuf(5)*ibuf(6)) > 1.0 ) wrk(1:ibuf(5)*ibuf(6)) = 1.0
      call putfld2(701,wrk,ibuf,maxx)

      !--- DBG output
      ibuf(3) = transfer("OBPT", 1)
      wrk(1:ibuf(5)*ibuf(6)) = reshape(regrid_list(regridID1)%src_frac, (/ibuf(5)*ibuf(6)/))
      !--- Set all cell fractions <= 1 to 0
      where( wrk(1:ibuf(5)*ibuf(6)) <= 1.0 ) wrk(1:ibuf(5)*ibuf(6)) = 0.0
      call putfld2(701,wrk,ibuf,maxx)

      !--- The difference in T63 cell fraction between T63 to ORCA1 and ORCA1 to T63
      ibuf(3) = transfer("DIFF", 1)
      wrk(1:ibuf(5)*ibuf(6)) = reshape(regrid_list(regridID1)%src_frac, (/ibuf(5)*ibuf(6)/)) &
                              -reshape(regrid_list(regridID2)%dst_frac, (/ibuf(5)*ibuf(6)/))
      call putfld2(701,wrk,ibuf,maxx)

      write(6,'(a,a4,1x,i10,1x,a4,1x,5i8)')"Created frac_land_mask_file_all"
    close(701)

    !--- Write another file containing only the T63 cell fraction
    ibuf(1:8) = 1
    ibuf(1) = transfer("GRID", 1)
    ibuf(3) = transfer("SRCF", 1)
    ibuf(7) = 0

    !--- The regrid operation T63 to ORCA1
    if ( frac_land_mask_add_olap ) then
      !--- Include the overlap longitude in the output file
      out_file = "t63_to_orca1_grid_cell_fraction_129x64"
      open(701, file=trim(out_file), form='unformatted')
      ibuf(5) = src_grid_dims(1) + 1
      ibuf(6) = src_grid_dims(2)
      if ( associated(cell_frac) ) deallocate(cell_frac)
      allocate( cell_frac(ibuf(5),ibuf(6)) )
      cell_frac(1:ibuf(5)-1,1:ibuf(6)) = regrid_list(regridID1)%src_frac(1:ibuf(5)-1,1:ibuf(6))
      cell_frac(ibuf(5),:) = cell_frac(1,:)
    else
      !--- Do not include the overlap longitude in the output file
      out_file = "t63_to_orca1_grid_cell_fraction_128x64"
      open(701, file=trim(out_file), form='unformatted')
      ibuf(5) = src_grid_dims(1)
      ibuf(6) = src_grid_dims(2)
      if ( associated(cell_frac) ) deallocate(cell_frac)
      allocate( cell_frac(ibuf(5),ibuf(6)) )
      cell_frac(1:ibuf(5),1:ibuf(6)) = regrid_list(regridID1)%src_frac(1:ibuf(5),1:ibuf(6))
    endif
    wrk(1:ibuf(5)*ibuf(6)) = reshape(cell_frac, (/ibuf(5)*ibuf(6)/))
    deallocate(cell_frac)
    !--- In the first version of this fractional land mask data, all cell fractions
    !--- that were greater than 1 were set to 1
    where( wrk(1:ibuf(5)*ibuf(6)) > 1.0 ) wrk(1:ibuf(5)*ibuf(6)) = 1.0
    call putfld2(701,wrk,ibuf,maxx)
    write(6,'(3a,a4,1x,i10,1x,a4,1x,5i8)')"Created ",trim(out_file)," containing ",ibuf(1:8)
    close(701)

    if ( .false. ) then

    !--- Define cpl_vinfo_t variables (internal to ccc_esmf)
    allocate(src_vinfo)
    src_vinfo%name     = "src_field"
    src_vinfo%grid     = trim(src_grid)
    src_vinfo%tag      = cpl_var_new_tag(5000)
    src_vinfo%size     = src_grid_dims(1)*src_grid_dims(2)
    src_vinfo%nlon     = src_grid_dims(1)  !--- Do not include overlap
    src_vinfo%nlat     = src_grid_dims(2)
    src_vinfo%olap     = 0
    src_vinfo%ncopy    = 1
    src_vinfo%freq     = 0
    src_vinfo%ccc_name = " SRC"
    src_vinfo%regrid%method   = trim(regrid_method)
    src_vinfo%regrid%norm_opt = trim(this_norm_opt)
    src_vinfo%regrid%use_src_mask   = use_src_mask
    !--- Add this variable defintion, overwriting any existing def with the same name
    call add_cpl_var(src_vinfo, exists=1, verbosity=cpl_verbosity)

    allocate(dst_vinfo)
    dst_vinfo%name     = "dst_field"
    dst_vinfo%grid     = trim(dst_grid)
    dst_vinfo%tag      = cpl_var_new_tag(5000)
    dst_vinfo%size     = dst_grid_dims(1)*dst_grid_dims(2)
    dst_vinfo%nlon     = dst_grid_dims(1)  !--- Do not include overlap
    dst_vinfo%nlat     = dst_grid_dims(2)
    dst_vinfo%olap     = 0
    dst_vinfo%ncopy    = 1
    dst_vinfo%freq     = 0
    dst_vinfo%ccc_name = " DST"
    dst_vinfo%regrid%method   = trim(regrid_method)
    dst_vinfo%regrid%norm_opt = trim(this_norm_opt)
    dst_vinfo%regrid%use_dst_mask   = use_dst_mask
    !--- Add this variable defintion, overwriting any existing def with the same name
    call add_cpl_var(dst_vinfo, exists=1, verbosity=cpl_verbosity)

    if ( associated(src_data)  ) deallocate(src_data)
    if ( associated(dst_data)  ) deallocate(dst_data)
    if ( associated(itmp_data) ) deallocate(itmp_data)

    allocate( src_data(src_grid_dims(1)*src_grid_dims(2)) )
    allocate( itmp_data(src_grid_dims(1)*src_grid_dims(2)) )
    src_data = 2.0
    itmp_data = reshape( src_grid_mask, (/src_grid_dims(1)*src_grid_dims(2)/) )
    where ( itmp_data == 0 ) src_data = 1.0

    !--- Make this a bilinear regrid operation
    dst_vinfo%regrid%method   = "bilinear"
    call add_cpl_var(dst_vinfo, exists=1, verbosity=cpl_verbosity)

    call regrid_Field(src_vinfo%name, src_data, dst_vinfo%name, dst_data, &
                      use_src_mask=.false., use_dst_mask=.true., verbosity=cpl_verbosity )

    !--- Reset the regrid method in dst_vinfo
    dst_vinfo%regrid%method   = trim(regrid_method)
    call add_cpl_var(dst_vinfo, exists=1, verbosity=cpl_verbosity)

    ibuf(1:8) = 1
    ibuf(1) = transfer("GRID", 1)
    ibuf(7) = 0
    open(701, file="frac_land_mask_file", form='unformatted')
      ibuf(3) = transfer("FRAC", 1)
      ibuf(5) = dst_grid_dims(1)
      ibuf(6) = dst_grid_dims(2)
      wrk(1:ibuf(5)*ibuf(6)) = dst_data(1:ibuf(5)*ibuf(6))
      call putfld2(701,wrk,ibuf,maxx)
      write(6,'(a,a4,1x,i10,1x,a4,1x,5i8)')"Wrote to frac_land_mask_file: ",ibuf(1:8)
    close(701)

    if ( associated(src_data)  ) deallocate(src_data)
    if ( associated(dst_data)  ) deallocate(dst_data)
    if ( associated(itmp_data) ) deallocate(itmp_data)

    endif

  end subroutine create_fractional_land_mask

  !====================================================================================
  !--- testing
  !====================================================================================
  subroutine test_grid()
    !--- Local
    real(kind=8), pointer :: src_data2d(:,:)
    real(kind=8), pointer :: dst_data2d(:,:)
    real(kind=8), pointer :: src_lon(:), src_lat(:), dst_lon(:), dst_lat(:)
    real(kind=8), pointer :: src_lon_bnds(:), src_lat_bnds(:), dst_lon_bnds(:), dst_lat_bnds(:)
    integer :: nx_src, ny_src, nx_dst, ny_dst, ix, iy, idx, member, k_test_func
    integer :: nx_src_frac, ny_src_frac, nx_dst_frac, ny_dst_frac
    logical :: use_src_frac, use_dst_frac, renorm_destarea
    integer :: curr_src_grid_id, curr_dst_grid_id, err2_regrid_id
    real(ESMF_KIND_R8),    pointer :: err1_data(:,:), err2_data(:,:)
    real(ESMF_KIND_R8),    pointer :: src_area(:,:), dst_area(:,:)
    integer(ESMF_KIND_I4), pointer :: src_mask(:,:), dst_mask(:,:)
    integer, pointer :: curr_src_mask(:,:), curr_dst_mask(:,:)
    real(ESMF_KIND_R8),    pointer :: src_frac(:,:), dst_frac(:,:)
    real(ESMF_KIND_R8) :: src_avg, dst_avg
    integer(ESMF_KIND_I), parameter ::  one=1
    integer(ESMF_KIND_I), parameter ::  two=2

    integer(kind=4) :: fid, rec_dim_id, rec_id
    integer(kind=4) :: xsrc_id, ysrc_id, xsrc_dim_id, ysrc_dim_id
    integer(kind=4) :: xdst_id, ydst_id, xdst_dim_id, ydst_dim_id
    integer(kind=4) :: xsrc_bnds_id, ysrc_bnds_id, xsrc_bnds_dim_id, ysrc_bnds_dim_id
    integer(kind=4) :: xdst_bnds_id, ydst_bnds_id, xdst_bnds_dim_id, ydst_bnds_dim_id
    integer(kind=4) :: src_data_id, dst_data_id, err1_data_id, err2_data_id
    integer(kind=4) :: src_mask_id, dst_mask_id
    integer(kind=4) :: src_area_id, dst_area_id
    integer(kind=4) :: src_frac_id, dst_frac_id

    integer(kind=4) :: descll_id, descal_id, description_id
    character(80) :: description(8)

    !--- The time associated with this variable
    real(kind=8) :: rec_val

    !--- The name of variable to be written
    character(32) :: var_name

    !--- The name of the output file
    character(128) :: file_out_name, strng1, strng2, strng3

    !--- Add a definition for the source grid (internal to ccc_esmf)
    call add_grid(id_src_grid, src_grid, &
                  grid_dims=src_grid_dims, &
                  grid_edges=src_grid_edges, &
                  grid_size=src_grid_size, &
                  cartesian=.true.)
    nx_src = src_grid_dims(1)
    ny_src = src_grid_dims(2)

    !--- Add a definition for the destination grid (internal to ccc_esmf)
    call add_grid(id_dst_grid, dst_grid, &
                  grid_dims=dst_grid_dims, &
                  grid_edges=dst_grid_edges, &
                  grid_size=dst_grid_size, &
                  cartesian=.true.)
    nx_dst = dst_grid_dims(1)
    ny_dst = dst_grid_dims(2)

    !--- Get the x and y center coordinate values on the src and dst grid
    call ESMF_GridGetCoord(grid_list(id_src_grid), coordDim=one, &
                           staggerloc=ESMF_STAGGERLOC_CENTER, &
                           farrayPtr=src_lon, rc=rc)
    lnum = __LINE__ ; call handle_ESMF_err(rc, &
        "Cannot retrieve src grid X values", line=lnum, method=method)

    call ESMF_GridGetCoord(grid_list(id_src_grid), coordDim=two, &
                           staggerloc=ESMF_STAGGERLOC_CENTER, &
                           farrayPtr=src_lat, rc=rc)
    lnum = __LINE__ ; call handle_ESMF_err(rc, &
        "Cannot retrieve src grid Y values", line=lnum, method=method)

    call ESMF_GridGetCoord(grid_list(id_dst_grid), coordDim=one, &
                           staggerloc=ESMF_STAGGERLOC_CENTER, &
                           farrayPtr=dst_lon, rc=rc)
    lnum = __LINE__ ; call handle_ESMF_err(rc, &
        "Cannot retrieve dst grid X values", line=lnum, method=method)

    call ESMF_GridGetCoord(grid_list(id_dst_grid), coordDim=two, &
                           staggerloc=ESMF_STAGGERLOC_CENTER, &
                           farrayPtr=dst_lat, rc=rc)
    lnum = __LINE__ ; call handle_ESMF_err(rc, &
        "Cannot retrieve dst grid Y values", line=lnum, method=method)

    if ( verbose > 1 ) then
      write(6,*)"src_lon: ",src_lon
      write(6,*)"src_lat: ",src_lat
      write(6,*)"dst_lon: ",dst_lon
      write(6,*)"dst_lat: ",dst_lat
    endif

    !--- Get the x and y corner coordinate values on the src and dst grid
    call ESMF_GridGetCoord(grid_list(id_src_grid), coordDim=one, &
                           staggerloc=ESMF_STAGGERLOC_CORNER, &
                           farrayPtr=src_lon_bnds, rc=rc)
    lnum = __LINE__ ; call handle_ESMF_err(rc, &
        "Cannot retrieve src grid X bounds values", line=lnum, method=method)

    call ESMF_GridGetCoord(grid_list(id_src_grid), coordDim=two, &
                           staggerloc=ESMF_STAGGERLOC_CORNER, &
                           farrayPtr=src_lat_bnds, rc=rc)
    lnum = __LINE__ ; call handle_ESMF_err(rc, &
        "Cannot retrieve src grid Y bounds values", line=lnum, method=method)

    call ESMF_GridGetCoord(grid_list(id_dst_grid), coordDim=one, &
                           staggerloc=ESMF_STAGGERLOC_CORNER, &
                           farrayPtr=dst_lon_bnds, rc=rc)
    lnum = __LINE__ ; call handle_ESMF_err(rc, &
        "Cannot retrieve dst grid X bounds values", line=lnum, method=method)

    call ESMF_GridGetCoord(grid_list(id_dst_grid), coordDim=two, &
                           staggerloc=ESMF_STAGGERLOC_CORNER, &
                           farrayPtr=dst_lat_bnds, rc=rc)
    lnum = __LINE__ ; call handle_ESMF_err(rc, &
        "Cannot retrieve dst grid Y bounds values", line=lnum, method=method)

    if ( verbose > 1 ) then
      write(6,*)"src_lon_bnds: ",src_lon_bnds
      write(6,*)"src_lat_bnds: ",src_lat_bnds
      write(6,*)"dst_lon_bnds: ",dst_lon_bnds
      write(6,*)"dst_lat_bnds: ",dst_lat_bnds
    endif

    !--- Retrieve a pointer to the grid area in the src grid
    call ESMF_GridGetItem(grid_list(id_src_grid), &
                          staggerloc=ESMF_STAGGERLOC_CENTER, &
                          itemflag=ESMF_GRIDITEM_AREA, &
                          farrayPtr=src_area, rc=rc)
    lnum = __LINE__ ; call handle_ESMF_err(rc, &
        "Cannot retrieve src grid area", line=lnum, method=method)

    !--- Retrieve a pointer to the grid area in the dst grid
    call ESMF_GridGetItem(grid_list(id_dst_grid), &
                          staggerloc=ESMF_STAGGERLOC_CENTER, &
                          itemflag=ESMF_GRIDITEM_AREA, &
                          farrayPtr=dst_area, rc=rc)
    lnum = __LINE__ ; call handle_ESMF_err(rc, &
        "Cannot retrieve dst grid area", line=lnum, method=method)

    !--- Retrieve a pointer to the grid mask in the src grid
    call ESMF_GridGetItem(grid_list(id_src_grid), &
                          staggerloc=ESMF_STAGGERLOC_CENTER, &
                          itemflag=ESMF_GRIDITEM_MASK, &
                          farrayPtr=src_mask, rc=rc)
    lnum = __LINE__ ; call handle_ESMF_err(rc, &
        "Cannot retrieve src grid mask", line=lnum, method=method)

    !--- Retrieve a pointer to the grid mask in the dst grid
    call ESMF_GridGetItem(grid_list(id_dst_grid), &
                          staggerloc=ESMF_STAGGERLOC_CENTER, &
                          itemflag=ESMF_GRIDITEM_MASK, &
                          farrayPtr=dst_mask, rc=rc)
    lnum = __LINE__ ; call handle_ESMF_err(rc, &
        "Cannot retrieve dst grid mask", line=lnum, method=method)

    !--- Determine which grid masks are to be used
    use_src_mask=.true.
    use_dst_mask=.true.

    !--- Determine the value in each mask that indicates that that cell
    !--- is not to be used in the remapping operation
    !--- As defined here, a cell mask value = 0 indicates that cell is not used
    if ( associated(src_mask_values) ) deallocate(src_mask_values)
    allocate( src_mask_values(1) )
    src_mask_values = 0
    if ( associated(dst_mask_values) ) deallocate(dst_mask_values)
    allocate( dst_mask_values(1) )
    dst_mask_values = 0

    write(6,*)"regrid: src_mask_values = ",src_mask_values
    write(6,*)"regrid: dst_mask_values = ",dst_mask_values

    !--- Allocate space for the source and destination data
    if ( associated(src_data)  ) deallocate(src_data)
    if ( associated(dst_data)  ) deallocate(dst_data)
    if ( associated(src_data2d)  ) deallocate(src_data2d)
    if ( associated(dst_data2d)  ) deallocate(dst_data2d)
    allocate( src_data(nx_src*ny_src) )
    allocate( dst_data(nx_dst*ny_dst) )
    allocate( src_data2d(nx_src,ny_src) )
    allocate( dst_data2d(nx_dst,ny_dst) )

    !--- Define cpl_vinfo_t variables (internal to ccc_esmf)
    allocate(src_vinfo)
    src_vinfo%name     = "src_field"
    src_vinfo%grid     = trim(src_grid)
    src_vinfo%tag      = cpl_var_new_tag(5000)
    src_vinfo%size     = src_grid_dims(1)*src_grid_dims(2)
    src_vinfo%nlon     = src_grid_dims(1)  !--- Do not include overlap
    src_vinfo%nlat     = src_grid_dims(2)
    src_vinfo%olap     = 0
    src_vinfo%ncopy    = 1
    src_vinfo%freq     = 0
    src_vinfo%ccc_name = " SRC"
    src_vinfo%regrid%method   = trim(regrid_method)
    src_vinfo%regrid%norm_opt = trim(this_norm_opt)
    src_vinfo%regrid%use_src_mask   = use_src_mask
    !--- Add this variable defintion, overwriting any existing def with the same name
    call add_cpl_var(src_vinfo, exists=1, verbosity=cpl_verbosity)

    allocate(dst_vinfo)
    dst_vinfo%name     = "dst_field"
    dst_vinfo%grid     = trim(dst_grid)
    dst_vinfo%tag      = cpl_var_new_tag(5000)
    dst_vinfo%size     = dst_grid_dims(1)*dst_grid_dims(2)
    dst_vinfo%nlon     = dst_grid_dims(1)  !--- Do not include overlap
    dst_vinfo%nlat     = dst_grid_dims(2)
    dst_vinfo%olap     = 0
    dst_vinfo%ncopy    = 1
    dst_vinfo%freq     = 0
    dst_vinfo%ccc_name = " DST"
    dst_vinfo%regrid%method   = trim(regrid_method)
    dst_vinfo%regrid%norm_opt = trim(this_norm_opt)
    dst_vinfo%regrid%use_dst_mask   = use_dst_mask
    !--- Add this variable defintion, overwriting any existing def with the same name
    call add_cpl_var(dst_vinfo, exists=1, verbosity=cpl_verbosity)

    !--- Assign source data values
    if ( nx_src == 3 .and. ny_src == 3 ) then
      k_test_func = 5
    else if ( nx_src == 5 .and. ny_src == 5 ) then
      k_test_func = 6
    else if ( nx_src == 6 .and. ny_src == 6 .and. interp_mask ) then
      k_test_func = 7
    else if ( nx_src == 6 .and. ny_src == 6 .and. interp_sicn ) then
      k_test_func = 8
    else
      k_test_func = 2
    endif
    do ix=1,nx_src
      do iy=1,ny_src
        src_data2d(ix,iy) = test_function( k_test_func, src_lon(ix), src_lat(iy) )
      enddo
    enddo
    src_data = reshape(src_data2d, (/nx_src*ny_src/))

    !--- Define the output file name
    strng1 = " "
    if ( src_grid(1:10) .eq. "grid_desc_" ) then
      strng1 = trim(src_grid(11:))
    else
      strng1 = trim(src_grid)
    endif
    if ( strng1(1:4) .eq. "test" ) then
      strng1 = trim(strng1(5:))
    endif
    ix = len_trim(strng1)
    if ( strng1(ix-2:ix) .eq. ".nc" ) then
      strng1 = strng1(1:ix-3)
    endif

    strng2 = " "
    if ( dst_grid(1:10) .eq. "grid_desc_" ) then
      strng2 = trim(dst_grid(11:))
    else
      strng2 = trim(dst_grid)
    endif
    if ( strng2(1:4) .eq. "test" ) then
      strng2 = trim(strng2(5:))
    endif
    ix = len_trim(strng2)
    if ( strng2(ix-2:ix) .eq. ".nc" ) then
      strng2 = strng2(1:ix-3)
    endif

    strng3 = " "
    write(strng3,'(a,i2.2)')"func",k_test_func

    file_out_name = " "
    file_out_name = "regrid_"//trim(strng3)//"_"//trim(strng1)//"_to_"//trim(strng2)//".nc"

    !--- Create a netcdf file to contain the test data
    call ncdf_open(fid, file_out_name)

    !--- Add coordinate variables
    call ncdf_add_coord(fid, xsrc_id, xsrc_dim_id, "xsrc", vals=src_lon)
    call ncdf_add_coord(fid, ysrc_id, ysrc_dim_id, "ysrc", vals=src_lat)
    call ncdf_add_coord(fid, xdst_id, xdst_dim_id, "xdst", vals=dst_lon)
    call ncdf_add_coord(fid, ydst_id, ydst_dim_id, "ydst", vals=dst_lat)

    !--- Add coordinate bounds
    call ncdf_add_coord(fid, xsrc_bnds_id, xsrc_bnds_dim_id, "xsrc_bnds", vals=src_lon_bnds)
    call ncdf_add_coord(fid, ysrc_bnds_id, ysrc_bnds_dim_id, "ysrc_bnds", vals=src_lat_bnds)
    call ncdf_add_coord(fid, xdst_bnds_id, xdst_bnds_dim_id, "xdst_bnds", vals=dst_lon_bnds)
    call ncdf_add_coord(fid, ydst_bnds_id, ydst_bnds_dim_id, "ydst_bnds", vals=dst_lat_bnds)

    !--- Define a record dimension named "member"
    !--- NOTE: Apparently the record dimension cannot be the first thing defined in the file
    call ncdf_add_dim(fid, rec_id, "member", record_dim=.true.)

    !--- Dimensions not associated with a variable must be
    !--- defined after the record dimension is defined

    !--- Add other variable definitions
    call ncdf_add_var(fid, src_data_id, "src_data", (/xsrc_id,ysrc_id,rec_id/))
    call ncdf_add_att(fid, src_data_id, "long_name", "Source data")

    call ncdf_add_var(fid, dst_data_id, "dst_data", (/xdst_id,ydst_id,rec_id/))
    call ncdf_add_att(fid, dst_data_id, "long_name", "Interpolated data")

    call ncdf_add_var(fid, err1_data_id, "err1_data", (/xdst_id,ydst_id,rec_id/))
    call ncdf_add_att(fid, err1_data_id, "long_name", "Error in interpolated data")

    call ncdf_add_var(fid, err2_data_id, "err2_data", (/xsrc_id,ysrc_id,rec_id/))
    call ncdf_add_att(fid, err2_data_id, "long_name", "Error in re-interpolated data")

    call ncdf_add_var(fid, src_mask_id, "src_mask", (/xsrc_id,ysrc_id,rec_id/), xtype=NF90_int)
    call ncdf_add_att(fid, src_mask_id, "long_name", "Source mask")
    call ncdf_write_var(fid, src_mask_id, vals=src_mask)

    call ncdf_add_var(fid, dst_mask_id, "dst_mask", (/xdst_id,ydst_id,rec_id/), xtype=NF90_int)
    call ncdf_add_att(fid, dst_mask_id, "long_name", "Destination mask")
    call ncdf_write_var(fid, dst_mask_id, vals=dst_mask)

    call ncdf_add_var(fid, src_frac_id, "src_frac", (/xsrc_id,ysrc_id,rec_id/))
    call ncdf_add_att(fid, src_frac_id, "long_name", "Source fraction")
    call ncdf_add_att(fid, src_frac_id, "comment", &
         "The fraction of each source cell participating in the remap")
    call ncdf_add_att(fid, src_frac_id, "caveat", &
         "src_frac is only defined for a conservative remap")

    call ncdf_add_var(fid, dst_frac_id, "dst_frac", (/xdst_id,ydst_id,rec_id/))
    call ncdf_add_att(fid, dst_frac_id, "long_name", "Destination fraction")
    call ncdf_add_att(fid, dst_frac_id, "comment", &
         "The fraction of each destination cell participating in the remap")
    call ncdf_add_att(fid, dst_frac_id, "caveat", &
         "dst_frac is only defined for a conservative remap")

    call ncdf_add_var(fid, src_area_id, "src_area", (/xsrc_id,ysrc_id/), vals=src_area)
    call ncdf_add_att(fid, src_area_id, "long_name", "Source area")

    call ncdf_add_var(fid, dst_area_id, "dst_area", (/xdst_id,ydst_id/), vals=dst_area)
    call ncdf_add_att(fid, dst_area_id, "long_name", "Destination area")

    !--- This is an example of how to define and assign a 1D character array in a netcdf file
    !--- The first (fastest changing) dimension must always be the length of a single element
    !--- in the character array. The second dimension will be the length of the array.
    !--- If the variable is to contain the record dimension then it must be the
    !--- last (slowest varying) dimension

    !--- Define a character array to hold a description of each test
    call ncdf_add_dim(fid, descll_id, "desc_ll", len(description(1)))
    call ncdf_add_dim(fid, descal_id, "desc_al", size(description))
    call ncdf_add_var(fid, description_id, "description", (/descll_id,descal_id,rec_id/), xtype=NF90_char)
    call ncdf_add_att(fid, description_id, "long_name", "Test descriptions")

    !--- Write global meta data
    call ncdf_add_att(fid, NF90_GLOBAL, "title", "ESMF Interpolation Tests")

    select case (k_test_func)
      case (1)
        !--- A constant value of one
        call ncdf_add_att(fid, NF90_GLOBAL, "test_function", &
             "Constant value of 1")

      case (2)
        !--- Quadratic in x and y, constant on boundaries
        call ncdf_add_att(fid, NF90_GLOBAL, "test_function", &
             "1 + 0.5*(x0*(x-x1)*(x2-x) + y0*(y-y1)*(y2-y))")
        call ncdf_add_att(fid, NF90_GLOBAL, "test_function_x1_x2", (/test_func_xmin,test_func_xmax/))
        call ncdf_add_att(fid, NF90_GLOBAL, "test_function_y1_y2", (/test_func_ymin,test_func_ymax/))
        call ncdf_add_att(fid, NF90_GLOBAL, "test_function_x0", "4/(x2-x1)**2")
        call ncdf_add_att(fid, NF90_GLOBAL, "test_function_y0", "4/(y2-y1)**2")

      case (3)
        !--- Bimodal trig function
        call ncdf_add_att(fid, NF90_GLOBAL, "test_function", &
             "1 + cos(x0*(x-x1)*(x2-x)*pi)*cos(y0*(y-y1)*(y2-y)*pi)")
        call ncdf_add_att(fid, NF90_GLOBAL, "test_function_x1_x2", (/test_func_xmin,test_func_xmax/))
        call ncdf_add_att(fid, NF90_GLOBAL, "test_function_y1_y2", (/test_func_ymin,test_func_ymax/))
        call ncdf_add_att(fid, NF90_GLOBAL, "test_function_x0", "4/(x2-x1)**2")
        call ncdf_add_att(fid, NF90_GLOBAL, "test_function_y0", "4/(y2-y1)**2")

      case (4)
        !--- Higher frequency trig function
        call ncdf_add_att(fid, NF90_GLOBAL, "test_function", &
             "1 + cos(x0*(x-x1)*(x2-x)*5*pi)*cos(y0*(y-y1)*(y2-y)*5*pi)")
        call ncdf_add_att(fid, NF90_GLOBAL, "test_function_x1_x2", (/test_func_xmin,test_func_xmax/))
        call ncdf_add_att(fid, NF90_GLOBAL, "test_function_y1_y2", (/test_func_ymin,test_func_ymax/))
        call ncdf_add_att(fid, NF90_GLOBAL, "test_function_x0", "4/(x2-x1)**2")
        call ncdf_add_att(fid, NF90_GLOBAL, "test_function_y0", "4/(y2-y1)**2")

      case (5)
         !--- Checker board pattern on a 3x3 grid
        call ncdf_add_att(fid, NF90_GLOBAL, "test_function", &
             "Checker board pattern (1/10) on a 3x3 grid")

      case (6)
         !--- Checker board pattern on a 5x5 grid
        call ncdf_add_att(fid, NF90_GLOBAL, "test_function", &
             "Checker board pattern (1/10) on a 5x5 grid")

      case (7)
         !--- Example of a land Mask on a 6x6 grid
        call ncdf_add_att(fid, NF90_GLOBAL, "test_function", &
             "Example of a land Mask on a 6x6 grid")

      case (8)
         !--- Example of SICN on a 6x6 grid
        call ncdf_add_att(fid, NF90_GLOBAL, "test_function", &
             "Example of SICN on a 6x6 grid")

    end select

    member=0

    if ( associated(curr_src_mask) ) deallocate(curr_src_mask)
    allocate( curr_src_mask(nx_src,ny_src) )
    curr_src_mask = src_mask
    curr_src_grid_id = id_src_grid
    if ( nx_src == 6 .and. ny_src == 6 .and. k_test_func /= 7 ) then
      curr_src_mask(1:6,6) = (/ 1, 1, 1, 1, 1, 1 /)
      curr_src_mask(1:6,5) = (/ 0, 0, 0, 0, 1, 1 /)
      curr_src_mask(1:6,4) = (/ 1, 0, 0, 1, 1, 1 /)
      curr_src_mask(1:6,3) = (/ 1, 1, 1, 1, 1, 1 /)
      curr_src_mask(1:6,2) = (/ 1, 1, 1, 1, 0, 0 /)
      curr_src_mask(1:6,1) = (/ 1, 1, 1, 1, 0, 0 /)
      call add_grid(curr_src_grid_id, src_grid, imask=curr_src_mask, cartesian=.true.)
    endif

    if ( associated(curr_dst_mask) ) deallocate(curr_dst_mask)
    allocate( curr_dst_mask(nx_dst,ny_dst) )
    curr_dst_mask = dst_mask
    curr_dst_grid_id = id_dst_grid
    if ( nx_dst == 6 .and. ny_dst == 6 ) then
      curr_dst_mask(1:6,6) = (/ 1, 1, 1, 1, 1, 1 /)
      curr_dst_mask(1:6,5) = (/ 0, 0, 0, 0, 1, 1 /)
      curr_dst_mask(1:6,4) = (/ 1, 0, 0, 1, 1, 1 /)
      curr_dst_mask(1:6,3) = (/ 1, 1, 1, 1, 1, 1 /)
      curr_dst_mask(1:6,2) = (/ 1, 1, 1, 1, 0, 0 /)
      curr_dst_mask(1:6,1) = (/ 1, 1, 1, 1, 0, 0 /)
      call add_grid(curr_dst_grid_id, dst_grid, imask=curr_dst_mask, cartesian=.true.)
    endif


    do idx=1,10

      !--- Make test specific changes
      description(:) = " "
      select case (idx)
        case (1)
          member = member + 1
          regrid_method = "conservative"
          this_norm_opt = "fracarea"
          renorm_destarea = .true.
          use_src_mask = .true.
          use_dst_mask = .true.

          description(1) = "method = conservative"
          description(2) = "Norm type = fracarea"
          strng = " "
          write(strng,'(a,l1)')"Renormalize destarea = ",renorm_destarea
          description(3) = trim(strng)

        case (2)
          member = member + 1
          regrid_method = "conservative"
          this_norm_opt = "destarea"
          renorm_destarea = .true.
          use_src_mask = .true.
          use_dst_mask = .true.

          description(1) = "method = conservative"
          description(2) = "Norm type = destarea"
          strng = " "
          write(strng,'(a,l1)')"Renormalize destarea = ",renorm_destarea
          description(3) = trim(strng)

        case (3)
          member = member + 1
          regrid_method = "conservative"
          this_norm_opt = "destarea"
          renorm_destarea = .false.
          use_src_mask = .true.
          use_dst_mask = .true.

          description(1) = "method = conservative"
          description(2) = "Norm type = destarea"
          strng = " "
          write(strng,'(a,l1)')"Renormalize destarea = ",renorm_destarea
          description(3) = trim(strng)

        case (104)
          member = member + 1
          regrid_method = "conservative"
          this_norm_opt = "fracarea"
          renorm_destarea = .true.
          use_src_mask = .true.
          use_dst_mask = .true.

          !--- Change the grid mask and add a new definition for the source grid
          if ( associated(curr_src_mask) ) deallocate(curr_src_mask)
          allocate( curr_src_mask(nx_src,ny_src) )
          curr_src_mask = src_mask
          curr_src_mask(1,1) = 0
          call add_grid(curr_src_grid_id, src_grid, imask=curr_src_mask, cartesian=.true.)

          description(1) = "method = conservative"
          description(2) = "Norm type = fracarea"
          strng = " "
          write(strng,'(a,l1)')"Renormalize destarea = ",renorm_destarea
          description(3) = trim(strng)

        case (105)
          member = member + 1
          regrid_method = "conservative"
          this_norm_opt = "fracarea"
          renorm_destarea = .true.
          use_src_mask = .true.
          use_dst_mask = .true.

          !--- Reset the src mask to its original value
          !--- curr_src_mask = src_mask
          !--- call add_grid(curr_src_grid_id, src_grid, imask=curr_src_mask, cartesian=.true.)

          !--- Change the grid mask and add a new definition for the destination grid
          if ( associated(curr_dst_mask) ) deallocate(curr_dst_mask)
          allocate( curr_dst_mask(nx_dst,ny_dst) )
          curr_dst_mask = 1
          curr_dst_mask(1:6,6) = (/ 1, 1, 1, 1, 1, 1 /)
          curr_dst_mask(1:6,5) = (/ 0, 0, 0, 0, 1, 1 /)
          curr_dst_mask(1:6,4) = (/ 1, 0, 0, 1, 1, 1 /)
          curr_dst_mask(1:6,3) = (/ 1, 1, 1, 1, 1, 1 /)
          curr_dst_mask(1:6,2) = (/ 1, 1, 1, 1, 0, 0 /)
          curr_dst_mask(1:6,1) = (/ 1, 1, 1, 1, 0, 0 /)
          call add_grid(curr_dst_grid_id, dst_grid, imask=curr_dst_mask, cartesian=.true.)

          description(1) = "method = conservative"
          description(2) = "Norm type = fracarea"
          strng = " "
          write(strng,'(a,l1)')"Renormalize destarea = ",renorm_destarea
          description(3) = trim(strng)

        case (6)
          member = member + 1
          regrid_method = "bilinear"
          this_norm_opt = "destarea"
          renorm_destarea = .true.
          use_src_mask = .true.
          use_dst_mask = .true.

          !--- Reset the dst mask to its original value
          curr_dst_mask = dst_mask
          call add_grid(curr_dst_grid_id, dst_grid, imask=curr_dst_mask, cartesian=.true.)

          description(1) = "method = bilinear"
          description(2) = "Norm type = destarea"
          strng = " "
          write(strng,'(a,l1)')"Renormalize destarea = ",renorm_destarea
          description(3) = trim(strng)

        case (7)
          member = member + 1
          regrid_method = "patch"
          this_norm_opt = "destarea"
          renorm_destarea = .true.
          use_src_mask = .true.
          use_dst_mask = .true.

          description(1) = "method = patch"
          description(2) = "Norm type = destarea"
          strng = " "
          write(strng,'(a,l1)')"Renormalize destarea = ",renorm_destarea
          description(3) = trim(strng)

        case (8)
          member = member + 1
          regrid_method = "nearest_stod"
          this_norm_opt = "destarea"
          renorm_destarea = .true.
          use_src_mask = .true.
          use_dst_mask = .true.

          description(1) = "method = nearest_stod"
          description(2) = "Norm type = destarea"
          strng = " "
          write(strng,'(a,l1)')"Renormalize destarea = ",renorm_destarea
          description(3) = trim(strng)

        case (9)
          member = member + 1
          regrid_method = "nearest_dtos"
          this_norm_opt = "destarea"
          renorm_destarea = .true.
          use_src_mask = .true.
          use_dst_mask = .true.

          description(1) = "method = nearest_dtos"
          description(2) = "Norm type = destarea"
          strng = " "
          write(strng,'(a,l1)')"Renormalize destarea = ",renorm_destarea
          description(3) = trim(strng)

        case default
          cycle
      end select

      write(6,*)"regrid: member=",member,"  regrid_method=",trim(regrid_method), &
                "  norm_type=",trim(this_norm_opt),"  renormalize_destarea=",renorm_destarea

      !--- Interpolate
      !--- Weights will be calculated if this regrid operation has not yet been seen
      call regrid_Field(src_vinfo%name, src_data, dst_vinfo%name, dst_data, regridID=regrid_id, &
                        src_grid_id=curr_src_grid_id, dst_grid_id=curr_dst_grid_id, &
                        method=regrid_method, norm_type=this_norm_opt, line_type="cartesian", &
                        use_src_mask=use_src_mask, use_dst_mask=use_dst_mask, &
                        src_mask_values=src_mask_values, dst_mask_values=dst_mask_values, &
                        missing_value=0.0_8, renormalize_destarea=renorm_destarea, verbosity=cpl_verbosity )

      !--- Reformat destination data as a 2D array
      dst_data2d = reshape(dst_data, (/nx_dst,ny_dst/))

      !--- Define an array containing the interpolation error
      !--- determined by comparison with the known function
      if ( associated(err1_data) ) deallocate(err1_data)
      allocate( err1_data(nx_dst,ny_dst) )
      do ix=1,nx_dst
        do iy=1,ny_dst
          err1_data(ix,iy) = test_function( k_test_func, dst_lon(ix), dst_lat(iy) ) - dst_data2d(ix,iy)
        enddo
      enddo

      !--- All masked cells will have zero error
      err1_data = err1_data * curr_dst_mask

      !--- Re-interpolate back onto the source grid and put the result into err2_data
      call regrid_Field(dst_vinfo%name, dst_data, src_vinfo%name, src_data, regridID=err2_regrid_id, &
                        src_grid_id=curr_dst_grid_id, dst_grid_id=curr_src_grid_id, &
                        method=regrid_method, norm_type=this_norm_opt, line_type="cartesian", &
                        use_src_mask=use_dst_mask, use_dst_mask=use_src_mask, &
                        src_mask_values=dst_mask_values, dst_mask_values=src_mask_values, &
                        missing_value=0.0_8, renormalize_destarea=renorm_destarea, verbosity=cpl_verbosity )

      !--- Reformat the resulting data as a 2D array
      if ( associated(err2_data) ) deallocate(err2_data)
      allocate( err2_data(nx_src,ny_src) )
      err2_data = reshape(src_data, (/nx_src,ny_src/))

      !--- All masked cells will have zero error
      err2_data = err2_data * curr_src_mask

      !--- Put the re-interpolation error into err2_data, defined as the difference
      !--- between the re-interpolated data and the original source data
write(6,*)"regrid:                src_data = ",src_data2d
write(6,*)"regrid: reinterpolated src_data = ",err2_data
      err2_data = src_data2d - err2_data

      !--- Get src_frac and dst_frac from the regrid list create by the call to regrid_field
      if ( associated(regrid_list(regrid_id)%src_frac) ) then
        nx_src_frac = size(regrid_list(regrid_id)%src_frac, dim=1)
        ny_src_frac = size(regrid_list(regrid_id)%src_frac, dim=2)
        if ( associated(src_frac) ) deallocate(src_frac)
        allocate( src_frac(nx_src_frac, ny_src_frac) )
        src_frac = regrid_list(regrid_id)%src_frac
        if ( nx_src_frac == nx_src .and. ny_src_frac == ny_src ) then
          use_src_frac = .true.
        else
          use_src_frac = .false.
          write(6,*)"shape of src_frac differs from shape of src_data."
          write(6,*)"    shape(src_frac) = ",shape(src_frac)
          write(6,*)"    shape(src_data) = ",shape(src_data2d)
        endif
      else
        write(6,*)"regrid: src_frac is not available."
        use_src_frac = .false.
      endif

      if ( associated(regrid_list(regrid_id)%dst_frac) ) then
        nx_dst_frac = size(regrid_list(regrid_id)%dst_frac, dim=1)
        ny_dst_frac = size(regrid_list(regrid_id)%dst_frac, dim=2)
        if ( associated(dst_frac) ) deallocate(dst_frac)
        allocate( dst_frac(nx_dst_frac, ny_dst_frac) )
        dst_frac = regrid_list(regrid_id)%dst_frac
        if ( nx_dst_frac == nx_dst .and. ny_dst_frac == ny_dst ) then
          use_dst_frac = .true.
        else
          use_dst_frac = .false.
          write(6,*)"shape of dst_frac differs from shape of dst_data."
          write(6,*)"    shape(dst_frac) = ",shape(dst_frac)
          write(6,*)"    shape(dst_data) = ",shape(dst_data2d)
        endif
      else
        write(6,*)"regrid: dst_frac is not available."
        use_dst_frac = .false.
      endif

      if ( trim(adjustl(regrid_method)) .ne. "conservative" ) then
        !--- src_frac and dst_frac are not defined
        use_src_frac = .false.
        use_dst_frac = .false.
      endif

      !--- This is the average over non-masked grid cells
      if ( use_src_frac ) then
        src_avg = sum(src_area*src_frac*src_data2d*curr_src_mask)
      else
        src_avg = sum(src_area*src_data2d*curr_src_mask)
      endif
      if ( use_dst_frac ) then
        dst_avg = sum(dst_area*dst_frac*dst_data2d*curr_dst_mask)
      else
        dst_avg = sum(dst_area*dst_data2d*curr_dst_mask)
      endif
      write(6,*)member," src_avg = ",src_avg
      write(6,*)member," dst_avg = ",dst_avg

      !--- Assign certain description lines
      strng = " "
      if ( curr_src_grid_id /= id_src_grid ) then
        !--- This grid mask has been modified from the original
        write(strng,'(a,i2,3a)')"src Grid ID = ",curr_src_grid_id, &
                                "  name = ",trim(regrid_list(regrid_id)%src_grid_name), &
                                "  ..new mask"
      else
        write(strng,'(a,i2,2a)')"src Grid ID = ",curr_src_grid_id, &
                                "  name = ",trim(regrid_list(regrid_id)%src_grid_name)
      endif
      description(4) = trim(strng)

      if ( curr_dst_grid_id /= id_dst_grid ) then
        !--- This grid mask has been modified from the original
        write(strng,'(a,i2,3a)')"dst Grid ID = ",curr_dst_grid_id, &
                                "  name = ",trim(regrid_list(regrid_id)%dst_grid_name), &
                                "  ..new mask"
      else
        write(strng,'(a,i2,2a)')"dst Grid ID = ",curr_dst_grid_id, &
                                "  name = ",trim(regrid_list(regrid_id)%dst_grid_name)
      endif
      description(5) = trim(strng)

      write(strng,'(a,f16.10)')"src Global avg = ",src_avg
      description(6) = trim(strng)
      write(strng,'(a,f16.10)')"dst Global avg = ",dst_avg
      description(7) = trim(strng)

      !--- Add a visual seperator for the last line of each description
      strng = " "
      write(strng,'(a,i2)')"------ END member ",member
      description(8) = trim(strng)

      if ( verbose > 1 ) then
        write(6,*)"src_data: "
        do iy=ny_src,1,-1
          write(6,'(20g18.8)')src_data2d(1:nx_src,iy)
        enddo

        write(6,*)"dst_data: "
        do iy=ny_dst,1,-1
          write(6,'(20g18.8)')dst_data2d(1:nx_dst,iy)
        enddo
      endif

      !--- Write the current description
      call ncdf_write_var(fid, description_id, vals=description, nt=member)

      !--- Write fields
      call ncdf_write_var(fid, src_data_id, vals=src_data2d, nt=member)
      call ncdf_write_var(fid, dst_data_id, vals=dst_data2d, nt=member)

      call ncdf_write_var(fid, err1_data_id, vals=err1_data, nt=member)
      call ncdf_write_var(fid, err2_data_id, vals=err2_data, nt=member)

      call ncdf_write_var(fid, src_mask_id, vals=curr_src_mask, nt=member)
      call ncdf_write_var(fid, dst_mask_id, vals=curr_dst_mask, nt=member)

      if ( use_src_frac ) then
        call ncdf_write_var(fid, src_frac_id, vals=src_frac, nt=member)
      endif
      if ( use_dst_frac ) then
        call ncdf_write_var(fid, dst_frac_id, vals=dst_frac, nt=member)
      endif

    enddo

    !--- Close the netcdf file
    call ncdf_close(fid)

  end subroutine test_grid

  function test_function(kfunc, x, y) result(val)
    integer :: kfunc
    real(8) :: x, y
    real(8) :: val

    !--- Local
    real(8) :: xmin, xmax, ymin, ymax
    real(8) :: xfact, yfact, xn, yn
    real(8) :: x1, x2, y1, y2
    real(8), allocatable :: xb(:), yb(:), fld(:,:)
    real(8) :: pi = 3.141592653589793238_8
    integer :: verbose = 0
    integer :: indx, ix, iy

    xmin = test_func_xmin
    xmax = test_func_xmax
    ymin = test_func_ymin
    ymax = test_func_ymax

    !--- xfact is defined such that xfact*(x-xmin)*(xmax-x) will
    !--- have a maximum value of 1 in the range xmin..xmax
    xfact = 4.0_8/(xmax-xmin)**2

    !--- yfact is defined such that yfact*(y-ymin)*(ymax-y) will
    !--- have a maximum value of 1 in the range ymin..ymax
    yfact = 4.0_8/(ymax-ymin)**2

    select case (kfunc)
      case (1)
        !--- Return a constant value of one
        val = 1.0_8

      case (2)
        !--- Return a 2d quadratic function, constant on all boundaries
        val = 1.0_8 + 0.5_8 * ( ( xfact*(x-xmin)*(xmax-x) ) + &
                                ( yfact*(y-ymin)*(ymax-y) ) )

      case (3)
        !--- Return a 2d trig function (cos*cos) bimodal in x and y
        xn = 1.0_8
        yn = 1.0_8
        val = 1.0_8 + cos( xfact*(x-xmin)*(xmax-x)*xn*pi ) * &
                      cos( yfact*(y-ymin)*(ymax-y)*yn*pi )

      case (4)
        !--- Return a 2d trig function (cos*cos) higher frequency
        xn = 5.0_8
        yn = 5.0_8
        val = 1.0_8 + cos( xfact*(x-xmin)*(xmax-x)*xn*pi ) * &
                      cos( yfact*(y-ymin)*(ymax-y)*yn*pi )

      case (5)
        !--- Return a specific set of values on a 3x3 grid
        !--- Define the x and y cell boundaries
        if ( allocated(xb) ) deallocate(xb)
        allocate( xb(4) )
        if ( allocated(yb) ) deallocate(yb)
        allocate( yb(4) )
        xb(1:4) = (/ 0.0_8, 2.0_8, 4.0_8, 6.0_8 /)
        yb(1:4) = (/ 0.0_8, 2.0_8, 4.0_8, 6.0_8 /)

        !--- Define the x and y cell values
        if ( allocated(fld) ) deallocate(fld)
        allocate( fld(3,3) )
        fld(:,3) = (/  1.0_8, 10.0_8,  1.0_8 /)
        fld(:,2) = (/ 10.0_8,  1.0_8, 10.0_8 /)
        fld(:,1) = (/  1.0_8, 10.0_8,  1.0_8 /)
        ix = 0
        iy = 0
        do idx1=1,size(xb)-1
          if ( x >= xb(idx1) .and. x <=  xb(idx1+1) ) ix = idx1
        enddo
        do idx1=1,size(yb)-1
          if ( y >= yb(idx1) .and. y <=  yb(idx1+1) ) iy = idx1
        enddo
        if ( ix < 1 .or. ix > size(fld,dim=1) .or. iy < 1 .or. iy > size(fld,dim=2) ) then
          write(6,*)"test_function: kfunc=5 ix or iy are out of bounds."
          write(6,*)"  ix=",ix,"  iy=",iy
          call xit("test_function",-1)
        endif

        val = fld(ix,iy)

        deallocate( fld, xb, yb )

        if ( verbose > -1 ) then
          write(6,*)"test_function: x=",x,"  y=",y,"  ix=",ix,"  iy=",iy,"  val=",val
        endif

      case (6)
        !--- Return a specific set of values on a 5x5 grid
        !--- Define the x and y cell boundaries
        if ( allocated(xb) ) deallocate(xb)
        allocate(xb(6))
        if ( allocated(yb) ) deallocate(yb)
        allocate(yb(6))
        xb(1:6) = (/ 0.0_8, 1.2_8, 2.4_8, 3.6_8, 4.8_8, 6.0_8 /)
        yb(1:6) = (/ 0.0_8, 1.2_8, 2.4_8, 3.6_8, 4.8_8, 6.0_8 /)

        !--- Define the x and y cell values
        if ( allocated(fld) ) deallocate(fld)
        allocate( fld(5,5) )
        fld(:,5) = (/  1.0_8, 10.0_8,  1.0_8, 10.0_8,  1.0_8 /)
        fld(:,4) = (/ 10.0_8,  1.0_8, 10.0_8,  1.0_8, 10.0_8 /)
        fld(:,3) = (/  1.0_8, 10.0_8,  1.0_8, 10.0_8,  1.0_8 /)
        fld(:,2) = (/ 10.0_8,  1.0_8, 10.0_8,  1.0_8, 10.0_8 /)
        fld(:,1) = (/  1.0_8, 10.0_8,  1.0_8, 10.0_8,  1.0_8 /)
        ix = 0
        iy = 0
        do idx1=1,size(xb)-1
          if ( x >= xb(idx1) .and. x <=  xb(idx1+1) ) ix = idx1
        enddo
        do idx1=1,size(yb)-1
          if ( y >= yb(idx1) .and. y <=  yb(idx1+1) ) iy = idx1
        enddo
        if ( ix < 1 .or. ix > size(fld,dim=1) .or. iy < 1 .or. iy > size(fld,dim=2) ) then
          write(6,*)"test_function: kfunc=5 ix or iy are out of bounds."
          write(6,*)"  ix=",ix,"  iy=",iy
          call xit("test_function",-1)
        endif

        val = fld(ix,iy)

        deallocate( fld, xb, yb )

        if ( verbose > -1 ) then
          write(6,*)"test_function: x=",x,"  y=",y,"  ix=",ix,"  iy=",iy,"  val=",val
        endif

      case (7)
        !--- Return a specific set of values on a 6x6 grid
        !--- Define the x and y cell boundaries
        if ( allocated(xb) ) deallocate(xb)
        allocate(xb(7))
        if ( allocated(yb) ) deallocate(yb)
        allocate(yb(7))
        xb(1:7) = (/ 0.0_8, 1.0_8, 2.0_8, 3.0_8, 4.0_8, 5.0_8, 6.0_8 /)
        yb(1:7) = (/ 0.0_8, 1.0_8, 2.0_8, 3.0_8, 4.0_8, 5.0_8, 6.0_8 /)

        !--- Define the x and y cell values
        if ( allocated(fld) ) deallocate(fld)
        allocate( fld(6,6) )

        !--- This is an example of a land mask
        fld(:,6) = (/ 1.0_8, 1.0_8, 1.0_8, 1.0_8, 1.0_8, 1.0_8 /)
        fld(:,5) = (/ 0.0_8, 0.0_8, 0.0_8, 0.0_8, 1.0_8, 1.0_8 /)
        fld(:,4) = (/ 1.0_8, 0.0_8, 0.0_8, 1.0_8, 1.0_8, 1.0_8 /)
        fld(:,3) = (/ 1.0_8, 1.0_8, 1.0_8, 1.0_8, 1.0_8, 1.0_8 /)
        fld(:,2) = (/ 1.0_8, 1.0_8, 1.0_8, 1.0_8, 0.0_8, 0.0_8 /)
        fld(:,1) = (/ 1.0_8, 1.0_8, 1.0_8, 1.0_8, 0.0_8, 0.0_8 /)

        ix = 0
        iy = 0
        do idx1=1,size(xb)-1
          if ( x >= xb(idx1) .and. x <=  xb(idx1+1) ) ix = idx1
        enddo
        do idx1=1,size(yb)-1
          if ( y >= yb(idx1) .and. y <=  yb(idx1+1) ) iy = idx1
        enddo
        if ( ix < 1 .or. ix > size(fld,dim=1) .or. iy < 1 .or. iy > size(fld,dim=2) ) then
          write(6,*)"test_function: kfunc=7 ix or iy are out of bounds."
          write(6,*)"  ix=",ix,"  iy=",iy
          call xit("test_function",-1)
        endif

        val = fld(ix,iy)

        deallocate( fld, xb, yb )

        if ( verbose > -1 ) then
          write(6,*)"test_function: x=",x,"  y=",y,"  ix=",ix,"  iy=",iy,"  val=",val
        endif

      case (8)
        !--- Return a specific set of values on a 6x6 grid
        !--- Define the x and y cell boundaries
        if ( allocated(xb) ) deallocate(xb)
        allocate(xb(7))
        if ( allocated(yb) ) deallocate(yb)
        allocate(yb(7))
        xb(1:7) = (/ 0.0_8, 1.0_8, 2.0_8, 3.0_8, 4.0_8, 5.0_8, 6.0_8 /)
        yb(1:7) = (/ 0.0_8, 1.0_8, 2.0_8, 3.0_8, 4.0_8, 5.0_8, 6.0_8 /)

        !--- Define the x and y cell values
        if ( allocated(fld) ) deallocate(fld)
        allocate( fld(6,6) )

        !--- This is an example of SICN on a 6x6 grid
        fld(:,6) = (/ 0.5_8, 0.5_8, 1.0_8,  0.0_8, 0.0_8, 1.0_8 /)
        fld(:,5) = (/ 0.0_8, 0.0_8, 0.0_8,  0.0_8, 1.0_8, 0.0_8 /)
        fld(:,4) = (/ 0.0_8, 0.0_8, 0.0_8, 0.15_8, 0.1_8, 0.1_8 /)
        fld(:,3) = (/ 0.3_8, 0.0_8, 0.0_8, 0.15_8, 0.1_8, 0.1_8 /)
        fld(:,2) = (/ 0.0_8, 0.0_8, 0.0_8,  0.3_8, 0.0_8, 0.0_8 /)
        fld(:,1) = (/ 0.0_8, 0.0_8, 0.0_8,  0.1_8, 0.0_8, 0.0_8 /)

        ix = 0
        iy = 0
        do idx1=1,size(xb)-1
          if ( x >= xb(idx1) .and. x <=  xb(idx1+1) ) ix = idx1
        enddo
        do idx1=1,size(yb)-1
          if ( y >= yb(idx1) .and. y <=  yb(idx1+1) ) iy = idx1
        enddo
        if ( ix < 1 .or. ix > size(fld,dim=1) .or. iy < 1 .or. iy > size(fld,dim=2) ) then
          write(6,*)"test_function: kfunc=8 ix or iy are out of bounds."
          write(6,*)"  ix=",ix,"  iy=",iy
          call xit("test_function",-1)
        endif

        val = fld(ix,iy)

        deallocate( fld, xb, yb )

        if ( verbose > -1 ) then
          write(6,*)"test_function: x=",x,"  y=",y,"  ix=",ix,"  iy=",iy,"  val=",val
        endif

      case default
        write(6,*)"test_function: Invalid function kind = ",kfunc
        call xit("test_function",-9)

    end select

    if ( verbose > 0 ) then
      write(6,*)"test_function: x=",x,"  y=",y,"  val=",val
      if ( verbose > 1 ) then
        write(6,*)"test_function: xfact=",xfact,"  yfact=",yfact
        write(6,*)"test_function: argx/(n*pi)=",xfact*(x-xmin)*(xmax-x), &
                               "  argy/(n*pi)=",yfact*(y-ymin)*(ymax-y)
        write(6,*)"test_function:  sin(argx)=",sin(xfact*(x-xmin)*(xmax-x)*pi), &
                                "  sin(argy)=",sin(yfact*(y-ymin)*(ymax-y)*pi)
      endif
    endif

  end function test_function

end module regrid_mod

