program regrid

  !--- Interpolate data read from input files onto another grid
  !--- Input and output grids are specified by the user

  !--- ccc_esmf also uses com_cpl, strings, ccc_netcdf, ccc_io, store
  use regrid_mod

  implicit none

  character(64) :: grid_id
  logical :: ok, src_overlap, dst_overlap
  integer :: src_dims(2)

  integer :: nc4to8
  integer (4):: ncid,ncfid,ncstat,nvars, recdim, varid,dimids(5),ndims,nstart(3),ncount(3)
  integer, parameter :: iuin=1, iuout=2, iuorig=3
  logical :: remote, remote_src_grid, remote_dst_grid
  logical :: match_found, testing=.false.
  character(30) :: cckind, ccname

  real(kind=8), allocatable :: fld_in(:,:), fld_out(:,:)
  real(kind=8), allocatable :: src_arr(:), dst_arr(:), src_arr2(:), dst_arr2(:)
  real(kind=8), allocatable :: values(:,:)

  !--- Index of the current grid description returned from create_grid_desc
  integer :: curr_grid

  character(256) :: area_frac_file

  type(ESMF_Field) :: src_area_field, dst_area_field

  !--- CCCma io specific
  integer :: machine, me32o64
  integer :: intsize, inteflt
  external me32o64, inteflt
  common /machtyp/ machine,intsize

  !-------------------------------------------------------------------------------------
  !-------------------------------------------------------------------------------------

  if (use_timers) call timer_cpu( 'start', idx=1, tag='regrid' )

  ! Initialize machine and intsize (required for CCCma io routines)
  machine = me32o64(nx)
  intsize = inteflt(nx)

  !--- Output file name
  fout = 'regrid_output'
  usr_def_fout = .false.

  !--- File name to hold original data selected from input data
  forig = 'regrid_orig'

  !--- Files containing descriptions of the source and destination grids
  src_grid=" "
  dst_grid=" "
  curr_grid=0

  !--- The name of a CCCma binary file containing ocean data description info
  ocn_desc = " "

  !--- The name of a CCCma binary file containing a gaussian grid land mask
  !---   -1 for land, anything else is not-land
  mask_gg = " "

  !--- The name of a netcdf file (used by NEMO) containing ORCA coordinates
  nemo_coords = " "

  !--- (start|stop)_ibuf2, if >0, will indicate the first and last value of ibuf2
  !--- to be read from the input file. That is, any records with ibuf2 in the range
  !--- start_ibuf2 <= ibuf2 <= stop_ibuf2 will be kept, all otehr will be ignored
  start_ibuf2 = -1
  stop_ibuf2  = -1

  !--- Process the command line args
  call process_clg()

  if ( create_frac_land_mask ) then
    !--- Set defaults for src/dst grids when creating fractional land mask
    if ( len_trim(src_grid) < 1 ) then
      !--- Define src_grid here if not supplied on the command line
      src_grid = "t63"
    endif
    if ( len_trim(dst_grid) < 1 ) then
      !--- Define dst_grid here if not supplied on the command line
      dst_grid = "orca1"
    endif
  endif

  testing = .false.
  if ( src_grid(1:4) .eq. "test" ) testing = .true.
  if ( dst_grid(1:4) .eq. "test" ) testing = .true.

  select case ( trim(adjustl(src_grid)) )
    case ( 'atm' )
      !--- Use a standard atm grid desciption file
      src_grid = "grid_desc_t63_o_gcm3.5_landmask_128x64v5.nc"
    case ( 'ocn', 'nemo' )
      !--- Use a standard ocean grid description file
      src_grid = "grid_desc_orca1_nemo_3.4_orca1_coordinates_ukorca1_with_mask.nc"
  end select

  select case ( trim(adjustl(dst_grid)) )
    case ( 'atm' )
      !--- Use a standard atm grid desciption file
      dst_grid = "grid_desc_t63_o_gcm3.5_landmask_128x64v5.nc"
    case ( 'ocn', 'nemo' )
      !--- Use a standard ocean grid description file
      dst_grid = "grid_desc_orca1_nemo_3.4_orca1_coordinates_ukorca1_with_mask.nc"
  end select

  if ( grid_desc_only ) then
    !--- Create a grid description file then exit
    if ( len_trim(src_grid) .le. 0 ) then
      write(6,*)'src_grid must be defined when only grid description file is created.'
      call usage(-4)
    endif

  else
    !--- Normal processing
    if ( .not. create_frac_land_mask .and. .not. testing .and. nfiles .le. 0) then
      write(6,*)'regrid: No input data files were specified on the command line.'
      call usage(-4)
    endif

    if ( len_trim(src_grid) .le. 0 ) then
      ok = .false.
      if ( len_trim(dst_grid) > 0 .and. len_trim(ocn_desc) > 0 ) then
        !--- If the destination grid is provided along with an ocean description file
        !--- then assume the source grid is described by ocn_desc
        src_grid = 'use_ocn_desc'
        ok = .true.
      endif
      if ( .not. ok ) then
        write(6,*)'regrid: No source grid file was specified on the command line.'
        call usage(-4)
      endif
    endif

    if ( len_trim(dst_grid) .le. 0 ) then
      ok = .false.
      if ( len_trim(src_grid) > 0 .and. len_trim(ocn_desc) > 0 ) then
        !--- If the source grid is provided along with an ocean description file
        !--- then assume the destination grid is described by ocn_desc
        dst_grid = 'use_ocn_desc'
        ok = .true.
      endif
      if ( .not. ok ) then
        write(6,*)'regrid: No destination grid file was specified on the command line.'
        call usage(-4)
      endif
    endif
  endif

  !--- Verify that we have a valid map type
  select case(trim(regrid_method))
    case ('conservative', 'cv')
      regrid_method = 'conservative'
      if (.not.usr_def_fout) fout="regrid_output_cv"
    case ('bilinear', 'bl')
      regrid_method = 'bilinear'
      if (.not.usr_def_fout) fout="regrid_output_bl"
    case ('patch')
      regrid_method = 'patch'
      if (.not.usr_def_fout) fout="regrid_output_patch"
    case ('nearest_stod', 'stod')
      regrid_method = 'nearest_stod'
      if (.not.usr_def_fout) fout="regrid_output_stod"
    case ('nearest_dtos', 'dtos')
      regrid_method = 'nearest_dtos'
      if (.not.usr_def_fout) fout="regrid_output_dtos"
    case default
      write(6,'(2a)')'regrid: Invalid map_type ',trim(regrid_method)
      call usage(-4)
  end select

  !--- Verify that we have a valid normalization option
  select case(trim(this_norm_opt))
    case ('fracarea')
    case ('destarea')
    case ('none')
    case default
      write(6,'(2a)')'regrid: Invalid norm_opt ',trim(this_norm_opt)
      call usage(-4)
  end select

  !--- Valid grid IDs that are recognized by create_grid_desc are:
  !---    t31, t47, t63, t95, t127
  !---    ocnt_256x192, ocnv_256x192, use_ocn_desc
  !---    orca2, orca1, orca025

  !--- Ensure the input grid description files exist, if not then create it
  if ( .not. locate_file(trim(src_grid),remote_src_grid) ) then
    grid_id = trim(adjustl(src_grid))
    if ( .not. src_masked ) then
      curr_mask_type = -1
    else
      curr_mask_type = 0
    endif
    !--- Create a grid description file based on the value of grid_id
    !--- create_grid_desc will return a new name for src_grid
    if ( len_trim(ocn_desc) > 0 .and. &
         len_trim(mask_gg) > 0 .and. &
         len_trim(nemo_coords) > 0 ) then
      !--- Pass nemo_coords, ocn_desc and mask_gg even though only one will be used
      !--- depending on the value of grid_id
      call create_grid_desc( grid_id, src_grid, curr_grid, mask_type=curr_mask_type, &
            ocn_desc=trim(ocn_desc), mask_gg=trim(mask_gg), nemo_coords=trim(nemo_coords), &
            olaplon=olaplon )
    else if ( len_trim(ocn_desc) > 0 .and. len_trim(mask_gg) > 0 ) then
      !--- Pass both ocn_desc and mask_gg even though only one will be used
      !--- depending on the value of grid_id
      call create_grid_desc( grid_id, src_grid, curr_grid, mask_type=curr_mask_type, &
                             ocn_desc=trim(ocn_desc), mask_gg=trim(mask_gg), &
                             olaplon=olaplon )
    else if ( len_trim(ocn_desc) > 0 .and. len_trim(nemo_coords) > 0 ) then
      !--- Pass both ocn_desc and nemo_coords even though only one will be used
      !--- depending on the value of grid_id
      call create_grid_desc( grid_id, src_grid, curr_grid, mask_type=curr_mask_type, &
                             ocn_desc=trim(ocn_desc), nemo_coords=trim(nemo_coords), &
                             olaplon=olaplon )
    else if ( len_trim(mask_gg) > 0 .and. len_trim(nemo_coords) > 0 ) then
      !--- Pass both mask_gg and nemo_coords even though only one will be used
      !--- depending on the value of grid_id
      call create_grid_desc( grid_id, src_grid, curr_grid, mask_type=curr_mask_type, &
                             mask_gg=trim(mask_gg), nemo_coords=trim(nemo_coords), &
                             olaplon=olaplon )
    else if ( len_trim(mask_gg) > 0 ) then
      call create_grid_desc( grid_id, src_grid, curr_grid, mask_type=curr_mask_type, &
                             mask_gg=trim(mask_gg), olaplon=olaplon )
    else if ( len_trim(ocn_desc) > 0 ) then
      call create_grid_desc( grid_id, src_grid, curr_grid, mask_type=curr_mask_type, &
                             ocn_desc=trim(ocn_desc), olaplon=olaplon )
    else if ( len_trim(nemo_coords) > 0 ) then
      call create_grid_desc( grid_id, src_grid, curr_grid, mask_type=curr_mask_type, &
                             nemo_coords=trim(nemo_coords), olaplon=olaplon )
    else
      call create_grid_desc( grid_id, src_grid, curr_grid, mask_type=curr_mask_type, &
                             olaplon=olaplon )
    endif
  endif

  if ( grid_desc_only ) then
    if ( remote_src_grid ) then
      strng=' '
      strng="release "//trim(src_grid)
      call system(trim(strng))
    endif
    stop
  endif

  !--- Ensure the output grid description files exist, if not then create it
  if ( .not. locate_file(trim(dst_grid),remote_dst_grid) ) then
    grid_id = trim(adjustl(dst_grid))
    if ( .not. dst_masked ) then
      curr_mask_type = -1
    else
      curr_mask_type = 0
    endif
    !--- Create a grid description file based on the value of grid_id
    !--- create_grid_desc will return a new name for dst_grid
    if ( len_trim(ocn_desc) > 0 .and. &
         len_trim(mask_gg) > 0 .and. &
         len_trim(nemo_coords) > 0 ) then
      !--- Pass nemo_coords, ocn_desc and mask_gg even though only one will be used
      !--- depending on the value of grid_id
      call create_grid_desc( grid_id, dst_grid, curr_grid, mask_type=curr_mask_type, &
            ocn_desc=trim(ocn_desc), mask_gg=trim(mask_gg), nemo_coords=trim(nemo_coords), &
            olaplon=olaplon )
    else if ( len_trim(ocn_desc) > 0 .and. len_trim(mask_gg) > 0 ) then
      !--- Pass both ocn_desc and mask_gg even though only one will be used
      !--- depending on the value of grid_id
      call create_grid_desc( grid_id, dst_grid, curr_grid, mask_type=curr_mask_type, &
                             ocn_desc=trim(ocn_desc), mask_gg=trim(mask_gg), &
                             olaplon=olaplon )
    else if ( len_trim(ocn_desc) > 0 .and. len_trim(nemo_coords) > 0 ) then
      !--- Pass both ocn_desc and nemo_coords even though only one will be used
      !--- depending on the value of grid_id
      call create_grid_desc( grid_id, dst_grid, curr_grid, mask_type=curr_mask_type, &
                             ocn_desc=trim(ocn_desc), nemo_coords=trim(nemo_coords), &
                             olaplon=olaplon )
    else if ( len_trim(mask_gg) > 0 .and. len_trim(nemo_coords) > 0 ) then
      !--- Pass both mask_gg and nemo_coords even though only one will be used
      !--- depending on the value of grid_id
      call create_grid_desc( grid_id, dst_grid, curr_grid, mask_type=curr_mask_type, &
                             mask_gg=trim(mask_gg), nemo_coords=trim(nemo_coords), &
                             olaplon=olaplon )
    else if ( len_trim(mask_gg) > 0 ) then
      call create_grid_desc( grid_id, dst_grid, curr_grid, mask_type=curr_mask_type, &
                             mask_gg=trim(mask_gg), olaplon=olaplon )
    else if ( len_trim(ocn_desc) > 0 ) then
      call create_grid_desc( grid_id, dst_grid, curr_grid, mask_type=curr_mask_type, &
                             ocn_desc=trim(ocn_desc), olaplon=olaplon )
    else if ( len_trim(nemo_coords) > 0 ) then
      call create_grid_desc( grid_id, dst_grid, curr_grid, mask_type=curr_mask_type, &
                             nemo_coords=trim(nemo_coords), olaplon=olaplon )
    else
      call create_grid_desc( grid_id, dst_grid, curr_grid, mask_type=curr_mask_type, &
                               olaplon=olaplon )
    endif
  endif

  !--- Initialize ESMF
  call ESMF_Initialize ( defaultCalKind=ESMF_CALKIND_GREGORIAN, &
                          defaultlogfilename="Regrid.Log", rc=rc)
  if (rc /= ESMF_SUCCESS) then
    write(6,*)'regrid: Problem initializing ESMF.'
    call ESMF_Finalize(endflag=ESMF_END_ABORT)
    call xit("regrid",-1)
  endif

  if ( create_frac_land_mask ) then
    call create_fractional_land_mask()

    !--- Remove any links to the grid definition files
    if ( remote_src_grid ) then
      strng=' '
      strng="release "//trim(src_grid)
      call system(trim(strng))
    endif
    if ( remote_dst_grid ) then
      strng=' '
      strng="release "//trim(dst_grid)
      call system(trim(strng))
    endif

    stop
  endif

  if ( testing ) then
    write(6,*)"About to test things"
    call test_grid()
    stop
  endif

  !--- Add a definition for the source grid (internal to ccc_esmf)
  call add_grid(id_src_grid, src_grid, &
                grid_dims=src_grid_dims, &
                grid_edges=src_grid_edges, &
                grid_size=src_grid_size)

  !--- Retrieve a pointer to the src grid mask
  !--- Note that reassigning src_grid_mask here will change the mask that is used in
  !--- the remap calculation below, since src_grid_mask is a pointer to that mask
  call ESMF_GridGetItem(grid_list(id_src_grid), &
                        staggerloc=ESMF_STAGGERLOC_CENTER, &
                        itemflag=ESMF_GRIDITEM_MASK, &
                        farrayPtr=src_grid_mask, rc=rc)
  if (rc /= ESMF_SUCCESS) then
    write(6,*)'regrid: Unable to retrive a pointer to the source grid mask.'
    call ESMF_Finalize(endflag=ESMF_END_ABORT)
    call xit("regrid",-2)
  endif
  if ( .not. associated(src_grid_mask) ) then
    write(6,*)'regrid: Pointer to the source grid mask is not associated.'
    call ESMF_Finalize(endflag=ESMF_END_ABORT)
    call xit("regrid",-2)
  endif
  if ( size(src_grid_mask,1) /= src_grid_dims(1) ) then
    write(6,*)"regrid: First dim of src grid does not match src_grid_dims."
    write(6,*)"   mask_dim(1),src_grid_dims(1) = ",size(src_grid_mask,1),src_grid_dims(1)
    call xit("regrid",-1)
  endif
  if ( size(src_grid_mask,2) /= src_grid_dims(2) ) then
    write(6,*)"regrid: Second dim of src grid does not match src_grid_dims."
    write(6,*)"   mask_dim(2),src_grid_dims(2) = ",size(src_grid_mask,2),src_grid_dims(2)
    call xit("regrid",-1)
  endif

!xxx  !--- src_area_field will be an ESMF field type to contain source field values
!xxx  src_area_field = ESMF_FieldCreate( grid_list(id_src_grid), ESMF_TYPEKIND_R8, rc=rc)
!xxx  if (rc /= ESMF_SUCCESS) then
!xxx    write(6,*)'regrid: Unable to create a source area field.'
!xxx    call ESMF_Finalize(endflag=ESMF_END_ABORT)
!xxx    call xit("regrid",-2)
!xxx  endif
!xxx
!xxx  !--- Compute src grid cell areas and store them in the src_area_field object
!xxx  call ESMF_FieldRegridGetArea(src_area_field, rc=rc)
!xxx  if (rc /= ESMF_SUCCESS) then
!xxx    write(6,*)'regrid: Unable to calculate areas in source field.'
!xxx    call ESMF_Finalize(endflag=ESMF_END_ABORT)
!xxx    call xit("regrid",-2)
!xxx  endif
!xxx
!xxx  !--- Extract the 2D area array from src_area_field
!xxx  if ( associated(src_area_data) ) nullify( src_area_data )
!xxx  call ESMF_FieldGet( src_area_field, farrayPtr=src_area_data, rc=rc )
!xxx  if (rc /= ESMF_SUCCESS) then
!xxx    write(6,*)'regrid: Unable to extract a pointer to area data from source field.'
!xxx    call ESMF_Finalize(endflag=ESMF_END_ABORT)
!xxx    call xit("regrid",-2)
!xxx  endif
!xxx
!xxx  write(6,*)"sum(src_area_data) = ",sum(src_area_data)
!xxx
!xxxwrite(6,*)"regrid: src grid_edges = ",src_grid_edges
!xxxflush(6)

  !--- Add a definition for the destination grid (internal to ccc_esmf)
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
    write(6,*)'regrid: Unable to retrive a pointer to the source grid mask.'
    call ESMF_Finalize(endflag=ESMF_END_ABORT)
    call xit("regrid",-2)
  endif
  if ( .not. associated(dst_grid_mask) ) then
    write(6,*)'regrid: Pointer to the source grid mask is not associated.'
    call ESMF_Finalize(endflag=ESMF_END_ABORT)
    call xit("regrid",-2)
  endif
  if ( size(dst_grid_mask,1) /= dst_grid_dims(1) ) then
    write(6,*)"regrid: First dim of dst grid does not match dst_grid_dims."
    write(6,*)"   mask_dim(1),dst_grid_dims(1) = ",size(dst_grid_mask,1),dst_grid_dims(1)
    call xit("regrid",-1)
  endif
  if ( size(dst_grid_mask,2) /= dst_grid_dims(2) ) then
    write(6,*)"regrid: Second dim of dst grid does not match dst_grid_dims."
    write(6,*)"   mask_dim(2),dst_grid_dims(2) = ",size(dst_grid_mask,2),dst_grid_dims(2)
    call xit("regrid",-1)
  endif

!xxx  !--- dst_area_field will be an ESMF field type to contain destination cell area
!xxx  dst_area_field = ESMF_FieldCreate( grid_list(id_dst_grid), ESMF_TYPEKIND_R8, rc=rc)
!xxx  if (rc /= ESMF_SUCCESS) then
!xxx    write(6,*)'regrid: Unable to create a destination area field.'
!xxx    call ESMF_Finalize(endflag=ESMF_END_ABORT)
!xxx    call xit("regrid",-2)
!xxx  endif
!xxx
!xxx  !--- Compute dst grid cell areas and store them in the dst_area_field object
!xxx  call ESMF_FieldRegridGetArea(dst_area_field, rc=rc)
!xxx  if (rc /= ESMF_SUCCESS) then
!xxx    write(6,*)'regrid: Unable to calculate areas in source field.'
!xxx    call ESMF_Finalize(endflag=ESMF_END_ABORT)
!xxx    call xit("regrid",-2)
!xxx  endif
!xxx
!xxx  !--- Extract the 2D area array from dst_area_field
!xxx  if ( associated(dst_area_data) ) nullify( dst_area_data )
!xxx  call ESMF_FieldGet( dst_area_field, farrayPtr=dst_area_data, rc=rc )
!xxx  if (rc /= ESMF_SUCCESS) then
!xxx    write(6,*)'regrid: Unable to extract a pointer to area data from destination field.'
!xxx    call ESMF_Finalize(endflag=ESMF_END_ABORT)
!xxx    call xit("regrid",-2)
!xxx  endif
!xxx
!xxx  write(6,*)"sum(dst_area_data) = ",sum(dst_area_data)
!xxx
!xxxwrite(6,*)"regrid: dst grid_edges = ",dst_grid_edges
!xxxflush(6)

  !--- Determine which grid masks are to be used
  use_src_mask=.true.
  use_dst_mask=.false.
  if ( associated(src_mask_values) ) deallocate(src_mask_values)
  allocate( src_mask_values(1) )
  src_mask_values = 0
  if ( associated(dst_mask_values) ) deallocate(dst_mask_values)
  allocate( dst_mask_values(1) )
  dst_mask_values = 0

  !--- This invocation of find_regrid_id will cause weights to be generated
  !--- for this remapping operation. These weights will be written to a file
  !--- as well as being stored internal to ccc_esmf
  call find_regrid_id(regrid_id, src_grid, dst_grid, regrid_method,  &
                      use_src_mask, use_dst_mask, &
                      src_mask_values, dst_mask_values, &
                      norm_type=this_norm_opt, create=.true., verbosity=cpl_verbosity)

  if ( .false. .and. trim(adjustl(regrid_method)) .eq. "conservative" ) then
    !--- This is a conservative remap
    area_frac_file="cell_area_and_fraction"

    !--- Generating regid weights for a conservative remap will also cause
    !--- src and dst cell area and fraction fields to be stored internally
    strng = " "
    write(strng,'(a,i3.3)')"src_frac",regrid_id
    nwrds = store_ReadRecord(trim(strng), other_gid, src_frac, nx=nx_sfrac, ny=ny_sfrac, idx=-1 )
    if ( verbose > 10 ) call store_ListRecord(trim(strng), other_gid)

    strng = " "
    write(strng,'(a,i3.3)')"dst_frac",regrid_id
    nwrds = store_ReadRecord(trim(strng), other_gid, dst_frac, nx=nx_dfrac, ny=ny_dfrac, idx=-1 )
    if ( verbose > 10 ) call store_ListRecord(trim(strng), other_gid)

    !--- Write src and dst cell area and fraction fields to a CCCma binary file
    ibuf(1:8) = 1
    ibuf(1) = transfer("GRID", 1)
    ibuf(7) = 0
    open(701, file=trim(area_frac_file), form='unformatted')
      ibuf(3) = transfer("SRCF", 1)
      ibuf(5) = nx_sfrac
      ibuf(6) = ny_sfrac
      wrk(1:ibuf(5)*ibuf(6)) = src_frac(1:ibuf(5)*ibuf(6))
      where ( wrk(1:ibuf(5)*ibuf(6)) > 1.0 ) wrk = 1.0

if ( .false. ) then
      if ( src_grid_dims(1) /= nx_sfrac .or. src_grid_dims(2) /= ny_sfrac ) then
        write(6,*)"regrid: Size mismatch between internal src_fracNNN and src grid"
        call xit("regrid",-1)
      endif
      allocate( itmp_data(src_grid_dims(1)*src_grid_dims(2)) )
      itmp_data = reshape( src_grid_mask, (/src_grid_dims(1)*src_grid_dims(2)/) )
      where ( itmp_data == 1 ) wrk(1:ibuf(5)*ibuf(6)) = 0.0
endif

      call putfld2(701,wrk,ibuf,maxx)

    close(701)

  endif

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
  src_vinfo%regrid%use_src_mask = use_src_mask
  src_vinfo$regrid%use_dst_mask = use_dst_mask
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
  dst_vinfo%regrid%use_src_mask = use_src_mask
  dst_vinfo$regrid%use_dst_mask = use_dst_mask
  !--- Add this variable defintion, overwriting any existing def with the same name
  call add_cpl_var(dst_vinfo, exists=1, verbosity=cpl_verbosity)

  !--- Assign dimension sizes using the grid_dims returned from the subroutine add_grid
  nx1 = src_grid_dims(1)
  ny1 = src_grid_dims(2)
  nx2 = dst_grid_dims(1)
  ny2 = dst_grid_dims(2)

  !--- Attach a new CCCma binary file to hold output data
  if ( .not. nc_out ) then
    open(iuout, file=trim(fout), form='unformatted')
  endif

  if ( write_orig_fld ) then
    !--- Open a separate file to hold the original data
    open(iuorig, file=trim(forig), form='unformatted')
  endif

  !--- Loop over input files and read/interpolate every GRID record found
  READ_FILES: do kfile=1,nfiles
    curr_file = files(kfile)
    if ( nc_in ) then
       ncstat = nf90_open(trim(curr_file), NF90_NOWRITE, ncid)
       ncstat = nf90_inquire(ncid, nVariables=nvars, unlimitedDimId=recdim) 
       varid = 0
    else
       call cc_open(iuin,trim(curr_file),remote,1)
    endif

    ok = .true.
    nrec = 0
    READ_RECORDS: do while (ok)
      if ( nc_in ) then
        varid=varid+1
        if ( varid.ge.nvars) exit READ_RECORDS
        ncstat = nf90_inquire_variable(ncid, varid, name=ccname, ndims=ndims,dimids=dimids)
        if (ndims.lt.3) cycle READ_RECORDS
        ncstat = nf90_inquire_dimension(ncid, dimid=dimids(1), len=nx)
        ncstat = nf90_inquire_dimension(ncid, dimid=dimids(2), len=ny)
        ncstat = nf90_inquire_dimension(ncid, dimid=dimids(2), len=max_rec_read)
        if ( nx == nx1+2 ) then !not read first/last column if lon cyclic detected
            nx=nx1
            nstart=(/ 2,1,nrec+1 /)
        else
            nstart=(/ 1,1,nrec+1 /)
        endif
        ncount=(/ nx,ny,1_4 /)
        allocate(values(nx,ny))
        ncstat=nf90_get_var(ncid, varid, values, start = nstart, count = ncount )
        if(ncstat /= nf90_NoErr) ok=.false.
        wrk(1:nx*ny) = reshape(values,(/ nx*ny /))
        deallocate(values)
      else
        !--- Read the next GRID record from the input file
        call getfld2(iuin, wrk, nc4to8("GRID"), -1, -1, -1, ibuf, maxx, ok)
        if (verbose > 1) then
          write(6,'(a,a4,1x,i10,1x,a4,1x,5i8)')'read: ',ibuf(1:8)
        endif
        !--- Get KIND and NAME as char from the integer label
        cckind = transfer(ibuf(1),cckind)
        ccname(1:4) = transfer(ibuf(3),ccname(1:4))
        nx = ibuf(5)
        ny = ibuf(6)
      endif
      if ( .not. ok ) exit READ_RECORDS

      if (nvlist.gt.0) then
        !--- Include only names found in vlist
        match_found = .false.
        do idx1=1,nvlist
          if ( trim(adjustl(ccname)) .eq. &
               trim(adjustl(vlist(idx1))) ) then
            match_found = .true.
            varid = 0
          endif
        enddo
        !--- If this variable name is not in the list then skip
        if ( .not.match_found ) cycle READ_RECORDS
      endif

      !--- Exclude records outside of any user supplied time range
      if ( start_ibuf2 > -1 ) then
        if ( ibuf(2) < start_ibuf2 ) cycle READ_RECORDS
      endif
      if ( stop_ibuf2 > -1 ) then
        if ( ibuf(2) >  stop_ibuf2 ) cycle READ_RECORDS
      endif

      !--- Determine size of input record and compare with input grid size
      if ( (nx /= nx1 .and. nx /= nx1+2 .and. nx /= nx1+1 ) .or. ny /= ny1 ) then
        !--- The current record is not defined on the input grid
        if (verbose > 0) then
          write(6,'(a,a4,1x,i10,1x,a4,1x,5i8)')'Skipping: ',ibuf(1:8)
          write(6,'(a)')'  which does not conform to the input grid size.'
          write(6,'(a,2i8)')'    Input grid nx, ny = ',nx1,ny1
          write(6,'(a,2i8)')'Current record nx, ny = ',nx,ny
        endif
        cycle READ_RECORDS
      endif

      !--- Count the number of GRID records that are read
      nrec = nrec + 1

      if (verbose > 0) then
        write(6,'(i6,a,a4,1x,i10,1x,a4,1x,5i8)')nrec,' interpolating: ',ibuf(1:8)
      endif

!xxx      !--- Allocate and assign the input and output arrays for interpolation
!xxx       if ( allocated(src_arr) ) deallocate(src_arr)
!xxx       if ( allocated(dst_arr) ) deallocate(dst_arr)
!xxx       allocate( src_arr(nx*ny), dst_arr(nx2*ny2) )
!xxx       src_arr(1:nx*ny) = wrk(1:nx*ny)
!xxx       dst_arr(:) = 0.0
!xxx       src_dims(1:2) = (/nx,ny/)

      !--- Interpolate this field onto the destination grid
      if ( associated(src_data) ) deallocate(src_data)
      allocate( src_data(nx*ny) )
      src_data(1:nx*ny) = wrk(1:nx*ny)
      call regrid_Field(src_vinfo%name, src_data, dst_vinfo%name, dst_data, &
                        method=trim(regrid_method), norm_type=this_norm_opt, &
                        use_src_mask=use_src_mask, use_dst_mask=use_dst_mask, &
                        src_grid_id=id_src_grid, dst_grid_id=id_dst_grid,   &
                        src_dynmask_value=273.149993896484_8,dst_dynmask_value=273.149993896484_8, &
                        verbosity=cpl_verbosity)

      if (verbose > -1) then
        write(6,'(a,2g14.6,a,i8)')'source min,max: ', &
            minval(src_data, mask=src_data.ne.fillvalue), &
            maxval(src_data, mask=src_data.ne.fillvalue), &
            '  fillvalue count = ',count(src_data.eq.fillvalue)
        write(6,'(a,2g14.6,a,i8)')'  dest min,max: ', &
            minval(dst_data, mask=dst_data.ne.fillvalue), &
            maxval(dst_data, mask=dst_data.ne.fillvalue), &
            '  fillvalue count = ',count(dst_data.eq.fillvalue)
      endif

#undef test_remap2d
#ifdef test_remap2d
      !--- Interpolate onto the output grid using the remap2d interface

      !--- Allocate and assign the input array for remap2d
      if ( allocated(fld_in) ) deallocate( fld_in )
      allocate( fld_in(nx,ny) )
      fld_in(:,:) = reshape( wrk, (/ nx, ny /) )

      !--- Allocate the output array used in remap2d
      if ( allocated(fld_out) ) deallocate( fld_out )
      allocate( fld_out(nx2,ny2) )
      fld_out = 0.0

      if (verbose > -1) then
        write(6,'(a,2g14.6,a,i8)')'source min,max: ', &
            minval(fld_in,mask=fld_in.ne.fillvalue), &
            maxval(fld_in,mask=fld_in.ne.fillvalue), &
            '  fillvalue count = ',count(fld_in.eq.fillvalue)
        write(6,'(a,2g14.6,a,i8)')'  dest min,max: ', &
            minval(fld_out,mask=fld_out.ne.fillvalue), &
            maxval(fld_out,mask=fld_out.ne.fillvalue), &
            '  fillvalue count = ',count(fld_out.eq.fillvalue)
      endif

      !--- Compare with the previous interpolation
      if ( allocated(dst_arr2) ) deallocate(dst_arr2)
      allocate( dst_arr2(nx2*ny2) )
      dst_arr2 = reshape( fld_out, (/nx2*ny2/) )
      dst_arr2 = dst_arr - dst_arr2
      write(6,'(a,2g14.6,a,i8)')'dst_arr2 min,max: ', &
          minval(dst_arr2,mask=dst_arr2.ne.fillvalue), &
          maxval(dst_arr2,mask=dst_arr2.ne.fillvalue), &
          '  fillvalue count = ',count(dst_arr2.eq.fillvalue)
      deallocate( dst_arr2 )
      deallocate( fld_in   )
      deallocate( fld_out  )
#endif

      if ( write_orig_fld ) then
        !--- Write the original input record to the output file prior
        !--- to writing the interpolated field to the same output file
        call putfld2(iuorig, wrk, ibuf, maxx)
      endif

      !--- If the interoplated field was overwritten in new_map then reset ibuf3
      select case ( trim(adjustl(overwrite_with)) )
        case ("grid_frac")
          !--- Over write the output array with the grid fraction array.
          !--- For a conservative remapping this is the area fraction of each grid
          !--- cell that participates in the remapping.
          !--- For other remapping options, the grid frac array is one where the
          !--- grid point participates in the remapping and zero otherwise.
          !--- In all cases this fraction is determined by the source grid mask, not
          !--- the grid mask of the destination array.
          ibuf(3) = transfer("FRAC",1)
        case ("grid_area")
          !--- Over write the output array with the grid area array
          !--- The grid area array is only computed during a conservative remapping
          !--- All other remapping types will fill this array with zeros
          ibuf(3) = transfer("AREA",1)
      end select

      if ( nc_out ) then
        !--- Write the interpolated field to a netcdf file
        curr_time = nrec
        nc_file = " "
        nc_file = trim(curr_file)//".nc"
        nc_name = ccname
        nwrds = nx2*ny2
        if ( nrec == 1 ) then
          call write_nc1(nc_file, dst_data, nc_name, curr_time, dst_grid, nwrds, create=.true.)
        else
          call write_nc1(nc_file, dst_data, nc_name, curr_time, dst_grid, nwrds)
        endif

      else
        !--- Dump interpolated field to a CCCma binary file
        nwrds = nx2*ny2
        wrk(1:nwrds) = dst_data(1:nwrds)
        ibuf(5) = nx2
        ibuf(6) = ny2
        ibuf(8) = 1
        call putfld2(iuout, wrk, ibuf, maxx)
      endif

      if ( write_reinterp_diff ) then
        !--- Interpolate back to the original grid and compare with input data
        if ( allocated(src_arr2) ) deallocate( src_arr2 )
        allocate( src_arr2(nx*ny) )
        !--- Always ask for the output array to be returned with the cyclic
        !--- longitude included so that this twice interpolated array may be
        !--- compared with the original field that also contains a cyclic lon
        src_dims(1:2) = (/nx2,ny2/)
        if (verbose > -1) then
          write(6,*)'============= Reverse interpolation'
          write(6,'(a,2g14.6,a,i8)')'source min,max: ', &
              minval(dst_arr, mask=dst_arr.ne.fillvalue), &
              maxval(dst_arr, mask=dst_arr.ne.fillvalue), &
              '  fillvalue count = ',count(dst_arr.eq.fillvalue)
          write(6,'(a,2g14.6,a,i8)')'  dest min,max: ', &
              minval(src_arr2, mask=src_arr2.ne.fillvalue), &
              maxval(src_arr2, mask=src_arr2.ne.fillvalue), &
              '  fillvalue count = ',count(src_arr2.eq.fillvalue)
        endif
        wrk(:) = 0.0
        where (src_arr == fillvalue .or. src_arr2 == fillvalue)
          wrk(1:nx*ny) = fillvalue
        elsewhere
          wrk(1:nx*ny) = src_arr - src_arr2
        end where

        if ( nc_out ) then
          !--- Write the interpolated field to a netcdf file
          curr_time = nrec
          nc_file = " "
          nc_file = trim(curr_file)//".nc"
          nc_name = " "
          nc_name = ccname
          nwrds = nx*ny
          src_arr2(1:nx*ny) = wrk(1:nx*ny)
          call write_nc1(nc_file, src_arr2, nc_name, curr_time, src_grid, nwrds)
        else
          !--- Dump the difference between the original data and twice interpolated data
          !--- (ie interpolated onto output grid then back to input grid)
          ibuf(3) = nc4to8("DIFF")
          ibuf(5) = nx
          ibuf(6) = ny
          ibuf(8) = 1
          call putfld2(iuout, wrk, ibuf, maxx)
        endif

        deallocate( src_arr2 )
      endif

      !--- Clean up before reading the next record
      if ( allocated(src_arr) ) deallocate( src_arr )

      !--- Do not exceed the maximum number of records
      !--- that may be read from a single input file
      if (nrec .ge. max_rec_read) exit

    enddo READ_RECORDS

    !--- Close the current input file
    if ( nc_in ) then
        ncstat = nf90_close(ncid)
    else
        call cc_close(iuin,trim(curr_file),remote,1)
    endif

  enddo READ_FILES

  if ( nc_out ) then
    write(6,'(2a)')'Created file ',trim(nc_file)
  else
    close(iuout)
    write(6,*)"Create output file containing interpolated data ",trim(fout)
  endif

  if ( write_orig_fld ) then
    close(iuorig)
    write(6,*)"Create output file containing original data ",trim(forig)
  endif

  !--- Remove any links to the grid definition files
  if ( remote_src_grid ) then
    strng=' '
    strng="release "//trim(src_grid)
    call system(trim(strng))
  endif
  if ( remote_dst_grid ) then
    strng=' '
    strng="release "//trim(dst_grid)
    call system(trim(strng))
  endif

  !--- Clean up
  if ( allocated(src_arr) ) deallocate( src_arr )
  if ( allocated(dst_arr) ) deallocate( dst_arr )
  if ( associated(src_mask_values) ) deallocate(src_mask_values)
  if ( associated(dst_mask_values) ) deallocate(dst_mask_values)

  if (use_timers) call timer_cpu( 'stop', idx=1, tag='remap' )
  if (use_timers) call timer_cpu( 'print' )

  !--- Finalize ESMF
  call ESMF_Finalize()

contains

  !--- Start/Stop a given timer or print times
  subroutine timer_cpu(action, idx, tag)
    implicit none

    character(*), intent(in) :: action
    integer, intent(in), optional :: idx
    character(*), intent(in), optional :: tag

    !--- Local
    integer, parameter :: max_timers=100
    logical, save, dimension(max_timers) :: in_use = .false.
    real, save, dimension(max_timers) :: total_cpu = 0.0
    real, save, dimension(max_timers) :: time_in  = 0.0
    real, save, dimension(max_timers) :: time_out = 0.0
    character(32), save, dimension(max_timers) :: tags = " "
    real :: curr_cpu = 0.0
    integer :: curr_timer

    if ( len_trim(action) .le. 0 ) then
      write(6,'(a)')'timer_cpu: Missing action.'
      call abort
    endif

    if ( trim(adjustl(action)) .ne. 'print' ) then
      if ( .not. present(idx) ) then
        write(6,'(a)')'timer_cpu: idx must be present unless action=print.'
        call abort
      endif

      if ( idx.le.0 .or. idx.gt.max_timers ) then
        write(6,'(a,i6,a)')'timer_cpu: Index = ',idx,' is out of range.'
        call abort
      endif

      if ( present(tag) ) then
        tags(idx) = trim(adjustl(tag))
      endif
    endif

    select case ( trim(adjustl(action)) )
      case ('start')
        if ( in_use(idx) ) then
          write(6,'(a,i4,a)')'timer_cpu: Attempting to start timer ',idx, &
            ' but it is currently running ...Ignored'
          return
        endif
        in_use(idx) = .true.
        call cpu_time( time_in(idx) )

      case ('stop', 'stop_and_print')
        if ( .not. in_use(idx) ) then
          write(6,'(a,i4,a)')'timer_cpu: Attempting to stop timer ',idx, &
            ' but it is not running ...Ignored'
          return
        endif
        call cpu_time( time_out(idx) )
        curr_cpu = time_out(idx) - time_in(idx)
        total_cpu(idx) = total_cpu(idx) + curr_cpu
        if ( trim(adjustl(action)) .eq. 'stop_and_print' ) then
          if ( present(tag) ) then
            write(6,'(a,i4,a,g16.8,a,g16.8,4x,a)') 'Stopped timer ',idx,' after ', &
              curr_cpu,' seconds.  Total=',total_cpu(idx),trim(tag)
          else
            write(6,'(a,i4,a,g16.8,a,g16.8)') 'Stopped timer ',idx,' after ', &
              curr_cpu,' seconds.  Total=',total_cpu(idx)
          endif
        endif
        in_use(idx) = .false.

      case ('print')
        do curr_timer=1,max_timers
          if ( total_cpu(curr_timer) .gt. 0.0 ) then
            if ( len_trim(tags(curr_timer)).gt.0 ) then
              write(6,'(a,i4,a,g16.8,a,4x,a)')'Total for timer ',curr_timer, &
                ' is ',total_cpu(curr_timer),' seconds.',trim(tags(curr_timer))
            else
              write(6,'(a,i4,a,g16.8,a)')'Total for timer ',curr_timer, &
                ' is ',total_cpu(curr_timer),' seconds.'
            endif
          endif
        enddo

      case default
        write(6,*)"timer_cpu: Invalid action ",trim(action)
        call abort
    end select

  end subroutine timer_cpu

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

  subroutine read_grid_dims(nx, ny, grid_file, lat, lon, imask, msg)

    use netcdf

    !--- The shape of the 2D grid
    integer, intent(out) :: nx, ny

    !--- Name of file containing the grid info
    character(*), intent(in) :: grid_file

    integer, intent(out), optional :: imask(:)
    real(8), intent(out), optional :: lat(:)
    real(8), intent(out), optional :: lon(:)
    character(*), intent(out), optional :: msg

    !--- local

    character(128) :: title
    character(256) :: etxt

    integer (4) :: ncvid, grid_rank, grid_size
    integer (4), allocatable, dimension(:) :: grid_dims
    real(8), allocatable :: grid_lon(:,:), grid_lat(:,:), wrk(:)

    !---------------------------------------------------------------

    !--- Open the grid info file
    ncstat = nf90_open(grid_file, NF90_NOWRITE, ncfid)
    etxt = " "
    write(etxt,'("read_grid_dims: Problem opening file ",a)')trim(grid_file)
    call nc_error_handler(ncfid, ncstat, 1, msg=trim(etxt))

    !--- Read and assign the "title" attribute
    title = ' '
    ncstat = nf90_get_att(ncfid,NF90_GLOBAL,'title',title)
    call nc_error_handler(ncfid, ncstat, 2)

    !--- Read the size of this grid
    ncstat = nf90_inq_dimid(ncfid, 'grid_size', ncvid)
    call nc_error_handler(ncfid, ncstat, 3)
    ncstat = nf90_inquire_dimension(ncfid, ncvid, len=grid_size)
    call nc_error_handler(ncfid, ncstat, 4)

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

    if ( present(lat) ) then
      !--- Also read grid center latitude
      ncstat = nf90_inq_varid(ncfid, 'grid_center_lat', ncvid)
      call nc_error_handler(ncfid, ncstat, 9)
      !--- Read lat as an array of shape (nx,ny)
      allocate( grid_lat(nx,ny), wrk(nx*ny) )
      ncstat = nf90_get_var(ncfid, ncvid, wrk)
      call nc_error_handler(ncfid, ncstat, 10)
      !--- Return lat as a 1D array of length ny
      grid_lat = reshape( wrk, (/nx,ny/) )
      lat(1:ny) = grid_lat(1,1:ny)
      deallocate( grid_lat, wrk )
    endif

    if ( present(lon) ) then
      !--- Also read grid center longitude
      ncstat = nf90_inq_varid(ncfid, 'grid_center_lon', ncvid)
      call nc_error_handler(ncfid, ncstat, 11)
      !--- Read lon as an array of shape (nx,ny)
      allocate( grid_lon(nx,ny), wrk(nx*ny) )
      ncstat = nf90_get_var(ncfid, ncvid, wrk)
      call nc_error_handler(ncfid, ncstat, 12)
      !--- Return lon as a 1D array of length nx
      grid_lon = reshape( wrk, (/nx,ny/) )
      lon(1:nx) = grid_lon(1:nx,1)
      deallocate( grid_lon, wrk )
    endif

    if ( present(imask) ) then
      !--- Also read the integer mask
      ncstat = nf90_inq_varid(ncfid, 'grid_imask', ncvid)
      call nc_error_handler(ncfid, ncstat, 7)
      ncstat = nf90_get_var(ncfid, ncvid, imask)
      call nc_error_handler(ncfid, ncstat, 8)
    endif

    !--- Close the netcdf file
    ncstat = nf90_close(ncfid)
    call nc_error_handler(ncfid, ncstat, 13)

    if ( present(msg) ) then
      if ( trim(adjustl(msg)) .eq. "write" ) then
        !--- Write a diagnostic message to stdout
        write(6,'(a,2i6,2a)')' shape: ',nx,ny,'   title: ',trim(title)
      else
        !--- Write a diagnostic message into a string to pass back to caller
        write(msg,'(a,2i6,2a)')' shape: ',nx,ny,'   title: ',trim(title)
      endif
    endif

  end subroutine read_grid_dims

  subroutine write_nc1(fname, var, vname, curr_time, grid, nwrds, create)

    use netcdf

    !--- Name of file to create
    character(*), intent(in) :: fname

    !--- Variable values in a 1D array
    real(kind=8), intent(in) :: var(:)

    !--- A string to use as the variable name in the netcdf output file
    character(*), intent(in) :: vname

    !--- The time associated with this variable
    integer(kind=8), intent(in) :: curr_time

    !--- Name of file containing grid information
    character(*), intent(in) :: grid

    !--- The number of words in the data passed in var
    integer, intent(in) :: nwrds

    !--- Name of file containing grid information
    logical, intent(in), optional :: create

    !--- local

    !--- Latitude and longitude values
    real(kind=8), allocatable :: lon(:)
    real(kind=8), allocatable :: lat(:)
    real(kind=8), allocatable :: time_vals(:)

    logical :: create_new_file, found, new_lat, new_lon
    real(kind=8), allocatable :: var_tmp(:,:)
    character(len=NF90_MAX_NAME) :: curr_name
    character(len=2) :: ch2
    integer :: nx_grid, ny_grid, lon_n, lat_n, dim_n
    integer :: ix, iy, nxx, idx1, idx2
    integer (kind=4) :: ncstat, fid, vid, idx
    integer (kind=4) :: ndims, nvars, natts, recdim_id, dimsz
    integer (kind=4), save :: nx, ny, nt
    integer (kind=4), save :: lon_dim_id, lat_dim_id, time_dim_id
    integer (kind=4), save :: lon_id, lat_id, time_id

    !---------------------------------------------------------------

    if (len_trim(fname) <= 0) then
      write(6,'(a)')'write_nc1: fname is not defined.'
      flush(6)
      call xit("write_nc1",-1)
    endif

    if (len_trim(vname) <= 0) then
      write(6,'(a)')'write_nc1: vname is not defined.'
      flush(6)
      call xit("write_nc1",-2)
    endif

    !--- Determine lat/lon cooordinates from the grid description file
    call read_grid_dims(nx_grid, ny_grid, grid)
    allocate( lon(nx_grid), lat(ny_grid) )
    call read_grid_dims(nx_grid, ny_grid, grid, lon=lon, lat=lat)

    nx = nx_grid
    ny = ny_grid

    if ( nx<=0 .or. ny<=0 ) then
      write(6,'(a)')'write_nc1: Invalid dimension sizes.'
      write(6,'(a,2i8)')'  nx, ny = ',nx,ny
      flush(6)
      call xit("write_nc1",-3)
    endif

    if ( present(create) ) then
      !--- Use the input value of create
      create_new_file = create
    else
      !--- If the file exists then read it, if not, create a new file
      inquire(file=trim(adjustl(fname)), exist=found)
      if (found) then
        create_new_file = .false.
      else
        create_new_file = .true.
      endif
    endif

    if ( create_new_file ) then

      !--- Create the output netcdf file, overwriting any file by that name
      ncstat = nf90_create(fname, NF90_CLOBBER, fid)
      call nc_error_handler(fid, ncstat, 6)

      !--- Define dimension IDs
      ncstat = nf90_def_dim(fid, "time", NF90_UNLIMITED, time_dim_id)
      call nc_error_handler(fid, ncstat, 6)

      ncstat = nf90_def_dim(fid, "lon1", nx, lon_dim_id)
      call nc_error_handler(fid, ncstat, 4)

      ncstat = nf90_def_dim(fid, "lat1", ny, lat_dim_id)
      call nc_error_handler(fid, ncstat, 5)

      !--- Define dimension variables
      ncstat = nf90_def_var(fid, "time", NF90_DOUBLE, time_dim_id, time_id)
      call nc_error_handler(fid, ncstat, 9)

      ncstat = nf90_put_att(fid, time_id, "long_name", "Time")
      call nc_error_handler(fid, ncstat, 7)

      ncstat = nf90_put_att(fid, time_id, "units", "ibuf2")
      call nc_error_handler(fid, ncstat, 7)

      ncstat = nf90_def_var(fid, "lon1", NF90_DOUBLE, lon_dim_id, lon_id)
      call nc_error_handler(fid, ncstat, 7)

      ncstat = nf90_put_att(fid, lon_id, "long_name", "Longitude")
      call nc_error_handler(fid, ncstat, 7)

      ncstat = nf90_put_att(fid, lon_id, "units", "degrees_east")
      call nc_error_handler(fid, ncstat, 7)

      ncstat = nf90_def_var(fid, "lat1", NF90_DOUBLE, lat_dim_id, lat_id)
      call nc_error_handler(fid, ncstat, 8)

      ncstat = nf90_put_att(fid, lat_id, "long_name", "Latitude")
      call nc_error_handler(fid, ncstat, 7)

      ncstat = nf90_put_att(fid, lat_id, "units", "degrees_north")
      call nc_error_handler(fid, ncstat, 7)

      !--- Define the output variable and its attributes
      ncstat = nf90_def_var(fid, trim(adjustl(vname)), NF90_FLOAT, &
                            (/lon_dim_id, lat_dim_id, time_dim_id/), vid)
      call nc_error_handler(fid, ncstat, 10)

      !--- Get out of define mode
      ncstat = nf90_enddef(fid)
      call nc_error_handler(fid, ncstat, 11)

      !--- Write coordinate variable data
      ncstat = nf90_put_var(fid, lon_id, lon(1:nx))
      call nc_error_handler(fid, ncstat, 12)

      ncstat = nf90_put_var(fid, lat_id, lat(1:ny))
      call nc_error_handler(fid, ncstat, 13)

      nt = 0

    else
      !--- Open an existing netcdf file for writing in data mode
      ncstat = nf90_open(fname, NF90_WRITE, fid)
      call nc_error_handler(fid, ncstat, 11)

      !--- Find out about existing variables
      ncstat = nf90_Inquire(fid, ndims, nvars, natts, time_dim_id)
      call nc_error_handler(fid, ncstat, 11)

      !--- Determine the current size of the record dimension
      ncstat = nf90_Inquire_Dimension(fid, time_dim_id, name=curr_name, len=dimsz)
      call nc_error_handler(fid, ncstat, 11)
      nt = dimsz

      !--- Determine the variable ID of the time coordinate
      ncstat = nf90_inq_varid(fid, "time", time_id)
      call nc_error_handler(fid, ncstat, 11)

      !--- Determine if curr_time has already been written and if so what is nt
      if ( allocated(time_vals) ) deallocate(time_vals)
      allocate( time_vals(dimsz) )
      ncstat = nf90_get_var(fid, time_id, time_vals)
      call nc_error_handler(fid, ncstat, 11)
      do idx = 1,dimsz
        if ( abs(curr_time-time_vals(idx)) .lt. &
             5.0*abs(nearest(time_vals(idx),1.0) - time_vals(idx)) ) then
          !--- We have a match
          !--- Note nt is incremented below prior to writing
          nt = idx - 1
          exit
        endif
      enddo
      deallocate(time_vals)

      !--- Put the file into define mode
      ncstat = nf90_redef(fid)
      call nc_error_handler(fid, ncstat, 10)

      !--- If a dimension is named lon?? or lat?? and is the same size as nx or ny
      !--- then assume that it is the dimension to be used for this variable
      lon_dim_id = -1
      lat_dim_id = -1
      lon_n = 0
      lat_n = 0
      do idx=1,ndims
        ncstat = nf90_Inquire_Dimension(fid, idx, name=curr_name, len=dimsz)
        call nc_error_handler(fid, ncstat, 11)
        !--- Ensure any NULL in curr_name(4:5) is converted to a space
        if ( curr_name(4:4) .eq. achar(0) ) curr_name(4:4) = " "
        if ( curr_name(5:5) .eq. achar(0) ) curr_name(5:5) = " "
        if ( curr_name(1:3) .eq. "lon" ) then
          ch2 = curr_name(4:5)
          read(ch2,*)dim_n
          lon_n = max(lon_n, dim_n)
          if ( dimsz == nx ) lon_dim_id = idx
        endif
        if ( curr_name(1:3) .eq. "lat" ) then
          ch2 = curr_name(4:5)
          read(ch2,*)dim_n
          lat_n = max(lat_n, dim_n)
          if ( dimsz == ny ) lat_dim_id = idx
        endif
      enddo

      new_lon = .false.
      if ( lon_dim_id < 0 ) then
        !--- The input lon dimension was not found in the file
        new_lon = .true.
        if ( lon_n == 0 ) then
          lon_n = 1
        else
          lon_n = lon_n + 1
        endif
        ch2 = " "
        write(ch2,'(i2)')lon_n
        curr_name = " "
        curr_name = "lon"//trim(adjustl(ch2))
        !--- Define the new lon dimension ID
        ncstat = nf90_def_dim(fid, trim(curr_name), nx, lon_dim_id)
        call nc_error_handler(fid, ncstat, 4)

        !--- Define the new lon coordinate variable
        ncstat = nf90_def_var(fid, trim(curr_name), NF90_DOUBLE, lon_dim_id, lon_id)
        call nc_error_handler(fid, ncstat, 7)

        ncstat = nf90_put_att(fid, lon_id, "long_name", "Longitude")
        call nc_error_handler(fid, ncstat, 7)

        ncstat = nf90_put_att(fid, lon_id, "units", "degrees_east")
        call nc_error_handler(fid, ncstat, 7)
      endif

      new_lat = .false.
      if ( lat_dim_id < 0 ) then
        !--- The input lat dimension was not found in the file
        new_lat = .true.
        if ( lat_n == 0 ) then
          lat_n = 1
        else
          lat_n = lat_n + 1
        endif
        ch2 = " "
        write(ch2,'(i2)')lat_n
        curr_name = " "
        curr_name = "lat"//trim(adjustl(ch2))
        !--- Define the new lat dimension ID
        ncstat = nf90_def_dim(fid, trim(curr_name), ny, lat_dim_id)
        call nc_error_handler(fid, ncstat, 4)

        !--- Define the new lat coordinate variable
        ncstat = nf90_def_var(fid, trim(curr_name), NF90_DOUBLE, lat_dim_id, lat_id)
        call nc_error_handler(fid, ncstat, 7)

        ncstat = nf90_put_att(fid, lat_id, "long_name", "Latitude")
        call nc_error_handler(fid, ncstat, 7)

        ncstat = nf90_put_att(fid, lat_id, "units", "degrees_east")
        call nc_error_handler(fid, ncstat, 7)
      endif

      vid = -1
      do idx=1,nvars
        ncstat = nf90_Inquire_Variable(fid, idx, name=curr_name)
        call nc_error_handler(fid, ncstat, 11)
        if ( trim(adjustl(curr_name)) .eq. trim(adjustl(vname)) ) then
          !--- The input variable already exists in this file
          vid = idx
          exit
        endif
      enddo

      if ( vid<0 ) then
        !--- The input variable was not found in the file
        ncstat = nf90_def_var(fid, trim(adjustl(vname)), NF90_FLOAT, &
                              (/lon_dim_id, lat_dim_id, time_dim_id/), vid)
        call nc_error_handler(fid, ncstat, 10)
      endif

      !--- Get out of define mode
      ncstat = nf90_enddef(fid)
      call nc_error_handler(fid, ncstat, 11)

      if ( new_lon ) then
        !--- Write lon coordinate variable data if newly defined
        ncstat = nf90_put_var(fid, lon_id, lon(1:nx))
        call nc_error_handler(fid, ncstat, 12)
      endif

      if ( new_lat ) then
        !--- Write lat coordinate variable data if newly defined
        ncstat = nf90_put_var(fid, lat_id, lat(1:ny))
        call nc_error_handler(fid, ncstat, 13)
      endif

    endif

    !--- Increment the time counter
    nt = nt + 1

    ncstat = nf90_put_var( fid, time_id, curr_time, start=(/nt/) )
    call nc_error_handler(fid, ncstat, 14)

    if ( allocated(var_tmp) ) deallocate(var_tmp)
    allocate( var_tmp(nx,ny) )
    if ( nwrds == nx*ny ) then
      !---- The input data does not contain an overlap lon
      var_tmp(1:nx,1:ny) = reshape(var(1:nx*ny),(/ nx,ny/))
    elseif ( nwrds == (nx-1)*ny ) then
      !---- The input data does not contain an overlap lon
      var_tmp(1:nx-1,1:ny) = reshape(var(1:(nx-1)*ny),(/ nx-1,ny-0 /))
      var_tmp(nx,1:ny) = var_tmp(nx-1,1:ny) 
    else if (nwrds == (nx+1)*ny) then
      !---- The input data contains an overlap lon
      nxx = nx + 1
      idx2=0
      do iy=1,ny
        do ix=1,nxx
          !--- idx1 is the index into the overlap array
          idx1 = (iy-1)*nxx + ix
          if (mod(idx1,nxx).eq.0) then
            !--- This is the overlap longitude ...ignore it
            cycle
          endif
          idx2=idx2+1
          var_tmp(ix,iy) = var(idx1)
        end do
      end do
      if (idx2 .ne. nx*ny) then
        write(6,'(a)')'write_nc1: Problem removing cyclic longitude from input arr.'
        write(6,'(a,i8)')'  Grid size after removal =  ',idx2
        write(6,'(a,i8)')'       Grid size expected =  ',nx*ny
        call xit("write_nc1",-90)
      endif
    else
      write(6,'(a)')'write_nc1: Invalid input array size.'
      write(6,'(a,2i8)')'  nx, ny = ',nx,ny
      write(6,'(a,i8)')'   nwrds = ',nwrds
      flush(6)
      call xit("write_nc1",-91)
    endif
    ncstat = nf90_put_var( fid, vid, var_tmp, start=(/1_4,1_4,nt/), count=(/nx,ny,1_4/) )
    call nc_error_handler(fid, ncstat, 92)

    !--- Close the netcdf file
    ncstat = nf90_close(fid)
    call nc_error_handler(fid, ncstat, 99)

    !--- Clean up
    if ( allocated(lon)     ) deallocate(lon)
    if ( allocated(lat)     ) deallocate(lat)
    if ( allocated(var_tmp) ) deallocate(var_tmp)

  end subroutine write_nc1

end program regrid
