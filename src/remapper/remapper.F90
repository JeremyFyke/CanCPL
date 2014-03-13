!xxx #define scrip_o3mct
!xxx #define scrip_lanl15

#if defined scrip_o3mct && defined script_lanl15
  You cannot define both scrip_o3mct and scrip_lanl15
#endif

module remapper
  !--- Interpolate a 2d field
  !--- Remapping info is read from a file the first time it is required and
  !--- stored in memory. Thereafter the in memory remapping data is used.

  use ESMF
  use ESMF_UtilTypesMod
  use ESMF_IOScripMod
  use ESMF_IOGridspecMod
  use ESMF_RegridWeightGenMod
  use ESMF_RegridWeightGenCheckMod

  !--- Use the netcdf f90 interface
  use netcdf

  use ccc_netcdf, only: nc_error_handler

  use strings, only : lowerc, upperc

  use grid_desc, only : create_grid_desc, read_grid_desc_file
  use grid_desc, only : grid_desc_list, n_grid_desc_list

  use ccc_io, only : locate_file

!xxx  !--- Define constants used for various type sizes
!xxx#ifdef scrip_o3mct
!xxx  use kinds_mod, only : char_len, int_kind, real_kind, dbl_kind
!xxx#endif
!xxx#ifdef scrip_lanl15
!xxx  use SCRIP_KindsMod, only : SCRIP_i4, SCRIP_i8, SCRIP_r4, SCRIP_r8
!xxx#endif
!xxx
!xxx  !--- Some 8 byte constants used in scrip routines
!xxx  use constants, only : zero, one, two, three, four, five
!xxx  use constants, only : half, quart, bignum, tiny, pi, pi2, pih
!xxx
!xxx  !--- Normalization option identifier
!xxx  use remap_vars, only : norm_opt_none    ! = 1
!xxx  use remap_vars, only : norm_opt_dstarea ! = 2
!xxx  use remap_vars, only : norm_opt_frcarea ! = 3
!xxx#ifdef scrip_o3mct
!xxx  use remap_vars, only : norm_opt_nonorm  ! = 4
!xxx#endif
!xxx
!xxx  !--- Integer flags associated with particular map types
!xxx  use remap_vars, only : map_type_conserv  ! = 1
!xxx  use remap_vars, only : map_type_bilinear ! = 2
!xxx  use remap_vars, only : map_type_bicubic  ! = 3
!xxx  use remap_vars, only : map_type_distwgt  ! = 4
!xxx#ifdef scrip_o3mct
!xxx  use remap_vars, only : map_type_gauswgt  ! = 5
!xxx#endif

  implicit none

  private

  public :: new_map, remap1d, remap2d
  public :: fillvalue
  public :: overwrite_with

  public :: ESMF_KIND_I, ESMF_KIND_I4, ESMF_KIND_I8
  public :: ESMF_KIND_R, ESMF_KIND_R4, ESMF_KIND_R8
  public :: ESMF_KIND_L

  !--- Define a generic interface for remap1d and remap2d
  !--- to accomodate various input data array types and shapes
  interface new_map
    module procedure remap1d
    module procedure remap2d
  end interface

!  integer, parameter :: sz_i4 = selected_int_kind(9)  !-- short integer
!  integer, parameter :: sz_i8 = selected_int_kind(15) !-- long integer
!  integer, parameter :: sz_r4 = selected_real_kind(3,25)  !-- short real
!  integer, parameter :: sz_r8 = selected_real_kind(6,45)  !-- long real
!  integer, parameter :: sz_ch = 80   !-- default char length

  integer, parameter :: sz_i4 = ESMF_KIND_I4
  integer, parameter :: sz_i8 = ESMF_KIND_I8
  integer, parameter :: sz_r4 = ESMF_KIND_R4
  integer, parameter :: sz_r8 = ESMF_KIND_R8
  integer, parameter :: sz_ch = 80   !-- default char length
  !--- Default integer and real kind used by ESMF routines
  !--- Note this may be different from the default values in the calling routines
  integer, parameter :: sz_i = ESMF_KIND_I
  integer, parameter :: sz_r = ESMF_KIND_R

  logical (kind=4) :: l4var
  logical (kind=8) :: l8var
  integer, parameter :: sz_l4 = kind(l4var)
  integer, parameter :: sz_l8 = kind(l8var)

  !--- Logical variables passed into ESMF routines need to be of the same kind
  !--- as the default logical variable that was compiled into the ESMF library
  !--- On AIX, with the xlf compiler the default logical kind is the same as
  !--- the default integer kind (ie if ESMF is compiled with -qintsize=4 then
  !--- the default logical variable is also 4 bytes).
  !--- Define ESMF_KIND_L to be the ESMF default logical kind
  integer, parameter :: ESMF_KIND_L = ESMF_KIND_I

  !--- Define True and False parameters of kind default ESMF logical
  !--- to use in calls to ESMF routines
  logical(ESMF_KIND_L), parameter :: ltrue=.true., lfalse=.false.

!xxx#ifdef scrip_o3mct
!xxx  !--- int_kind, real_kind, dbl_kind are defined in kinds_mod
!xxx  integer, parameter :: sz_i4 = int_kind   !-- short integer
!xxx  integer, parameter :: sz_i8 = int_kind   !-- long integer
!xxx  integer, parameter :: sz_r4 = real_kind  !-- short real
!xxx  integer, parameter :: sz_r8 = dbl_kind   !-- long real
!xxx  integer, parameter :: sz_ch = char_len   !-- default char length
!xxx#endif
!xxx
!xxx#ifdef scrip_lanl15
!xxx  !--- int_kind, real_kind, dbl_kind are defined in kinds_mod
!xxx  integer, parameter :: sz_i4 = SCRIP_i4   !-- short integer
!xxx  integer, parameter :: sz_i8 = SCRIP_i8   !-- long integer
!xxx  integer, parameter :: sz_r4 = SCRIP_r4   !-- short real
!xxx  integer, parameter :: sz_r8 = SCRIP_r8   !-- long real
!xxx  integer, parameter :: sz_ch = 80         !-- default char length
!xxx#endif

  real (kind=ESMF_KIND_R8), parameter ::  &
      zero   = 0.0_ESMF_KIND_R8, &
      one    = 1.0_ESMF_KIND_R8, &
      two    = 2.0_ESMF_KIND_R8, &
      three  = 3.0_ESMF_KIND_R8, &
      four   = 4.0_ESMF_KIND_R8, &
      five   = 5.0_ESMF_KIND_R8, &
      half   = 0.5_ESMF_KIND_R8, &
      quart  = 0.25_ESMF_KIND_R8, &
      bignum = 1.e+20_ESMF_KIND_R8, &
      tiny   = 1.e-14_ESMF_KIND_R8, &
      pi     = 3.14159265358979323846_ESMF_KIND_R8, &
      pi2    = two*pi, &
      pih    = half*pi

  !--- Convert rad to degrees and visa versa
  real (kind=ESMF_KIND_R8), parameter :: rad2deg=180.0_ESMF_KIND_R8/pi
  real (kind=ESMF_KIND_R8), parameter :: deg2rad=pi/180.0_ESMF_KIND_R8

  integer (kind=sz_i4), parameter :: &
      norm_opt_none    = 1, &
      norm_opt_dstarea = 2, &
      norm_opt_frcarea = 3, &
      norm_opt_nonorm  = 4

  integer (kind=sz_i4), parameter :: &
      map_type_conserv  = 1, &
      map_type_bilinear = 2, &
      map_type_bicubic  = 3, &
      map_type_distwgt  = 4, &
      map_type_gauswgt  = 5

  type remap_t
    !--- A string used to uniquely identify this map
    character (len=256) :: id = " "

    !--- An ESMF route handle 
    type(ESMF_RouteHandle) :: rh

    !--- Source and destination field objects used with this remap
    type(ESMF_Field) :: src_field
    type(ESMF_Field) :: dst_field

    !--- Source and destination grid shape
    integer :: src_dims(2)
    integer :: dst_dims(2)

    !--- Source and destination coordinate values
    real(ESMF_KIND_R8), pointer, dimension(:,:) :: src_lon => null()
    real(ESMF_KIND_R8), pointer, dimension(:,:) :: src_lat => null()
    real(ESMF_KIND_R8), pointer, dimension(:,:) :: dst_lon => null()
    real(ESMF_KIND_R8), pointer, dimension(:,:) :: dst_lat => null()

    !--- Coefficients for a sparse matrix which interpolates from src_Field to dst_Field
    real(ESMF_KIND_R8), pointer, dimension(:) :: factor_list => null()

    !--- Indices for a sparse matrix which interpolates from src_Field to dst_Field
    !--- Dimension ( 2, size(factor_list) )
    !--- factorIndexList(1,:) specifies the index of the source element in src_Field
    !--- factorIndexList(2,:) specifies the index of the destination element in dst_Field
    integer(ESMF_KIND_I4), pointer, dimension(:,:) :: factor_index_list => null()

    !--- The fraction of each source cell participating in the regridding
    !--- Only valid for conservative remapping
    real(ESMF_KIND_R8), pointer, dimension(:,:) :: src_frac => null()

    !--- The fraction of each destination cell participating in the regridding
    !--- Only valid for conservative remapping
    real(ESMF_KIND_R8), pointer, dimension(:,:) :: dst_frac => null()

    !--- A list of any unmapped destination point indicies
    integer(ESMF_KIND_I4), pointer, dimension(:) :: unmapped_dst_list => null()

    !--- True if previously defined
    logical :: defined = .false.
  end type remap_t

  !--- Define a container to hold pointers to remap_t
  type remap_ptr_t
    type(remap_t), pointer :: ptr => null()
  end type remap_ptr_t

  !--- The maximum number of remaps that are held in memory
  integer, parameter :: max_remap_list = 20

  type(remap_ptr_t), pointer :: remap_list(:)

  !--- The current number of remaps that are held in memory
  integer, save :: n_remap_list = 0

!xxx  !--- Define a container to hold info for a particular remapping
!xxx  type map_t
!xxx    !--- A string used to uniquely identify this map
!xxx    character (len=256) :: id = " "
!xxx
!xxx    !--- The name of the file from which the current map was read
!xxx    character (len=256) :: file_name = " "
!xxx
!xxx    !--- A title for the current map, read from the file
!xxx    character (len=256) :: title = " "
!xxx
!xxx    !--- Integer flag to indicate map method
!xxx    !---   1 == conservative  (n_wts = 3)
!xxx    !---   2 == bilinear      (n_wts = 1)
!xxx    !---   3 == bicubic       (n_wts = 4)
!xxx    !---   4 == distwgt       (n_wts = 1)
!xxx    !---   5 == particle      (n_wts = 1)
!xxx    integer (sz_i4) :: type = 0
!xxx
!xxx    !--- Integer flag to indicate normalization option
!xxx    !---   1 == none
!xxx    !---   2 == destarea
!xxx    !---   3 == fracarea
!xxx    integer (sz_i4) :: norm_opt = 0
!xxx
!xxx    !--- Size of the source and destination grids
!xxx    integer (sz_i4) :: src_size = 0
!xxx    integer (sz_i4) :: dst_size = 0
!xxx
!xxx    !--- Number of dimensions in source and destination grids
!xxx    integer (sz_i4) :: src_ndims = 0
!xxx    integer (sz_i4) :: dst_ndims = 0
!xxx
!xxx    !--- Shape of the source and destination grids
!xxx    integer (sz_i4), dimension(:), pointer :: src_dims => null()
!xxx    integer (sz_i4), dimension(:), pointer :: dst_dims => null()
!xxx
!xxx    !--- Number of links and number of weights for this map
!xxx    integer (sz_i4) :: n_links = 0
!xxx    integer (sz_i4) :: n_wts = 0
!xxx
!xxx    !--- Source grid lat and lon of cell centers
!xxx    real (sz_r8), dimension(:), pointer :: src_lat => null()
!xxx    real (sz_r8), dimension(:), pointer :: src_lon => null()
!xxx
!xxx    !--- Destination grid lat and lon of cell centers
!xxx    real (sz_r8), dimension(:), pointer :: dst_lat => null()
!xxx    real (sz_r8), dimension(:), pointer :: dst_lon => null()
!xxx
!xxx    !--- Logical mask on source grid
!xxx    logical, dimension(:), pointer :: src_mask => null()
!xxx
!xxx    !--- Logical mask on destination grid
!xxx    logical, dimension(:), pointer :: dst_mask => null()
!xxx
!xxx    !--- Grid cell area for the source grid
!xxx    real (sz_r8), dimension(:), pointer :: src_area => null()
!xxx
!xxx    !--- Grid cell area for the destination grid
!xxx    real (sz_r8), dimension(:), pointer :: dst_area => null()
!xxx
!xxx    !--- Grid cell fraction for the source grid
!xxx    real (sz_r8), dimension(:), pointer :: src_frac => null()
!xxx
!xxx    !--- Grid cell fraction for the destination grid
!xxx    real (sz_r8), dimension(:), pointer :: dst_frac => null()
!xxx
!xxx    !--- source address for each link
!xxx    integer (sz_i4), dimension(:), pointer :: src_add => null()
!xxx
!xxx    !--- destination address for each link
!xxx    integer (sz_i4), dimension(:), pointer :: dst_add => null()
!xxx
!xxx    !--- remapping weights
!xxx    real (sz_r8), dimension(:,:), pointer :: wts => null()
!xxx  end type map_t
!xxx
!xxx  !--- Define a container to hold a pointer to map_t
!xxx  !--- which may be used to define an array of pointers or
!xxx  !--- to safely pass a pointer into a subroutine
!xxx  type map_array_t
!xxx    type(map_t), pointer :: map => null()
!xxx  end type map_array_t
!xxx
!xxx  !--- The maximum number of different maps to hold in memory
!xxx  integer (sz_i4), parameter :: max_maps = 20
!xxx
!xxx  !--- The current number of maps that are held in memory
!xxx  integer (sz_i4), save :: n_maps = 0
!xxx
!xxx  type (map_array_t), pointer :: maps(:)
!xxx
!xxx  !--- Boolean flag to indicate when initialization is required
!xxx  logical, save :: init_maps = .true.

  !--- Boolean flag to indicate that the land/ocean mask found in the
  !--- user supplied grid description files is to be used during the
  !--- calculation of interpolation weights
  !--- Note: use_file_mask is used by scrip routine grid_init
  logical, save :: use_file_mask = .false.

  integer :: verbose=0

  !--- fillvalue used to initialize output (interpolated) arrays
  real (sz_r8), parameter :: fillvalue = 1e38

  !--- Used for debugging
  !--- overwrite_with will identify a field that will over write the
  !--- output array before being returned to the calling program
  character(len=32) :: overwrite_with = " "

!-----------------------------------------------------------------
contains
!-----------------------------------------------------------------

    !===========================================================================
    !===========================================================================
    subroutine remap1d(src_arr_in, src_grid, dst_arr_out, dst_grid, src_dims, &
               map_type, src_masked, dst_masked, cyclic, normalize, &
               mask_gg, ocn_desc, check)

      !--- Input array containing data values on the source grid
      real (sz_r8), intent(in) :: src_arr_in(:)

      !--- The name of a netcdf file containing info about the source grid
      !--- This needs to be in SCRIP format similar to the following
      !---    dimensions:
      !---            grid_size = 8192 ;
      !---            grid_corners = 4 ;
      !---            grid_rank = 2 ;
      !---    variables:
      !---            int grid_dims(grid_rank) ;
      !---            double grid_center_lat(grid_size) ;
      !---                    grid_center_lat:units = "degrees" ;
      !---            double grid_center_lon(grid_size) ;
      !---                    grid_center_lon:units = "degrees" ;
      !---            int grid_imask(grid_size) ;
      !---                    grid_imask:units = "unitless" ;
      !---            double grid_corner_lat(grid_size, grid_corners) ;
      !---                    grid_corner_lat:units = "degrees" ;
      !---            double grid_corner_lon(grid_size, grid_corners) ;
      !---                    grid_corner_lon:units = "degrees" ;
      !---
      !---    // global attributes:
      !---                    :title = "T63 Gaussian Grid -- 128x64" ;
      character(*), intent(inout) :: src_grid

      !--- Output array that will contain data values on the destination grid
      real (sz_r8),  intent(out) :: dst_arr_out(:)

      !--- The name of a file containing info about the destination grid
      !--- This needs to be in the same format as src_grid
      character(*), intent(inout) :: dst_grid

      !--- The x and y dimesion sizes associated with the data in src_arr_in
      integer, intent(in) :: src_dims(2)

      !--- A string indicating the type of remapping to be done
      !--- This string is optional and the default is "bilinear"
      !--- Possible values are:
      !---     cv, conservative
      !---     bl, bilinear
      !---     bc, bicubic
      !---     dw, distwgt
      !---     gw, gauswgt
      character(*), intent(in) :: map_type

      !--- Logical input flag to indicate whether or not land/ocean masks supplied
      !--- in the files src_grid and dst_grid will be used during the creation
      !--- of interpolation weights and associated map info
      !--- src/dst_masked = T means masks will be used as found in src_grid/dst_grid
      !--- src/dst_masked = F means masks will not be used (ie all grid points will
      !---            participate in the weights calculation)
      logical, intent(in) :: src_masked
      logical, intent(in) :: dst_masked

      !--- Logical input flag to indicate whether or not a cyclic longitude
      !--- will be added to the output interpolant
      logical, intent(in) :: cyclic

      !--- A string indicating the normalization option used for this map
      !--- This string is optional and the default is "fracArea"
      !--- Possible values are:
      !---     none
      !---     fracArea
      !---     destArea
      character(*), intent(in), optional :: normalize

      !--- The name of a CCCma binary file containing a gaussian grid land mask
      !---   -1 for land, anything else is not-land
      !--- This file must be consistent with the gaussian grid to be created
      !--- Only used if create_grid_desc is called below
      character(*), intent(in), optional :: mask_gg
      logical :: use_mask_gg

      !--- The name of a CCCma binary file containing ocean data description info
      !--- This file must define: LON, LONH, LAT, LATH, Z, ZH, ZBOT
      !--- Only used if create_grid_desc is called below
      character(*), intent(in), optional :: ocn_desc
      logical :: use_ocn_desc

      logical, intent(in), optional :: check
      logical :: check_remap

      !--- local
      real (sz_r8), dimension(:), allocatable :: grad1,grad2,grad3
      real (sz_r8), dimension(:), allocatable :: tmp_arr
      real (sz_r8), dimension(:), allocatable :: src_arr, dst_arr
      integer (sz_i4), dimension(:), allocatable :: tmp_idx

      integer :: idx1, idx2, ix, iy, n, curr_map
      integer :: nx_src, ny_src, nx_dst, ny_dst
      integer :: src_size, dst_size
      integer :: nx, ny

      integer (sz_i4) :: dstadd, srcadd
      real (sz_r8) :: wt1, wt2, wt3, wt4

      character( 64) :: this_map_type, this_norm_opt
      character(256) :: remap_file1_name, remap_file2_name
      character(512) :: map_id, strng, wgt_file, file_name_nc

      logical :: ok, src_olap, dst_olap
      logical :: remote_src_grid, remote_dst_grid
      logical :: second_order_conserv = .false.
      logical :: use_src_mask, use_dst_mask
      logical :: save_weights

      integer :: idx_src_grid = -1
      integer :: idx_dst_grid = -1
      character(64) :: grid_id

      !--- A local variable to contain the route handle returned from create_remap_esmf
      type(ESMF_RouteHandle) :: curr_route_handle

      !--- Generic source and destination fields returned from create_remap_esmf
      type(ESMF_Field) :: curr_src_field
      type(ESMF_Field) :: curr_dst_field

      !--- Pointers returned by ESMF_FieldGet and used to assign field data arrays
      real(ESMF_KIND_R8), pointer, dimension(:,:) :: src_ptr => null()
      real(ESMF_KIND_R8), pointer, dimension(:,:) :: dst_ptr => null()
      real(ESMF_KIND_R8), pointer, dimension(:,:) :: err_ptr => null()

      !--- Pointers used to pass coordinate values to subroutines
      real(ESMF_KIND_R8), pointer, dimension(:) :: lon1d_ptr => null()
      real(ESMF_KIND_R8), pointer, dimension(:) :: lat1d_ptr => null()

      !--- The time passed to write_field_nc
      real(ESMF_KIND_R8) :: curr_time=0

      !--- ESMF return status
      integer(ESMF_KIND_I) :: rc

      !--- The name of variable passed to write_field_nc
      character(256) :: var_name

      integer :: curr_remap

      logical, save :: first_call = .true.
      integer, save :: n_call = 0

      n_call = n_call + 1

      if ( present(check) ) then
        check_remap = check
      else
        check_remap = .false.
      endif

      if ( check_remap ) then
        save_weights = .true.
      else
        save_weights = .false.
      endif

      !--- The first time through allocate space for the remap list
      if ( .not. associated(remap_list) ) allocate( remap_list(max_remap_list) )

      if (first_call) then
        first_call = .false.
        !--- Initialize ESMF
        call ESMF_Initialize ( defaultCalKind=ESMF_CALKIND_GREGORIAN, &
                                defaultlogfilename="Remapper.Log", &
                                logkindflag=ESMF_LOGKIND_MULTI, rc=rc)
        if (rc /= ESMF_SUCCESS) call ErrorMsgAndAbort(0)
      endif

!xxx      if (init_maps) then
!xxx        allocate( maps(max_maps) )
!xxx        init_maps = .false.
!xxx      endif

      !--- User supplied shape for src_arr
      nx_src = src_dims(1)
      ny_src = src_dims(2)

      !--- Define the type of remap
      this_map_type = lowerc( trim(adjustl(map_type)) )
      select case(trim(this_map_type))
        case ('cv', 'conservative')
        case ('bl', 'bilinear')
        case ('patch')
        case ('stod', 'nearest_stod')
        case ('dtos', 'nearest_dtos')
        case default
          write(6,'(2a)')'remap1d: Invalid map_type ', trim(this_map_type)
          call xit("remap1d",-1)
      end select

      !--- Determine if land/ocean masks supplied in the input grid
      !--- description files will be used
      use_src_mask = src_masked
      use_dst_mask = dst_masked

      !--- Define the normalization option
      if ( present(normalize) ) then
        !--- User supplied
        this_norm_opt = lowerc( trim(adjustl(normalize)) )
      else
        !--- Default
        this_norm_opt = 'fracarea'
      endif
      select case(trim(this_norm_opt))
        case ('none')
        case ('fracarea')
        case ('destarea')
        case default
          write(6,'(2a)')'remap1d: Invalid normalize ', trim(this_norm_opt)
          call xit("remap1d",-2)
      end select

      !--- Ensure the input grid description files exist, if not then create it
      if ( .not. locate_file(trim(src_grid),remote_src_grid) ) then
        !--- If create_grid_desc is successful it will reset src_grid to the name
        !--- of the grid description file that it creates
        !--- If create_grid_desc fails, it will abort
        grid_id = " "
        grid_id = trim(adjustl(src_grid))
        use_mask_gg = .false.
        if ( present(mask_gg) ) then
          if (len_trim(mask_gg) > 0) use_mask_gg = .true.
        endif
        use_ocn_desc = .false.
        if ( present(ocn_desc) ) then
          if (len_trim(ocn_desc) > 0) use_ocn_desc = .true.
        endif
        if ( use_mask_gg .and. use_ocn_desc ) then
          !--- Pass both ocn_desc and mask_gg even though only one will be used
          call create_grid_desc( grid_id, src_grid, idx_src_grid, &
                 ocn_desc=trim(ocn_desc), mask_gg=trim(mask_gg) )
        else if ( use_mask_gg ) then
          !--- Pass mask_gg
          call create_grid_desc( grid_id, src_grid, idx_src_grid, &
                 mask_gg=trim(mask_gg) )
        else if ( use_ocn_desc ) then
          !--- Pass ocn_desc
          call create_grid_desc( grid_id, src_grid, idx_src_grid, &
                 ocn_desc=trim(ocn_desc) )
        else
          call create_grid_desc( grid_id, src_grid, idx_src_grid )
        endif
      endif

      !--- Ensure the output grid description files exist, if not then create it
      if ( .not. locate_file(trim(dst_grid),remote_dst_grid) ) then
        !--- If create_grid_desc is successful it will reset dst_grid to the name
        !--- of the grid description file that it creates
        !--- If create_grid_desc fails, it will abort
        grid_id = " "
        grid_id = trim(adjustl(dst_grid))
        use_mask_gg = .false.
        if ( present(mask_gg) ) then
          if (len_trim(mask_gg) > 0) use_mask_gg = .true.
        endif
        use_ocn_desc = .false.
        if ( present(ocn_desc) ) then
          if (len_trim(ocn_desc) > 0) use_ocn_desc = .true.
        endif
        if ( use_mask_gg .and. use_ocn_desc ) then
          !--- Pass both ocn_desc and mask_gg even though only one will be used
          call create_grid_desc( grid_id, dst_grid, idx_dst_grid, &
                 ocn_desc=trim(ocn_desc), mask_gg=trim(mask_gg) )
        else if ( use_mask_gg ) then
          !--- Pass mask_gg
          call create_grid_desc( grid_id, dst_grid, idx_dst_grid, &
                 mask_gg=trim(mask_gg) )
        else if ( use_ocn_desc ) then
          !--- Pass ocn_desc
          call create_grid_desc( grid_id, dst_grid, idx_dst_grid, &
                 ocn_desc=trim(ocn_desc) )
        else
          call create_grid_desc( grid_id, dst_grid, idx_dst_grid )
        endif
      endif

      !--- Determine the unique map index associated with the current
      !--- source and destination grids and mapping options
      !--- Create new remapping info and store in remap_list if this map does not exist
      curr_remap = create_remap_esmf(src_grid, dst_grid, &
                   this_map_type, this_norm_opt, use_src_mask, use_dst_mask, &
                   save_weights, wgt_file)

      if ( check_remap ) then
        if (verbose > -1) then
          if ( associated(remap_list(curr_remap)%ptr%unmapped_dst_list) ) then
            !--- Print out all unmapped destination points
            write(6,*)' '
            write(6,*)'All ',size(remap_list(curr_remap)%ptr%unmapped_dst_list), &
              ' unmapped destination points:'
            nx = remap_list(curr_remap)%ptr%dst_dims(1)
            do idx1=1,size(remap_list(curr_remap)%ptr%unmapped_dst_list)
              idx2 = remap_list(curr_remap)%ptr%unmapped_dst_list(idx1)
              call idx2d_from_1d(ix,iy,idx2,nx)
              write(6,*)'addr,ix,iy,lon,lat = ',idx2,ix,iy, &
                  remap_list(curr_remap)%ptr%dst_lon(ix,iy), &
                  remap_list(curr_remap)%ptr%dst_lat(ix,iy)
            enddo
          endif
        endif

        !--- Print some info generated by interpolating a known function (2 + cos(lat)**2 * cos(2*lon))
        call ESMF_RegridWeightGenCheck(wgt_file, rc=rc)
        if (rc /= ESMF_SUCCESS) call ErrorMsgAndAbort(0)
      endif

      !--- Define src_size and dst_size as the total number of cells in the source and
      !--- destination grids, according to data read from each grid description file
      src_size = remap_list(curr_remap)%ptr%src_dims(1) * remap_list(curr_remap)%ptr%src_dims(2)
      dst_size = remap_list(curr_remap)%ptr%dst_dims(1) * remap_list(curr_remap)%ptr%dst_dims(2)

      !--- Verify that the input nx_src and ny_src are consistent with this map
      ok = .false.
      if ( ( nx_src == remap_list(curr_remap)%ptr%src_dims(1)     .or.  &
             nx_src == remap_list(curr_remap)%ptr%src_dims(1)+1 ) .and. &
             ny_src == remap_list(curr_remap)%ptr%src_dims(2)             ) ok = .true.
      if ( .not. ok ) then
        write(6,'(a)')'remap1d: Input nx_src and ny_src are inconsistent with current remap.'
        write(6,'(a,2i8)')'  Input nx_src,ny_src = ',nx_src,ny_src
        write(6,'(a,2i8)')'        Require nx,ny = ',remap_list(curr_remap)%ptr%src_dims(1), &
                                                     remap_list(curr_remap)%ptr%src_dims(2)
        call xit("remap1d",-7)
      endif

      !--- Determine if the input src_arr contains a cyclic longitude
      src_olap = .false.
      if ( nx_src == remap_list(curr_remap)%ptr%src_dims(1) + 1 ) src_olap = .true.

      !--- The user detemines whether or not the output array
      !--- will contain a cyclic longitude
      dst_olap = cyclic

      !--- Verify that the input src_arr_in and dst_arr_out sizes are sufficient
      if ( size(src_arr_in) < src_size ) then
        write(6,'(a)')'remap1d: Input src_arr size is too small.'
        write(6,'(a,i8)')'     Input size = ',size(src_arr_in)
        write(6,'(a,i8)')'  Required size = ',src_size
        call xit("remap1d",-5)
      endif
      if ( dst_olap ) then
        !--- Need space for the overlap lon
        idx2 = dst_size + remap_list(curr_remap)%ptr%dst_dims(2)
      else
        idx2 = dst_size
      endif
      if ( size(dst_arr_out) < idx2 ) then
        write(6,'(a)')'remap1d: Input dst_arr size is too small.'
        write(6,'(a,i8)')'     Input size = ',size(dst_arr_out)
        write(6,'(a,i8)')'  Required size = ',idx2
        call xit("remap1d",-6)
      endif

      !--- Allocate space for the internal src_arr and assign it from the user
      !--- supplied src_arr_in after removing any overlap longitude
      if ( allocated(src_arr) ) deallocate(src_arr)
      allocate( src_arr(src_size) )

      if ( src_olap ) then
        !--- Remove the overlapping longitude from the input source array
        idx2=0
        do iy=1,ny_src
          do ix=1,nx_src
            idx1 = (iy-1)*nx_src + ix
            if (mod(idx1,nx_src).eq.0) then
              !--- This is the overlap longitude ...ignore it
              cycle
            endif
            idx2=idx2+1
            src_arr(idx2) = src_arr_in(idx1)
          end do
        end do
        if (idx2 .ne. src_size) then
          write(6,'(a)')'remap1d: Problem removing cyclic longitude from src_arr.'
          write(6,'(a,i8)')'  Grid size after removal =  ',idx2
          write(6,'(a,i8)')'       Grid size expected =  ',src_size
          call xit("remap1d",-8)
        endif
      else
        !--- Simply copy src_arr_in to src_arr
        src_arr(1:src_size) = src_arr_in(1:src_size)
      endif

      !--- Copy the input source array into the src field used by ESMF_FieldRegrid
      call ESMF_FieldGet( remap_list(curr_remap)%ptr%src_field, farrayPtr=src_ptr, rc=rc )
      if (rc /= ESMF_SUCCESS) call ErrorMsgAndAbort(0)

      if ( associated(src_ptr) ) then
        src_ptr = reshape( src_arr, (/ size(src_ptr,dim=1), size(src_ptr,dim=2) /) )
      else
        write(*,*)'Failed to get valid src_ptr from ESMF_FieldGet'
        call xit("remap1d",-1)
      endif
      deallocate( src_arr )

!      if (check_remap) then
!        !--- Interpolate a test function rather than the input source values
!        src_ptr = two + cos(deg2rad*remap_list(curr_remap)%ptr%src_lat)**2 &
!                      * cos(two*deg2rad*remap_list(curr_remap)%ptr%src_lon)
!      endif

      !--- Get a pointer to the array in dst_field
      call ESMF_FieldGet( remap_list(curr_remap)%ptr%dst_field, farrayPtr=dst_ptr, rc=rc)
      if (rc /= ESMF_SUCCESS) call ErrorMsgAndAbort(0)

      if ( associated(dst_ptr) ) then
        !--- Initialize the destination array with fillvalue
        dst_ptr = fillvalue
      else
        write(*,*)'Failed to get valid dst_ptr from ESMF_FieldGet'
        call xit("remap1d",-1)
      endif

      !--- Regrid this field
      call ESMF_FieldRegrid( routehandle = remap_list(curr_remap)%ptr%rh, &
                             srcField = remap_list(curr_remap)%ptr%src_field, &
                             dstField = remap_list(curr_remap)%ptr%dst_field, &
                           zeroregion = ESMF_REGION_SELECT,   &
                            checkflag = ltrue,                &
                                    rc = rc )
      if (rc /= ESMF_SUCCESS) call ErrorMsgAndAbort(0)

      !--- Copy the destination field produced by ESMF_FieldRegrid to dst_arr_out
      if ( associated(dst_ptr) ) then

!        if (check_remap) then
!          !--- Return the error from interpolating the test function rather than
!          !--- the input source values interpolated onto the destination grid
!          allocate( err_ptr(size(dst_ptr,dim=1), size(dst_ptr,dim=2)) )
!          err_ptr = two + cos(deg2rad*remap_list(curr_remap)%ptr%dst_lat)**2 &
!                        * cos(two*deg2rad*remap_list(curr_remap)%ptr%dst_lon)
!          dst_ptr = dst_ptr - err_ptr
!          deallocate( err_ptr )
!        endif

        if ( dst_olap ) then
          !--- Add a cyclic longitude to the output data
          nx = remap_list(curr_remap)%ptr%dst_dims(1)
          ny = remap_list(curr_remap)%ptr%dst_dims(2)
          if ( nx /= size(dst_ptr,dim=1) .or. ny /= size(dst_ptr,dim=2) ) then
            write(6,'(a)')'remap1d: Destination nx or ny are inconsistent with current remap.'
            write(6,'(a,2i8)')'    Destination nx,ny = ',nx,ny
            write(6,'(a,2i8)')'        Require nx,ny = ',size(dst_ptr,dim=1), &
                                                         size(dst_ptr,dim=2)
            call xit("remap1d",-7)
          endif

          dst_arr_out = reshape( transpose( &
                           reshape(transpose(dst_ptr), (/ ny,nx+1 /), pad=dst_ptr(1,:)) ), &
                           (/ (nx+1)*ny /) )
        else
          !--- Return the interpolated array without any extra columns
          dst_arr_out = reshape(dst_ptr, (/ dst_size /))
        endif

      else
        write(*,*)'Failed to get valid dst_ptr from ESMF_FieldGet'
        call xit("remap1d",-1)
      endif

      if (check_remap) then
        stop
      endif

      if ( .false. ) then
        curr_time = n_call
        file_name_nc = 'var.nc'
        var_name = " "
        write(var_name,'(a,i3.3)')'xxy',n_call

        !--- Define local lon and lat vectors
        nx = remap_list(curr_remap)%ptr%dst_dims(1)
        ny = remap_list(curr_remap)%ptr%dst_dims(2)
        allocate( lon1d_ptr(nx), lat1d_ptr(ny) )
        lon1d_ptr(:) = remap_list(curr_remap)%ptr%dst_lon(:,1)
        lat1d_ptr(:) = remap_list(curr_remap)%ptr%dst_lat(1,:)

        !--- Write the interpolated field to a netcdf file
        call write_field_nc(file_name_nc, dst_ptr, lon1d_ptr, lat1d_ptr, &
                               curr_time, var_name=var_name, rc=rc)
        if (rc /= ESMF_SUCCESS) call ErrorMsgAndAbort(0)

        deallocate(lon1d_ptr, lat1d_ptr)
      endif

      !--- Clean up
      nullify( src_ptr, dst_ptr )

    end subroutine remap1d

    subroutine idx2d_from_1d(ix, iy, addr, nx)
      !--- Calculate the x and y indicies of a 2D array in column-major order
      !--- using nx = size(xdim) and the index (addr) in a 1D array corresponding
      !--- with the sequential layout in memory of the 2D array

      implicit none
      integer, intent(out) :: ix, iy
      integer, intent(in)  :: addr, nx

      ix = 1 + mod(addr-1,nx)
      iy = (addr-1)/nx + 1
    end subroutine idx2d_from_1d

    !===========================================================================
    !--- remap2d is a wrapper that call remap1d but supports 2d arrays as input
    !===========================================================================
    subroutine remap2d(fld_in, src_grid, fld_out, dst_grid, map_type, &
               src_masked, dst_masked, cyclic, normalize, &
               mask_gg, ocn_desc, check)

      !--- Input array containing data values on the source grid
      !--- This array must be dimesioned either (nx,ny) or (nx+1,ny) where
      !--- nx and ny are the array dimensions read from the src_grid file
      real (sz_r8), dimension(:,:), intent(in) :: fld_in(:,:)

      !--- The name of a file containing info about the source grid
      !--- This needs to be in a format suitable for input to the scrip driver
      character(*), intent(inout) :: src_grid

      !--- Output array that will contain data values on the destination grid
      !--- This array must be dimesioned either (nx,ny) or (nx+1,ny) where
      !--- nx and ny are the array dimensions read from the dst_grid file
      real (sz_r8), dimension(:,:), intent(out) :: fld_out(:,:)

      !--- The name of a file containing info about the destination grid
      !--- This needs to be in a format suitable for input to the scrip driver
      character(*), intent(inout) :: dst_grid

      !--- A string indicating the type of remapping to be done
      !--- This string is optional and the default is "bilinear"
      !--- Possible values are:
      !---     conservative
      !---     bilinear
      !---     bicubic
      !---     distwgt
      !---     gauswgt
      character(*), intent(in) :: map_type

      !--- Logical input flag to indicate whether or not land/ocean masks supplied
      !--- in the files src_grid and dst_grid will be used during the creation
      !--- of interpolation weights and associated map info
      !--- src/dst_masked = T means masks will be used as found in src_grid/dst_grid
      !--- src/dst_masked = F means masks will not be used (ie all grid points will
      !---            participate in the weights calculation)
      logical, intent(in) :: src_masked
      logical, intent(in) :: dst_masked

      !--- Logical input flag to indicate whether or not a cyclic longitude
      !--- will be added to the output interpolant
      logical, intent(in) :: cyclic

      !--- A string indicating the nomalization option used for this map
      !--- This string is optional and the default is "fracArea"
      !--- Possible values are:
      !---     none
      !---     fracArea
      !---     destArea
      character(*), intent(in), optional :: normalize

      !--- The name of a CCCma binary file containing a gaussian grid land mask
      !---   -1 for land, anything else is not-land
      !--- This file must be consistent with the gaussian grid to be created
      !--- Only used if create_grid_desc is called below
      character(*), intent(in), optional :: mask_gg
      logical :: use_mask_gg

      !--- The name of a CCCma binary file containing ocean data description info
      !--- This file must define: LON, LONH, LAT, LATH, Z, ZH, ZBOT
      !--- Only used if create_grid_desc is called below
      character(*), intent(in), optional :: ocn_desc
      logical :: use_ocn_desc

      logical, intent(in), optional :: check
      logical :: check_remap

      !--- local
      real (sz_r8), dimension(:), allocatable :: src_arr_in, dst_arr_out

      integer :: idx1, idx2, n, curr_map
      integer :: nx_src, ny_src, nx_dst, ny_dst
      integer :: src_dims(2)

      integer (sz_i4) :: dstadd, srcadd
      real (sz_r8) :: wt1, wt2, wt3, wt4

      character( 64) :: this_map_type, this_norm_opt
      character(256) :: remap_file1_name, remap_file2_name
      character(512) :: map_id, strng

      logical :: src_olap, dst_olap, ok

      if ( present(check) ) then
        check_remap = check
      else
        check_remap = .false.
      endif

      nx_src = size(fld_in,  dim=1)
      ny_src = size(fld_in,  dim=2)
      nx_dst = size(fld_out, dim=1)
      ny_dst = size(fld_out, dim=2)

      src_dims(1) = nx_src
      src_dims(2) = ny_src

      allocate( src_arr_in(nx_src*ny_src) )
      allocate( dst_arr_out(nx_dst*ny_dst) )

      !--- Copy the input source array to a local 1D array
      src_arr_in = reshape( fld_in, (/nx_src*ny_src /) )

      if ( present(normalize) .and. present(mask_gg) .and. present(ocn_desc) ) then
        call remap1d(src_arr_in, src_grid, dst_arr_out, dst_grid, src_dims, &
                     trim(map_type), src_masked, dst_masked, cyclic, normalize=trim(normalize), &
                     mask_gg=trim(mask_gg), ocn_desc=trim(ocn_desc), check=check_remap )

      else if ( present(normalize) .and. present(mask_gg) ) then
        call remap1d(src_arr_in, src_grid, dst_arr_out, dst_grid, src_dims, &
                     trim(map_type), src_masked, dst_masked, cyclic, normalize=trim(normalize), &
                     mask_gg=trim(mask_gg), check=check_remap )

      else if ( present(normalize) .and. present(ocn_desc) ) then
        call remap1d(src_arr_in, src_grid, dst_arr_out, dst_grid, src_dims, &
                     trim(map_type), src_masked, dst_masked, cyclic, normalize=trim(normalize), &
                     ocn_desc=trim(ocn_desc), check=check_remap )

      else if ( present(ocn_desc) .and. present(mask_gg) ) then
        call remap1d(src_arr_in, src_grid, dst_arr_out, dst_grid, src_dims, &
                     trim(map_type), src_masked, dst_masked, cyclic, &
                     mask_gg=trim(mask_gg), ocn_desc=trim(ocn_desc), check=check_remap )

      else if ( present(normalize) ) then
        call remap1d(src_arr_in, src_grid, dst_arr_out, dst_grid, src_dims, &
                     trim(map_type), src_masked, dst_masked, cyclic, &
                     normalize=trim(normalize), check=check_remap )

      else if ( present(mask_gg) ) then
        call remap1d(src_arr_in, src_grid, dst_arr_out, dst_grid, src_dims, &
                     trim(map_type), src_masked, dst_masked, cyclic, &
                     mask_gg=trim(mask_gg), check=check_remap )

      else if ( present(ocn_desc) ) then
        call remap1d(src_arr_in, src_grid, dst_arr_out, dst_grid, src_dims, &
                     trim(map_type), src_masked, dst_masked, cyclic, &
                     ocn_desc=trim(ocn_desc), check=check_remap )

      else
        call remap1d(src_arr_in, src_grid, dst_arr_out, dst_grid, src_dims, &
                      trim(map_type), src_masked, dst_masked, cyclic, check=check_remap)

      endif

      !--- Return the interpolant to the 2D output array
      fld_out = reshape( dst_arr_out, (/nx_dst,ny_dst/) )

      deallocate( src_arr_in, dst_arr_out )

    end subroutine remap2d

    !===========================================================================
    !===========================================================================
    function def_map_id(src_grid_file, dst_grid_file, &
               map_type, norm_opt_in, use_src_mask, use_dst_mask) &
      result(map_id)
      !===============================================================
      !--- define a map_id that will be unique for the current
      !--- source and destination grids and current mapping
      !===============================================================
      character(512) :: map_id
      character(*), intent(in) :: src_grid_file
      character(*), intent(in) :: dst_grid_file
      character(*), intent(in) :: map_type
      character(*), intent(in) :: norm_opt_in
      logical,      intent(in) :: use_src_mask
      logical,      intent(in) :: use_dst_mask

      !--- local
      integer :: idx0
      character(256) :: strng1, strng2

      !--- Extract just the file basename (ie ignore any part of the
      !--- path name before the last "/") from the input source and
      !--- destination grid file names
      idx0 = 1 + max(index(src_grid_file,'/',back=.true.),0)
      strng1 = " "
      strng1 = trim(src_grid_file(idx0:))
      idx0 = 1 + max(index(dst_grid_file,'/',back=.true.),0)
      strng2 = " "
      strng2 = trim(dst_grid_file(idx0:))
      map_id = " "
      map_id = trim(adjustl(strng1))   //"|"// &
               trim(adjustl(strng2))   //"|"// &
               trim(adjustl(map_type)) //"|"// &
               trim(adjustl(norm_opt_in))
      if ( use_src_mask .and. use_dst_mask ) then
        !--- This remap will incorporate the integer mask supplied in
        !--- both the source and destination grid description files
        map_id = trim(map_id)//"|srcMask|dstMask"
      else if ( use_src_mask ) then
        !--- This remap will incorporate the integer mask supplied
        !--- in the source grid description file
        map_id = trim(map_id)//"|srcMask|NoMask"
      else if ( use_dst_mask ) then
        !--- This remap will incorporate the integer mask supplied
        !--- in the destination grid description file
        map_id = trim(map_id)//"|NoMask|dstMask"
      else
        !--- No mask is used, all grid points will participate in the remap
        map_id = trim(map_id)//"|NoMask|NoMask"
      endif
    end function def_map_id

!xxx    !===========================================================================
!xxx    !===========================================================================
!xxx      subroutine read_remap_file(map, file_name)
!xxx        !===============================================================
!xxx        !--- Read remap data from a file and populate the supplied map container
!xxx        !===============================================================
!xxx
!xxx        !--- Container to hold current remapping variables
!xxx        type(map_t), intent(out) :: map
!xxx
!xxx        !--- Name of file containing remap data
!xxx        character(*), intent(in) :: file_name
!xxx
!xxx        !--- local
!xxx
!xxx        !--- map_method    ...character string for map_type
!xxx        !--- normalize_opt ...character string for normalization option
!xxx        !--- convention    ...character string for output convention
!xxx        character(256) :: map_method, normalize_opt, convention
!xxx
!xxx        integer (kind=4) :: ncstat, ncfid, ncvid
!xxx        integer (kind=4), allocatable, dimension(:) :: imask
!xxx        integer :: idx, ic
!xxx
!xxx        !---------------------------------------------------------------
!xxx
!xxx        !--- Open the remap data file
!xxx        ncstat = nf90_open(file_name, NF90_NOWRITE, ncfid)
!xxx        call nc_error_handler(ncfid, ncstat, 1)
!xxx
!xxx        !--- Assign the file_name attribute
!xxx        map%file_name = trim(adjustl(file_name))
!xxx
!xxx!xxx        !--- Replace any blanks with underscore in this title
!xxx!xxx        !--- and convert upper case letters to lower case
!xxx!xxx        this_map_name = adjustl(this_map_name)
!xxx!xxx        do idx=1,len_trim(this_map_name)
!xxx!xxx          if (this_map_name(idx:idx) == " ") then
!xxx!xxx            this_map_name(idx:idx) = '_'
!xxx!xxx          else
!xxx!xxx            ic = iachar(this_map_name(idx:idx))
!xxx!xxx            if (ic >= 65 .and. ic <= 90) then
!xxx!xxx              !--- This is one of [A-Z] ...convert to lower case
!xxx!xxx              this_map_name(idx:idx) = achar(ic+32)
!xxx!xxx            endif
!xxx!xxx          endif
!xxx!xxx        enddo
!xxx!xxx        if ( trim(adjustl(this_map_name)) /=
!xxx!xxx     &       trim(adjustl(map_name)) ) then
!xxx!xxx          !--- The input map name does not match that read from the file
!xxx!xxx          write(6,'(2a)')
!xxx!xxx     &      "read_remap_file: Invalid map id found in ",trim(file_name)
!xxx!xxx          write(6,'(2a)')'  Expected map id: ',trim(map_name)
!xxx!xxx          write(6,'(2a)')'     Found map id: ',trim(this_map_name)
!xxx!xxx          !--- Close the netcdf file and abort
!xxx!xxx          ncstat = nf90_close(ncfid)
!xxx!xxx          call xit("read_remap_file",-1)
!xxx!xxx        endif
!xxx!xxx
!xxx!xxx        !--- Assign the current map id
!xxx!xxx        map%id = trim(adjustl(map_name))
!xxx
!xxx        !--- Read and assign the "title" attribute
!xxx        map%title = ' '
!xxx        ncstat = nf90_get_att(ncfid,NF90_GLOBAL,'title',map%title)
!xxx        call nc_error_handler(ncfid, ncstat, 2)
!xxx
!xxx        if (verbose > 0) then
!xxx          write(6,*)'Reading remapping:',trim(map%title)
!xxx          write(6,*)'        From file:',trim(file_name)
!xxx        endif
!xxx
!xxx        !--- Read normalization option
!xxx        normalize_opt = ' '
!xxx        ncstat = nf90_get_att(ncfid, NF90_GLOBAL, 'normalization', normalize_opt)
!xxx        call nc_error_handler(ncfid, ncstat, 3)
!xxx
!xxx        !--- Assign the integer flag value associated with this option
!xxx        select case(normalize_opt)
!xxx        case ('none')
!xxx          map%norm_opt = norm_opt_none
!xxx        case ('fracarea')
!xxx          map%norm_opt = norm_opt_frcarea
!xxx        case ('destarea')
!xxx          map%norm_opt = norm_opt_dstarea
!xxx#ifdef scrip_o3mct
!xxx        case ('nonorm')
!xxx          map%norm_opt = norm_opt_nonorm
!xxx#endif
!xxx        case default
!xxx          write(6,'(2a)')'read_remap_file: Invalid normalization option ',trim(normalize_opt)
!xxx          call xit("read_remap_file",-1)
!xxx        end select
!xxx
!xxx        !--- Get the type of mapping from the global "map_method" attribute
!xxx        map_method = ' '
!xxx        ncstat = nf90_get_att(ncfid, NF90_GLOBAL, 'map_method', map_method)
!xxx        call nc_error_handler(ncfid, ncstat, 4)
!xxx
!xxx        !--- Assign the integer flag value associated with this map method
!xxx        select case(map_method)
!xxx        case('Conservative remapping')
!xxx          map%type = map_type_conserv
!xxx        case('Bilinear remapping')
!xxx          map%type = map_type_bilinear
!xxx        case('Distance weighted avg of nearest neighbors')
!xxx          map%type = map_type_distwgt
!xxx        case('Bicubic remapping')
!xxx          map%type = map_type_bicubic
!xxx#ifdef scrip_o3mct
!xxx        case('Gaussian weighted avg of nearest neighbors')
!xxx          map%type = map_type_gauswgt
!xxx#endif
!xxx        case default
!xxx          write(6,'(2a)')'read_remap_file: Invalid map type ',trim(map_method)
!xxx          call xit("read_remap_file",-2)
!xxx        end select
!xxx
!xxx        !--- Ensure this file uses the SCRIP convention
!xxx        convention = ' '
!xxx        ncstat = nf90_get_att(ncfid, NF90_GLOBAL, 'conventions', convention)
!xxx        call nc_error_handler(ncfid, ncstat, 5)
!xxx
!xxx        if (trim(adjustl(convention)) /= 'SCRIP') then
!xxx          write(6,'(2a)')'read_remap_file: Invalid convention ',trim(convention)
!xxx          call xit("read_remap_file",-3)
!xxx        endif
!xxx
!xxx        !--- Read source grid size
!xxx        ncstat = nf90_inq_dimid(ncfid, 'src_grid_size', ncvid)
!xxx        call nc_error_handler(ncfid, ncstat, 6)
!xxx        ncstat = nf90_inquire_dimension(ncfid, ncvid, len=map%src_size)
!xxx        call nc_error_handler(ncfid, ncstat, 7)
!xxx
!xxx        !--- Read destination grid size
!xxx        ncstat = nf90_inq_dimid(ncfid, 'dst_grid_size', ncvid)
!xxx        call nc_error_handler(ncfid, ncstat, 8)
!xxx        ncstat = nf90_inquire_dimension(ncfid, ncvid, len=map%dst_size)
!xxx        call nc_error_handler(ncfid, ncstat, 9)
!xxx
!xxx        !--- Read number of dims in source grid
!xxx        ncstat = nf90_inq_dimid(ncfid, 'src_grid_rank', ncvid)
!xxx        call nc_error_handler(ncfid, ncstat, 10)
!xxx        ncstat = nf90_inquire_dimension(ncfid, ncvid, len=map%src_ndims)
!xxx        call nc_error_handler(ncfid, ncstat, 11)
!xxx
!xxx        !---  Read number of dims in destination grid
!xxx        ncstat = nf90_inq_dimid(ncfid, 'dst_grid_rank', ncvid)
!xxx        call nc_error_handler(ncfid, ncstat, 12)
!xxx        ncstat = nf90_inquire_dimension(ncfid, ncvid, len=map%dst_ndims)
!xxx        call nc_error_handler(ncfid, ncstat, 13)
!xxx
!xxx        !--- Read the number of links for this map
!xxx        ncstat = nf90_inq_dimid(ncfid, 'num_links', ncvid)
!xxx        call nc_error_handler(ncfid, ncstat, 14)
!xxx        ncstat = nf90_inquire_dimension(ncfid, ncvid, len=map%n_links)
!xxx        call nc_error_handler(ncfid, ncstat, 15)
!xxx
!xxx        !--- Read number of weights for this map
!xxx        ncstat = nf90_inq_dimid(ncfid, 'num_wgts', ncvid)
!xxx        call nc_error_handler(ncfid, ncstat, 16)
!xxx        ncstat = nf90_inquire_dimension(ncfid, ncvid, len=map%n_wts)
!xxx        call nc_error_handler(ncfid, ncstat, 17)
!xxx
!xxx        !---------------------------------------------------------------
!xxx        !--- Allocate space for weights etc
!xxx
!xxx        !--- Input/Output grid shape
!xxx        allocate( map%src_dims( map%src_ndims ) )
!xxx        allocate( map%dst_dims( map%dst_ndims ) )
!xxx
!xxx        !--- Latitude and longitude of grid cell centers
!xxx        allocate( map%src_lat( map%src_size ) )
!xxx        allocate( map%src_lon( map%src_size ) )
!xxx        allocate( map%dst_lat( map%dst_size ) )
!xxx        allocate( map%dst_lon( map%dst_size ) )
!xxx
!xxx        !--- Grid cell fraction and area
!xxx        allocate( map%src_area( map%src_size ) )
!xxx        allocate( map%src_frac( map%src_size ) )
!xxx        allocate( map%dst_area( map%dst_size ) )
!xxx        allocate( map%dst_frac( map%dst_size ) )
!xxx
!xxx        !--- Grid mask
!xxx        allocate( map%src_mask( map%src_size ) )
!xxx        allocate( map%dst_mask( map%dst_size ) )
!xxx
!xxx        !--- link addresses
!xxx        allocate( map%src_add( map%n_links ) )
!xxx        allocate( map%dst_add( map%n_links ) )
!xxx
!xxx        !--- Weights
!xxx        allocate( map%wts( map%n_wts, map%n_links ) )
!xxx
!xxx        !---------------------------------------------------------------
!xxx        !--- Read weights etc
!xxx
!xxx        !--- Read the shape of the source grid
!xxx        ncstat = nf90_inq_varid(ncfid, 'src_grid_dims', ncvid)
!xxx        call nc_error_handler(ncfid, ncstat, 18)
!xxx        ncstat = nf90_get_var(ncfid, ncvid, map%src_dims)
!xxx        call nc_error_handler(ncfid, ncstat, 19)
!xxx
!xxx        !--- Read the shape of the destination grid
!xxx        ncstat = nf90_inq_varid(ncfid, 'dst_grid_dims', ncvid)
!xxx        call nc_error_handler(ncfid, ncstat, 20)
!xxx        ncstat = nf90_get_var(ncfid, ncvid, map%dst_dims)
!xxx        call nc_error_handler(ncfid, ncstat, 21)
!xxx
!xxx        !--- Read center lat and lon for source grid
!xxx        ncstat = nf90_inq_varid(ncfid, 'src_grid_center_lat', ncvid)
!xxx        call nc_error_handler(ncfid, ncstat, 22)
!xxx        ncstat = nf90_get_var(ncfid, ncvid, map%src_lat)
!xxx        call nc_error_handler(ncfid, ncstat, 23)
!xxx        ncstat = nf90_inq_varid(ncfid, 'src_grid_center_lon', ncvid)
!xxx        call nc_error_handler(ncfid, ncstat, 24)
!xxx        ncstat = nf90_get_var(ncfid, ncvid, map%src_lon)
!xxx        call nc_error_handler(ncfid, ncstat, 25)
!xxx
!xxx        !--- Read center lat and lon for destination grid
!xxx        ncstat = nf90_inq_varid(ncfid, 'dst_grid_center_lat', ncvid)
!xxx        call nc_error_handler(ncfid, ncstat, 26)
!xxx        ncstat = nf90_get_var(ncfid, ncvid, map%dst_lat)
!xxx        call nc_error_handler(ncfid, ncstat, 27)
!xxx        ncstat = nf90_inq_varid(ncfid, 'dst_grid_center_lon', ncvid)
!xxx        call nc_error_handler(ncfid, ncstat, 28)
!xxx        ncstat = nf90_get_var(ncfid, ncvid, map%dst_lon)
!xxx        call nc_error_handler(ncfid, ncstat, 29)
!xxx
!xxx        !--- Read the source grid imask and transfer to a logical mask
!xxx        !--- imask = 1 means the grid cell will be used in the remapping
!xxx        !--- imask = 0 means the grid cell will not be used in the remapping
!xxx        ncstat = nf90_inq_varid(ncfid, 'src_grid_imask', ncvid)
!xxx        call nc_error_handler(ncfid, ncstat, 30)
!xxx        if ( allocated(imask) ) deallocate( imask )
!xxx        allocate( imask(map%src_size) )
!xxx        ncstat = nf90_get_var(ncfid, ncvid, imask)
!xxx        call nc_error_handler(ncfid, ncstat, 31)
!xxx        map%src_mask = .false.
!xxx        where (imask == 1) map%src_mask = .true.
!xxx        deallocate( imask )
!xxx
!xxx        !--- Read the destination grid imask and transfer to a logical mask
!xxx        !--- imask = 1 means the grid cell will be used in the remapping
!xxx        !--- imask = 0 means the grid cell will not be used in the remapping
!xxx        ncstat = nf90_inq_varid(ncfid, 'dst_grid_imask', ncvid)
!xxx        call nc_error_handler(ncfid, ncstat, 32)
!xxx        if ( allocated(imask) ) deallocate( imask )
!xxx        allocate( imask(map%dst_size) )
!xxx        ncstat = nf90_get_var(ncfid, ncvid, imask)
!xxx        call nc_error_handler(ncfid, ncstat, 33)
!xxx        map%dst_mask = .false.
!xxx        where (imask == 1) map%dst_mask = .true.
!xxx        deallocate( imask )
!xxx
!xxx        !--- Read the source grid area array
!xxx        ncstat = nf90_inq_varid(ncfid, 'src_grid_area', ncvid)
!xxx        call nc_error_handler(ncfid, ncstat, 34)
!xxx        ncstat = nf90_get_var(ncfid, ncvid, map%src_area)
!xxx        call nc_error_handler(ncfid, ncstat, 35)
!xxx
!xxx        !--- Read the destination grid area array
!xxx        ncstat = nf90_inq_varid(ncfid, 'dst_grid_area', ncvid)
!xxx        call nc_error_handler(ncfid, ncstat, 36)
!xxx        ncstat = nf90_get_var(ncfid, ncvid, map%dst_area)
!xxx        call nc_error_handler(ncfid, ncstat, 37)
!xxx
!xxx        !--- Read the source grid fraction array
!xxx        ncstat = nf90_inq_varid(ncfid, 'src_grid_frac', ncvid)
!xxx        call nc_error_handler(ncfid, ncstat, 38)
!xxx        ncstat = nf90_get_var(ncfid, ncvid, map%src_frac)
!xxx        call nc_error_handler(ncfid, ncstat, 39)
!xxx
!xxx        !--- Read the destination grid fraction array
!xxx        ncstat = nf90_inq_varid(ncfid, 'dst_grid_frac', ncvid)
!xxx        call nc_error_handler(ncfid, ncstat, 40)
!xxx        ncstat = nf90_get_var(ncfid, ncvid, map%dst_frac)
!xxx        call nc_error_handler(ncfid, ncstat, 41)
!xxx
!xxx        !--- Read source grid address array
!xxx        ncstat = nf90_inq_varid(ncfid, 'src_address', ncvid)
!xxx        call nc_error_handler(ncfid, ncstat, 42)
!xxx        ncstat = nf90_get_var(ncfid, ncvid, map%src_add)
!xxx        call nc_error_handler(ncfid, ncstat, 43)
!xxx
!xxx        !--- Read destination grid address array
!xxx        ncstat = nf90_inq_varid(ncfid, 'dst_address', ncvid)
!xxx        call nc_error_handler(ncfid, ncstat,44)
!xxx        ncstat = nf90_get_var(ncfid, ncvid, map%dst_add)
!xxx        call nc_error_handler(ncfid, ncstat, 45)
!xxx
!xxx        !--- Read weights array
!xxx        ncstat = nf90_inq_varid(ncfid, 'remap_matrix', ncvid)
!xxx        call nc_error_handler(ncfid, ncstat, 46)
!xxx        ncstat = nf90_get_var(ncfid, ncvid, map%wts)
!xxx        call nc_error_handler(ncfid, ncstat, 47)
!xxx
!xxx        !--- Close the netcdf file
!xxx        ncstat = nf90_close(ncfid)
!xxx        call nc_error_handler(ncfid, ncstat, 48)
!xxx
!xxx      end subroutine read_remap_file

!xxx    !===========================================================================
!xxx    !===========================================================================
!xxx    subroutine nc_error_handler(fid, status, eid, msg)
!xxx      !======================================================================
!xxx      ! Handle error conditions returned from calls to netcdf routines.
!xxx      !======================================================================
!xxx
!xxx      implicit none
!xxx
!xxx      !--- Input
!xxx      integer(kind=4) :: fid     !--- netcdf file id
!xxx      integer(kind=4) :: status  !--- return status from netcdf routine
!xxx      integer :: eid
!xxx      character(*), optional :: msg
!xxx
!xxx      !--- Local
!xxx      integer(kind=4) :: lstatus
!xxx
!xxx      !--- If there is no error then simply return
!xxx      if (status == NF90_NOERR) return
!xxx
!xxx      !--- See what the netcdf libs have to say about this error
!xxx      write(6,'(a)') trim( nf90_strerror(status) )
!xxx
!xxx      !--- Close the netcdf file
!xxx      lstatus = nf90_close(fid)
!xxx
!xxx      !--- Print the user supplied message, if any
!xxx      if ( present(msg) ) write(6,'(a)') trim(msg)
!xxx
!xxx      !--- Abort
!xxx      if (eid.gt.0) eid = -eid
!xxx      call xit("NC_ERROR", eid)
!xxx
!xxx    end subroutine nc_error_handler

    !===========================================================================
    ! Create remap data used with ESMF
    !===========================================================================
    function create_remap_esmf(src_grid_file, dst_grid_file, &
        this_map_method, this_norm_opt, use_src_mask, use_dst_mask, &
        save_weights_to_file, wgt_file)  result(remap_index)
      !===============================================================
      !--- Create interpolation weights

      implicit none

      !--- Input

      character(*), intent(in) :: src_grid_file
      character(*), intent(in) :: dst_grid_file
      character(*), intent(in) :: this_map_method
      character(*), intent(in) :: this_norm_opt

      !--- If use_src_mask = T then use the mask read from the grid description file
      !--- If use_src_mask = F then use a mask that is everywhere true
      logical,      intent(in) :: use_src_mask

      !--- If use_dst_mask = T then use the mask read from the grid description file
      !--- If use_dst_mask = F then use a mask that is everywhere true
      logical,      intent(in) :: use_dst_mask

      !--- Write remap weights to an external file, if true
      logical,      intent(in) :: save_weights_to_file

      !--- Name of the weights file created when save_weights_to_file is true
      character(*), intent(inout) :: wgt_file

      !--- Return value

      integer :: remap_index

      !--- Local

      type(ESMF_RouteHandle)         :: route_handle
      real   (ESMF_KIND_R8), pointer, dimension(:)   :: factor_list => null()
      integer(ESMF_KIND_I4), pointer, dimension(:,:) :: factor_index_list => null()
      type(ESMF_Field)               :: src_FracField
      type(ESMF_Field)               :: dst_FracField
      type(ESMF_Field)               :: src_field
      type(ESMF_Field)               :: dst_field
      type(ESMF_Grid)                :: src_grid, dst_grid
      type(ESMF_FileFormat_Flag)     :: file_format
      type(ESMF_RegridMethod_Flag)   :: regrid_method
      type(ESMF_PoleMethod_Flag)     :: pole_method = ESMF_POLEMETHOD_NONE
      integer(ESMF_KIND_I)           :: pole_npts = 0
      type(ESMF_NormType_Flag)       :: norm_type
      type(ESMF_UnmappedAction_Flag) :: unmapped_action
      type(ESMF_TypeKind_Flag)       :: grid_coord_kind
      type(ESMF_CoordSys_Flag)       :: coord_sys
      type(ESMF_Index_Flag)          :: src_grid_indexflag
      type(ESMF_Index_Flag)          :: dst_grid_indexflag
      type(ESMF_GridStatus_Flag)     :: grid_status
      type(ESMF_TypeKind_Flag)       :: src_typekind, dst_typekind
      type(ESMF_Array)               :: src_mask, dst_mask
      type(ESMF_Field)               :: src_AreaField
      type(ESMF_Field)               :: dst_AreaField
      type(ESMF_ArraySpec)           :: arrayspec

      integer(ESMF_KIND_I)           :: regDecomp(2)
      integer(ESMF_KIND_I) :: dim_count, tile_count, staggerloc_count, localde_count
      integer(ESMF_KIND_I), target :: coord_dim_count(2)
      integer(ESMF_KIND_I4), pointer, dimension(:) :: unmapped_dst_list => null()

      integer(ESMF_KIND_I4), dimension(1) :: srcmask_values
      integer(ESMF_KIND_I4), dimension(1) :: dstmask_values

      !--- Pointers returned by ESMF_GridGetCoord and used to assign local arrays
      real(ESMF_KIND_R8), pointer, dimension(:,:) :: lon_ptr => null()
      real(ESMF_KIND_R8), pointer, dimension(:,:) :: lat_ptr => null()

      !--- Pointer returned by ESMF_FieldGet and used to assign local arrays
      real(ESMF_KIND_R8), pointer, dimension(:,:) :: farray_ptr => null()

      !--- Used when writing weights to an external netcdf file
      real(ESMF_KIND_R8), pointer, dimension(:) :: srcArea_out
      real(ESMF_KIND_R8), pointer, dimension(:) :: dstArea_out
      real(ESMF_KIND_R8), pointer, dimension(:) :: srcFrac_out
      real(ESMF_KIND_R8), pointer, dimension(:) :: dstFrac_out

      real(ESMF_KIND_R8), pointer, dimension(:) :: lon1d => null()
      real(ESMF_KIND_R8), pointer, dimension(:) :: lat1d => null()

      logical :: add_external_src_mask, add_external_dst_mask
      logical :: ignore_unmapped = .true.
      integer(kind=4), allocatable, dimension(:) :: imask
      integer(kind=ESMF_KIND_I4), pointer, dimension(:,:) :: local_src_mask => null()
      integer(kind=ESMF_KIND_I4), pointer, dimension(:,:) :: local_dst_mask => null()

      !--- ESMF return status
      integer(ESMF_KIND_I) :: rc

      integer(kind=4) :: ncstat, ncfid, ncvid
      integer(kind=4) :: src_grid_rank, dst_grid_rank
      integer(kind=4) :: src_size, dst_size
      integer(kind=4) :: grid_dims(2)
      integer         :: src_dims(2), dst_dims(2)
      character(128)  :: src_grid_title, dst_grid_title, grid_name
      character(256)  :: map_id, strng, wgt_title
      logical         :: exists, access_src, access_dst
      integer         :: ix, iy, nx, ny, idx1, idx2, n_unmapped
      !---------------------------------------------------------------

      !--- Sanity check on input parameters
      if ( len_trim(src_grid_file) <= 0 ) then
        write(6,'(a)')'create_remap_esmf: Source grid file name is empty.'
        call xit("create_remap_esmf",-2)
      endif
      if ( len_trim(dst_grid_file) <= 0 ) then
        write(6,'(a)')'create_remap_esmf: Destination grid file name is empty.'
        call xit("create_remap_esmf",-3)
      endif
      if ( len_trim(this_map_method) <= 0 ) then
        write(6,'(a)')'create_remap_esmf: Map type description is empty.'
        call xit("create_remap_esmf",-4)
      endif
      if ( len_trim(this_norm_opt) <= 0 ) then
        write(6,'(a)')'create_remap_esmf: this_norm_opt is empty.'
        call xit("create_remap_esmf",-5)
      endif

      !--- Initialize return value
      remap_index = 0

      !--- define a map_id that will be unique for the current
      !--- source and destination grids and mapping options
      map_id = " "
      map_id = def_map_id(src_grid_file, dst_grid_file, &
                          this_map_method, this_norm_opt, use_src_mask, use_dst_mask)

      !--- n_remap_list is the number of remaps that are currently defined
      if (n_remap_list > 0) then
        !--- See if the current map is already stored in memory
        do idx1 = 1,n_remap_list
          if ( trim(adjustl(map_id)) .eq. trim(adjustl(remap_list(idx1)%ptr%id)) ) then
            !--- Found a match, return this value
            remap_index = idx1
            if ( verbose > 1 ) then
              write(6,*)" "
              write(6,'(a,i3,2x,a)')'Using existing map index, map ID: ',idx1,trim(map_id)
            endif
            return
          endif
        enddo
      endif

      !--- Find the source grid description file
      access_src = .false.
      inquire( file=trim(src_grid_file), exist=exists )
      if ( .not. exists ) then
        !--- If this does not exists attempt to "access" it
        strng=' '
        strng="access "//trim(src_grid_file)//" "//trim(src_grid_file)//" 2>/dev/null"
        if (verbose > 2) write(6,*)trim(strng)
        call system( trim(strng) )
        inquire( file=trim(src_grid_file), exist=exists )
        if ( .not. exists ) then
          !--- Not available via "access"
          write(6,'(2a)') &
            'create_remap_esmf: Unable to locate source grid file ',trim(src_grid_file)
          call xit("create_remap_esmf",-5)
        endif
        access_src = .true.
      endif

      !--- Find the destination grid description file
      access_dst = .false.
      inquire( file=trim(dst_grid_file), exist=exists )
      if ( .not. exists ) then
        !--- If this does not exists attempt to "access" it
        strng=' '
        strng="access "//trim(dst_grid_file)//" "//trim(dst_grid_file)//" 2>/dev/null"
        if (verbose > 2) write(6,*)trim(strng)
        call system( trim(strng) )
        inquire( file=trim(dst_grid_file), exist=exists )
        if ( .not. exists ) then
          !--- Not available via "access"
          write(6,'(2a)') &
            'create_remap_esmf: Unable to locate dest grid file ',trim(dst_grid_file)
          call xit("create_remap_esmf",-6)
        endif
        access_dst = .true.
      endif

      !--- add_external_src_mask and add_external_dst_mask are not needed since the mask information
      !--- is read by ESMF_GridCreate. The code is maintained with both add_external_src_mask
      !--- and add_external_dst_mask set to false to be used as an example of how to add a
      !--- griditem via calls to ESMF routines.
      !--- Note that the use of either mask is controlled by inclusion of one or
      !--- both of srcMaskValues or dstMaskValues in the ESMF_FieldRegridStore call
      add_external_src_mask = .false.
      add_external_dst_mask = .false.

      !--- Read info from the source and destination grid description files

      !--- Open the source grid description file
      ncstat = nf90_open(src_grid_file, NF90_NOWRITE, ncfid)
      call nc_error_handler(ncfid, ncstat, 1)

      !--- Verify that the source grid rank is 2
      ncstat = nf90_inq_dimid(ncfid, 'grid_rank', ncvid)
      call nc_error_handler(ncfid, ncstat, 10)
      ncstat = nf90_inquire_dimension(ncfid, ncvid, len=src_grid_rank)
      call nc_error_handler(ncfid, ncstat, 11)
      if ( src_grid_rank /= 2 ) then
        write(*,*)'create_remap_esmf: Invalid source grid rank = ',src_grid_rank
        call xit("create_remap_esmf",-5)
      endif

      !--- Read and assign the source grid "title" attribute
      src_grid_title = ' '
      ncstat = nf90_get_att(ncfid,NF90_GLOBAL,'title',src_grid_title)
      call nc_error_handler(ncfid, ncstat, 2)

      !--- Read the shape of the source grid
      ncstat = nf90_inq_varid(ncfid, 'grid_dims', ncvid)
      call nc_error_handler(ncfid, ncstat, 18)
      ncstat = nf90_get_var(ncfid, ncvid, grid_dims)
      call nc_error_handler(ncfid, ncstat, 19)
      src_dims(:) = grid_dims(:)

      !--- Read source grid size
      ncstat = nf90_inq_dimid(ncfid, 'grid_size', ncvid)
      call nc_error_handler(ncfid, ncstat, 6)
      ncstat = nf90_inquire_dimension(ncfid, ncvid, len=src_size)
      call nc_error_handler(ncfid, ncstat, 7)

      if ( add_external_src_mask ) then
        !--- Read the source grid imask and transfer to a 2D mask
        !--- imask = 1 means the grid cell will be used in the remapping
        !--- imask = 0 means the grid cell will not be used in the remapping

        ncstat = nf90_inq_varid(ncfid, 'grid_imask', ncvid)
        call nc_error_handler(ncfid, ncstat, 30)
        if ( allocated(imask) ) deallocate( imask )
        allocate( imask(src_size) )
        ncstat = nf90_get_var(ncfid, ncvid, imask)
        call nc_error_handler(ncfid, ncstat, 31)
        if ( associated(local_src_mask) ) deallocate( local_src_mask )
        allocate( local_src_mask(src_dims(1),src_dims(2)) )
        local_src_mask = 0
        do iy=1,src_dims(2)
          do ix=1,src_dims(1)
            idx1 = (iy-1)*src_dims(1) + ix
            if (imask(idx1)==1) local_src_mask(ix,iy) = 1
          enddo
        enddo
        deallocate( imask )
      endif

      !--- Close the source grid description file
      ncstat = nf90_close(ncfid)
      call nc_error_handler(ncfid, ncstat, 48)

      if (verbose > 1) then
        write(*,*)'create_remap_esmf: source grid'
        write(*,*)'    title = ',trim(src_grid_title)
        write(*,*)'    shape = ',src_dims(:)
      endif

      !--- Open the destination grid description file
      ncstat = nf90_open(dst_grid_file, NF90_NOWRITE, ncfid)
      call nc_error_handler(ncfid, ncstat, 1)

      !--- Verify that the destination grid rank is 2
      ncstat = nf90_inq_dimid(ncfid, 'grid_rank', ncvid)
      call nc_error_handler(ncfid, ncstat, 10)
      ncstat = nf90_inquire_dimension(ncfid, ncvid, len=dst_grid_rank)
      call nc_error_handler(ncfid, ncstat, 11)
      if ( dst_grid_rank /= 2 ) then
        write(*,*)'create_remap_esmf: Invalid destination grid rank = ',dst_grid_rank
        call xit("create_remap_esmf",-5)
      endif

      !--- Read and assign the destination grid "title" attribute
      dst_grid_title = ' '
      ncstat = nf90_get_att(ncfid,NF90_GLOBAL,'title',dst_grid_title)
      call nc_error_handler(ncfid, ncstat, 2)

      !--- Read the shape of the destination grid
      ncstat = nf90_inq_varid(ncfid, 'grid_dims', ncvid)
      call nc_error_handler(ncfid, ncstat, 18)
      ncstat = nf90_get_var(ncfid, ncvid, grid_dims)
      call nc_error_handler(ncfid, ncstat, 19)
      dst_dims(:) = grid_dims(:)

      !--- Read destination grid size
      ncstat = nf90_inq_dimid(ncfid, 'grid_size', ncvid)
      call nc_error_handler(ncfid, ncstat, 6)
      ncstat = nf90_inquire_dimension(ncfid, ncvid, len=dst_size)
      call nc_error_handler(ncfid, ncstat, 7)

      if ( add_external_dst_mask ) then
        !--- Read the destination grid imask and transfer to a 2D mask
        !--- imask = 1 means the grid cell will be used in the remapping
        !--- imask = 0 means the grid cell will not be used in the remapping

        ncstat = nf90_inq_varid(ncfid, 'grid_imask', ncvid)
        call nc_error_handler(ncfid, ncstat, 30)
        if ( allocated(imask) ) deallocate( imask )
        allocate( imask(dst_size) )
        ncstat = nf90_get_var(ncfid, ncvid, imask)
        call nc_error_handler(ncfid, ncstat, 31)
        if ( associated(local_dst_mask) ) deallocate( local_dst_mask )
        allocate( local_dst_mask(dst_dims(1),dst_dims(2)) )
        local_dst_mask = 0
        do iy=1,dst_dims(2)
          do ix=1,dst_dims(1)
            idx1 = (iy-1)*dst_dims(1) + ix
            if (imask(idx1)==1) local_dst_mask(ix,iy) = 1
          enddo
        enddo
        deallocate( imask )
      endif

      !--- Close the destination grid description file
      ncstat = nf90_close(ncfid)
      call nc_error_handler(ncfid, ncstat, 48)

      if (verbose > 1) then
        write(*,*)'create_remap_esmf: destination grid'
        write(*,*)'    title = ',trim(dst_grid_title)
        write(*,*)'    shape = ',dst_dims(:)
      endif

!xxx      !--- Create an ESMF distgrid object for the source grid
!xxx      src_distgrid = ESMF_DistGridCreate( minIndex=(/1,1/), maxIndex=src_dims, rc=rc )
!xxx      if (rc /= ESMF_SUCCESS) call ErrorMsgAndAbort(0)

      !--- Create an ESMF Grid object from the input source grid file
      file_format = ESMF_FILEFORMAT_SCRIP
      regdecomp = (/1,1/)
      src_grid = ESMF_GridCreate( src_grid_file, file_format, regdecomp, rc=rc)
!??      src_grid = ESMF_GridCreate( src_grid_file, file_format, regdecomp, &
!??                                          isSphere = .true., &
!??                                  addCornerStagger = .true., &
!??                                                rc = rc )
      if (rc /= ESMF_SUCCESS) call ErrorMsgAndAbort(0)

!???      src_grid = ESMF_GridCreate1PeriDim( minIndex = (/1,1/), &
!???                                          maxIndex = src_dims, &
!???                                         regDecomp = (/1,1/), &
!???                                         indexflag = ESMF_INDEX_GLOBAL, &
!???                                              name = "Source Grid", &
!???                                                rc = rc )
!???      if (rc /= ESMF_SUCCESS) call ErrorMsgAndAbort(0)
!???
!???      !--- Allocate space for the source grid coordinates
!???      call ESMF_GridAddCoord(src_grid, staggerloc=ESMF_STAGGERLOC_CENTER, rc=rc)
!???      if (rc /= ESMF_SUCCESS) call ErrorMsgAndAbort(0)

      if ( add_external_src_mask ) then
        !--- Use the mask previously defined in local_src_mask
        !--- Get index flag from src_grid for use in ArrayCreate
        call ESMF_GridGet(src_grid, indexflag=src_grid_indexflag, rc=rc)
        if (rc /= ESMF_SUCCESS) call ErrorMsgAndAbort(0)

!xxx        !--- Define an ESMF array object containing the source mask
!xxx        src_mask = ESMF_ArrayCreate( src_distgrid, local_src_mask, &
!xxx                                        indexflag = src_grid_indexflag,  &
!xxx                                     datacopyflag = ESMF_DATACOPY_VALUE, &
!xxx                                             name = 'SourceMask',        &
!xxx                                               rc = rc )
!xxx        if (rc /= ESMF_SUCCESS) call ErrorMsgAndAbort(0)
        deallocate(local_src_mask)

        !--- Add this mask array as a grid item
        call ESMF_GridAddItem(src_grid, itemflag=ESMF_GRIDITEM_MASK, rc=rc)
        if (rc /= ESMF_SUCCESS) call ErrorMsgAndAbort(0)

        call ESMF_GridSetItem(src_grid, itemflag=ESMF_GRIDITEM_MASK, array=src_mask, rc=rc)
        if (rc /= ESMF_SUCCESS) call ErrorMsgAndAbort(0)
      endif

      if (verbose > 1) then
        call ESMF_GridGet(src_grid, rc = rc, &
                            coordTypeKind = grid_coord_kind,    &
                                 dimCount = dim_count,          &
                                tileCount = tile_count,         &
                          staggerlocCount = staggerloc_count,   &
                             localDECount = localde_count,      &
                                 coordSys = coord_sys,          &
                            coordDimCount = coord_dim_count,    &
                                indexflag = src_grid_indexflag, &
                                   status = grid_status,        &
                                     name = grid_name)
        if (rc /= ESMF_SUCCESS) call ErrorMsgAndAbort(0)
        write(*,*)'source ESMF grid name: ',trim(grid_name)
        write(*,*)'             coord system = ',coord_sys
        write(*,*)'          coord dim count = ',coord_dim_count
        write(*,*)'          coord type kind = ',grid_coord_kind
        write(*,*)'                dim count = ',dim_count
        write(*,*)'               tile count = ',tile_count
        write(*,*)'   stagger location count = ',staggerloc_count
        write(*,*)'           local DE count = ',localde_count
        write(*,*)'               index flag = ',src_grid_indexflag
        write(*,*)'              status flag = ',grid_status
      endif

!xxx      !--- Create an ESMF distgrid object for the destination grid
!xxx      dst_distgrid = ESMF_DistGridCreate( minIndex=(/1,1/), maxIndex=dst_dims, rc=rc )
!xxx      if (rc /= ESMF_SUCCESS) call ErrorMsgAndAbort(0)

      !--- Create an ESMF_Grid object from the input destination grid file
      file_format = ESMF_FILEFORMAT_SCRIP
      regdecomp = (/1,1/)
      dst_grid = ESMF_GridCreate( dst_grid_file, ESMF_FILEFORMAT_SCRIP, regdecomp, &
                                          isSphere = ltrue, &
                                  addCornerStagger = ltrue, &
                                                rc = rc )
      if (rc /= ESMF_SUCCESS) call ErrorMsgAndAbort(0)

      if ( add_external_dst_mask ) then
        !--- Use the mask previously defined in local_dst_mask
        !--- Get index flag from dst_grid for use in ArrayCreate
        call ESMF_GridGet(dst_grid, indexflag=dst_grid_indexflag, rc=rc)
        if (rc /= ESMF_SUCCESS) call ErrorMsgAndAbort(0)

!xxx        !--- Define an ESMF array object containing the source mask
!xxx        dst_mask = ESMF_ArrayCreate( dst_distgrid, local_dst_mask, &
!xxx                                        indexflag = dst_grid_indexflag,  &
!xxx                                     datacopyflag = ESMF_DATACOPY_VALUE, &
!xxx                                             name = 'DestinationMask',   &
!xxx                                               rc = rc )
!xxx        if (rc /= ESMF_SUCCESS) call ErrorMsgAndAbort(0)
        deallocate(local_dst_mask)

        !--- Add this mask array as a grid item
        call ESMF_GridAddItem(dst_grid, itemflag=ESMF_GRIDITEM_MASK, rc=rc)
        if (rc /= ESMF_SUCCESS) call ErrorMsgAndAbort(0)

        call ESMF_GridSetItem(dst_grid, itemflag=ESMF_GRIDITEM_MASK, array=dst_mask, rc=rc)
        if (rc /= ESMF_SUCCESS) call ErrorMsgAndAbort(0)
      endif

      if (verbose > 1) then
        call ESMF_GridGet(dst_grid, rc = rc, &
                            coordTypeKind = grid_coord_kind,    &
                                 dimCount = dim_count,          &
                                tileCount = tile_count,         &
                          staggerlocCount = staggerloc_count,   &
                             localDECount = localde_count,      &
                                 coordSys = coord_sys,          &
                            coordDimCount = coord_dim_count,    &
                                indexflag = dst_grid_indexflag, &
                                   status = grid_status,        &
                                     name = grid_name)
        if (rc /= ESMF_SUCCESS) call ErrorMsgAndAbort(0)
        write(*,*)'destination ESMF grid name: ',trim(grid_name)
        write(*,*)'             coord system = ',coord_sys
        write(*,*)'          coord dim count = ',coord_dim_count
        write(*,*)'          coord type kind = ',grid_coord_kind
        write(*,*)'                dim count = ',dim_count
        write(*,*)'               tile count = ',tile_count
        write(*,*)'   stagger location count = ',staggerloc_count
        write(*,*)'           local DE count = ',localde_count
        write(*,*)'               index flag = ',dst_grid_indexflag
        write(*,*)'              status flag = ',grid_status
      endif

      !--- Create a ESMF field objects from the src_grid and a typekind
      src_typekind = ESMF_TYPEKIND_R8
      !--- src_field will hold the source field values
      src_field = ESMF_FieldCreate( src_grid, ESMF_TYPEKIND_R8, rc=rc)
      if (rc /= ESMF_SUCCESS) call ErrorMsgAndAbort(0)
      !--- src_fracfield will hold the fraction of each source cell
      !--- participating in the regridding
      src_fracfield = ESMF_FieldCreate( src_grid, ESMF_TYPEKIND_R8, rc=rc)
      if (rc /= ESMF_SUCCESS) call ErrorMsgAndAbort(0)

      !--- Create ESMF field objects from the dst_grid and a typekind
      dst_typekind = ESMF_TYPEKIND_R8
      !--- dst_field will hold the destination field values
      dst_field = ESMF_FieldCreate( dst_grid, ESMF_TYPEKIND_R8, rc=rc)
      if (rc /= ESMF_SUCCESS) call ErrorMsgAndAbort(0)
      !--- dst_fracfield will hold the fraction of each destination cell
      !--- participating in the regridding
      dst_fracfield = ESMF_FieldCreate( dst_grid, ESMF_TYPEKIND_R8, rc=rc)
      if (rc /= ESMF_SUCCESS) call ErrorMsgAndAbort(0)

      !--- Assign values to regrid_method, pole_method and pole_npts
      select case( trim(this_map_method) )
      case ('conservative', 'conserve', 'cv')
        regrid_method = ESMF_REGRIDMETHOD_CONSERVE
        pole_method = ESMF_POLEMETHOD_NONE
        pole_npts   = 0
      case ('bilinear', 'bl')
        regrid_method = ESMF_REGRIDMETHOD_BILINEAR
        pole_method = ESMF_POLEMETHOD_ALLAVG
        pole_npts   = -1
      case ('patch')
        regrid_method = ESMF_REGRIDMETHOD_PATCH
        pole_method = ESMF_POLEMETHOD_ALLAVG
        pole_npts   = -1
      case ('nearest_stod')
        regrid_method = ESMF_REGRIDMETHOD_NEAREST_STOD
        pole_method = ESMF_POLEMETHOD_ALLAVG
        pole_npts   = -1
      case ('nearest_dtos')
        regrid_method = ESMF_REGRIDMETHOD_NEAREST_DTOS
        pole_method = ESMF_POLEMETHOD_ALLAVG
        pole_npts   = -1
      case default
        write(6,*)'create_remap_esmf: Unknown mapping method ',trim(this_map_method)
        call xit("create_remap_esmf",-1)
      end select

      !--- Assign a value to norm_type
      select case( trim(this_norm_opt) )
      case ('fracarea')
        norm_type = ESMF_NORMTYPE_FRACAREA
      case ('destarea')
        norm_type = ESMF_NORMTYPE_DSTAREA
      case default
        write(6,*)'create_remap_esmf: Unknown normalization option ',trim(this_norm_opt)
        call xit("create_remap_esmf",-1)
      end select

      !--- Decide what to do when a destination point cannot be mapped to a
      !--- source grid cell
      if (ignore_unmapped) then
        !--- Ignore these points
        unmapped_action = ESMF_UNMAPPEDACTION_IGNORE
      else
        !--- Abort if any of these points are found
        unmapped_action = ESMF_UNMAPPEDACTION_ERROR
      endif

      !--- Define the source and destination mask values that will be masked out
      !--- A location is masked if and only if the value for that location in the mask
      !--- that is read from the grid description file matches one of the values listed
      !--- in srcmask_values or dstmaks_values
      !--- It is assumed in the following that a value of 0 in imask, read from the grid
      !--- description file, will indicate the point is masked
      !--- It is also assumed that the value 947 will never appear in imask
      if ( use_src_mask .and. use_dst_mask ) then
        !--- Mask both source and destination fields
        srcmask_values(1) = 0
        dstmask_values(1) = 0
      else if ( use_src_mask ) then
        !--- Mask only source field
        srcmask_values(1) = 0
        dstmask_values(1) = 947
      else if ( use_dst_mask ) then
        !--- Mask only destination field
        srcmask_values(1) = 947
        dstmask_values(1) = 0
      else
        !--- No mask used on either field
        srcmask_values(1) = 947
        dstmask_values(1) = 947
      endif

      !--- Create the weights and store in route_handle
      call ESMF_FieldRegridStore( src_field, dst_field, rc=rc, &
                                   routehandle = route_handle,      &
                                    factorList = factor_list,       &
                               factorIndexList = factor_index_list, &
                                  srcFracField = src_fracfield,     &
                                  dstFracField = dst_fracfield,     &
                                 srcMaskValues = srcmask_values,    &
                                 dstMaskValues = dstmask_values,    &
                                  regridmethod = regrid_method,     &
                                    polemethod = pole_method,       &
                               regridPoleNPnts = pole_npts,         &
                                      lineType = ESMF_LINETYPE_GREAT_CIRCLE, &
                                      normType = norm_type,         &
                                unmappedaction = unmapped_action,   &
                              ignoreDegenerate = ltrue,            &
                               unmappedDstList = unmapped_dst_list)
      if (rc /= ESMF_SUCCESS) call ErrorMsgAndAbort(0)

      !--- Increment the map counter
      n_remap_list = n_remap_list + 1

      if (n_remap_list > max_remap_list) then
        write(6,*)'remap1d: Maximum number of stored route remap_list exceeded.'
        call xit("create_remap_esmf",-1)
      endif

      !--- Allocate space for this remap list item
      allocate( remap_list(n_remap_list)%ptr )

      if ( remap_list(n_remap_list)%ptr%defined ) then
        write(*,*)'create_remap_esmf: remap_list ',n_remap_list,' is already defined.'
        call xit("create_remap_esmf",-2)
      endif

      !--- Assign a new id to this map
      strng = " "
      strng = def_map_id(src_grid_file, dst_grid_file, &
                         this_map_method, this_norm_opt, use_src_mask, use_dst_mask)
      if ( verbose > -1 ) then
        write(6,'(a,i3,2x,a)')'New map index, map ID: ',n_remap_list,trim(map_id)
      endif

      !--- Ensure an empty string is returned when weights are not written to a file
      wgt_file = " "

      if ( save_weights_to_file ) then
        !--- Save these weights to an external file
        write(wgt_file,'(a,i2.2,a)')"regrid_weights",n_remap_list,".nc"
        write(*,*)'Creating weights file ',trim(wgt_file)
        wgt_title = " "
        write(wgt_title,'(4a)')"Weights for remap from ", &
            trim(src_grid_title)," to ",trim(dst_grid_title)
        if ( regrid_method == ESMF_REGRIDMETHOD_CONSERVE ) then

          !--- Calculate source grid area and copy into the 1D srcArea_out array
          call compute_grid_area2D(src_grid, grid_dims, srcArea_out, rc)
          if (rc /= ESMF_SUCCESS) call ErrorMsgAndAbort(0)

          if ( grid_dims(1) /= src_dims(1) .or. grid_dims(2) /= src_dims(2) ) then
            write(*,*)'create_remap_esmf: src_AreaField array size miss match.'
            write(*,*)'   expecting nx, ny = ',src_dims(1),src_dims(2)
            write(*,*)'       found nx, ny = ',grid_dims(1),grid_dims(2)
            call xit("create_remap_esmf",-1)
          endif

          !--- Calculate destination grid area and copy into the 1D dstArea_out array
         call compute_grid_area2D(dst_grid, grid_dims, dstArea_out, rc)
          if (rc /= ESMF_SUCCESS) call ErrorMsgAndAbort(0)

          if ( grid_dims(1) /= dst_dims(1) .or. grid_dims(2) /= dst_dims(2) ) then
            write(*,*)'create_remap_esmf: dst_AreaField array size miss match.'
            write(*,*)'   expecting nx, ny = ',dst_dims(1),dst_dims(2)
            write(*,*)'       found nx, ny = ',grid_dims(1),grid_dims(2)
            call xit("create_remap_esmf",-1)
          endif

          !--- Copy the 2D src_fracfield array to the 1D srcFrac_out array
          call ESMF_FieldGet( src_fracfield, farrayPtr=farray_ptr, rc=rc )
          if (rc /= ESMF_SUCCESS) call ErrorMsgAndAbort(0)
          if ( associated(farray_ptr) ) then
            nx = size(farray_ptr,dim=1)
            ny = size(farray_ptr,dim=2)
            if ( nx /= src_dims(1) .or. ny /= src_dims(2) ) then
              write(*,*)'create_remap_esmf: src_fracfield array size miss match.'
              write(*,*)'   expecting nx, ny = ',src_dims(1),src_dims(2)
              write(*,*)'       found nx, ny = ',nx,ny
              call xit("create_remap_esmf",-1)
            endif
            allocate( srcFrac_out(nx*ny) )
            srcFrac_out = reshape( farray_ptr, (/nx*ny/) )
            nullify( farray_ptr )
          else
            write(*,*)'Failed to get valid src_fracfield pointer from ESMF_FieldGet'
            call xit("create_remap_esmf",-1)
          endif

          !--- Copy the 2D dst_fracfield array to the 1D dstFrac_out array
          call ESMF_FieldGet( dst_fracfield, farrayPtr=farray_ptr, rc=rc )
          if (rc /= ESMF_SUCCESS) call ErrorMsgAndAbort(0)
          if ( associated(farray_ptr) ) then
            nx = size(farray_ptr,dim=1)
            ny = size(farray_ptr,dim=2)
            if ( nx /= dst_dims(1) .or. ny /= dst_dims(2) ) then
              write(*,*)'create_remap_esmf: dst_fracfield array size miss match.'
              write(*,*)'   expecting nx, ny = ',dst_dims(1),dst_dims(2)
              write(*,*)'       found nx, ny = ',nx,ny
              call xit("create_remap_esmf",-1)
            endif
            allocate( dstFrac_out(nx*ny) )
            dstFrac_out = reshape( farray_ptr, (/nx*ny/) )
            nullify( farray_ptr )
          else
            write(*,*)'Failed to get valid dst_fracfield pointer from ESMF_FieldGet'
            call xit("create_remap_esmf",-1)
          endif

          !--- Create the external weights file
          call ESMF_OutputScripWeightFile (wgt_file, factor_List, factor_Index_List, &
                             srcFile = trim(src_grid_file),   &
                             dstFile = trim(dst_grid_file),   &
                         srcFileType = ESMF_FILEFORMAT_SCRIP, &
                         dstFileType = ESMF_FILEFORMAT_SCRIP, &
                              method = regrid_method,         &
                            normType = norm_type,             &
                               title = trim(wgt_title),       &
                             srcArea = srcArea_out,           &
                             dstArea = dstArea_out,           &
                             srcFrac = srcFrac_out,           &
                             dstFrac = dstFrac_out,           &
                                  rc = rc)
          if (rc /= ESMF_SUCCESS) call ErrorMsgAndAbort(0)

          !--- Clean up
          deallocate( srcArea_out, dstArea_out, srcFrac_out, dstFrac_out )
        else
          !--- Copy the 2D dst_fracfield array to the 1D dstFrac_out array
          call ESMF_FieldGet( dst_fracfield, farrayPtr=farray_ptr, rc=rc )
          if (rc /= ESMF_SUCCESS) call ErrorMsgAndAbort(0)
          if ( associated(farray_ptr) ) then
            nx = size(farray_ptr,dim=1)
            ny = size(farray_ptr,dim=2)
            if ( nx /= dst_dims(1) .or. ny /= dst_dims(2) ) then
              write(*,*)'create_remap_esmf: dst_fracfield array size miss match.'
              write(*,*)'   expecting nx, ny = ',dst_dims(1),dst_dims(2)
              write(*,*)'       found nx, ny = ',nx,ny
              call xit("create_remap_esmf",-1)
            endif
            allocate( dstFrac_out(nx*ny) )
            dstFrac_out = reshape( farray_ptr, (/nx*ny/) )
            nullify( farray_ptr )
          else
            write(*,*)'Failed to get valid dst_fracfield pointer from ESMF_FieldGet'
            call xit("create_remap_esmf",-1)
          endif

          !--- Create the external weights file
          call ESMF_OutputScripWeightFile (wgt_file, factor_List, factor_Index_List, &
                             srcFile = trim(src_grid_file),   &
                             dstFile = trim(dst_grid_file),   &
                         srcFileType = ESMF_FILEFORMAT_SCRIP, &
                         dstFileType = ESMF_FILEFORMAT_SCRIP, &
                              method = regrid_method,         &
                            normType = norm_type,             &
                               title = trim(wgt_title),       &
                             dstFrac = dstFrac_out,           &
                                  rc = rc)
          if (rc /= ESMF_SUCCESS) call ErrorMsgAndAbort(0)

          !--- Clean up
          deallocate( dstFrac_out )
        endif
      endif

      !--- Store route handle and field pointers for use later
      remap_list(n_remap_list)%ptr%id        = trim(strng)
      remap_list(n_remap_list)%ptr%rh        = route_handle
      remap_list(n_remap_list)%ptr%src_field = src_field
      remap_list(n_remap_list)%ptr%dst_field = dst_field
      remap_list(n_remap_list)%ptr%src_dims  = src_dims
      remap_list(n_remap_list)%ptr%dst_dims  = dst_dims

      !--- Get source grid lon
      call ESMF_GridGetCoord(src_grid, coordDim=1_sz_i, farrayPtr=lon_ptr, rc=rc)
      if (rc /= ESMF_SUCCESS) call ErrorMsgAndAbort(0)

      if ( associated(lon_ptr) ) then
        allocate( remap_list(n_remap_list)%ptr% &
                  src_lon(size(lon_ptr,dim=1), size(lon_ptr,dim=2)) )
        remap_list(n_remap_list)%ptr%src_lon = lon_ptr
        nullify(lon_ptr)
      else
        write(6,*)'create_remap_esmf: Unable to retrieve src longitude from ESMF grid.'
        call xit("create_remap_esmf",-1)
      endif

      !--- Get source grid lat
      call ESMF_GridGetCoord(src_grid, coordDim=2_sz_i, farrayPtr=lat_ptr, rc=rc)
      if (rc /= ESMF_SUCCESS) call ErrorMsgAndAbort(0)

      if ( associated(lat_ptr) ) then
        allocate( remap_list(n_remap_list)%ptr% &
                  src_lat(size(lat_ptr,dim=1),size(lat_ptr,dim=2)) )
        remap_list(n_remap_list)%ptr%src_lat = lat_ptr
        nullify(lat_ptr)
      else
        write(6,*)'create_remap_esmf: Unable to retrieve src latitude from ESMF grid.'
        call xit("create_remap_esmf",-1)
      endif

      !--- Get destination grid lon
      call ESMF_GridGetCoord(dst_grid, coordDim=1_sz_i, farrayPtr=lon_ptr, rc=rc)
      if (rc /= ESMF_SUCCESS) call ErrorMsgAndAbort(0)

      if ( associated(lon_ptr) ) then
        allocate( remap_list(n_remap_list)%ptr% &
                  dst_lon(size(lon_ptr,dim=1),size(lon_ptr,dim=2)) )
        remap_list(n_remap_list)%ptr%dst_lon = lon_ptr
        nullify(lon_ptr)
      else
        write(6,*)'create_remap_esmf: Unable to retrieve dst longitude from ESMF grid.'
        call xit("create_remap_esmf",-1)
      endif

      !--- Get destination grid lat
      call ESMF_GridGetCoord(dst_grid, coordDim=2_sz_i, farrayPtr=lat_ptr, rc=rc)
      if (rc /= ESMF_SUCCESS) call ErrorMsgAndAbort(0)

      if ( associated(lat_ptr) ) then
        allocate( remap_list(n_remap_list)%ptr% &
                  dst_lat(size(lat_ptr,dim=1),size(lat_ptr,dim=2)) )
        remap_list(n_remap_list)%ptr%dst_lat = lat_ptr
        nullify(lat_ptr)
      else
        write(6,*)'create_remap_esmf: Unable to retrieve dst latitude from ESMF grid.'
        call xit("create_remap_esmf",-1)
      endif

      !--- Copy the source fracfield array into the current element of remap list
      call ESMF_FieldGet( src_fracfield, farrayPtr=farray_ptr, rc=rc )
      if (rc /= ESMF_SUCCESS) call ErrorMsgAndAbort(0)

      if ( associated(farray_ptr) ) then
        allocate( remap_list(n_remap_list)%ptr% &
                  src_frac( size(farray_ptr,dim=1), size(farray_ptr,dim=2) ) )
        remap_list(n_remap_list)%ptr%src_frac = farray_ptr
        nullify( farray_ptr )
      else
        write(*,*)'Failed to get valid src_fracfield pointer from ESMF_FieldGet'
        call xit("create_remap_esmf",-1)
      endif

      !--- Copy the destination fracfield array into the current element of remap list
      call ESMF_FieldGet( dst_fracfield, farrayPtr=farray_ptr, rc=rc )
      if (rc /= ESMF_SUCCESS) call ErrorMsgAndAbort(0)

      if ( associated(farray_ptr) ) then
        allocate( remap_list(n_remap_list)%ptr% &
                  dst_frac( size(farray_ptr,dim=1), size(farray_ptr,dim=2) ) )
        remap_list(n_remap_list)%ptr%dst_frac = farray_ptr
        nullify( farray_ptr )
      else
        write(*,*)'Failed to get valid dst_fracfield pointer from ESMF_FieldGet'
        call xit("create_remap_esmf",-1)
      endif

      !--- Release resources used by src_fracfield and dst_fracfield
      call ESMF_FieldDestroy(src_fracfield, rc=rc)
      if (rc /= ESMF_SUCCESS) call ErrorMsgAndAbort(0)

      call ESMF_FieldDestroy(dst_fracfield, rc=rc)
      if (rc /= ESMF_SUCCESS) call ErrorMsgAndAbort(0)

      if ( associated(factor_list) ) then
        !--- Add a list of sparse matrix interpolation coefficients
        allocate( remap_list(n_remap_list)%ptr%factor_list( size(factor_list) ) )
        remap_list(n_remap_list)%ptr%factor_list = factor_list

        !--- factor_list is allocated during the call to ESMF_FieldRegridStore
        deallocate( factor_list )
      endif

      if ( associated(factor_index_list) ) then
        !--- Add the 2D index list associated with factor_list
        allocate( remap_list(n_remap_list)%ptr% &
          factor_index_list( size(factor_index_list,dim=1), size(factor_index_list,dim=2) ) )
        remap_list(n_remap_list)%ptr%factor_index_list = factor_index_list

        !--- factor_index_list is allocated during the call to ESMF_FieldRegridStore
        deallocate( factor_index_list )
      endif

      n_unmapped = 0
      if ( associated(unmapped_dst_list) ) then
        !--- Add a list of unmapped destination points
        n_unmapped = size(unmapped_dst_list)
        allocate( remap_list(n_remap_list)%ptr%unmapped_dst_list( n_unmapped ) )
        remap_list(n_remap_list)%ptr%unmapped_dst_list = unmapped_dst_list

        if ( verbose > 10 ) then
          !--- Print the list of unmapped destination points
          write(*,*)'unmapped_dst_list contains ',n_unmapped,' elements.'
          ! write(*,*)'unmapped_dst_list = ',unmapped_dst_list(:)
          idx2 = size(remap_list(n_remap_list)%ptr%dst_lat)
          allocate( lat1d(idx2), lon1d(idx2) )
          lon1d = reshape( remap_list(n_remap_list)%ptr%dst_lon, (/idx2/) )
          lat1d = reshape( remap_list(n_remap_list)%ptr%dst_lat, (/idx2/) )
          do idx1=1,n_unmapped
            write(6,'(i6,2x,2g18.10)') &
                idx1,lon1d(unmapped_dst_list(idx1)),lat1d(unmapped_dst_list(idx1))
            write(947,'(i6,2x,2g18.10)') &
                idx1,lon1d(unmapped_dst_list(idx1)),lat1d(unmapped_dst_list(idx1))
          enddo
          deallocate( lat1d, lon1d )
        endif

        !--- unmapped_dst_list is allocated during the call to ESMF_FieldRegridStore
        deallocate( unmapped_dst_list )
      endif
      if ( n_unmapped > 0 ) then
        write(6,*)'Number of unmapped destination points = ',n_unmapped
      endif

      !--- Identify this element of remap_list as defined
      remap_list(n_remap_list)%ptr%defined = .true.

      !--- Return the new remap index
      remap_index = n_remap_list

      !--- Release resources used by src_grid and dst_grid
      call ESMF_GridDestroy(src_grid, rc=rc)
      if (rc /= ESMF_SUCCESS) call ErrorMsgAndAbort(0)

      call ESMF_GridDestroy(dst_grid, rc=rc)
      if (rc /= ESMF_SUCCESS) call ErrorMsgAndAbort(0)

    end function create_remap_esmf

    !===========================================================================
    !--- Compute the area of each cell in the input grid
    !--- Return this area as a 1D array
    !===========================================================================
    subroutine compute_grid_area2D(grid, grid_dims, area, rc)
      type(ESMF_Grid) :: grid
      integer(kind=4) :: grid_dims(2)
      integer(ESMF_KIND_I) :: rc

      !--- Return the area as a 1D array
      real (ESMF_KIND_R8), pointer, dimension(:) :: area

      type(ESMF_Field) :: areaField
      type(ESMF_ArraySpec) ::arrayspec
      real (ESMF_KIND_R8), pointer :: area2D(:,:)
      integer(ESMF_KIND_I) :: localrc, grid_size

      !--- Define an arrayspec for the area field
      call ESMF_ArraySpecSet(arrayspec, 2_sz_i, ESMF_TYPEKIND_R8, rc=localrc)
      if (localrc /= ESMF_SUCCESS) then
         rc = localrc
         return
      endif

      !--- Create a field on the grid to hold the areas
      AreaField = ESMF_FieldCreate( grid, arrayspec, &
                                    staggerloc = ESMF_STAGGERLOC_CENTER, &
                                          name = "area", &
                                            rc = localrc )
      if (localrc /= ESMF_SUCCESS) then
         rc = localrc
         return
      endif

      !--- Compute grid areas
      call ESMF_FieldRegridGetArea(AreaField, rc=localrc)
      if (localrc /= ESMF_SUCCESS) then
         rc = localrc
         return
      endif

      !--- Extract the 2D array from AreaField and assign it to the 1D area array
      call ESMF_FieldGet( AreaField, farrayPtr=Area2D, rc=localrc )
      if (localrc /= ESMF_SUCCESS) then
         rc = localrc
         return
      endif
      if ( associated(Area2D) ) then
        grid_dims(1) = size(Area2D,dim=1)
        grid_dims(2) = size(Area2D,dim=2)
        grid_size = size(Area2D,dim=1) * size(Area2D,dim=2)
        allocate( area(grid_size) )
        area = reshape( Area2D, (/grid_size/) )
        nullify( Area2D )
      else
        write(*,*)'Failed to get valid AreaField pointer from ESMF_FieldGet'
        call xit("compute_grid_area2D",-1)
      endif

      !--- Clean up
      call ESMF_FieldDestroy( AreaField, rc=localrc )
      if (localrc /= ESMF_SUCCESS) then
         rc = localrc
         return
      endif

    end subroutine compute_grid_area2D

    !===========================================================================
    !--- Write a 2D array containing field data to a netcdf file
    !===========================================================================
    recursive subroutine write_field_nc(file_name, var2d, lon, lat, curr_time, var_name, &
                              create, allow_new, rc)
      implicit none

      !--- The name of the output file
      character(*), intent(in) :: file_name

      !--- Data from this ESMF field is written to the output file
      real(ESMF_KIND_R8), pointer, dimension(:,:) :: var2d

      !--- Coordinate variables
      real(ESMF_KIND_R8), pointer, dimension(:)   :: lon, lat

      !--- The time associated with this variable
      real(ESMF_KIND_R8), intent(in) :: curr_time

      !--- The name of variable to be written
      character(*),    intent(in) :: var_name

      !--- Overwrite any existing file, if true
      logical,          intent(in), optional  :: create

      !--- Allow this routine to create new files with different names when
      !--- a variable does not already exists in an existing file
      logical,          intent(in), optional  :: allow_new

      !--- Return code
      integer(ESMF_KIND_I), intent(out), optional :: rc

      !--- Local
      integer :: localrc

      !--- Space to hold time values read from the file
      real(kind=8), allocatable :: time_vals(:)

      !--- Names of coordinate valiable written to (or read from) the file
      character(len=NF90_MAX_NAME) :: lon_name, lat_name, time_name

      logical :: create_new_file, found, new_lat, new_lon, allow_new_file
      logical :: nt_exists
      character(len=NF90_MAX_NAME) :: curr_name
      character(len=2) :: ch2
      character(len=512) :: strng, local_file_name
      integer :: lon_n, lat_n, dim_n
      integer :: ix, iy, nxx, idx1, idx2
      integer :: nx_file, ny_file, nt_file
      integer (kind=4) :: ncstat, fid, vid, idx
      integer (kind=4) :: ndims, nvars, natts, recdim_id, dimsz
      integer (kind=4) :: nx, ny, nt
      integer (kind=4) :: lon_dim_id, lat_dim_id, time_dim_id
      integer (kind=4) :: lon_id, lat_id, time_id
      integer (kind=4) :: start_idx(3), count_idx(3)

      !---------------------------------------------------------------

      rc = ESMF_SUCCESS

      if ( .not. associated(var2d) ) then
        write(6,'(a)')'write_field_nc: var2d is not defined.'
        call flush(6)
        call xit("write_field_nc",-1)
      endif

      if ( .not. associated(lon) ) then
        write(6,'(a)')'write_field_nc: lon is not defined.'
        call flush(6)
        call xit("write_field_nc",-2)
      endif

      if ( .not. associated(lat) ) then
        write(6,'(a)')'write_field_nc: lat is not defined.'
        call flush(6)
        call xit("write_field_nc",-3)
      endif

      if (len_trim(file_name) <= 0) then
        write(6,'(a)')'write_field_nc: file_name is not defined.'
        call flush(6)
        call xit("write_field_nc",-4)
      endif

      if (len_trim(var_name) <= 0) then
        write(6,'(a)')'write_field_nc: var_name is not defined.'
        call flush(6)
        call xit("write_field_nc",-5)
      endif

      !--- Define coordinate names
      lon_name  = 'lon'
      lat_name  = 'lat'
      time_name = 'time'

      !--- Keep a copy of the file name in case it gets changed here
      local_file_name = " "
      local_file_name = trim(file_name)

      nt_exists = .false.

      !--- Determine coordinate dimension sizes from input array sizes
      nx = size(lon)
      ny = size(lat)
      if ( nx /= size(var2d, dim=1) .or. ny /= size(var2d, dim=2) ) then
        write(6,'(a)')'write_field_nc: Inconsistent dimension sizes.'
        write(6,'(a,2i8)')'  nlon, nlat: ', nx,ny
        write(6,'(a,2i8)')'  var2d dims: ', size(var2d,1),size(var2d,2)
        call flush(6)
        call xit("write_field_nc",-6)
      endif

      !--- allow_new_file determines when this routine is allowed to create an output file
      !--- with a new name if the variable name or dimension sizes for the input var2d array
      !--- do not match those found in the existing file
      if ( present(allow_new) ) then
        allow_new_file = allow_new
      else
        allow_new_file = .true.
      endif

      if ( present(create) ) then
        !--- Use the input value of create
        create_new_file = create
      else
        !--- If the file exists then read it, if not, create a new file
        inquire(file=trim(adjustl(local_file_name)), exist=found)
        if (found) then
          create_new_file = .false.
        else
          create_new_file = .true.
        endif
      endif

      if ( create_new_file ) then

        call create_new_file_nc()

      else

        call query_existing_file_nc()

        !--- The input variable name must be found in the file to continue
        !--- The input dimension sizes must match those read from the file to continue
        if ( vid < 0 .or. nx /= nx_file .or. ny /= ny_file ) then
          if ( vid < 0 ) then
            write(6,'(4a)')'write_field_nc: The variable ',trim(var_name), &
                ' was not found in ',trim(local_file_name)
          endif
          if ( nx /= nx_file .or. ny /= ny_file ) then
            write(6,'(2a)')'write_field_nc: Input dimension sizes do not match those in ', &
                trim(local_file_name)
            write(6,'(a,2i8)')'    input nx, ny: ',nx,ny
            write(6,'(a,2i8)')'     file nx, ny: ',nx_file,ny_file
          endif
          if ( allow_new_file ) then
            !--- Close the current netcdf file
            ncstat = nf90_close(fid)
            call nc_error_handler(fid, ncstat, 99)

            !--- Create an new netcdf file with a different name
            idx1 = index(local_file_name,'.nc')
            if (idx1 > 1) then
              local_file_name = local_file_name(1:idx1-1)//'_'//trim(adjustl(var_name))//'.nc'
            else
              local_file_name = trim(adjustl(var_name))//'.nc'
            endif

            !--- If the file exists then read it, if not, create a new file
            inquire(file=trim(adjustl(local_file_name)), exist=found)
            if (found) then
              write(6,*)'               Reading existing file ',trim(local_file_name)
              call query_existing_file_nc()
              if ( vid < 0 .or. nx /= nx_file .or. ny /= ny_file ) then
                if ( vid < 0 ) then
                  write(6,'(4a)')'write_field_nc: The variable ',trim(var_name), &
                      ' was not found in ',trim(local_file_name)
                endif
                if ( nx /= nx_file .or. ny /= ny_file ) then
                  write(6,'(2a)')'write_field_nc: Input dimension sizes do not match those in ', &
                      trim(local_file_name)
                  write(6,'(a,2i8)')'    input nx, ny: ',nx,ny
                  write(6,'(a,2i8)')'     file nx, ny: ',nx_file,ny_file
                endif
                !--- If we get here then do not try anything more
                call flush(6)
                call xit("write_field_nc",-7)
              endif
            else
              write(6,*)'               Creating a new file ',trim(local_file_name)
              call create_new_file_nc()
            endif

          else
            !--- Simply abort
            call flush(6)
            call xit("write_field_nc",-9)

          endif
        endif

        if ( vid<0 ) then
          !--- The input variable was not found in the file

          !--- Put the file into define mode
          ncstat = nf90_redef(fid)
          call nc_error_handler(fid, ncstat, 10)

          ncstat = nf90_def_var(fid, trim(adjustl(var_name)), NF90_FLOAT, &
                                (/lon_dim_id, lat_dim_id, time_dim_id/), vid)
          call nc_error_handler(fid, ncstat, 10)

          !--- Get out of define mode
          ncstat = nf90_enddef(fid)
          call nc_error_handler(fid, ncstat, 11)
        endif

      endif

      !--- Increment the time counter
      nt = nt + 1

      if (nt_exists) then
        write(6,'(a,i6,2a)')'write_field_nc: Overwriting existing time slice at index ',nt, &
            ' in variable ',trim(var_name)
        call flush(6)
      endif

      !--- Write the current time to the output file
      ncstat = nf90_put_var( fid, time_id, curr_time, start=(/nt/) )
      call nc_error_handler(fid, ncstat, 14)

      !--- Write the field to the output file
      start_idx = (/1_4,1_4,nt/)
      count_idx = (/nx,ny,1_4/)
      ncstat = nf90_put_var( fid, vid, var2d, start=start_idx, count=count_idx )
      call nc_error_handler(fid, ncstat, 92)

      !--- Close the netcdf file
      ncstat = nf90_close(fid)
      call nc_error_handler(fid, ncstat, 99)

    contains

      subroutine create_new_file_nc()
!xxx      subroutine create_new_file_nc(fid, time_dim_id, time_id, &
!xxx                                    lon_dim_id, lon_id, lat_dim_id, lat_id, vid, nt)
!xxx        integer(kind=4) :: fid, time_dim_id, time_id, lon_dim_id, lon_id, lat_dim_id, lat_id, vid, nt

        !--- On return the netcdf file will be open and in data mode

        !--- Create the output netcdf file, overwriting any file by that name
        ncstat = nf90_create(local_file_name, NF90_CLOBBER, fid)
        call nc_error_handler(fid, ncstat, 1)

        !--- Define dimension IDs
        ncstat = nf90_def_dim(fid, trim(time_name), NF90_UNLIMITED, time_dim_id)
        call nc_error_handler(fid, ncstat, 2)

        ncstat = nf90_def_dim(fid, trim(lon_name), nx, lon_dim_id)
        call nc_error_handler(fid, ncstat, 3)

        ncstat = nf90_def_dim(fid, trim(lat_name), ny, lat_dim_id)
        call nc_error_handler(fid, ncstat, 4)

        !--- Define dimension variables
        ncstat = nf90_def_var(fid, trim(time_name), NF90_DOUBLE, time_dim_id, time_id)
        call nc_error_handler(fid, ncstat, 5)

        ncstat = nf90_put_att(fid, time_id, "long_name", "Time")
        call nc_error_handler(fid, ncstat, 6)

        ncstat = nf90_put_att(fid, time_id, "units", "ibuf2")
        call nc_error_handler(fid, ncstat, 7)

        ncstat = nf90_def_var(fid, trim(lon_name), NF90_DOUBLE, lon_dim_id, lon_id)
        call nc_error_handler(fid, ncstat, 8)

        ncstat = nf90_put_att(fid, lon_id, "long_name", "Longitude")
        call nc_error_handler(fid, ncstat, 9)

        ncstat = nf90_put_att(fid, lon_id, "units", "degrees_east")
        call nc_error_handler(fid, ncstat, 10)

        ncstat = nf90_def_var(fid, trim(lat_name), NF90_DOUBLE, lat_dim_id, lat_id)
        call nc_error_handler(fid, ncstat, 11)

        ncstat = nf90_put_att(fid, lat_id, "long_name", "Latitude")
        call nc_error_handler(fid, ncstat, 12)

        ncstat = nf90_put_att(fid, lat_id, "units", "degrees_north")
        call nc_error_handler(fid, ncstat, 13)

        !--- Define the output variable and its attributes
        ncstat = nf90_def_var(fid, trim(adjustl(var_name)), NF90_FLOAT, &
                              (/lon_dim_id, lat_dim_id, time_dim_id/), vid)
        call nc_error_handler(fid, ncstat, 14)

        !--- Get out of define mode
        ncstat = nf90_enddef(fid)
        call nc_error_handler(fid, ncstat, 15)

        !--- Write coordinate variable data
        ncstat = nf90_put_var(fid, lon_id, lon(1:nx))
        call nc_error_handler(fid, ncstat, 16)

        ncstat = nf90_put_var(fid, lat_id, lat(1:ny))
        call nc_error_handler(fid, ncstat, 17)

        nt = 0

      end subroutine create_new_file_nc

      subroutine query_existing_file_nc()
!xxx      subroutine query_existing_file_nc(fid, vid, ndims, nvars, natts, time_dim_id, time_id, &
!xxx          lon_dim_id, lat_dim_id, nt_file, nx_file, ny_file, nt)
!xxx        integer(kind=4) :: fid, vid, ndims, nvars, natts, time_dim_id, time_id, &
!xxx          lon_dim_id, lat_dim_id, nt
!xxx        integer :: nt_file, nx_file, ny_file

        !--- On return the netcdf file will be open and in data mode

        !--- Open an existing netcdf file for writing in data mode
        ncstat = nf90_open(local_file_name, NF90_WRITE, fid)
        call nc_error_handler(fid, ncstat, 11)

        !--- Find out about existing variables
        ncstat = nf90_Inquire(fid, ndims, nvars, natts, time_dim_id)
        call nc_error_handler(fid, ncstat, 11)

        !--- Determine the current size of the record dimension
        ncstat = nf90_Inquire_Dimension(fid, time_dim_id, name=curr_name, len=dimsz)
        call nc_error_handler(fid, ncstat, 11)
        nt_file = dimsz

        !--- Determine the variable ID of the time coordinate
        ncstat = nf90_inq_varid(fid, trim(time_name), time_id)
        call nc_error_handler(fid, ncstat, 11)

        !--- Determine if a variable name var_name exists in this file
        vid = -1
        do idx=1,nvars
          ncstat = nf90_Inquire_Variable(fid, idx, name=curr_name)
          call nc_error_handler(fid, ncstat, 11)
          !--- Ensure any NULLs in curr_name are converted to blanks
          call strng_rm_nulls(curr_name)
          if ( trim(adjustl(curr_name)) .eq. trim(adjustl(var_name)) ) then
            !--- The input variable exists in this file
            vid = idx
            exit
          endif
        enddo

        !--- Get info about lat/lon coordinates previously written to this file
        nx_file = -1
        ny_file = -1
        lon_dim_id = -1
        lat_dim_id = -1
        do idx=1,ndims
          ncstat = nf90_Inquire_Dimension(fid, idx, name=curr_name, len=dimsz)
          call nc_error_handler(fid, ncstat, 11)
          !--- Ensure any NULLs in curr_name are converted to blanks
          call strng_rm_nulls(curr_name)
          if ( trim(curr_name) .eq. trim(lon_name) ) then
            nx_file = dimsz
            lon_dim_id = idx
          endif
          if ( trim(curr_name) .eq. trim(lat_name) ) then
            ny_file = dimsz
            lat_dim_id = idx
          endif
        enddo

!xxx        !--- Verify that these coordinates exist in the file
!xxx        if ( nx_file < 0 ) then
!xxx          write(6,'(4a)')'write_field_nc: ',trim(lon_name),' is not defined in ',trim(local_file_name)
!xxx          call flush(6)
!xxx          call xit("write_field_nc",-7)
!xxx        endif
!xxx        if ( ny_file < 0 ) then
!xxx          write(6,'(4a)')'write_field_nc: ',trim(lat_name),' is not defined in ',trim(local_file_name)
!xxx          call flush(6)
!xxx          call xit("write_field_nc",-8)
!xxx        endif

        nt = nt_file
        nt_exists = .false.
        if ( nt_file > 0 ) then
          !--- Determine if curr_time has already been written and if so what is nt
          if ( allocated(time_vals) ) deallocate(time_vals)
          allocate( time_vals(nt_file) )
          ncstat = nf90_get_var(fid, time_id, time_vals)
          call nc_error_handler(fid, ncstat, 11)
          do idx = 1,nt_file
            if ( abs(curr_time-time_vals(idx)) .lt. &
                 5.0*abs(nearest(time_vals(idx),1.0) - time_vals(idx)) ) then
              !--- We have a match
              !--- Note nt is incremented below prior to writing
              nt = idx - 1
              nt_exists = .true.
              exit
            endif
          enddo
          deallocate(time_vals)
        endif

      end subroutine query_existing_file_nc

    end subroutine write_field_nc

    subroutine strng_rm_nulls(strng)
      !--- Replace any nulls found in the input string with blanks
      implicit none
      character(*), intent(inout) :: strng
      integer :: idx

      do idx=1,len(strng)
        if ( strng(idx:idx) .eq. achar(0) ) strng(idx:idx) = " "
      enddo

    end subroutine strng_rm_nulls

    !===========================================================================
    ! Error exit routine
    !===========================================================================
    subroutine ErrorMsgAndAbort(localPet)
      integer ::  localPet
  
      if (localPet >= 0) then
        write(*,*) "ERROR: Problem on processor ",localPet
      endif
      write(*,*) "ERROR: See PET*.Remapper.Log files for details."

!      call xit("error",-1)

      call ESMF_Finalize(endflag=ESMF_END_ABORT)
  
    end subroutine ErrorMsgAndAbort

end module remapper
