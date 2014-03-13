      module remapper
      !--- Interpolate a 2d field using SCRIP weights
      !--- Remapping info is read from a file the first time it is required and
      !--- stored in memory. Thereafter the in memory remapping data is used.

      !--- Use the netcdf f90 interface
      use netcdf

      !--- Define constants used for various type sizes
      use SCRIP_KindsMod, only : SCRIP_i4, SCRIP_i8, SCRIP_r4, SCRIP_r8

      !--- Some 8 byte constants used in scrip routines
      use constants, only : zero, one, two, three, four, five
      use constants, only : half, quart, bignum, tiny, pi, pi2, pih

      !--- Normalization option identifier
      use remap_vars, only : norm_opt_none    ! = 1
      use remap_vars, only : norm_opt_dstarea ! = 2
      use remap_vars, only : norm_opt_frcarea ! = 3

      !--- Integer flags associated with particular map types
      use remap_vars, only : map_type_conserv  ! = 1
      use remap_vars, only : map_type_bilinear ! = 2
      use remap_vars, only : map_type_bicubic  ! = 3
      use remap_vars, only : map_type_distwgt  ! = 4
      use remap_vars, only : map_type_particle ! = 5

      implicit none

      private

      public :: remap2d, nc_error_handler

      !--- Define a container to hold info for a particular remapping
      type map_t
        !--- A string used to uniquely identify this map
        character (len=256) :: id = " "

        !--- The name of the file from which the current map was read
        character (len=256) :: file_name = " "

        !--- A title for the current map, read from the file
        character (len=256) :: title = " "

        !--- Integer flag to indicate map method
        !---   1 == conservative  (n_wts = 3)
        !---   2 == bilinear      (n_wts = 1)
        !---   3 == bicubic       (n_wts = 4)
        !---   4 == distwgt       (n_wts = 1)
        !---   5 == particle      (n_wts = 1)
        integer (SCRIP_i4) :: type = 0

        !--- Integer flag to indicate normalization option
        !---   1 == none
        !---   2 == destarea
        !---   3 == fracarea
        integer (SCRIP_i4) :: norm_opt = 0

        !--- Size of the source and destination grids
        integer (SCRIP_i4) :: src_size = 0
        integer (SCRIP_i4) :: dst_size = 0

        !--- Number of dimensions in source and destination grids
        integer (SCRIP_i4) :: src_ndims = 0
        integer (SCRIP_i4) :: dst_ndims = 0

        !--- Shape of the source and destination grids
        integer (SCRIP_i4), dimension(:), pointer :: src_dims => null()
        integer (SCRIP_i4), dimension(:), pointer :: dst_dims => null()

        !--- Number of links and number of weights for this map
        integer (SCRIP_i4) :: n_links = 0
        integer (SCRIP_i4) :: n_wts = 0

        !--- Source grid lat and lon of cell centers
        real (SCRIP_r8), dimension(:), pointer :: src_lat => null()
        real (SCRIP_r8), dimension(:), pointer :: src_lon => null()

        !--- Destination grid lat and lon of cell centers
        real (SCRIP_r8), dimension(:), pointer :: dst_lat => null()
        real (SCRIP_r8), dimension(:), pointer :: dst_lon => null()

        !--- Logical mask on source grid
        logical, dimension(:), pointer :: src_mask => null()

        !--- Logical mask on destination grid
        logical, dimension(:), pointer :: dst_mask => null()

        !--- Grid cell area for the source grid
        real (SCRIP_r8), dimension(:), pointer :: src_area => null()

        !--- Grid cell area for the destination grid
        real (SCRIP_r8), dimension(:), pointer :: dst_area => null()

        !--- Grid cell fraction for the source grid
        real (SCRIP_r8), dimension(:), pointer :: src_frac => null()

        !--- Grid cell fraction for the destination grid
        real (SCRIP_r8), dimension(:), pointer :: dst_frac => null()

        !--- source address for each link
        integer (SCRIP_i4), dimension(:), pointer :: src_add => null()

        !--- destination address for each link
        integer (SCRIP_i4), dimension(:), pointer :: dst_add => null()

        !--- remapping weights
        real (SCRIP_r8), dimension(:,:), pointer :: wts => null()
      end type map_t

      !--- Define a container to hold a pointer to map_t
      !--- which may be used to define an array of pointers or
      !--- to safely pass a pointer into a subroutine
      type map_array_t
        type(map_t), pointer :: map => null()
      end type map_array_t

      !--- The maximum number of different maps to hold in memory
      integer (SCRIP_i4), parameter :: max_maps = 20

      !--- The current number of maps that are held in memory
      integer (SCRIP_i4), save :: n_maps = 0

      type (map_array_t), pointer :: maps(:)

      !--- Boolean flag to indicate when initialization is required
      logical, save :: init_maps = .true.

      !--- Boolean flag to indicate that the land/ocean mask found in the
      !--- user supplied grid description files is to be used during the
      !--- calculation of interpolation weights
      logical, save :: use_file_mask = .false.

      integer :: verbose=0

      !-----------------------------------------------------------------
      contains
      !-----------------------------------------------------------------

      subroutine remap2d(fld_in, src_grid, fld_out, dst_grid,
     &             map_type_in, norm_opt_in, src_overlap, dst_overlap,
     &             masked)

        !--- Input array containing data values on the source grid
        !--- This array must be dimesioned either (nx,ny) or (nx+1,ny) where
        !--- nx and ny are the array dimensions read from the src_grid file
        real, dimension(:,:), intent(in) :: fld_in(:,:)

        !--- The name of a file containing info about the source grid
        !--- This needs to be in a format suitable for input to the scrip driver
        character(*), intent(in) :: src_grid

        !--- Output array that will contain data values on the destination grid
        !--- This array must be dimesioned either (nx,ny) or (nx+1,ny) where
        !--- nx and ny are the array dimensions read from the dst_grid file
        real, dimension(:,:), intent(out) :: fld_out(:,:)

        !--- The name of a file containing info about the destination grid
        !--- This needs to be in a format suitable for input to the scrip driver
        character(*), intent(in) :: dst_grid

        !--- A string indicating the type of remapping to be done
        !--- This string is optional and the default is "bilinear"
        !--- Possible values are:
        !---     conservative
        !---     bilinear
        !---     bicubic
        !---     distwgt
        character(*), intent(in), optional :: map_type_in

        !--- A string indicating the nomalization option used for this map
        !--- This string is optional and the default is "fracArea"
        character(*), intent(in), optional :: norm_opt_in
        !--- Possible values are:
        !---     none
        !---     fracArea
        !---     destArea

        !--- Logical output flags to indicate whether or not the input arrays
        !--- contain overlapping longitudes
        !--- src_overlap = T means fld_in  is dimensioned for overlap lon
        !--- dst_overlap = T means fld_out is dimensioned for overlap lon
        logical, intent(out), optional :: src_overlap, dst_overlap

        !--- Logical input flag to indicate whether or not land/ocean masks supplied
        !--- in the files src_grid and dst_grid will be used during the creation
        !--- of interpolation weights and associated map info
        !--- masked = T means masks will be used as found in src_grid/dst_grid
        !--- masked = F means masks will not be used (ie all grid points will
        !---            participate in the weights calculation)
        logical, intent(in), optional :: masked

        !--- local
        real (SCRIP_r8), dimension(:), allocatable :: src_arr, dst_arr
        real (SCRIP_r8), dimension(:), allocatable :: grad1,grad2,grad3
        real (SCRIP_r8), dimension(:), allocatable :: tmp_arr

        integer (SCRIP_i4) :: idx1, idx2, n, curr_map
        integer (SCRIP_i4) :: nx_src, ny_src, nx_dst, ny_dst

        integer (SCRIP_i4) :: dstadd, srcadd
        real (SCRIP_r8) :: wt1, wt2, wt3, wt4

        character( 32) :: this_map_type, this_norm_opt
        character(256) :: remap_file1_name, remap_file2_name
        character(512) :: map_id, strng

        logical :: src_olap, dst_olap, ok

        if (init_maps) then
          allocate( maps(max_maps) )
          init_maps = .false.
        endif

        !--- Define the type of remap
        if ( present(map_type_in) ) then
          !--- User supplied
          this_map_type = trim(adjustl(map_type_in))
        else
          !--- Default
          this_map_type = 'bilinear'
        endif
        select case(trim(this_map_type))
          case ('conservative')
          case ('bilinear')
          case ('bicubic')
          case ('distwgt')
          case default
            write(6,'(2a)')'remap2d: Invalid map_type_in ',
     &        trim(this_map_type)
            call xit("remap2d",-1)
        end select

        !--- Define the normalization option
        if ( present(norm_opt_in) ) then
          !--- User supplied
          this_norm_opt = trim(adjustl(norm_opt_in))
        else
          !--- Default
          this_norm_opt = 'fracArea'
        endif
        select case(trim(this_norm_opt))
          case ('none')
          case ('fracArea')
          case ('destArea')
          case default
            write(6,'(2a)')'remap2d: Invalid norm_opt_in ',
     &        trim(this_norm_opt)
            call xit("remap2d",-2)
        end select

        !--- Determine if land/ocean masks supplied in the input grid
        !--- description files will be used
        if ( present(masked) ) then
          !--- Use the input value of masked
          use_file_mask = masked
        else
          !--- The default is to not use these masks
          use_file_mask = .false.
        endif

        !--- define a map_id that will be unique for the current
        !--- source and destination grids and current mapping
        map_id = " "
        map_id = def_map_id(src_grid, dst_grid,
     &             this_map_type, this_norm_opt, use_file_mask)

        curr_map = 0
        if (n_maps > 0) then
          !--- See if the current map is already stored in memory
          do idx1 = 1,n_maps
            if ( trim(adjustl(map_id)) .eq.
     &           trim(adjustl(maps(idx1)%map%id)) ) then
              curr_map = idx1
              exit
            endif
          enddo
        endif

        if ( verbose > -5 .and. curr_map > 0 ) then
          write(6,*)" "
          write(6,'(a,i3)')'Using remap data from map ',curr_map
          call print_map_t(maps(curr_map)%map, 0)
        endif

        if (curr_map == 0) then
          !--- The current map has not been seen before, save it now

          !--- Increment the map counter
          n_maps = n_maps + 1
          if (n_maps > max_maps) then
            write(6,*)
     &        'remap2d: Maximum number of stored maps exceeded.'
            call xit("remap2d",-1)
          endif
          allocate( maps(n_maps)%map )

          !--- Assign the incremented value to curr_map
          curr_map = n_maps

          !--- Determine a name for the file created by create_remap_data
          !--- These file names must be unique in the current working dir
          remap_file1_name = unique_fname("remap_data1_", ".nc")
          remap_file2_name = unique_fname("remap_data2_", ".nc")

          !--- Create files containing remapping info
          call create_remap_data(remap_file1_name, remap_file2_name,
     &           src_grid, dst_grid, this_map_type, this_norm_opt)

          !--- Read info from files just created and populate their map containers
          call read_remap_file(maps(n_maps)%map, remap_file1_name)
          if (maps(n_maps)%map%src_ndims /= 2 .or.
     &        maps(n_maps)%map%dst_ndims /= 2 ) then
            write(6,'(2a)')
     &        'remap2d: Invalid number of dimensions found in ',
     &        trim(remap_file1_name)
            write(6,'(a,i4)')'  dims in source grid: ',
     &        maps(n_maps)%map%src_ndims
            write(6,'(a,i4)')'  dims in   dest grid: ',
     &        maps(n_maps)%map%dst_ndims
            call xit("remap2d",-2)
          endif

          !--- Assign a new map id to this map
          strng = " "
          strng = def_map_id(src_grid, dst_grid,
     &              this_map_type, this_norm_opt, use_file_mask)
          maps(n_maps)%map%id = trim(strng)

          if (verbose > -5) then
            write(6,*)" "
            write(6,'(a,i3)')'Created remap data for map ',n_maps
            call print_map_t(maps(n_maps)%map, 0)
          endif

          !--- The reverse remap file was also created by create_remap_data
          !--- Increment the maps counter and store this map data as well
          n_maps = n_maps + 1
          if (n_maps > max_maps) then
            write(6,*)
     &        'remap2d: Maximum number of stored maps exceeded.'
            call xit("remap2d",-3)
          endif
          allocate( maps(n_maps)%map )

          call read_remap_file(maps(n_maps)%map, remap_file2_name)
          if (maps(n_maps)%map%src_ndims /= 2 .or.
     &        maps(n_maps)%map%dst_ndims /= 2 ) then
            write(6,'(2a)')
     &        'remap2d: Invalid number of dimensions found in ',
     &        trim(remap_file2_name)
            write(6,'(a,i4)')'  dims in source grid: ',
     &        maps(n_maps)%map%src_ndims
            write(6,'(a,i4)')'  dims in   dest grid: ',
     &        maps(n_maps)%map%dst_ndims
            call xit("remap2d",-4)
          endif

          !--- Assign a new map id to this map
          strng = " "
          strng = def_map_id(dst_grid, src_grid,
     &              this_map_type, this_norm_opt, use_file_mask)
          maps(n_maps)%map%id = trim(strng)

          if (verbose > -5) then
            write(6,*)" "
            write(6,'(a,i3)')'Created remap data for map ',n_maps
            call print_map_t(maps(n_maps)%map, 0)
          endif
        endif

        !--- Determine if either input array contains an overlapping longitude
        nx_src = size(fld_in, dim=1)
        ny_src = size(fld_in, dim=2)
        nx_dst = size(fld_out, dim=1)
        ny_dst = size(fld_out, dim=2)
        src_olap = .false.
        dst_olap = .false.
        if ( nx_src ==  maps(curr_map)%map%src_dims(1) + 1 ) then
          !--- Assume overlapping lon on input source grid
          src_olap = .true.
        endif
        if ( nx_dst ==  maps(curr_map)%map%dst_dims(1) + 1 ) then
          !--- Assume overlapping lon on input destination grid
          dst_olap = .true.
        endif

        !--- Assign output values for (src|dst)_overlap, if present
        if ( present(src_overlap) ) src_overlap = src_olap
        if ( present(dst_overlap) ) dst_overlap = dst_olap

        if (verbose > -5) then
          write(6,'(a,2i6,a,l1)')'src input dims: ',nx_src,ny_src,
     &      '  overlap = ',src_olap
          write(6,'(a,2i6)')'src   map dims: ',
     &      maps(curr_map)%map%src_dims(:)
          write(6,'(a,2i6,a,l1)')'dst input dims: ',nx_dst,ny_dst,
     &      '  overlap = ',dst_olap
          write(6,'(a,2i6)')'dst   map dims: ',
     &      maps(curr_map)%map%dst_dims(:)
        endif

        !--- Verify input array shape is consistent with the current map
        ok = .true.
        if (src_olap) then
          if ( nx_src /= maps(curr_map)%map%src_dims(1)+1 ) ok=.false.
        else
          if ( nx_src /= maps(curr_map)%map%src_dims(1) ) ok=.false.
        endif
        if ( ny_src /= maps(curr_map)%map%src_dims(2) ) ok=.false.
        if (dst_olap) then
          if ( nx_dst /= maps(curr_map)%map%dst_dims(1)+1 ) ok=.false.
        else
          if ( nx_dst /= maps(curr_map)%map%dst_dims(1) ) ok=.false.
        endif
        if ( ny_dst /= maps(curr_map)%map%dst_dims(2) ) ok=.false.
        if ( .not.ok ) then
          write(6,'(a)')
     &      'remap2d: Input arrays do not comform to remap data'
          write(6,'(a,i4,a,i4,a)')
     &      ' input source grid dims: (',nx_src,',',ny_src,')'
          write(6,'(a,i4,a,i4,a)')
     &      ' remap source grid dims: (',maps(curr_map)%map%src_dims(1),
     &      ',',maps(curr_map)%map%src_dims(2),')'
          write(6,'(a,i4,a,i4,a)')
     &      ' input   dest grid dims: (',nx_dst,',',ny_dst,')'
          write(6,'(a,i4,a,i4,a)')
     &      ' remap   dest grid dims: (',maps(curr_map)%map%dst_dims(1),
     &      ',',maps(curr_map)%map%dst_dims(2),')'
          call xit("remap2d",-5)
        endif

        !--- Allocate 1D work space to hold source and destination
        !--- arrays use during interpolation
        allocate( src_arr(maps(curr_map)%map%src_size) )
        allocate( dst_arr(maps(curr_map)%map%dst_size) )

        if (verbose > 5) then
          write(6,'(a,2i8)')'shape(src_arr): ',shape(src_arr)
          write(6,'(a,2i8)')'shape(dst_arr): ',shape(dst_arr)
          write(6,'(a,2i8)')'    shape(maps(curr_map)%map%wts): ',
     &      shape(maps(curr_map)%map%wts)
          write(6,'(a,2i8)')'shape(maps(curr_map)%map%src_add): ',
     &      shape(maps(curr_map)%map%src_add)
          write(6,'(a,2i8)')'shape(maps(curr_map)%map%dst_add): ',
     &      shape(maps(curr_map)%map%dst_add)
        endif

        !--- Recast the input source array as 1D
        !--- remove overlap lon, if present
        if (src_olap) then
          src_arr(:) = reshape( fld_in(1:nx_src-1,:),
     &                          (/ maps(curr_map)%map%src_size /) )
        else
          src_arr(:) = reshape( fld_in(:,:),
     &                          (/ maps(curr_map)%map%src_size /) )
        endif

        !--- Interpolation details differ according to map type
        if ( maps(curr_map)%map%n_wts == 1 ) then
          !--- This is a first order remap
          dst_arr(:) = 0
          do n=1,maps(curr_map)%map%n_links
            dstadd = maps(curr_map)%map%dst_add(n)
            srcadd = maps(curr_map)%map%src_add(n)
            wt1 = maps(curr_map)%map%wts(1,n)
            dst_arr(dstadd) = dst_arr(dstadd) + src_arr(srcadd)*wt1
          enddo

        else
          !--- This is a second order remap
          if ( maps(curr_map)%map%type == map_type_conserv ) then
            !--- Conservative remapping may use 3 weights
            !--- Do a first order conservative remap
            dst_arr(:) = 0
            do n=1,maps(curr_map)%map%n_links
              dstadd = maps(curr_map)%map%dst_add(n)
              srcadd = maps(curr_map)%map%src_add(n)
              wt1 = maps(curr_map)%map%wts(1,n)
              dst_arr(dstadd) = dst_arr(dstadd) + src_arr(srcadd)*wt1
            enddo

          else if ( maps(curr_map)%map%type == map_type_bicubic ) then
            !--- Bicubic remapping uses 4 weights
            !--- Bicubic remapping requires "x", "y" and "xy"  gradients
            allocate( grad1(maps(curr_map)%map%src_size) )
            allocate( grad2(maps(curr_map)%map%src_size) )
            allocate( grad3(maps(curr_map)%map%src_size) )
            grad1(:) = 0
            grad2(:) = 0
            grad3(:) = 0
            !--- Calculate gradients from the source array
            call calc_grads(src_arr, grad1, grad2, grad3,
     &                      maps(curr_map)%map%src_dims,
     &                      maps(curr_map)%map%src_size,
     &                      maps(curr_map)%map%src_mask)
            dst_arr(:) = 0
            do n=1,maps(curr_map)%map%n_links
              dstadd = maps(curr_map)%map%dst_add(n)
              srcadd = maps(curr_map)%map%src_add(n)
              wt1 = maps(curr_map)%map%wts(1,n)
              wt2 = maps(curr_map)%map%wts(2,n)
              wt3 = maps(curr_map)%map%wts(3,n)
              wt4 = maps(curr_map)%map%wts(4,n)
              dst_arr(dstadd) = dst_arr(dstadd) + src_arr(srcadd)*wt1 +
     &        grad1(srcadd)*wt2 + grad2(srcadd)*wt3 + grad3(srcadd)*wt4
            enddo
            deallocate( grad1, grad2, grad3 )

          else
            !--- This should not happen
            write(6,'(a,i4,a)')
     &        'remap2d: Unknown second order map type = ',
     &        maps(curr_map)%map%type
            call xit("remap2d",-7)
          endif
        endif

        if ( maps(curr_map)%map%type == map_type_conserv .or. 
     &       maps(curr_map)%map%type == map_type_particle ) then
          allocate( tmp_arr(maps(curr_map)%map%dst_size) )
          select case ( maps(curr_map)%map%norm_opt )
          case (norm_opt_none)
            tmp_arr = maps(curr_map)%map%dst_frac *
     &                maps(curr_map)%map%dst_area
            where (tmp_arr /= zero)
              dst_arr = dst_arr/tmp_arr
            else where
              dst_arr = zero
            end where
          case (norm_opt_frcarea)
          case (norm_opt_dstarea)
            where (maps(curr_map)%map%dst_frac /= zero)
              dst_arr = dst_arr/maps(curr_map)%map%dst_frac
            else where
              dst_arr = zero
            end where
          end select
          deallocate( tmp_arr )
        endif

        !--- Return the interpolant to the 2D output array
        n=0
        do idx2=1,maps(curr_map)%map%dst_dims(2)
          do idx1=1,maps(curr_map)%map%dst_dims(1)
             n = n+1
             fld_out(idx1,idx2) = dst_arr(n)
          end do
        end do

        if (dst_olap) then
          !--- Add the overlap longitude to the output array
          do idx2=1,ny_dst
            fld_out(nx_dst,idx2) = fld_out(1,idx2)
          enddo
        endif

        if (verbose > -1) then
          write(6,'(a)')'---------------------------------------------'
          write(6,'(2a)')'remap2d: ',trim(maps(curr_map)%map%title)
          write(6,'(a,2g14.6)')'source min,max: ',
     &      minval(src_arr),maxval(src_arr)
          write(6,'(a,2g14.6)')'  dest min,max: ',
     &      minval(dst_arr),maxval(dst_arr)
          if ( maps(curr_map)%map%type == map_type_conserv .or. 
     &         maps(curr_map)%map%type == map_type_particle ) then
            !--- Calculate an integral using the cell area
            !--- Note that cell area is only defined for conservative maps
            !--- For all other map types cell area is zero
            write(6,'(a,1pe20.14)')'Source grid integral = ',
     &        sum(src_arr * maps(curr_map)%map%src_area *
     &                      maps(curr_map)%map%src_frac)
            write(6,'(a,1pe20.14)')'  Dest grid integral = ',
     &        sum(dst_arr * maps(curr_map)%map%dst_area *
     &                      maps(curr_map)%map%dst_frac)
          endif
          !--- Calculate an average
          !--- In this case the grid area array has been zeroed and the
          !--- grid fraction array contains 1 for grid points that take
          !--- part in the remap and zero otherwise
          n = count( maps(curr_map)%map%src_frac > 0.5 )
          if (n.eq.0) then
            wt1 = 1
          else
            wt1 = n
          endif
          write(6,'(a,g16.8)')'Source grid avg = ',
     &      sum(src_arr * maps(curr_map)%map%src_frac)/wt1
          n = count( maps(curr_map)%map%dst_frac > 0.5 )
          if (n.eq.0) then
            wt1 = 1
          else
            wt1 = n
          endif
          write(6,'(a,g16.8)')'  Dest grid avg = ',
     &      sum(dst_arr * maps(curr_map)%map%dst_frac)/wt1
          write(6,'(a)')'---------------------------------------------'
        endif

        !--- Clean up
        deallocate( src_arr, dst_arr )

      end subroutine remap2d

      subroutine print_map_t(map, mode)
        !===============================================================
        !--- Print elements of map_t to stdout
        !===============================================================
        type(map_t), intent(in) :: map
        integer :: mode
        integer :: n

        !--- strings and size info
        write(6,'(2a)')'        id: ',trim(map%id)
        write(6,'(2a)')' file_name: ',trim(map%file_name)
        write(6,'(2a)')'     title: ',trim(map%title)
        write(6,'(a,i6)')'      type: ',map%type
        write(6,'(a,i6)')'  norm_opt: ',map%norm_opt
        write(6,'(a,i6)')'  src_size: ',map%src_size
        write(6,'(a,i6)')'  dst_size: ',map%dst_size
        if ( mode > 2 ) then
          write(6,'(a,i6)')' src_ndims: ',map%src_ndims
          write(6,'(a,i6)')' dst_ndims: ',map%dst_ndims
        endif
        if (allocated(map%src_dims)) then
          write(6,'(a,2i6)')'  src_dims: ',map%src_dims
        endif
        if (allocated(map%dst_dims)) then
          write(6,'(a,2i6)')'  dst_dims: ',map%dst_dims
        endif
        write(6,'(a,i6)')'   n_links: ',map%n_links
        write(6,'(a,i6)')'     n_wts: ',map%n_wts

        if ( mode <= 0 ) return

        !--- Source and destination lat and lon
        if (allocated(map%src_lat).and.allocated(map%src_dims)) then
          n = map%src_dims(1)
          write(6,'(a)')'source latitude:'
          write(6,'(10g16.8)')map%src_lat(1::n)
        endif
        if (allocated(map%src_lon).and.allocated(map%src_dims)) then
          n = map%src_dims(1)
          write(6,'(a)')'source longitude:'
          write(6,'(10g16.8)')map%src_lon(1:n)
        endif
        if (allocated(map%dst_lat).and.allocated(map%dst_dims)) then
          n = map%dst_dims(1)
          write(6,'(a)')'destination latitude:'
          write(6,'(10g16.8)')map%dst_lat(1::n)
        endif
        if (allocated(map%dst_lon).and.allocated(map%dst_dims)) then
          n = map%dst_dims(1)
          write(6,'(a)')'destination longitude:'
          write(6,'(10g16.8)')map%dst_lon(1:n)
        endif

        if ( mode <= 1 ) return

        !--- Source and destination masks
        if (allocated(map%src_mask)) then
          write(6,'(a)')'source mask:'
          write(6,'(100l1)')map%src_mask
        endif
        if (allocated(map%dst_mask)) then
          write(6,'(a)')'destination mask:'
          write(6,'(100l1)')map%dst_mask
        endif

        if ( mode <= 2 ) return

        !--- !--- Grid cell area for the source grid
        !--- real (SCRIP_r8), dimension(:), pointer :: src_area => null()

        !--- !--- Grid cell area for the destination grid
        !--- real (SCRIP_r8), dimension(:), pointer :: dst_area => null()

        !--- !--- Grid cell fraction for the source grid
        !--- real (SCRIP_r8), dimension(:), pointer :: src_frac => null()

        !--- !--- Grid cell fraction for the destination grid
        !--- real (SCRIP_r8), dimension(:), pointer :: dst_frac => null()

        !--- !--- source address for each link
        !--- integer (SCRIP_i4), dimension(:), pointer :: src_add => null()

        !--- !--- destination address for each link
        !--- integer (SCRIP_i4), dimension(:), pointer :: dst_add => null()

        !--- !--- remapping weights
        !--- real (SCRIP_r8), dimension(:,:), pointer :: wts => null()
      end subroutine print_map_t

      function def_map_id(src_grid_file, dst_grid_file,
     &           map_type, norm_opt_in, file_mask) result(map_id)
        !===============================================================
        !--- define a map_id that will be unique for the current
        !--- source and destination grids and current mapping
        !===============================================================
        character(512) :: map_id
        character(*), intent(in) :: src_grid_file
        character(*), intent(in) :: dst_grid_file
        character(*), intent(in) :: map_type
        character(*), intent(in) :: norm_opt_in
        logical,      intent(in) :: file_mask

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
        map_id = trim(adjustl(strng1))   //"|"//
     &           trim(adjustl(strng2))   //"|"//
     &           trim(adjustl(map_type)) //"|"//
     &           trim(adjustl(norm_opt_in))
        if ( file_mask ) then
          !--- This remap will incorporate the integer mask supplied
          !--- in the grid description file
          map_id = trim(map_id)//"|mask"
        else
          !--- No mask is used, all grid points will participate in the remap
          map_id = trim(map_id)//"|nomask"
        endif
      end function def_map_id

!xxx      subroutine write_remap_file(file1_name, file2_name,
!xxx     &             src_grid, dst_grid, map_type, norm_opt)
!xxx        !===============================================================
!xxx        !--- Create a pair of remap data files using the external
!xxx        !--- program "scrip"
!xxx        !===============================================================
!xxx        character(*), intent(in) :: file1_name, file2_name
!xxx        character(*), intent(in) :: src_grid, dst_grid
!xxx        character(*), intent(in) :: map_type
!xxx        character(*), intent(in) :: norm_opt
!xxx
!xxx        !--- local
!xxx        character(512) :: strng
!xxx        character(128) :: grid1_name, grid2_name, map1_name, map2_name
!xxx        logical :: exists, access_src, access_dst
!xxx        integer :: iu, idx0, idx1, idx2, idx3, idx4
!xxx        integer :: newunit
!xxx        !---------------------------------------------------------------
!xxx
!xxx        !--- Sanity check on input parameters
!xxx        if ( len_trim(file1_name) <= 0 ) then
!xxx          write(6,'(a)')
!xxx     &      'write_remap_file: Remap data file name is empty.'
!xxx          call xit("write_remap_file",-1)
!xxx        endif
!xxx        if ( len_trim(file2_name) <= 0 ) then
!xxx          write(6,'(a)')
!xxx     &      'write_remap_file: Remap data file name is empty.'
!xxx          call xit("write_remap_file",-1)
!xxx        endif
!xxx        if ( len_trim(src_grid) <= 0 ) then
!xxx          write(6,'(a)')
!xxx     &      'write_remap_file: Source grid file name is empty.'
!xxx          call xit("write_remap_file",-2)
!xxx        endif
!xxx        if ( len_trim(dst_grid) <= 0 ) then
!xxx          write(6,'(a)')
!xxx     &      'write_remap_file: Destination grid file name is empty.'
!xxx          call xit("write_remap_file",-3)
!xxx        endif
!xxx        if ( len_trim(map_type) <= 0 ) then
!xxx          write(6,'(a)')
!xxx     &      'write_remap_file: Map type description is empty.'
!xxx          call xit("write_remap_file",-4)
!xxx        endif
!xxx        if ( len_trim(norm_opt) <= 0 ) then
!xxx          write(6,'(a)')
!xxx     &      'write_remap_file: norm_opt is empty.'
!xxx          call xit("write_remap_file",-5)
!xxx        endif
!xxx
!xxx        !--- Find the source grid description file
!xxx        access_src = .false.
!xxx        inquire( file=trim(src_grid), exist=exists )
!xxx        if ( .not. exists ) then
!xxx          !--- If this does not exists attempt to "access" it
!xxx          strng=' '
!xxx          strng="access "//trim(src_grid)//" "//trim(src_grid)
!xxx          if (verbose.gt.1) write(6,*)trim(strng)
!xxx          call system( trim(strng) )
!xxx          inquire( file=trim(src_grid), exist=exists )
!xxx          if ( .not. exists ) then
!xxx            !--- Not available via "access"
!xxx            write(6,'(2a)')
!xxx     &        'write_remap_file: Unable to locate source grid file ',
!xxx     &        trim(src_grid)
!xxx            call xit("write_remap_file",-5)
!xxx          endif
!xxx          access_src = .true.
!xxx        endif
!xxx
!xxx        !--- Find the destination grid description file
!xxx        access_dst = .false.
!xxx        inquire( file=trim(dst_grid), exist=exists )
!xxx        if ( .not. exists ) then
!xxx          !--- If this does not exists attempt to "access" it
!xxx          strng=' '
!xxx          strng="access "//trim(dst_grid)//" "//trim(dst_grid)
!xxx          if (verbose.gt.1) write(6,*)trim(strng)
!xxx          call system( trim(strng) )
!xxx          inquire( file=trim(dst_grid), exist=exists )
!xxx          if ( .not. exists ) then
!xxx            !--- Not available via "access"
!xxx            write(6,'(2a)')
!xxx     &        'write_remap_file: Unable to locate dest grid file ',
!xxx     &        trim(dst_grid)
!xxx            call xit("write_remap_file",-6)
!xxx          endif
!xxx          access_dst = .true.
!xxx        endif
!xxx
!xxx        !--- Extract the source grid name from the file name in src_grid
!xxx        !--- Ignore any part of the input file name before the last "/"
!xxx        idx0 = 1 + max(index(src_grid,'/',back=.true.),0)
!xxx        strng = " "
!xxx        strng = trim(src_grid(idx0:))
!xxx        if ( index(strng, "scrip_input_grid_") == 1 ) then
!xxx          !--- The source grid file name begins with "scrip_input_grid_"
!xxx          !--- Strip this prefix and use everything up to the ".nc" suffix
!xxx          idx1 = 18
!xxx          idx2 = len_trim(strng)-3
!xxx          grid1_name = strng(idx1:idx2)
!xxx        else
!xxx          !--- Use, at most, the last 20 chars before the ".nc" suffix
!xxx          idx1 = max(len_trim(strng)-23,1)
!xxx          idx2 = max(len_trim(strng)-3,1)
!xxx          grid1_name = strng(idx1:idx2)
!xxx        endif
!xxx
!xxx        !--- Extract the dest grid name from the file name in dst_grid
!xxx        !--- Ignore any part of the input file name before the last "/"
!xxx        idx0 = 1 + max(index(dst_grid,'/',back=.true.),0)
!xxx        strng = " "
!xxx        strng = trim(dst_grid(idx0:))
!xxx        if ( index(strng, "scrip_input_grid_") == 1 ) then
!xxx          !--- The source grid file name begins with "scrip_input_grid_"
!xxx          !--- Strip this prefix and use everything up to the ".nc" suffix
!xxx          idx1 = 18
!xxx          idx2 = len_trim(strng)-3
!xxx          grid2_name = strng(idx1:idx2)
!xxx        else
!xxx          !--- Use, at most, the last 20 chars before the ".nc" suffix
!xxx          idx1 = max(len_trim(strng)-23,1)
!xxx          idx2 = max(len_trim(strng)-3,1)
!xxx          grid2_name = strng(idx1:idx2)
!xxx        endif
!xxx
!xxx        !--- Define the map1 and map2 names using these grid names
!xxx        map1_name = " "
!xxx        map1_name = trim(grid1_name)//" to "//trim(adjustl(grid2_name))
!xxx        map2_name = " "
!xxx        map2_name = trim(grid2_name)//" to "//trim(adjustl(grid1_name))
!xxx
!xxx        !--- Create a namelist input file for the scrip invocation
!xxx        iu = newunit(20)
!xxx        open(iu, file='scrip_in', form='formatted')
!xxx        write(iu,'( a)') "&remapInputs"
!xxx        write(iu,'( a)') "  num_maps = 2"
!xxx        !--- Input files containin grid info
!xxx        write(iu,'(3a)') "  gridFile1 = '",trim(src_grid),"'"
!xxx        write(iu,'(3a)') "  gridFile2 = '",trim(dst_grid),"'"
!xxx        !--- Output files containing remap data
!xxx        write(iu,'(3a)') "  interpFile1 = '",trim(file1_name),"'"
!xxx        write(iu,'(3a)') "  interpFile2 = '",trim(file2_name),"'"
!xxx        !--- Name for grid1 --> grid2 map
!xxx        write(iu,'(3a)') "  mapName1 = '",trim(map1_name),"'"
!xxx        !--- Name for grid2 --> grid1 map
!xxx        write(iu,'(3a)') "  mapName2 = '",trim(map2_name),"'"
!xxx        !--- Regridding method
!xxx        write(iu,'(3a)') "  mapMethod = '",trim(map_type),"'"
!xxx        !--- Weight normalization option
!xxx        write(iu,'(3a)') "  normalizeOpt = '",trim(norm_opt),"'"
!xxx        write(iu,'( a)') "  outputFormat = 'scrip'"
!xxx        !--- restrict grid searches in: latitude, longitude, latlon
!xxx        write(iu,'( a)') "  restrict_type = 'latitude'"
!xxx        !--- Number of search bins used over entire domain
!xxx        write(iu,'( a)') "  num_srch_bins = 180"
!xxx        !--- If true the input coordinate file must contain grid area
!xxx        write(iu,'( a)') "  luse_grid1_area = .false."
!xxx        write(iu,'( a)') "  luse_grid2_area = .false."
!xxx        !--- Number of segments each lat-lon line must be subdivided into
!xxx        !--- to get an accurate representation of the curve in polar space
!xxx        write(iu,'( a)') "  num_polar_segs = 11"
!xxx        !--- Latitude above which line segments are transformed
!xxx        !--- to Lambert Space in the northern hemisphere
!xxx        write(iu,'( a)') "  npole_threshold = 1.5"
!xxx        !--- Latitude below which line segments are transformed
!xxx        !--- to Lambert space in the southern hemisphere
!xxx        write(iu,'( a)') "  spole_threshold = -1.5"
!xxx        write(iu,'( a)') "/"
!xxx        close(iu)
!xxx
!xxx        !--- Run scrip
!xxx        strng = " "
!xxx        strng="rm -f scrip_out"
!xxx        call system( trim(strng) )
!xxx        strng = " "
!xxx        strng="./scrip > scrip_out"
!xxx        call system( trim(strng) )
!xxx
!xxx        !--- Release the grid description files if they were accessed above
!xxx        if (access_src) then
!xxx          strng=' '
!xxx          strng="release "//trim(src_grid)
!xxx          if (verbose.gt.1) write(6,*)trim(strng)
!xxx          call system(trim(strng))
!xxx        endif
!xxx        if (access_dst) then
!xxx          strng=' '
!xxx          strng="release "//trim(dst_grid)
!xxx          if (verbose.gt.1) write(6,*)trim(strng)
!xxx          call system(trim(strng))
!xxx        endif
!xxx
!xxx        !--- Verify that the remap data files were created
!xxx        inquire( file=trim(file1_name), exist=exists )
!xxx        if ( .not. exists ) then
!xxx          write(6,'(2a)')
!xxx     &      'write_remap_file: Failed to create remap data file ',
!xxx     &      trim(file1_name)
!xxx          call xit("write_remap_file",-7)
!xxx        endif
!xxx        inquire( file=trim(file2_name), exist=exists )
!xxx        if ( .not. exists ) then
!xxx          write(6,'(2a)')
!xxx     &      'write_remap_file: Failed to create remap data file ',
!xxx     &      trim(file2_name)
!xxx          call xit("write_remap_file",-8)
!xxx        endif
!xxx
!xxx      end subroutine write_remap_file

      function unique_fname(pfx, sfx) result(fname)
        !=======================================================================
        ! Create a file name that begins with the string pfx and is unique in
        ! the current working directory.
        ! The file name is returned in the string fname.
        !
        ! Modified LS ...Jun,2013
        !   - convert from subroutine to function
        !   - renamed from get_unique_fname to unique_fname
        !   - modified to use date/time stamp + numeric suffix rather than a
        !     random number to generate the file name
        ! Created Larry Solheim ...Dec,2011
        !=======================================================================
        character(256) :: fname
        character(*), intent(in), optional :: pfx
        character(*), intent(in), optional :: sfx

        !--- local
        logical :: found, exists
        integer :: idx, idx2
        character(10) :: ver
        character( 8) :: curr_date
        character(10) :: curr_time
        character(512), save :: used_fnames(1000)
        integer, save :: n_used_fnames = 0

        found=.false.

        curr_date = " "
        curr_time = " "
        call date_and_time(curr_date, curr_time)

        ASSIGN_FNAME: do idx=1,999
          ver = " "
          write(ver,'("_",i3.3)')idx
          fname = " "
          if ( present(pfx) ) then
            !--- Prepend a user supplied prefix to the file name
            if ( len_trim(pfx).gt.0 ) then
              fname = trim(adjustl(pfx))
            endif
          endif

          if ( len_trim(fname).gt.0 ) then
            fname = trim(fname)
     &      //curr_date(1:4)//curr_date(5:6)//curr_date(7:8)//"_"
     &      //curr_time(1:2)//curr_time(3:4)//curr_time(5:6)//trim(ver)
          else
            fname = curr_date(1:4)//curr_date(5:6)//curr_date(7:8)//"_"
     &      //curr_time(1:2)//curr_time(3:4)//curr_time(5:6)//trim(ver)
          endif

          if ( present(sfx) ) then
            !--- Append a user supplied suffix
            if ( len_trim(sfx).gt.0 ) then
              fname = trim(fname)//trim(adjustl(sfx))
            endif
          endif

          !DBG write(6,'(2a)')" unique_fname: fname=",trim(fname)

          !--- If the temporay file already exists then try another name
          inquire(file=trim(fname),exist=exists)
          if (exists) then
            cycle
          else
            if (n_used_fnames.gt.0) then
              !--- Ensure this name has not been used before
              do idx2=1,n_used_fnames
                if (trim(adjustl(fname)) .eq.
     &              trim(adjustl(used_fnames(idx2))) ) then
                  !--- This is a previoulsy used file name
                  cycle ASSIGN_FNAME
                endif
              enddo
            endif
            found=.true.
            exit
          endif
        enddo ASSIGN_FNAME

        if (.not.found) then
          !--- Cannot find a file name that does not already exist
          write(6,'(2a)')
     &      ' unique_fname: Unable to find a unique file name.'
          call xit("UNIQUE_FNAME",-1)
        endif

        !--- maintain a record of previously used file names
        n_used_fnames = n_used_fnames + 1
        used_fnames(n_used_fnames) = trim(fname)

      end function unique_fname

!xxx        !--- allocate local arrays
!xxx        allocate (grid1_array    (grid1_size), 
!xxx     &             grid1_tmp      (grid1_size),
!xxx     &             grad1_lat      (grid1_size), 
!xxx     &             grad1_lon      (grid1_size), 
!xxx     &             grad1_lat_zero (grid1_size), 
!xxx     &             grad1_lon_zero (grid1_size), 
!xxx     &             grid2_array    (grid2_size), 
!xxx     &             grid2_tmp      (grid2_size))
!xxx
!xxx        grad1_lat_zero = zero
!xxx        grad1_lon_zero = zero
!xxx
!xxx        nx = input_dims(1)
!xxx        ny = input_dims(2)
!xxx        write(6,*) nx,ny
!xxx
!xxx        !-----------------------------------------------------------------------
!xxx        ! - if bicubic, we need 3 gradients in logical space
!xxx
!xxx        if (map_type == map_type_bicubic) then
!xxx
!xxx          write(6,*) 'bicubic'
!xxx          write(6,*) grid1_size
!xxx
!xxx          allocate (grad1_latlon (grid1_size)) 
!xxx
!xxx          do n=1,grid1_size
!xxx
!xxx            grad1_lat(n) = zero
!xxx            grad1_lon(n) = zero
!xxx            grad1_latlon(n) = zero
!xxx
!xxx!           if (n.ge.8000) write(6,*) 0,grid1_mask(n),nx
!xxx            if (grid1_mask(n)) then
!xxx
!xxx              delew = half
!xxx              delns = half
!xxx
!xxx              j = (n-1)/nx + 1
!xxx              i = n - (j-1)*nx
!xxx
!xxx              ip1 = i+1
!xxx              im1 = i-1
!xxx              jp1 = j+1
!xxx              jm1 = j-1
!xxx
!xxx              if (ip1 > nx) ip1 = ip1 - nx
!xxx              if (im1 < 1 ) im1 = nx
!xxx              if (jp1 > ny) then
!xxx                jp1 = j
!xxx                delns = one
!xxx              endif
!xxx              if (jm1 < 1 ) then
!xxx                jm1 = j
!xxx                delns = one
!xxx              endif
!xxx
!xxx              in  = (jp1-1)*nx + i
!xxx              is  = (jm1-1)*nx + i
!xxx              ie  = (j  -1)*nx + ip1
!xxx              iw  = (j  -1)*nx + im1
!xxx
!xxx              ine = (jp1-1)*nx + ip1
!xxx              inw = (jp1-1)*nx + im1
!xxx              ise = (jm1-1)*nx + ip1
!xxx              isw = (jm1-1)*nx + im1
!xxx
!xxx              ! -  compute i-gradient
!xxx
!xxx              if (.not. grid1_mask(ie)) then
!xxx                ie = n
!xxx                delew = one
!xxx              endif
!xxx              if (.not. grid1_mask(iw)) then
!xxx                iw = n
!xxx                delew = one
!xxx              endif
!xxx
!xxx              grad1_lat(n) = delew*(grid1_array(ie) - grid1_array(iw))
!xxx!             if (n.ge.8000) write(6,*) 1,grad1_lat(n)
!xxx
!xxx              ! -  compute j-gradient
!xxx
!xxx              if (.not. grid1_mask(in)) then
!xxx                in = n
!xxx                delns = one
!xxx              endif
!xxx              if (.not. grid1_mask(is)) then
!xxx                is = n
!xxx                delns = one
!xxx              endif
!xxx
!xxx              grad1_lon(n) = delns*(grid1_array(in) - grid1_array(is))
!xxx!             if (n.ge.8000) write(6,*) 2,grad1_lon(n)
!xxx
!xxx              ! -  compute ij-gradient
!xxx
!xxx              delew = half
!xxx              if (jp1 == j .or. jm1 == j) then
!xxx                delns = one
!xxx              else 
!xxx                delns = half
!xxx              endif
!xxx
!xxx              if (.not. grid1_mask(ine)) then
!xxx                if (in /= n) then
!xxx                  ine = in
!xxx                  delew = one
!xxx                else if (ie /= n) then
!xxx                  ine = ie
!xxx                  inw = iw
!xxx                  if (inw == n) delew = one
!xxx                  delns = one
!xxx                else
!xxx                  ine = n
!xxx                  inw = iw
!xxx                  delew = one
!xxx                  delns = one
!xxx                endif
!xxx              endif
!xxx
!xxx              if (.not. grid1_mask(inw)) then
!xxx                if (in /= n) then
!xxx                  inw = in
!xxx                  delew = one
!xxx                else if (iw /= n) then
!xxx                  inw = iw
!xxx                  ine = ie
!xxx                  if (ie == n) delew = one
!xxx                  delns = one
!xxx                else
!xxx                  inw = n
!xxx                  ine = ie
!xxx                  delew = one
!xxx                  delns = one
!xxx                endif
!xxx              endif
!xxx
!xxx              grad1_lat_zero(n) = delew*(grid1_array(ine) - grid1_array(inw))
!xxx!             if (n.ge.8000) write(6,*) 3,grad1_lat_zero(n)
!xxx
!xxx              if (.not. grid1_mask(ise)) then
!xxx                if (is /= n) then
!xxx                  ise = is
!xxx                  delew = one
!xxx                else if (ie /= n) then
!xxx                  ise = ie
!xxx                  isw = iw
!xxx                  if (isw == n) delew = one
!xxx                  delns = one
!xxx                else
!xxx                  ise = n
!xxx                  isw = iw
!xxx                  delew = one
!xxx                  delns = one
!xxx                endif
!xxx              endif
!xxx
!xxx              if (.not. grid1_mask(isw)) then
!xxx                if (is /= n) then
!xxx                  isw = is
!xxx                  delew = one
!xxx                else if (iw /= n) then
!xxx                  isw = iw
!xxx                  ise = ie
!xxx                  if (ie == n) delew = one
!xxx                  delns = one
!xxx                else
!xxx                  isw = n
!xxx                  ise = ie
!xxx                  delew = one
!xxx                  delns = one
!xxx                endif
!xxx              endif
!xxx
!xxx              grad1_lon_zero(n) = delew*(grid1_array(ise) - grid1_array(isw))
!xxx              grad1_latlon(n) = delns*(grad1_lat_zero(n) - grad1_lon_zero(n))
!xxx!             if (n.ge.8000) write(6,*) 4,grad1_lon_zero(n),grad1_latlon(n)
!xxx
!xxx            endif
!xxx          enddo
!xxx
!xxx          write(6,*) 'remapping'
!xxx          call remap(grid2_array, wts_map1, grid2_add_map1, grid1_add_map1, &
!xxx                     grid1_array, src_grad1=grad1_lat,                    &
!xxx                     src_grad2=grad1_lon, src_grad3=grad1_latlon)
!xxx
!xxx          print *,'Third order mapping from grid1 to grid2:'
!xxx          print *,'----------------------------------------'
!xxx          print *,'Grid1 min,max: ',minval(grid1_array),maxval(grid1_array)
!xxx          print *,'Grid2 min,max: ',minval(grid2_array  ),maxval(grid2_array  )
!xxx
!xxx          ! -  Conservation Test
!xxx
!xxx          print *,'Conservation:'
!xxx          print *,'Grid1 Integral = ',sum(grid1_array*grid1_area*grid1_frac)
!xxx          print *,'Grid2 Integral = ',sum(grid2_array  *grid2_area*grid2_frac)
!xxx
!xxx        !-----------------------------------------------------------------------
!xxx        ! - a first-order map from grid1 to grid2
!xxx
!xxx        else if (map_type /= map_type_conserv .AND. map_type /= map_type_bicubic) then
!xxx
!xxx          write(6,*) 'bilinear or nearest neighbour'
!xxx
!xxx          call remap(grid2_array, wts_map1, grid2_add_map1, grid1_add_map1, grid1_array)
!xxx
!xxx          print *,'First order mapping from grid1 to grid2:'
!xxx          print *,'----------------------------------------'
!xxx          print *,'Grid1 min,max: ',minval(grid1_array),maxval(grid1_array)
!xxx          print *,'Grid2 min,max: ',minval(grid2_array  ),maxval(grid2_array  )
!xxx
!xxx          ! -  Conservation Test
!xxx
!xxx          print *,'Conservation:'
!xxx          print *,'Grid1 Integral = ',sum(grid1_array*grid1_area*grid1_frac)
!xxx          print *,'Grid2 Integral = ',sum(grid2_array  *grid2_area*grid2_frac)
!xxx
!xxx        !-----------------------------------------------------------------------
!xxx        ! - conservative mappings:
!xxx        ! - a second-order map from grid1 to grid2 with only lat grads
!xxx
!xxx        else if (map_type == map_type_conserv .AND. lat_gradient) then
!xxx
!xxx          call remap(grid2_array, wts_map1, grid2_add_map1, grid1_add_map1,  &
!xxx                     grid1_array, src_grad1=grad1_lat,src_grad2=grad1_lon_zero) 
!xxx
!xxx          select case (norm_opt)
!xxx          case (norm_opt_none)
!xxx            grid2_tmp = grid2_frac*grid2_area
!xxx            where (grid2_tmp /= zero)
!xxx              grid2_array = grid2_array/grid2_tmp
!xxx            elsewhere
!xxx              grid2_array = zero
!xxx            end where
!xxx          case (norm_opt_frcarea)
!xxx          case (norm_opt_dstarea)
!xxx            where (grid2_frac /= zero)
!xxx              grid2_array = grid2_array/grid2_frac
!xxx            elsewhere
!xxx              grid2_array = zero
!xxx            end where
!xxx          end select
!xxx
!xxx          print *,'Second order mapping from grid1 to grid2 (lat only):'
!xxx          print *,'----------------------------------------'
!xxx          print *,'Grid1 min,max: ',minval(grid1_array),maxval(grid1_array)
!xxx          print *,'Grid2 min,max: ',minval(grid2_array  ),maxval(grid2_array  )
!xxx
!xxx          ! -  Conservation Test
!xxx
!xxx          print *,'Conservation:'
!xxx          print *,'Grid1 Integral = ',sum(grid1_array*grid1_area*grid1_frac)
!xxx          print *,'Grid2 Integral = ',sum(grid2_array*grid2_area*grid2_frac)
!xxx
!xxx        !-----------------------------------------------------------------------
!xxx        ! - conservative mappings:
!xxx        ! - a second-order map from grid1 to grid2 both gradients
!xxx
!xxx        else if (map_type == map_type_conserv .AND. .NOT. lat_gradient) then
!xxx
!xxx          call remap(grid2_array,wts_map1,grid2_add_map1,grid1_add_map1,  &
!xxx                     grid1_array, src_grad1=grad1_lat,src_grad2=grad1_lon) 
!xxx
!xxx          select case (norm_opt)
!xxx          case (norm_opt_none)
!xxx            grid2_tmp = grid2_frac*grid2_area
!xxx            where (grid2_tmp /= zero)
!xxx              grid2_array = grid2_array/grid2_tmp
!xxx            elsewhere
!xxx              grid2_array = zero
!xxx            end where
!xxx          case (norm_opt_frcarea)
!xxx          case (norm_opt_dstarea)
!xxx            where (grid2_frac /= zero)
!xxx              grid2_array = grid2_array/grid2_frac
!xxx            elsewhere
!xxx              grid2_array = zero
!xxx            end where
!xxx          end select
!xxx
!xxx          print *,'Second order mapping from grid1 to grid2:'
!xxx          print *,'-----------------------------------------'
!xxx          print *,'Grid1 min,max: ',minval(grid1_array),maxval(grid1_array)
!xxx          print *,'Grid2 min,max: ',minval(grid2_array  ),maxval(grid2_array  )
!xxx
!xxx          ! -  Conservation Test
!xxx
!xxx          print *,'Conservation:'
!xxx          print *,'Grid1 Integral = ',sum(grid1_array*grid1_area*grid1_frac)
!xxx          print *,'Grid2 Integral = ',sum(grid2_array*grid2_area*grid2_frac)
!xxx
!xxx        endif
!xxx
!xxx        !--- Clean up
!xxx        deallocate (grid1_tmp, grad1_lat, grad1_lon,
!xxx     &              grad1_lat_zero, grad1_lon_zero,
!xxx     &              grid2_tmp)

      subroutine read_remap_file(map, file_name)
        !===============================================================
        !--- Read remap data from a file and populate the supplied map container
        !===============================================================

        !--- Container to hold current remapping variables
        type(map_t), intent(out) :: map

        !--- Name of file containing remap data
        character(*), intent(in) :: file_name

        !--- local

        character(256) :: 
     &   map_method       ! character string for map_type
     &,  normalize_opt    ! character string for normalization option
     &,  convention       ! character string for output convention

        integer (SCRIP_i4) :: ncstat, ncfid, ncvid
        integer (SCRIP_i4), allocatable, dimension(:) :: imask
        integer :: idx, ic

        !---------------------------------------------------------------

        !--- Open the remap data file
        ncstat = nf90_open(file_name, NF90_NOWRITE, ncfid)
        call nc_error_handler(ncfid, ncstat, 1)

        !--- Assign the file_name attribute
        map%file_name = trim(adjustl(file_name))

!xxx        !--- Replace any blanks with underscore in this title
!xxx        !--- and convert upper case letters to lower case
!xxx        this_map_name = adjustl(this_map_name)
!xxx        do idx=1,len_trim(this_map_name)
!xxx          if (this_map_name(idx:idx) == " ") then
!xxx            this_map_name(idx:idx) = '_'
!xxx          else
!xxx            ic = iachar(this_map_name(idx:idx))
!xxx            if (ic >= 65 .and. ic <= 90) then
!xxx              !--- This is one of [A-Z] ...convert to lower case
!xxx              this_map_name(idx:idx) = achar(ic+32)
!xxx            endif
!xxx          endif
!xxx        enddo
!xxx        if ( trim(adjustl(this_map_name)) /=
!xxx     &       trim(adjustl(map_name)) ) then
!xxx          !--- The input map name does not match that read from the file
!xxx          write(6,'(2a)')
!xxx     &      "read_remap_file: Invalid map id found in ",trim(file_name)
!xxx          write(6,'(2a)')'  Expected map id: ',trim(map_name)
!xxx          write(6,'(2a)')'     Found map id: ',trim(this_map_name)
!xxx          !--- Close the netcdf file and abort
!xxx          ncstat = nf90_close(ncfid)
!xxx          call xit("read_remap_file",-1)
!xxx        endif
!xxx
!xxx        !--- Assign the current map id
!xxx        map%id = trim(adjustl(map_name))

        !--- Read and assign the "title" attribute
        map%title = ' '
        ncstat = nf90_get_att(ncfid,NF90_GLOBAL,'title',map%title)
        call nc_error_handler(ncfid, ncstat, 2)

        if (verbose > 0) then
          write(6,*)'Reading remapping:',trim(map%title)
          write(6,*)'        From file:',trim(file_name)
        endif

        !--- Read normalization option
        normalize_opt = ' '
        ncstat = nf90_get_att(ncfid, NF90_GLOBAL, 'normalization',
     &                        normalize_opt)
        call nc_error_handler(ncfid, ncstat, 3)

        !--- Assign the integer flag value associated with this option
        select case(normalize_opt)
        case ('none')
          map%norm_opt = norm_opt_none
        case ('fracarea')
          map%norm_opt = norm_opt_frcarea
        case ('destarea')
          map%norm_opt = norm_opt_dstarea
        case default
          write(6,'(2a)')
     &      'read_remap_file: Invalid normalization option ',
     &      trim(normalize_opt)
          call xit("read_remap_file",-1)
        end select

        !--- Get the type of mapping from the global "map_method" attribute
        map_method = ' '
        ncstat = nf90_get_att(ncfid, NF90_GLOBAL, 'map_method',
     &                        map_method)
        call nc_error_handler(ncfid, ncstat, 4)

        !--- Assign the integer flag value associated with this map method
        select case(map_method)
        case('Conservative remapping')
          map%type = map_type_conserv
        case('Bilinear remapping')
          map%type = map_type_bilinear
        case('Distance weighted avg of nearest neighbors')
          map%type = map_type_distwgt
        case('Bicubic remapping')
          map%type = map_type_bicubic
        case('Particle remapping')
          map%type = map_type_particle
        case default
          write(6,'(2a)')
     &      'read_remap_file: Invalid map type ',trim(map_method)
          call xit("read_remap_file",-2)
        end select

        !--- Ensure this file uses the SCRIP convention
        convention = ' '
        ncstat = nf90_get_att(ncfid, NF90_GLOBAL, 'conventions',
     &                        convention)
        call nc_error_handler(ncfid, ncstat, 5)

        if (trim(adjustl(convention)) /= 'SCRIP') then
          write(6,'(2a)')
     &      'read_remap_file: Invalid convention ',trim(convention)
          call xit("read_remap_file",-3)
        endif

        !--- Read source grid size
        ncstat = nf90_inq_dimid(ncfid, 'src_grid_size', ncvid)
        call nc_error_handler(ncfid, ncstat, 6)
        ncstat = nf90_inquire_dimension(ncfid, ncvid, len=map%src_size)
        call nc_error_handler(ncfid, ncstat, 7)

        !--- Read destination grid size
        ncstat = nf90_inq_dimid(ncfid, 'dst_grid_size', ncvid)
        call nc_error_handler(ncfid, ncstat, 8)
        ncstat = nf90_inquire_dimension(ncfid, ncvid, len=map%dst_size)
        call nc_error_handler(ncfid, ncstat, 9)

        !--- Read number of dims in source grid
        ncstat = nf90_inq_dimid(ncfid, 'src_grid_rank', ncvid)
        call nc_error_handler(ncfid, ncstat, 10)
        ncstat = nf90_inquire_dimension(ncfid, ncvid, len=map%src_ndims)
        call nc_error_handler(ncfid, ncstat, 11)

        !---  Read number of dims in destination grid
        ncstat = nf90_inq_dimid(ncfid, 'dst_grid_rank', ncvid)
        call nc_error_handler(ncfid, ncstat, 12)
        ncstat = nf90_inquire_dimension(ncfid, ncvid, len=map%dst_ndims)
        call nc_error_handler(ncfid, ncstat, 13)

        !--- Read the number of links for this map
        ncstat = nf90_inq_dimid(ncfid, 'num_links', ncvid)
        call nc_error_handler(ncfid, ncstat, 14)
        ncstat = nf90_inquire_dimension(ncfid, ncvid, len=map%n_links)
        call nc_error_handler(ncfid, ncstat, 15)

        !--- Read number of weights for this map
        ncstat = nf90_inq_dimid(ncfid, 'num_wgts', ncvid)
        call nc_error_handler(ncfid, ncstat, 16)
        ncstat = nf90_inquire_dimension(ncfid, ncvid, len=map%n_wts)
        call nc_error_handler(ncfid, ncstat, 17)

        !---------------------------------------------------------------
        !--- Allocate space for weights etc

        !--- Input/Output grid shape
        allocate( map%src_dims( map%src_ndims ) )
        allocate( map%dst_dims( map%dst_ndims ) )

        !--- Latitude and longitude of grid cell centers
        allocate( map%src_lat( map%src_size ) )
        allocate( map%src_lon( map%src_size ) )
        allocate( map%dst_lat( map%dst_size ) )
        allocate( map%dst_lon( map%dst_size ) )

        !--- Grid cell fraction and area
        allocate( map%src_area( map%src_size ) )
        allocate( map%src_frac( map%src_size ) )
        allocate( map%dst_area( map%dst_size ) )
        allocate( map%dst_frac( map%dst_size ) )

        !--- Grid mask
        allocate( map%src_mask( map%src_size ) )
        allocate( map%dst_mask( map%dst_size ) )

        !--- link addresses
        allocate( map%src_add( map%n_links ) )
        allocate( map%dst_add( map%n_links ) )

        !--- Weights
        allocate( map%wts( map%n_wts, map%n_links ) )

        !---------------------------------------------------------------
        !--- Read weights etc

        !--- Read the shape of the source grid
        ncstat = nf90_inq_varid(ncfid, 'src_grid_dims', ncvid)
        call nc_error_handler(ncfid, ncstat, 18)
        ncstat = nf90_get_var(ncfid, ncvid, map%src_dims)
        call nc_error_handler(ncfid, ncstat, 19)

        !--- Read the shape of the destination grid
        ncstat = nf90_inq_varid(ncfid, 'dst_grid_dims', ncvid)
        call nc_error_handler(ncfid, ncstat, 20)
        ncstat = nf90_get_var(ncfid, ncvid, map%dst_dims)
        call nc_error_handler(ncfid, ncstat, 21)

        !--- Read center lat and lon for source grid
        ncstat = nf90_inq_varid(ncfid, 'src_grid_center_lat', ncvid)
        call nc_error_handler(ncfid, ncstat, 22)
        ncstat = nf90_get_var(ncfid, ncvid, map%src_lat)
        call nc_error_handler(ncfid, ncstat, 23)
        ncstat = nf90_inq_varid(ncfid, 'src_grid_center_lon', ncvid)
        call nc_error_handler(ncfid, ncstat, 24)
        ncstat = nf90_get_var(ncfid, ncvid, map%src_lon)
        call nc_error_handler(ncfid, ncstat, 25)

        !--- Read center lat and lon for destination grid
        ncstat = nf90_inq_varid(ncfid, 'dst_grid_center_lat', ncvid)
        call nc_error_handler(ncfid, ncstat, 26)
        ncstat = nf90_get_var(ncfid, ncvid, map%dst_lat)
        call nc_error_handler(ncfid, ncstat, 27)
        ncstat = nf90_inq_varid(ncfid, 'dst_grid_center_lon', ncvid)
        call nc_error_handler(ncfid, ncstat, 28)
        ncstat = nf90_get_var(ncfid, ncvid, map%dst_lon)
        call nc_error_handler(ncfid, ncstat, 29)

        !--- Read the source grid imask and transfer to a logical mask
        !--- imask = 1 means the grid cell will be used in the remapping
        !--- imask = 0 means the grid cell will not be used in the remapping
        ncstat = nf90_inq_varid(ncfid, 'src_grid_imask', ncvid)
        call nc_error_handler(ncfid, ncstat, 30)
        if ( allocated(imask) ) deallocate( imask )
        allocate( imask(map%src_size) )
        ncstat = nf90_get_var(ncfid, ncvid, imask)
        call nc_error_handler(ncfid, ncstat, 31)
!???        if ( use_file_mask ) then
          !--- Use the mask found in the file
          where (imask == 1)
            map%src_mask = .true.
          elsewhere
            map%src_mask = .false.
          endwhere
!???        else
!???          !--- Ignore the mask found in the file
!???          !--- All grid points will be used
!???          map%src_mask = .true.
!???        endif
        deallocate( imask )

        !--- Read the destination grid imask and transfer to a logical mask
        !--- imask = 1 means the grid cell will be used in the remapping
        !--- imask = 0 means the grid cell will not be used in the remapping
        ncstat = nf90_inq_varid(ncfid, 'dst_grid_imask', ncvid)
        call nc_error_handler(ncfid, ncstat, 32)
        if ( allocated(imask) ) deallocate( imask )
        allocate( imask(map%dst_size) )
        ncstat = nf90_get_var(ncfid, ncvid, imask)
        call nc_error_handler(ncfid, ncstat, 33)
!???        if ( use_file_mask ) then
          !--- Use the mask found in the file
          where (imask == 1)
            map%dst_mask = .true.
          elsewhere
            map%dst_mask = .false.
          endwhere
!???        else
!???          !--- Ignore the mask found in the file
!???          !--- All grid points will be used
!???          map%dst_mask = .true.
!???        endif
        deallocate( imask )

        !--- Read the source grid area array
        ncstat = nf90_inq_varid(ncfid, 'src_grid_area', ncvid)
        call nc_error_handler(ncfid, ncstat, 34)
        ncstat = nf90_get_var(ncfid, ncvid, map%src_area)
        call nc_error_handler(ncfid, ncstat, 35)

        !--- Read the destination grid area array
        ncstat = nf90_inq_varid(ncfid, 'dst_grid_area', ncvid)
        call nc_error_handler(ncfid, ncstat, 36)
        ncstat = nf90_get_var(ncfid, ncvid, map%dst_area)
        call nc_error_handler(ncfid, ncstat, 37)

        !--- Read the source grid fraction array
        ncstat = nf90_inq_varid(ncfid, 'src_grid_frac', ncvid)
        call nc_error_handler(ncfid, ncstat, 38)
        ncstat = nf90_get_var(ncfid, ncvid, 
     &                        map%src_frac)
        call nc_error_handler(ncfid, ncstat, 39)

        !--- Read the destination grid fraction array
        ncstat = nf90_inq_varid(ncfid, 'dst_grid_frac', ncvid)
        call nc_error_handler(ncfid, ncstat, 40)
        ncstat = nf90_get_var(ncfid, ncvid, map%dst_frac)
        call nc_error_handler(ncfid, ncstat, 41)

        !--- Read source grid address array
        ncstat = nf90_inq_varid(ncfid, 'src_address', ncvid)
        call nc_error_handler(ncfid, ncstat, 42)
        ncstat = nf90_get_var(ncfid, ncvid, map%src_add)
        call nc_error_handler(ncfid, ncstat, 43)

        !--- Read destination grid address array
        ncstat = nf90_inq_varid(ncfid, 'dst_address', ncvid)
        call nc_error_handler(ncfid, ncstat,44)
        ncstat = nf90_get_var(ncfid, ncvid, map%dst_add)
        call nc_error_handler(ncfid, ncstat, 45)

        !--- Read weights array
        ncstat = nf90_inq_varid(ncfid, 'remap_matrix', ncvid)
        call nc_error_handler(ncfid, ncstat, 46)
        ncstat = nf90_get_var(ncfid, ncvid, map%wts)
        call nc_error_handler(ncfid, ncstat, 47)

        !--- Close the netcdf file
        ncstat = nf90_close(ncfid)
        call nc_error_handler(ncfid, ncstat, 48)

      end subroutine read_remap_file

      subroutine calc_grads(src_arr, grad_lat, grad_lon, grad_latlon,
     &                      src_dims, src_size, src_mask)
        !======================================================================
        !--- Given the source array values and mask, calculate gradients
        !--- ("x","y","xy") required for a second order remapping
        !======================================================================

        real(SCRIP_r8), dimension(:) :: src_arr
        real(SCRIP_r8), dimension(:) :: grad_lat, grad_lon, grad_latlon
        integer(SCRIP_i4), dimension(:) :: src_dims
        integer(SCRIP_i4) :: src_size
        logical, dimension(:) :: src_mask
        
        real(SCRIP_r8), dimension(:), allocatable :: grad_lat_zero
        real(SCRIP_r8), dimension(:), allocatable :: grad_lon_zero

        integer (SCRIP_i4) :: i,j,n,imin,imax,idiff, nx, ny,
     &    ip1,im1,jp1,jm1,in,is,ie,iw,ine,inw,ise,isw
        real (SCRIP_r8) :: delew, delns

        nx = src_dims(1)
        ny = src_dims(2)

        allocate ( grad_lat_zero (src_size) )
        allocate ( grad_lon_zero (src_size) )

        grad_lat_zero = zero
        grad_lon_zero = zero

        do n=1,src_size

          grad_lat(n) = zero
          grad_lon(n) = zero
          grad_latlon(n) = zero

          if (src_mask(n)) then

            delew = half
            delns = half

            j = (n-1)/nx + 1
            i = n - (j-1)*nx

            ip1 = i+1
            im1 = i-1
            jp1 = j+1
            jm1 = j-1

            if (ip1 > nx) ip1 = ip1 - nx
            if (im1 < 1 ) im1 = nx
            if (jp1 > ny) then
              jp1 = j
              delns = one
            endif
            if (jm1 < 1 ) then
              jm1 = j
              delns = one
            endif

            in  = (jp1-1)*nx + i
            is  = (jm1-1)*nx + i
            ie  = (j  -1)*nx + ip1
            iw  = (j  -1)*nx + im1

            ine = (jp1-1)*nx + ip1
            inw = (jp1-1)*nx + im1
            ise = (jm1-1)*nx + ip1
            isw = (jm1-1)*nx + im1

            !*** compute i-gradient

            if (.not. src_mask(ie)) then
              ie = n
              delew = one
            endif
            if (.not. src_mask(iw)) then
              iw = n
              delew = one
            endif
 
            grad_lat(n) = delew*(src_arr(ie) - src_arr(iw))

            !*** compute j-gradient

            if (.not. src_mask(in)) then
              in = n
              delns = one
            endif
            if (.not. src_mask(is)) then
              is = n
              delns = one
            endif
 
            grad_lon(n) = delns*(src_arr(in) - src_arr(is))

            !*** compute ij-gradient

            delew = half
            if (jp1 == j .or. jm1 == j) then
              delns = one
            else 
              delns = half
            endif

            if (.not. src_mask(ine)) then
              if (in /= n) then
                ine = in
                delew = one
              else if (ie /= n) then
                ine = ie
                inw = iw
                if (inw == n) delew = one
                delns = one
              else
                ine = n
                inw = iw
                delew = one
                delns = one
              endif
            endif

            if (.not. src_mask(inw)) then
              if (in /= n) then
                inw = in
                delew = one
              else if (iw /= n) then
                inw = iw
                ine = ie
                if (ie == n) delew = one
                delns = one
              else
                inw = n
                ine = ie
                delew = one
                delns = one
              endif
            endif

            grad_lat_zero(n) = delew*(src_arr(ine) -
     &                                 src_arr(inw))

            if (.not. src_mask(ise)) then
              if (is /= n) then
                ise = is
                delew = one
              else if (ie /= n) then
                ise = ie
                isw = iw
                if (isw == n) delew = one
                delns = one
              else
                ise = n
                isw = iw
                delew = one
                delns = one
              endif
            endif

            if (.not. src_mask(isw)) then
              if (is /= n) then
                isw = is
                delew = one
              else if (iw /= n) then
                isw = iw
                ise = ie
                if (ie == n) delew = one
                delns = one
              else
                isw = n
                ise = ie
                delew = one
                delns = one
              endif
            endif

            grad_lon_zero(n) = delew*(src_arr(ise) -
     &                                 src_arr(isw))

            grad_latlon(n) = delns*(grad_lat_zero(n) -
     &                               grad_lon_zero(n))

          endif
        enddo

        !--- Clean up
        deallocate( grad_lat_zero, grad_lon_zero )

      end subroutine calc_grads

      subroutine nc_error_handler(fid, status, eid, msg)
        !======================================================================
        ! Handle error conditions returned from calls to netcdf routines.
        !======================================================================

        implicit none

        !--- Input
        integer(kind=SCRIP_i4) :: fid     !--- netcdf file id
        integer(kind=SCRIP_i4) :: status  !--- return status from netcdf routine
        integer :: eid
        character(*), optional :: msg

        !--- Local
        integer(kind=SCRIP_i4) :: lstatus

        !--- If there is no error then simply return
        if (status == NF90_NOERR) return

        !--- See what the netcdf libs have to say about this error
        write(6,'(a)') trim( nf90_strerror(status) )

        !--- Close the netcdf file
        lstatus = nf90_close(fid)

        !--- Print the user supplied message, if any
        if ( present(msg) ) write(6,'(a)') trim(msg)

        !--- Abort
        if (eid.gt.0) eid = -eid
        call xit("NC_ERROR", eid)

      end subroutine nc_error_handler

      subroutine create_remap_data(file1_name, file2_name,
     &             src_grid, dst_grid, this_map_method, this_norm_opt)
        !===============================================================
        !--- Compute SCRIP weights
        !--- Create a pair of remap data files using scrip routines

        use SCRIP_KindsMod             ! module defining data types
        use SCRIP_CommMod              ! for initializing comm environment
        use SCRIP_ErrorMod             ! SCRIP error checking and logging
        use SCRIP_IOUnitsMod           ! manages I/O units
        use SCRIP_ConfigMod            ! SCRIP configuration module
        use SCRIP_InitMod              ! SCRIP initialization
        use constants                  ! module for common constants
        use timers                     ! CPU timers
        use grids                      ! module with grid information
        use remap_vars                 ! common remapping variables
        use remap_conservative         ! routines for conservative remap
        use remap_distance_weight      ! routines for dist-weight remap
        use remap_bilinear             ! routines for bilinear interp
        use remap_bicubic              ! routines for bicubic  interp
        use SCRIP_RemapParticleMod     ! routines for particle remap
        use remap_write                ! routines for remap output

        implicit none

        !--- Input
        character(*), intent(in) :: file1_name, file2_name
        character(*), intent(in) :: src_grid, dst_grid
        character(*), intent(in) :: this_map_method
        character(*), intent(in) :: this_norm_opt

        !---  local variables

        !--- error flag
        integer (SCRIP_i4) :: errorCode

        character (SCRIP_charLength) ::
     &      gridFile1,       ! filename of grid file containing grid1
     &      gridFile2,       ! filename of grid file containing grid2
     &      interpFile1,     ! filename for output remap data (map1)
     &      interpFile2,     ! filename for output remap data (map2)
     &      mapName1,        ! name for mapping from grid1 to grid2
     &      mapName2,        ! name for mapping from grid2 to grid1
     &      mapMethod,       ! choice for mapping method
     &      normalizeOpt,    ! option for normalizing weights
     &      outputFormat     ! option for output conventions

        character (17), parameter :: rtnName = 'create_remap_data'
        integer (SCRIP_i4) :: n, iunit

        !--- local
        character(512) :: strng
        character(128) :: map1_name, map2_name
        logical :: exists, access_src, access_dst
        integer :: iu, idx0, idx1, idx2, idx3, idx4
        integer :: newunit
        !---------------------------------------------------------------

        !--- Sanity check on input parameters
        if ( len_trim(file1_name) <= 0 ) then
          write(6,'(a)')
     &      'create_remap_data: Remap data file name is empty.'
          call xit("create_remap_data",-1)
        endif
        if ( len_trim(file2_name) <= 0 ) then
          write(6,'(a)')
     &      'create_remap_data: Remap data file name is empty.'
          call xit("create_remap_data",-1)
        endif
        if ( len_trim(src_grid) <= 0 ) then
          write(6,'(a)')
     &      'create_remap_data: Source grid file name is empty.'
          call xit("create_remap_data",-2)
        endif
        if ( len_trim(dst_grid) <= 0 ) then
          write(6,'(a)')
     &      'create_remap_data: Destination grid file name is empty.'
          call xit("create_remap_data",-3)
        endif
        if ( len_trim(this_map_method) <= 0 ) then
          write(6,'(a)')
     &      'create_remap_data: Map type description is empty.'
          call xit("create_remap_data",-4)
        endif
        if ( len_trim(this_norm_opt) <= 0 ) then
          write(6,'(a)')
     &      'create_remap_data: this_norm_opt is empty.'
          call xit("create_remap_data",-5)
        endif

        !--- Find the source grid description file
        access_src = .false.
        inquire( file=trim(src_grid), exist=exists )
        if ( .not. exists ) then
          !--- If this does not exists attempt to "access" it
          strng=' '
          strng="access "//trim(src_grid)//" "//trim(src_grid)
          if (verbose.gt.1) write(6,*)trim(strng)
          call system( trim(strng) )
          inquire( file=trim(src_grid), exist=exists )
          if ( .not. exists ) then
            !--- Not available via "access"
            write(6,'(2a)')
     &        'create_remap_data: Unable to locate source grid file ',
     &        trim(src_grid)
            call xit("create_remap_data",-5)
          endif
          access_src = .true.
        endif

        !--- Find the destination grid description file
        access_dst = .false.
        inquire( file=trim(dst_grid), exist=exists )
        if ( .not. exists ) then
          !--- If this does not exists attempt to "access" it
          strng=' '
          strng="access "//trim(dst_grid)//" "//trim(dst_grid)
          if (verbose.gt.1) write(6,*)trim(strng)
          call system( trim(strng) )
          inquire( file=trim(dst_grid), exist=exists )
          if ( .not. exists ) then
            !--- Not available via "access"
            write(6,'(2a)')
     &        'create_remap_data: Unable to locate dest grid file ',
     &        trim(dst_grid)
            call xit("create_remap_data",-6)
          endif
          access_dst = .true.
        endif

        !--- Extract the source grid name from the file name in src_grid
        !--- Ignore any part of the input file name before the last "/"
        idx0 = 1 + max(index(src_grid,'/',back=.true.),0)
        strng = " "
        strng = trim(src_grid(idx0:))
        if ( index(strng, "scrip_input_grid_") == 1 ) then
          !--- The source grid file name begins with "scrip_input_grid_"
          !--- Strip this prefix and use everything up to the ".nc" suffix
          idx1 = 18
          idx2 = len_trim(strng)-3
          grid1_name = strng(idx1:idx2)
        else
          !--- Use, at most, the last 20 chars before the ".nc" suffix
          idx1 = max(len_trim(strng)-23,1)
          idx2 = max(len_trim(strng)-3,1)
          grid1_name = strng(idx1:idx2)
        endif

        !--- Extract the dest grid name from the file name in dst_grid
        !--- Ignore any part of the input file name before the last "/"
        idx0 = 1 + max(index(dst_grid,'/',back=.true.),0)
        strng = " "
        strng = trim(dst_grid(idx0:))
        if ( index(strng, "scrip_input_grid_") == 1 ) then
          !--- The source grid file name begins with "scrip_input_grid_"
          !--- Strip this prefix and use everything up to the ".nc" suffix
          idx1 = 18
          idx2 = len_trim(strng)-3
          grid2_name = strng(idx1:idx2)
        else
          !--- Use, at most, the last 20 chars before the ".nc" suffix
          idx1 = max(len_trim(strng)-23,1)
          idx2 = max(len_trim(strng)-3,1)
          grid2_name = strng(idx1:idx2)
        endif

        !--- Define the map1 and map2 names using these grid names
        map1_name = " "
        map1_name = trim(grid1_name)//" to "//trim(adjustl(grid2_name))
        map2_name = " "
        map2_name = trim(grid2_name)//" to "//trim(adjustl(grid1_name))

        !---  initialize communication environment and SCRIP package
        errorCode = SCRIP_Success
        call SCRIP_CommInitMessageEnvironment
        call SCRIP_Initialize(errorCode)
        if ( SCRIP_errorCheck(errorCode, rtnName,
     &                        'error initializing SCRIP')) then
           call SCRIP_driverExit(errorCode)
        endif

        !---  initialize timers
        call timers_init
        do n=1,max_timers
           call timer_clear(n)
        end do

        !--- Configuration parameters
        !---     gridFile1 = 'filename'   (input file for first grid)
        !---     gridFile2 = 'filename'   (input file for second grid)
        !---     interpFile1 = 'filename' (output file for grid1->grid2 map)
        !---     interpFile2 = 'filename' (output file for grid2->grid1 map)
        !---     mapName1    = 'name'     (name for grid1->grid2 map)
        !---     mapName2    = 'name'     (name for grid2->grid1 map)
        !---     num_maps     = 1 or 2     (1 for a single grid1->grid2 map,
        !---                               2 for computing map for both directions)
        !---     luse_grid1_area = T or F (true to use input grid area 
        !---     luse_grid2_area = T or F  in place of SCRIP-computed area)
        !---     mapMethod   = 'method'   (regrid method: conservative, bilinear, 
        !---                               bicubic or nearNbr)
        !---     normalizeOpt = 'option'  (option for weight normalization:
        !---                               none, dstArea, fracArea)
        !---     outputFormat = 'format'  (output format - scrip or ccsm)
        !---     restrict_type = 'type'   (choice for restricting grid searches:
        !---                               latitude, longitude, latlon)
        !---     num_srch_bins = [1-n] (integer number of search bins to divide
        !---                                domain and speed grid searches)
        !---     num_polar_segs = 11 (Number of segments each lat-lon line must be
        !---                          subdivided into to get an accurate representation
        !---                          of the equivalent curve in polar space
        !---     npole_threshold = 1.5 (Latitude above which line segments are transformed
        !---			    to Lambert Space in the northern hemisphere)
        !---     spole_threshold = -1.5 (Latitude below with line segments are transformed
        !---			    to Lambert space in the southern hemisphere
        !---     num_threads     = 2 (Number of simultaneous threads to run program with)

        !-------------------------
        !--- module grids declares
        !-------------------------
        !--- luse_grid1_area
        !--- luse_grid2_area
        !--- restrict_type
        !--- num_srch_bins
        !--- north_thresh
        !--- south_thresh
        !--- npseg
        !--- luse_grid_centers
        !--- grid1_name
        !--- grid2_name

        !------------------------------
        !--- module remap_vars declares
        !------------------------------
        !--- num_maps
        !--- num_links_map1
        !--- max_links_map1
        !--- num_links_map2
        !--- max_links_map2
        !--- map_type
        !--- map_type_conserv
        !--- map_type_bilinear
        !--- map_type_bicubic
        !--- map_type_distwgt
        !--- map_type_particle
        !--- norm_opt
        !--- norm_opt_none
        !--- norm_opt_dstarea
        !--- norm_opt_frcarea

        !--------------------------------------
        !--- module remap_conservative declares
        !--------------------------------------
        !--- nthreads

        num_maps = 2
        gridFile1 = trim(src_grid)
        gridFile2 = trim(dst_grid)
        interpFile1 = trim(file1_name)
        interpFile2 = trim(file2_name)
        mapName1 = trim(map1_name)
        mapName2 = trim(map2_name)
        mapMethod = trim(this_map_method)
        normalizeOpt = trim(this_norm_opt)
        outputFormat = 'scrip'
        nthreads = 2

        restrict_type = 'latitude'
        num_srch_bins = 180
        luse_grid1_area = .false.
        luse_grid2_area = .false.
        npseg = 11           !--- num_polar_segs = 11
        north_thresh = 1.5   !--- npole_threshold = 1.5
        south_thresh = -1.5  !--- spole_threshold = -1.5

        !--- Assign a value to map_type, which is declared in module remap_vars
        select case(mapMethod)
        case ('conservative')
           map_type = map_type_conserv
           luse_grid_centers = .false.
        case ('bilinear')
           map_type = map_type_bilinear
           luse_grid_centers = .true.
        case ('bicubic')
           map_type = map_type_bicubic
           luse_grid_centers = .true.
        case ('distwgt')
           map_type = map_type_distwgt
           luse_grid_centers = .true.
        case ('particle')
           map_type = map_type_particle
           luse_grid_centers = .false.
        case default
           call SCRIP_ErrorSet(errorCode, rtnName,
     &                         'unknown mapping method')
           call SCRIP_driverExit(errorCode)
        end select

        !--- Assign a value to norm_opt, which is declared in module remap_vars
        select case(trim(normalizeOpt))
        case ('none')
           norm_opt = norm_opt_none
        case ('fracArea')
           norm_opt = norm_opt_frcarea
        case ('destArea')
           norm_opt = norm_opt_dstarea
        case default
           call SCRIP_ErrorSet(errorCode, rtnName,
     &                         'unknown normalization option')
           call SCRIP_driverExit(errorCode)
        end select

        !---  initialize grid information for both grids
        call grid_init(gridFile1, gridFile2, errorCode, use_file_mask)

        if (SCRIP_ErrorCheck(errorCode, rtnName,
     &                       'Error initializing grids')) then
          call SCRIP_driverExit(errorCode)
        endif

        write(SCRIP_stdout, '(2a)')
     &    'Computing remappings between: ',grid1_name
        write(SCRIP_stdout, '(2a)')
     &    '                         and  ',grid2_name

        !--- initialize remapping variables.
        call init_remap_vars

        !--- call appropriate interpolation setup routine based on type of
        !--- remapping requested.
        select case(map_type)
        case(map_type_conserv)
           call remap_conserv
        case(map_type_bilinear)
           call remap_bilin
        case(map_type_distwgt)
           call remap_distwgt
        case(map_type_bicubic)
           call remap_bicub
        case(map_type_particle)
           call SCRIP_RemapParticleCreate(errorCode)
        case default
           call SCRIP_ErrorSet(errorCode, rtnName, 'Invalid Map Type')
           call SCRIP_driverExit(errorCode)
        end select

        !--- reduce size of remapping arrays
        if (num_links_map1 /= max_links_map1) then
          call resize_remap_vars(1_SCRIP_i4,
     &                           num_links_map1-max_links_map1)
        endif
        if ((num_maps > 1) .and.
     &      (num_links_map2 /= max_links_map2)) then
          call resize_remap_vars(2_SCRIP_i4,
     &                           num_links_map2-max_links_map2)
        endif

        !--- write remapping info to file.
        call write_remap(mapName1, mapName2, 
     &    interpFile1, interpFile2, outputFormat, errorCode)
        if (SCRIP_ErrorCheck(errorCode, rtnName,
     &                       'error in write_remap')) then
          call SCRIP_driverExit(errorCode)
        endif

        !--- Release the grid description files if they were accessed above
        if (access_src) then
          strng=' '
          strng="release "//trim(src_grid)
          if (verbose.gt.1) write(6,*)trim(strng)
          call system(trim(strng))
        endif
        if (access_dst) then
          strng=' '
          strng="release "//trim(dst_grid)
          if (verbose.gt.1) write(6,*)trim(strng)
          call system(trim(strng))
        endif

        !--- Verify that the remap data files were created
        inquire( file=trim(file1_name), exist=exists )
        if ( .not. exists ) then
          write(6,'(2a)')
     &      'create_remap_data: Failed to create remap data file ',
     &      trim(file1_name)
          call xit("create_remap_data",-7)
        endif
        inquire( file=trim(file2_name), exist=exists )
        if ( .not. exists ) then
          write(6,'(2a)')
     &      'create_remap_data: Failed to create remap data file ',
     &      trim(file2_name)
          call xit("create_remap_data",-8)
        endif

      end subroutine create_remap_data

      subroutine SCRIP_driverExit(errorCode)
        !--- Die on error from script routines

        use SCRIP_KindsMod
        use SCRIP_CommMod
        use SCRIP_ErrorMod

        !--- Input error flag
        integer (SCRIP_i4), intent(in) :: errorCode

        !--- Print any logged errors encountered during execution
        call SCRIP_errorPrint(errorCode, SCRIP_masterTask)
        call SCRIP_CommExitMessageEnvironment

        stop

      end subroutine SCRIP_driverExit

      end module remapper
