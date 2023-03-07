! Cap for coupling to GEM
!   Gets compiled into the physics interface within GEM
module cancpl_gem

    use mpi
    use, intrinsic :: iso_fortran_env, only: REAL64, INT64, REAL32, INT32, &
                                             stdin => input_unit,   &
                                             stdout => output_unit, &
                                             stderr => error_unit
    use com_cpl, only: err_exit, dp, sp, idp, isp

    implicit none
    private
    public cpl_cancpl_init
    public cpl_cancpl_finalize_init
    public cpl_cancpl_send_fld
    public cpl_cancpl_recv_fld
    public cpl_cancpl_initiate_recv
    public cpl_cancpl_terminate_send

contains

    subroutine cpl_cancpl_init( number_of_longitudes, number_of_latitudes, yinyang_center_lats,          &
                                yinyang_center_lons, yinyang_corner_lats, yinyang_corner_lons,           &
                                yinyang_cell_areas, yinyang_panel_weights, earths_radius, agcm_timestep, &
                                number_of_steps_between_coupling, with_biogeochem, model_comm,           &
                                agcm_root, send_sequence, recv_sequence)
        !====================================================================================
        !> @author
        !> Clint Seinen
        !
        !> Initialize CanCPL variables/fields to support CanCPL communication with CanAM-GEM
        !
        !   Note that not all necessary fields are available when this routine is called.
        !   As such we require cpl_cancpl_finalize_init to be called once we get them.
        !
        !====================================================================================
        ! VARIABLE IMPORT
        use com_cpl, only: model_communicator, atm_master, cpl_master
        use com_cpl, only: atm_delt, atm_ksteps
        use com_cpl, only: atm_send_var, atm_recv_var
        use com_cpl, only: cpl_time_string

        ! SUBROUTINE/FUNCTION IMPORT
        use com_cpl, only: init_common_coupler_parameters, cpl_initialize_events
        use com_cpl, only: bcastGroup
        implicit none

        ! ARGS
        integer,                                  intent(in   ) :: number_of_longitudes, number_of_latitudes
        integer,                                  intent(in   ) :: number_of_steps_between_coupling
        real,                                     intent(in   ) :: earths_radius, agcm_timestep
        logical,                                  intent(in   ) :: with_biogeochem
        integer,                                  intent(  out) :: model_comm
        integer,                                  intent(  out) :: agcm_root
        character(32), allocatable, dimension(:), intent(  out) :: send_sequence
        character(32), allocatable, dimension(:), intent(  out) :: recv_sequence
        real(kind = sp), dimension(:,:),          intent(in   ) :: yinyang_center_lons, yinyang_center_lats
        real(kind = sp), dimension(:,:),          intent(in   ) :: yinyang_corner_lons, yinyang_corner_lats
        real(kind = sp), dimension(:,:),          intent(in   ) :: yinyang_cell_areas, yinyang_panel_weights

        ! LOCAL
        integer :: myrank, ierror, i, j, indx
        character(32) :: method

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Kick necessary MPI objects out into the interface
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        model_comm = model_communicator
        agcm_root  = atm_master
        call MPI_COMM_RANK(model_communicator, myrank, ierror)

        !~~~~~~~~~~~~~~~~~
        ! Set timing info
        !~~~~~~~~~~~~~~~~~
        ! Timing info
        atm_delt = agcm_timestep
        atm_ksteps = number_of_steps_between_coupling
        write(stdout,*) "Setting up GEM coupling communication for every", atm_ksteps, "steps"
        write(stdout,*) "   at ", atm_delt, " seconds for every step"

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! load common coupler namelist params
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        call init_common_coupler_parameters()

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! create the gem send/receive sequences
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        call create_gem_send_recv_seq(gem_send_seq = send_sequence, &
                                      gem_recv_seq = recv_sequence, &
                                      cancpl_expected_send_seq = atm_send_var, &
                                      cancpl_expected_recv_seq = atm_recv_var)

        !~~~~~~~~~~~~~~~~~~
        ! init grid arrays
        !~~~~~~~~~~~~~~~~~~
        !   - only done of the root task
        if ( myrank == atm_master) then
            call cpl_init_yinyang_grid_coords(  yinyang_center_lons   = yinyang_center_lons,   &
                                                yinyang_center_lats   = yinyang_center_lats,   &
                                                yinyang_corner_lons   = yinyang_corner_lons,   &
                                                yinyang_corner_lats   = yinyang_corner_lats,   &
                                                yinyang_cell_areas    = yinyang_cell_areas,    &
                                                yinyang_panel_weights = yinyang_panel_weights, &
                                                num_lats_per_grid     = number_of_latitudes,   &
                                                num_lons_per_grid     = number_of_longitudes,  &
                                                earths_radius         = earths_radius)
        end if

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Initialize the events list
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~
        call cpl_initialize_events()
    end subroutine cpl_cancpl_init

    subroutine cpl_cancpl_finalize_init()
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        !> @author
        !> Clint Seinen
        !
        !> Finalize CanCPL initialization
        !
        !   Currently, GEM is unable to offer up all variables needed by CanCPL
        !   when cpl_cancpl_init is called in the coupling interface. As such
        !   we need this routine that communicates to satisfy the final initialization
        !   considerations
        !
        !   Note that this is currently only needed to participate in a global
        !   communication of the coupler's time string with all components. We
        !   should assess if this is necessary and remove this is possible.
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! VARIABLE IMPORT
        use com_cpl, only: cpl_time_string, cpl_master, model_communicator

        ! ROUTINE IMPORT
        use com_cpl, only: bcastGroup
        implicit none
        call bcastGroup(cpl_time_string, cpl_master, model_communicator)
        write(stdout,*) "Coupling initialization complete - coupling start time: ", cpl_time_string
    end subroutine

    subroutine cpl_init_yinyang_grid_coords(yinyang_center_lons, yinyang_center_lats, yinyang_corner_lons,      &
                                                yinyang_corner_lats, yinyang_cell_areas, yinyang_panel_weights, &
                                                num_lats_per_grid, num_lons_per_grid, earths_radius)
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        !> @author
        !> Clint Seinen
        !
        !> Initialize AGCM Yin-Yang grid information,
        !   within com_cpl.F90 that are necessary
        !   for CanCPL to know the dimensions
        !
        ! This routine assumes that each yinyang_* array contains the info for BOTH the yin and yang
        !   grids, with the first (1:num_lons_per_grid,1:num_lats_per_grid) being the Yin grid and
        !   the next (1:num_lons_per_grid,num_lats_per_grid+1:(2*num_lats_per_grid)) being the Yang
        !   grid.
        !
        !   Note that for the corners there will be one more element in each direction.
        !
        !   PS: I don't like needing to copy the input arrays here, but note that the yinyang_ arrays
        !       aren't module level variables, so their space will be freed up when they leave scope.
        !       However, at some point we hope to refactor the coupler so we don't need to set
        !       com_cpl variables, but this would require a new communication paradigm for the
        !       initialization
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! VARIABLE IMPORT
        use com_cpl, only: atm_corner_lats_yin, atm_corner_lons_yin, atm_corner_lats_yang, atm_corner_lons_yang
        use com_cpl, only: atm_center_lats_yin, atm_center_lons_yin, atm_center_lats_yang, atm_center_lons_yang
        use com_cpl, only: atm_cell_areas_yin, atm_cell_areas_yang, atm_panel_weights_yin, atm_panel_weights_yang
        use com_cpl, only: atm_nlon, atm_nlat
        use com_cpl, only: atm_earth_radius

        ! ROUTINE IMPORT
        use com_cpl, only: err_exit
        implicit none

        ! ARGS
        real(kind = sp), dimension(:,:), intent(in) :: yinyang_center_lons, yinyang_center_lats
        real(kind = sp), dimension(:,:), intent(in) :: yinyang_corner_lons, yinyang_corner_lats
        real(kind = sp), dimension(:,:), intent(in) :: yinyang_cell_areas,  yinyang_panel_weights
        real,                            intent(in) :: earths_radius
        integer(kind = isp),             intent(in) :: num_lons_per_grid, num_lats_per_grid ! within each local area model(LAM)

        ! LOCAL
        character(32) :: method
        method = "cpl_init_yinyang_grid_coords"

        ! Set trivial scalars
        atm_earth_radius = earths_radius
        atm_nlon = num_lons_per_grid
        atm_nlat = num_lats_per_grid

        ! verify that we have right, stacked, lat/lon array sizes
        if ( size(yinyang_center_lons,1) /= atm_nlon .or. size(yinyang_center_lons,2) /= 2*atm_nlat ) then
            write(stderr,*) "size mismatch!"
            write(stderr,*) "   expected yinyang center lons as ", atm_nlon, "x", 2*atm_nlat
            write(stderr,*) "                           but got ", size(yinyang_center_lons,1), "x", size(yinyang_center_lons,2)
            call err_exit(method, -1)
        endif
        if ( size(yinyang_center_lats,1) /= atm_nlon .or. size(yinyang_center_lats,2) /= 2*atm_nlat ) then
            write(stderr,*) "Size mismatch!"
            write(stderr,*) "   Expected yinyang center lats as ", atm_nlon, "x", 2*atm_nlat
            write(stderr,*) "                           but got ", size(yinyang_center_lats,1), "x", size(yinyang_center_lats,2)
            call err_exit(method, -2)
        endif
        if ( size(yinyang_corner_lons,1) /= atm_nlon+1 .or. size(yinyang_corner_lons,2) /= 2*(atm_nlat+1) ) then
            write(stderr,*) "size mismatch!"
            write(stderr,*) "   expected yinyang corner lons as ", atm_nlon+1, "x", 2*(atm_nlat+1)
            write(stderr,*) "                           but got ", size(yinyang_corner_lons,1), "x", size(yinyang_corner_lons,2)
            call err_exit(method, -3)
        endif
        if ( size(yinyang_corner_lats,1) /= atm_nlon+1 .or. size(yinyang_corner_lats,2) /= 2*(atm_nlat+1) ) then
            write(stderr,*) "size mismatch!"
            write(stderr,*) "   expected yinyang corner lats as ", atm_nlon+1, "x", 2*(atm_nlat+1)
            write(stderr,*) "                           but got ", size(yinyang_corner_lats,1), "x", size(yinyang_corner_lats,2)
            call err_exit(method, -4)
        endif
        if ( size(yinyang_cell_areas,1) /= atm_nlon .or. size(yinyang_cell_areas,2) /= 2*atm_nlat ) then
            write(stderr,*) "size mismatch!"
            write(stderr,*) "   expected yinyang cell areas as ", atm_nlon, "x", 2*atm_nlat
            write(stderr,*) "                          but got ", size(yinyang_cell_areas,1), "x", size(yinyang_cell_areas,2)
            call err_exit(method, -5)
        endif
        if ( size(yinyang_panel_weights,1) /= atm_nlon .or. size(yinyang_panel_weights,2) /= 2*atm_nlat ) then
            write(stderr,*) "size mismatch!"
            write(stderr,*) "   expected yinyang cell panel weights as ", atm_nlon, "x", 2*atm_nlat
            write(stderr,*) "                          but got ", size(yinyang_panel_weights,1), "x", size(yinyang_panel_weights,2)
            call err_exit(method, -6)
        endif

        ! allocate the yin/yang grid arrays
        allocate(atm_center_lats_yin  (atm_nlon  ,atm_nlat  ), &
                 atm_center_lons_yin  (atm_nlon  ,atm_nlat  ), &
                 atm_corner_lats_yin  (atm_nlon+1,atm_nlat+1), &
                 atm_corner_lons_yin  (atm_nlon+1,atm_nlat+1), &
                 atm_cell_areas_yin   (atm_nlon  ,atm_nlat  ), &
                 atm_panel_weights_yin(atm_nlon  ,atm_nlat  ))

        allocate(atm_center_lats_yang  (atm_nlon  ,atm_nlat  ), &
                 atm_center_lons_yang  (atm_nlon  ,atm_nlat  ), &
                 atm_corner_lats_yang  (atm_nlon+1,atm_nlat+1), &
                 atm_corner_lons_yang  (atm_nlon+1,atm_nlat+1), &
                 atm_cell_areas_yang   (atm_nlon  ,atm_nlat  ), &
                 atm_panel_weights_yang(atm_nlon  ,atm_nlat  ))

        ! set values!
        atm_center_lats_yin   = yinyang_center_lats  (:,1:atm_nlat  )
        atm_center_lons_yin   = yinyang_center_lons  (:,1:atm_nlat  )
        atm_corner_lats_yin   = yinyang_corner_lats  (:,1:atm_nlat+1)
        atm_corner_lons_yin   = yinyang_corner_lons  (:,1:atm_nlat+1)
        atm_cell_areas_yin    = yinyang_cell_areas   (:,1:atm_nlat  )
        atm_panel_weights_yin = yinyang_panel_weights(:,1:atm_nlat  )

        atm_center_lats_yang   = yinyang_center_lats  (:,atm_nlat+1:2* atm_nlat   )
        atm_center_lons_yang   = yinyang_center_lons  (:,atm_nlat+1:2* atm_nlat   )
        atm_corner_lats_yang   = yinyang_corner_lats  (:,atm_nlat+2:2*(atm_nlat+1))
        atm_corner_lons_yang   = yinyang_corner_lons  (:,atm_nlat+2:2*(atm_nlat+1))
        atm_cell_areas_yang    = yinyang_cell_areas   (:,atm_nlat+1:2* atm_nlat   )
        atm_panel_weights_yang = yinyang_panel_weights(:,atm_nlat+1:2* atm_nlat   )
    end subroutine cpl_init_yinyang_grid_coords

    subroutine create_gem_send_recv_seq( gem_send_seq, gem_recv_seq, cancpl_expected_send_seq, &
                                         cancpl_expected_recv_seq)
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        !> @author
        !> Clint Seinen
        !
        !   From the granular, expected send/receive sequences from CanCPL (which includes the yin/yang split)
        !   create sequencies for the GEM-CPL interface that doesn't include the yin/yang split.
        !
        !   Additionally verify that the coupler expects send/receives in yin/yang groupings
        !
        !   As an example, if
        !
        !       cancpl_expected_send_seq = [ "BEGO_atm_yin", "BEGO_atm_yang", "SNOW_atm_yin", "SNOW_atm_yang" ]
        !
        !   This routine will return
        !
        !       gem_send_seq = [ "BEGO", "SNOW" ]
        !
        !   Notes:
        !       - at some point, we can probably make the grouping order a configurable param
        !       - TODO: make a local routine to collapse the lists.. the code for the recv/snd
        !           list is essentially identical
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        implicit none

        ! INPUTS
        character(32), dimension(:), intent(in) :: cancpl_expected_send_seq
        character(32), dimension(:), intent(in) :: cancpl_expected_recv_seq

        ! OUTPUTS
        character(32), allocatable, dimension(:), intent(out) :: gem_send_seq
        character(32), allocatable, dimension(:), intent(out) :: gem_recv_seq

        ! LOCAL
        integer :: i, j, k
        integer :: member1_ind, member2_ind
        integer :: cancpl_num_sends, num_grouped_sends
        integer :: cancpl_num_recvs, num_grouped_recvs
        character(:), allocatable :: method
        character(:), allocatable :: group_member1_id ! string used to identify the first member of a grouping
        character(:), allocatable :: group_member2_id ! string used to identify the second member of a grouping
        character(:), allocatable :: member1_basename
        character(:), allocatable :: member2_basename

        method           = "create_gem_send_recv_seq"
        group_member1_id = "_atm_yin"
        group_member2_id = "_atm_yang"

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Make sure the coupler is expecting an appropriate number of send/receives
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        cancpl_num_sends = size(cancpl_expected_send_seq)
        cancpl_num_recvs = size(cancpl_expected_recv_seq)
        if ( mod(cancpl_num_sends,2) /= 0 ) then
            write(stderr,*) "For coupling to GEM, we require 2 send operations for each variable!"
            write(stderr,*) "   one for the Yin grid, and one for the Yang grid"
            write(stderr,*) ""
            write(stderr,*) "   See nl_coupler_par!"
            flush(stderr)
            call err_exit(method, -1)
        end if
        if ( mod(cancpl_num_recvs,2) /= 0 ) then
            write(stderr,*) "For coupling to GEM, we require 2 recv operations for each variable!"
            write(stderr,*) "   one for the Yin grid, and one for the Yang grid"
            write(stderr,*) ""
            write(stderr,*) "   See nl_coupler_par!"
            flush(stderr)
            call err_exit(method, -2)
        end if
        num_grouped_sends = cancpl_num_sends/2
        num_grouped_recvs = cancpl_num_recvs/2

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Populate the send list for the interface
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        allocate(gem_send_seq(num_grouped_sends))
        do i = 1, num_grouped_sends
            member1_ind = 2*i - 1
            member2_ind = 2*i

            ! Try to identify the member ids in the grouping
            j = index(cancpl_expected_send_seq(member1_ind), group_member1_id)
            k = index(cancpl_expected_send_seq(member2_ind), group_member2_id)
            if ( ( j == 0 ) .or. ( k == 0 ) ) then
                write(stderr,*) " Failed to find both the group members for the", i, "send grouping!"
                write(stderr,*) "   Member 1 must be: *", group_member1_id
                write(stderr,*) "   Member 2 must be: *", group_member1_id
                write(stderr,*) " But got:"
                write(stderr,*) "   ", trim(cancpl_expected_send_seq(member1_ind))
                write(stderr,*) "   ", trim(cancpl_expected_send_seq(member2_ind))
                write(stderr,*) " See nl_coupler_par!"
                flush(stderr)
                call err_exit(method, -3)
            endif

            ! Extract the basename and make sure its the same for both members
            !   i.e. we have "BEGO_atm_yin" and "BEGO_atm_yang"
            member1_basename = cancpl_expected_send_seq(member1_ind)(1:j-1)
            member2_basename = cancpl_expected_send_seq(member2_ind)(1:k-1)
            if ( member1_basename /= member2_basename ) then
                write(stderr,*) " Variables must be grouped such that its VAR"//group_member1_id//" and then"
                write(stderr,*) "   VAR"//group_member2_id//" immediately after!"
                write(stderr,*) " But we found "//trim(cancpl_expected_send_seq(member1_ind))//" and then"
                write(stderr,*) "   "//trim(cancpl_expected_send_seq(member2_ind))//" in the send sequence!"
                write(stderr,*) " See nl_coupler_par!"
                flush(stderr)
                call err_exit(method, -4)
            endif

            ! store the basename in the sequence
            gem_send_seq(i) = member1_basename
            deallocate(member1_basename, member2_basename)
        end do

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Populate the recv list for the interface
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        allocate(gem_recv_seq(num_grouped_recvs))
        do i = 1, num_grouped_recvs
            member1_ind = 2*i - 1
            member2_ind = 2*i

            ! Try to identify the member ids in the grouping
            j = index(cancpl_expected_recv_seq(member1_ind), group_member1_id)
            k = index(cancpl_expected_recv_seq(member2_ind), group_member2_id)
            if ( ( j == 0 ) .or. ( k == 0 ) ) then
                write(stderr,*) " Failed to find both the group members for the", i, "recv grouping!"
                write(stderr,*) "   Member 1 must be: *", group_member1_id
                write(stderr,*) "   Member 2 must be: *", group_member1_id
                write(stderr,*) " But got:"
                write(stderr,*) "   ", trim(cancpl_expected_recv_seq(member1_ind))
                write(stderr,*) "   ", trim(cancpl_expected_recv_seq(member2_ind))
                write(stderr,*) " See nl_coupler_par!"
                flush(stderr)
                call err_exit(method, -5)
            endif

            ! Extract the basename and make sure its the same for both members
            !   i.e. we have "BEGO_atm_yin" and "BEGO_atm_yang"
            member1_basename = cancpl_expected_recv_seq(member1_ind)(1:j-1)
            member2_basename = cancpl_expected_recv_seq(member2_ind)(1:k-1)
            if ( member1_basename /= member2_basename ) then
                write(stderr,*) " Variables must be grouped such that its VAR"//group_member1_id//" and then"
                write(stderr,*) "   VAR"//group_member2_id//" immediately after!"
                write(stderr,*) " But we found "//trim(cancpl_expected_recv_seq(member1_ind))//" and then"
                write(stderr,*) "   "//trim(cancpl_expected_recv_seq(member2_ind))//" in the recv sequence"
                write(stderr,*) " See nl_coupler_par!"
                flush(stderr)
                call err_exit(method, -6)
            endif

            ! store the basename in the sequence
            gem_recv_seq(i) = member1_basename
            deallocate(member1_basename, member2_basename)
        end do

        !~~~~~~~~~
        ! Cleanup
        !~~~~~~~~~
        deallocate(method, group_member1_id, group_member2_id)
    end subroutine create_gem_send_recv_seq

    subroutine cpl_cancpl_send_fld(fld, fld_basename)
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        !> @author
        !> Clint Seinen
        !
        !> Send global yin-yang field to CanCPL by splitting the input
        !     global field into Yin & Yang fields and performing
        !     two send operations.
        !
        !   Assumes:
        !       - fld is a stacked field containing both the yin and yang
        !           grids
        !       - the yin and yang grids are stacked in the second dimension
        !       - the yin and yang grids are the same size
        !       - the yin field is sent first
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! VARIABLE IMPORT
        use com_cpl, only: cpl_master

        ! SUBROUTINE IMPORT
        use com_cpl, only: send_data_rec
        implicit none

        ! INPUTS
        real, dimension(:,:), intent(in) :: fld
        character(*),         intent(in) :: fld_basename

        ! LOCAL
        character(:), allocatable :: method
        integer :: size_i, size_j
        real(kind = dp), allocatable, dimension(:,:) :: yin_fld
        real(kind = dp), allocatable, dimension(:,:) :: yang_fld

        method = "cpl_cancpl_send_fld"

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Determine size of grids and make sure the input field
        !   matches our expectations
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        if ( mod(size(fld,dim=2),2) /= 0 ) then
            write(stderr,*) method, ": expects that the input field contains both the yin and yang fields"
            write(stderr,*) "   stacked in the second dimension and that they are the same size, but the"
            write(stderr,*) "   second dimension isn't divisible by 2!"
            call err_exit(method,-1)
        end if
        size_i = size(fld,dim=1)
        size_j = size(fld,dim=2)/2

        !~~~~~~~~~~~~~~~~~~~~~~~~
        ! Create separate fields
        !~~~~~~~~~~~~~~~~~~~~~~~~
        allocate(yin_fld(size_i, size_j), yang_fld(size_i, size_j))
        yin_fld(:,:)  = fld(1:size_i, 1:size_j)             ! first half is the yin field
        yang_fld(:,:) = fld(1:size_i, size_j+1:2*size_j)    ! second half is the yang field

        !~~~~~~
        ! Send
        !~~~~~~
        call send_data_rec(r_data = yin_fld,  dest = cpl_master, rec_name = fld_basename//"_atm_yin")
        call send_data_rec(r_data = yang_fld, dest = cpl_master, rec_name = fld_basename//"_atm_yang")

        !~~~~~~~~~
        ! Cleanup
        !~~~~~~~~~
        deallocate(method, yin_fld, yang_fld)

    end subroutine cpl_cancpl_send_fld

    subroutine cpl_cancpl_recv_fld(fld, fld_basename)
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        !> @author
        !> Clint Seinen
        !
        !> Receive separate yin-yang fields from CanCPL and join them
        !     back into a stacked global field before returning.
        !
        !   Assumes:
        !       - the coupler sends the field in two separate sends,
        !           one for the yin and one for the yang
        !       - the yin field is sent first
        !
        !   Notes:
        !       - recv_data_rec currently requires that the size of
        !           recv arrays be set, even though underneath, it
        !           uses the variable list ot verify the size. As
        !           such, here we set the size with atm_nlon/atm_nlat.
        !           It would be better to use the variable list sizes,
        !           but that would come at a loss of efficiency.
        !           - the proper solution to this would be to
        !               refactor the coupler's recv_data_rec so IT
        !               sets the array size based on the variable list
        !               information. We could then do some checks on the
        !               returned size here.
        !
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! VARIABLE IMPORT
        use com_cpl, only: cpl_master, atm_nlon, atm_nlat

        ! SUBROUTINE IMPORT
        use com_cpl, only: recv_data_rec
        implicit none

        ! INPUTS
        character(*), intent(in) :: fld_basename

        ! OUTPUTS
        real, allocatable, dimension(:,:), intent(out) :: fld

        ! LOCAL
        character(:), allocatable :: method
        integer(kind = idp), dimension(8) :: ibuf ! needed for legacy interface considerations
        real(kind = dp), dimension(atm_nlon, atm_nlat) :: yin_fld
        real(kind = dp), dimension(atm_nlon, atm_nlat) :: yang_fld

        method = "cpl_cancpl_recv_fld"

        !~~~~~~~~~~~~~~~~
        ! Receive fields
        !~~~~~~~~~~~~~~~~
        call recv_data_rec(r_data = yin_fld, ibuf = ibuf, origin = cpl_master, &
                            rec_name = trim(fld_basename)//"_atm_yin")
        call recv_data_rec(r_data = yang_fld, ibuf = ibuf, origin = cpl_master, &
                            rec_name = trim(fld_basename)//"_atm_yang")

        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Create the global, stacked field
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        allocate(fld(atm_nlon, atm_nlat*2))
        fld(1:atm_nlon,          1:atm_nlat  ) = yin_fld(:,:)
        fld(1:atm_nlon, atm_nlat+1:atm_nlat*2) = yang_fld(:,:)

        !~~~~~~~~~
        ! Cleanup
        !~~~~~~~~~
        deallocate(method)

    end subroutine cpl_cancpl_recv_fld

    subroutine cpl_cancpl_terminate_send(rank)
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        !> @author
        !> Clint Seinen
        !
        !> Tell the coupler the AGCM is done sending fields.
        !
        !   This is currently necessary because CanCPL requires
        !   an UNUSED integer message to be sent to it at
        !   the end of the send sequence. We can likely remove
        !   the need for this.
        !
        !   Note that the old documentation says these messages
        !   are constructed as follows:
        !       msg(1) : day of year
        !       msg(2) : num days since start of sim
        !       msg(3) : present month
        !       msg(4) : some integer representation of "DONE" if the simulation is done?
        !       msg(5) : time step
        !       msg(6) : DELT
        !       msg(7) : time step
        !   but it currently seems the values don't have any effect
        !
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! VARIABLE IMPORT
        use com_cpl, only: atm_master, cpl_master

        ! SUBROUTINE IMPORT
        use com_cpl, only: send_data_rec

        implicit none

        ! INPUTS
        integer, intent(in) :: rank

        ! LOCAL
        integer(kind = idp) :: msg(8)

        if ( rank == atm_master ) then
            msg(:) = 1
            call send_data_rec(msg, cpl_master, "MSG")
        end if
    end subroutine cpl_cancpl_terminate_send

    subroutine cpl_cancpl_initiate_recv(rank)
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        !> @author
        !> Clint Seinen
        !
        !> Tell the coupler the AGCM is ready to receive fields
        !
        !   This is current necessary as the coupler expects to
        !   broadcast its timestring and elasped time to component
        !   models before sending the fields.
        !
        !   Note that we temporarily update the time string here,
        !   before receiving it via the 'bcast_inter' call. This is
        !   because 'recv_data_rec' outputs the current value to
        !   stdout, and it will be the time value for the end of
        !   the PREVIOUS coupling interval. As such, we give it a
        !   temporary value to avoid confusion.
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! VARIABLE IMPORT
        use com_cpl, only: cpl_master, cpl_time_string, cpl_elapsed_time_secs
        use com_cpl, only: atm_master

        ! SUBROUTINE IMPORT
        use com_cpl, only: bcast_inter, recv_data_rec

        implicit none

        ! INPUTS
        integer, intent(in) :: rank ! currently only here to be consistent with cpl_cancpl_terminate_send

        ! LOCAL
        integer(idp), dimension(8) :: msg ! not used but needed to satisfy the recv_data_rec interface

        ! Assign temporary time string
        cpl_time_string = "INITIATE RECEIVE"

        if ( rank == atm_master ) then
            call recv_data_rec(msg, cpl_master, "MSG")
        end if

        ! Get true new values of the time string and elapsed time
        call bcast_inter(cpl_time_string,       cpl_master, "atm")
        call bcast_inter(cpl_elapsed_time_secs, cpl_master, "atm")

    end subroutine cpl_cancpl_initiate_recv
end module cancpl_gem
