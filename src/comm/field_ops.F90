module field_ops
  !***************************************************************************
  !--- Perform operations on fields found in storage (interpolation, linear
  !--- combinations, units changes, etc) to prepare the set of variables that
  !--- will be transferred to either the ocean or the agcm.
  !--- This is done after all dependent fields have been received from other
  !--- component models and current versions of these fields are in storage.
  !---
  !--- Larry Solheim ...Sep,2015
  !
  ! Add interface to call runoff_spreading in prepare_nemo_fields_from_yy_agcm_grid
  ! Duo Yang, 2024-11-29
  !***************************************************************************

  use com_cpl
  use ccc_esmf
  use ncdf
  use store
  use bulk
  use atm_f_data
  use timer
  use restart
  use spreading
  use river_route, only: river_state, river_routing, river_grid_areas, river_grid_flno_mask, &
                         total_runoff, overland_runoff, output_ocean_flux
  use cpl_timers,     only : start_timer, stop_timer


  implicit none; private

  public :: special_ops

  !--- Used for access to variable info (nx, ny, size, etc)
  type(cpl_vinfo_t), save :: curr_vinfo

  !--- Latent heat of fusion for fresh ice or snow (J/kg)
  real(kind=8), parameter :: Lfub = 0.334e6

  !--- Conversion factor for CO2 in mass mixing ratio to CO2 in ppm
  real(kind=8), parameter :: co2_mmr2ppm = 1e6_8 * 28.97_8/44.0_8

  !--- Variables sent from the coupler to the agcm
  integer, save :: n_cpl2atm = 0
  character(32), pointer, save :: cpl2atm_name(:) => null()

  !--- Variables sent from the agcm to the coupler
  integer, save :: n_atm2cpl = 0
  character(32), pointer, save :: atm2cpl_name(:) => null()

  !--- Variables sent from the coupler to the ocean
  integer, save :: n_cpl2ocn = 0
  character(32), pointer, save :: cpl2ocn_name(:) => null()

  !--- Variables sent from the ocean to the coupler
  integer, save :: n_ocn2cpl = 0
  character(32), pointer, save :: ocn2cpl_name(:) => null()

  !--- Have these lists been initialized or not
  logical, save :: ops_initialized = .false.

  !--- ESMF related
  integer(ESMF_KIND_I) :: lnum
  integer(ESMF_KIND_I) :: rc

  integer, save :: nt_hist = 0

  contains

    subroutine read_snow_atm_from_file(snow)
      real(kind=8), pointer :: snow(:)

      !--- Local
      integer(4) :: fid, vid, ncstat, nwrds
      character(128) :: fname
      real(kind=8), pointer :: snow_tmp(:,:) => null()

      if ( store_GetIndex("SNOW_atm", other_gid) > 0 ) then
        !--- Read SNOW_atm from storage
        nwrds = store_readRecord("SNOW_atm", other_gid, snow, idx=1)

      else
        !--- Read SNOW_atm from and external file

        !--- This file contains a single monthly mean for SNOW_atm
        fname = "/fs/dev/crb/had_data/data/uncs_snow_atm_monthly.nc.001"
        call ncdf_open(fid, fname, "r")

        !--- Read SNOW_atm from the file
        call ncdf_read_var(fid, "SNOW_atm", snow_tmp)
        snow = reshape(snow_tmp, (/129*64/))

        if ( associated(snow_tmp) ) deallocate(snow_tmp)

        call ncdf_close(fid)

        !--- Add this to storage
        call store_AppendRecord("SNOW_atm", other_gid, snow, create=.true., verbosity=cpl_verbosity)
      endif

    end subroutine read_snow_atm_from_file

    !***************************************************************************
    !--- Initialize cpl2atm_name, cpl2ocn_name, atm2cpl_name, ocn2cpl_name
    !***************************************************************************
    subroutine field_ops_init(verbosity)
      integer(kind=8), intent(in) :: verbosity

      integer :: idx1, idx2, idx3
      character(32) :: tmp_names(200)
      logical :: found
      character(:), allocatable :: curr_method
      curr_method = "field_ops_init"

      if (n_cpl2ocn == 0 .or. n_ocn2cpl == 0 .or. &
          n_cpl2atm == 0 .or. n_atm2cpl == 0) then
        !--- This initialization requires the event array to be defined
        if ( .not. associated(event) ) then
          write(stderr,*) curr_method, ": event is not defined."
          call xit(curr_method,-1)
        endif
      endif

      if (n_cpl2ocn == 0) then
        !--- Define the list of variables sent from the coupler to the ocean

        tmp_names(:) = " "
        do idx1=1,nevents
          if ( event(idx1)%is_msg ) then
            !--- Ignore message variables
            cycle
          endif

          !--- Count the number of variables to be sent coupler to ocean
          !--- and populate tmp_names with their names
          if ( trim(adjustl(event(idx1)%get_model)) .eq. "cpl" .and. &
               trim(adjustl(event(idx1)%put_model)) .eq. "ocn" ) then
            if ( n_cpl2ocn == 0 ) then
              n_cpl2ocn = n_cpl2ocn + 1
              tmp_names(n_cpl2ocn) = trim(adjustl(event(idx1)%put_var))
            else
              !--- Make sure there are no duplicate names
              found = .false.
              do idx2=1,n_cpl2ocn
                if ( trim(adjustl(event(idx1)%put_var)) .eq. &
                     trim(adjustl(tmp_names(idx2))) ) then
                  !--- This is a duplicate variable name
                  found = .true.
                  exit
                endif
              enddo
              if ( .not. found ) then
                n_cpl2ocn = n_cpl2ocn + 1
                tmp_names(n_cpl2ocn) = trim(adjustl(event(idx1)%put_var))
              endif
            endif
          endif
        enddo

        if ( n_cpl2ocn > 0 ) then
          !--- Allocate and assign cpl2ocn_name
          allocate( cpl2ocn_name(n_cpl2ocn) )
          cpl2ocn_name(1:n_cpl2ocn) = tmp_names(1:n_cpl2ocn)
        else
          !--- Set n_cpl2ocn to -1 to indicate that there are no cpl to ocn
          !--- variables to be added to this list
          n_cpl2ocn = -1
        endif

        if ( verbosity > 0 ) then
          write(stdout,*) curr_method, ': n_cpl2ocn = ',n_cpl2ocn
          write(stdout,*) " Vars:"
          if ( n_cpl2ocn > 0 ) write(stdout,*)("    "//trim(cpl2ocn_name(idx1))//" ",idx1=1,n_cpl2ocn)
          flush(stdout)
        endif

      endif

      if (n_ocn2cpl == 0) then
        !--- Define the list of variables sent from the ocean to the coupler

        tmp_names(:) = " "
        do idx1=1,nevents
          if ( event(idx1)%is_msg ) then
            !--- Ignore message variables
            cycle
          endif

          !--- Count the number of variables to be sent ocean to coupler
          !--- and populate tmp_names with their names
          if ( trim(adjustl(event(idx1)%get_model)) .eq. "ocn" .and. &
               trim(adjustl(event(idx1)%put_model)) .eq. "cpl" ) then
            if ( n_ocn2cpl == 0 ) then
              n_ocn2cpl = n_ocn2cpl + 1
              tmp_names(n_ocn2cpl) = trim(adjustl(event(idx1)%put_var))
            else
              !--- Make sure there are no duplicate names
              found = .false.
              do idx2=1,n_ocn2cpl
                if ( trim(adjustl(event(idx1)%put_var)) .eq. &
                     trim(adjustl(tmp_names(idx2))) ) then
                  !--- This is a duplicate variable name
                  found = .true.
                  exit
                endif
              enddo
              if ( .not. found ) then
                n_ocn2cpl = n_ocn2cpl + 1
                tmp_names(n_ocn2cpl) = trim(adjustl(event(idx1)%put_var))
              endif
            endif
          endif
        enddo

        if ( n_ocn2cpl > 0 ) then
          !--- Allocate and assign ocn2cpl_name
          allocate( ocn2cpl_name(n_ocn2cpl) )
          ocn2cpl_name(1:n_ocn2cpl) = tmp_names(1:n_ocn2cpl)
        else
          !--- Set n_ocn2cpl to -1 to indicate that there are no ocn to cpl
          !--- variables to be added to this list
          n_ocn2cpl = -1
        endif

        if ( verbosity > 0 ) then
          write(stdout,*) curr_method, ': n_ocn2cpl = ',n_ocn2cpl
          write(stdout,*) " Vars:"
          if ( n_ocn2cpl > 0 ) write(stdout,*)("    "//trim(ocn2cpl_name(idx1))//" ",idx1=1,n_ocn2cpl)
          flush(stdout)
        endif

      endif

      if (n_cpl2atm == 0) then
        !--- Define the list of variables sent from the coupler to the agcm

        tmp_names(:) = " "
        do idx1=1,nevents
          if ( event(idx1)%is_msg ) then
            !--- Ignore message variables
            cycle
          endif

          !--- Count the number of variables to be sent coupler to atmosphere
          !--- and populate tmp_names with their names
          if ( trim(adjustl(event(idx1)%get_model)) .eq. "cpl" .and. &
               trim(adjustl(event(idx1)%put_model)) .eq. "atm" ) then
            if ( n_cpl2atm == 0 ) then
              n_cpl2atm = n_cpl2atm + 1
              tmp_names(n_cpl2atm) = trim(adjustl(event(idx1)%put_var))
            else
              !--- Make sure there are no duplicate names
              found = .false.
              do idx2=1,n_cpl2atm
                if ( trim(adjustl(event(idx1)%put_var)) .eq. &
                     trim(adjustl(tmp_names(idx2))) ) then
                  !--- This is a duplicate variable name
                  found = .true.
                  exit
                endif
              enddo
              if ( .not. found ) then
                n_cpl2atm = n_cpl2atm + 1
                tmp_names(n_cpl2atm) = trim(adjustl(event(idx1)%put_var))
              endif
            endif
          endif
        enddo

        if ( n_cpl2atm > 0 ) then
          !--- Allocate and assign cpl2atm_name
          allocate( cpl2atm_name(n_cpl2atm) )
          cpl2atm_name(1:n_cpl2atm) = tmp_names(1:n_cpl2atm)
        else
          !--- Set n_cpl2atm to -1 to indicate that there are no cpl to atm
          !--- variables to be added to this list
          n_cpl2atm = -1
        endif

        if ( verbosity > 0 ) then
          write(stdout,*) curr_method, ': n_cpl2atm = ',n_cpl2atm
          write(stdout,*) " Vars:"
          if ( n_cpl2atm > 0 ) write(stdout,*)("    "//trim(cpl2atm_name(idx1))//" ",idx1=1,n_cpl2atm)
          flush(stdout)
        endif

      endif

      if (n_atm2cpl == 0) then
        !--- Define the list of variables sent from the agcm to the coupler

        tmp_names(:) = " "
        do idx1=1,nevents
          if ( event(idx1)%is_msg ) then
            !--- Ignore message variables
            cycle
          endif

          !--- Count the number of variables to be sent agcm to coupler
          !--- and populate tmp_names with their names
          if ( trim(adjustl(event(idx1)%get_model)) .eq. "atm" .and. &
               trim(adjustl(event(idx1)%put_model)) .eq. "cpl" ) then
            if ( n_atm2cpl == 0 ) then
              n_atm2cpl = n_atm2cpl + 1
              tmp_names(n_atm2cpl) = trim(adjustl(event(idx1)%put_var))
            else
              !--- Make sure there are no duplicate names
              found = .false.
              do idx2=1,n_atm2cpl
                if ( trim(adjustl(event(idx1)%put_var)) .eq. &
                     trim(adjustl(tmp_names(idx2))) ) then
                  !--- This is a duplicate variable name
                  found = .true.
                  exit
                endif
              enddo
              if ( .not. found ) then
                n_atm2cpl = n_atm2cpl + 1
                tmp_names(n_atm2cpl) = trim(adjustl(event(idx1)%put_var))
              endif
            endif
          endif
        enddo

        if ( n_atm2cpl > 0 ) then
          !--- Allocate and assign atm2cpl_name
          allocate( atm2cpl_name(n_atm2cpl) )
          atm2cpl_name(1:n_atm2cpl) = tmp_names(1:n_atm2cpl)
        else
          !--- Set n_atm2cpl to -1 to indicate that there are no agcm to cpl
          !--- variables to be added to this list
          n_atm2cpl = -1
        endif

        if ( verbosity > 0 ) then
          write(stdout,*) curr_method, ': n_atm2cpl = ',n_atm2cpl
          write(stdout,*) " Vars:"
          if ( n_atm2cpl > 0 ) write(stdout,*)("    "//trim(atm2cpl_name(idx1))//" ",idx1=1,n_atm2cpl)
          flush(stdout)
        endif

      endif

      !--- Make it known that these lists have been initialized
      ops_initialized = .true.
      deallocate(curr_method)

    end subroutine field_ops_init

    !***************************************************************************
    !--- Handle non-transfer events
    !***************************************************************************
    function special_ops(event_id) result(found)

      implicit none

      !--- The event array index
      integer, intent(in) :: event_id
      logical :: found

      !--- Local
      integer :: idx, gid
      character(32) :: get_name, put_name
      character(len=256) :: strnga, strngb
      integer(impi) :: sz, tag, ierr
      logical :: comm_with_atm, comm_with_ocn

      found = .true.

      !--- Ensure the lists (cpl2atm_name, cpl2ocn_name, etc) containing variable
      !--- names of fields sent to the atm and to the ocn, are defined
      if ( .not. ops_initialized ) call field_ops_init(verbosity=cpl_verbosity)

      !--- Set local parameters from the event list
      get_name = trim(adjustl(event(event_id)%get_var))
      put_name = trim(adjustl(event(event_id)%put_var))

      comm_with_atm = .false.
      if ( mod(cpl_elapsed_time_secs, cpl_atm_freq) == 0 ) comm_with_atm = .true.
      comm_with_ocn = .false.
      if ( mod(cpl_elapsed_time_secs, cpl_ocn_freq) == 0 ) comm_with_ocn = .true.

      select case ( trim(get_name) )
        case ('start_cpl2atm')
          call start_timer("cpl2atm")
          !--- The transfer from the coupler to the AGCM is about to start
          if ( comm_with_atm ) then
            !--- Stop timing ATM stop to ATM start
            call wall_time("ATM stop to ATM start", verbose=0)

            !--- Start timing the transfer from coupler to AGCM
            call wall_time("transfer CPL to ATM", reset=.true.)

            !--- Send a time and date string from the coupler to the atm
            !--- cpl_time_string is found in the com_cpl module
            call bcast_inter(cpl_time_string, cpl_master, "atm")
            !--- Send elasped coupler time in seconds from the coupler to the atm
            !--- cpl_elapsed_time_secs is found in the com_cpl module
            call bcast_inter(cpl_elapsed_time_secs, cpl_master, "atm")

            if ( atm_forcing_from_file ) then
              !--- Read atm forcing fields from a file
              call read_atm_forcing_data()
            endif

          endif

        case ('stop_cpl2atm')
          !--- The transfer from the coupler to the AGCM has just completed
          if ( comm_with_atm .and. n_cpl2atm > 0 ) then
            !--- Stop timing the transfer from coupler to AGCM
            call wall_time("transfer CPL to ATM", verbose=0)

            !--- Remove the first field from the storage list associated with
            !--- each name for fields sent coupler to agcm
            !--- These fields will be associated with the ocn group because they
            !--- were interpolated using data from the ocean
            do idx=1,n_cpl2atm
              !--- Retain a maximum of 2 records in each list
              !--- Reset the group ID for certain variables
              gid = filter_group_ID(cpl2atm_name(idx), ocn_gid)
              call store_ShiftRecord( cpl2atm_name(idx), gid, max_size=2 )
            enddo

            !--- Start timing one AGCM coupling step
            call wall_time("ATM coupling step", reset=.true.)
          endif
          call stop_timer("cpl2atm")

        case ('start_cpl2ocn')
          call start_timer("cpl2ocn")
          !--- The transfer from the coupler to the ocean is about to start
          if ( comm_with_ocn ) then
            !--- Stop timing OCN stop to OCN start
            call wall_time("OCN stop to OCN start", verbose=0)

            !--- Start timing the transfer from coupler to OCN
            call wall_time("transfer CPL to OCN", reset=.true.)

            if (use_nemo) then
              !--- Send a time and date string from the coupler to the ocean
              !--- cpl_time_string is found in the com_cpl module
              call bcast_inter(cpl_time_string, cpl_master, "ocn")
              !--- Send elasped coupler time in seconds from the coupler to the ocean
              !--- cpl_elapsed_time_secs is found in the com_cpl module
              call bcast_inter(cpl_elapsed_time_secs, cpl_master, "ocn")
            endif

          endif

        case ('stop_cpl2ocn')
          !--- The transfer from the coupler to the ocean has just completed
          if ( comm_with_ocn .and. n_cpl2ocn > 0 ) then
            !--- Stop timing the transfer from coupler to OCN
            call wall_time("transfer CPL to OCN", verbose=0)

            !--- Remove the first field from the storage list associated with
            !--- each name for fields sent coupler to ocean
            !--- These fields will be associated with the atm group because they
            !--- were interpolated using data from the agcm
            do idx=1,n_cpl2ocn
              !--- Retain a maximum of 2 records in each list
              gid = filter_group_ID(cpl2ocn_name(idx), atm_gid)
              call store_ShiftRecord( cpl2ocn_name(idx), gid, max_size=2 )
            enddo

            !--- Start timing one NEMO coupling step
            call wall_time("OCN coupling step", reset=.true.)
          endif
          call stop_timer("cpl2ocn")

        case ('start_atm2cpl')
          call start_timer("atm2cpl")
          !--- The transfer from the AGCM to the coupler is about to start
          if ( comm_with_atm ) then
            !--- Start timing the transfer from ATM to coupler
            call wall_time("transfer ATM to CPL", reset=.true.)

          endif

        case ('stop_atm2cpl')
          !--- The transfer from the AGCM to the coupler has just completed
          if ( comm_with_atm ) then

            !--- Stop timing one AGCM coupling step
            call wall_time("ATM coupling step", verbose=0)

            !--- Stop timing the transfer from ATM to coupler
            call wall_time("transfer ATM to CPL", verbose=0)

            !--- Start timing ATM stop to ATM start
            call wall_time("ATM stop to ATM start", reset=.true.)
          endif
          call stop_timer("atm2cpl")

        case ('start_ocn2cpl')
          call start_timer("ocn2cpl")
          !--- The transfer from the ocean to the coupler is about to start
          if ( comm_with_ocn ) then
            !--- Start timing the transfer from OCN to coupler
            call wall_time("transfer OCN to CPL", reset=.true.)

          endif

        case ('stop_ocn2cpl')
          !--- The transfer from the ocean to the coupler has just completed
          if ( comm_with_ocn ) then

            !--- Stop timing one NEMO coupling step
            call wall_time("OCN coupling step", verbose=0)

            !--- Stop timing the transfer from OCN to coupler
            call wall_time("transfer OCN to CPL", verbose=0)

            !--- Start timing OCN stop to OCN start
            call wall_time("OCN stop to OCN start", reset=.true.)
          endif
          call stop_timer("ocn2cpl")

        case ('prepare_nemo')
            !--- Start timing prepare NEMO fields
            call wall_time("prepare NEMO fields", reset=.true.)

            !--- Define NEMO fields using the AGCM variables just transfered
            call start_timer("prepare_nemo_fields")
            if ( use_gem ) then
                call prepare_nemo_fields_from_yy_agcm_grid()
            else
                call prepare_nemo_fields_from_mono_agcm_grid()
            end if
            call stop_timer("prepare_nemo_fields")

            if ( n_atm2cpl > 0 ) then
              !--- Remove the first field from the storage list associated with
              !--- each name for fields sent agcm to coupler
              !--- These fields will be associated with the atm group because they
              !--- contain data received directly from the agcm
              do idx=1,n_atm2cpl
                !--- Retain a maximum of 2 records in each list
                gid = filter_group_ID(atm2cpl_name(idx), atm_gid)
                call store_ShiftRecord( atm2cpl_name(idx), gid, max_size=2 )
              enddo
            endif

            !--- Stop timing prepare NEMO fields
            call wall_time("prepare NEMO fields", verbose=0)

        case ('prepare_agcm')
            !--- Start timing prepare ATM fields
            call wall_time("prepare ATM fields", reset=.true.)

            !--- Define AGCM fields using the NEMO variables just transfered
            call start_timer("prepare_agcm_fields")
            if ( use_gem ) then
                call prepare_yy_grid_agcm_fields_from_nemo()
            else
                call prepare_mono_grid_agcm_fields_from_nemo()
            end if
            call stop_timer("prepare_agcm_fields")
            if ( n_ocn2cpl > 0 ) then
              !--- Remove the first field from the storage list associated with
              !--- each name for fields sent ocean to coupler
              !--- These fields will be associated with the ocn group because they
              !--- contain data received directly from the ocean
              do idx=1,n_ocn2cpl
                !--- Retain a maximum of 2 records in each list
                gid = filter_group_ID(ocn2cpl_name(idx), ocn_gid)
                call store_ShiftRecord( ocn2cpl_name(idx), gid, max_size=2 )
              enddo
            endif

            !--- Stop timing prepare ATM fields
            call wall_time("prepare ATM fields", verbose=0)

        case default
          found = .false.

      end select

    end function special_ops

    subroutine prepare_nemo_fields_from_yy_agcm_grid()
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        !> @author
        !> Clint Seinen
        !
        !> Prepare nemo fields from Yin-Yang agcm grid
        !
        ! Add interface to call runoff_spreading
        ! Duo Yang, 2024-11-29
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        implicit none

        ! LOCAL
        character(:), allocatable :: curr_method
        character(80) :: yin_src_field_name     ! define name of ESMF field for logging
        character(32) :: yin_src_info_varname   ! used to access src grid information
        character(80) :: yang_src_field_name    ! define name of ESMF field for logging
        character(32) :: yang_src_info_varname  ! used to access src grid information
        character(32) :: nemo_output_name

        integer :: i, rec_size, gid, verbose=1
        integer(kind = idp) :: store_time_seconds
        real(kind=8) src_dynmask_local,dst_dynmask_local
        logical :: correct_negative_to_zero, make_default_remap
        integer :: tmp_regrid_id

        real(kind = dp) :: hc_global_sum,hc_global_deltat, value_YY_glb, value_ORCA_glb
        real(kind = dp) :: rcp = 3991.86795711963_8           !: ocean specific heat           [J/Kelvin/kg]

        ! field pointers
        real(kind = dp), pointer, dimension(:) :: yin_src_field     => null()
        real(kind = dp), pointer, dimension(:) :: yang_src_field    => null()
        real(kind = dp), pointer, dimension(:) :: nemo_target_field => null()
        real(kind = dp), pointer, dimension(:) :: tmp_target_field1 => null()
        real(kind = dp), pointer, dimension(:) :: tmp_target_field2 => null()
        real(kind = dp), pointer, dimension(:) :: tmp_target_field3 => null()
        real(kind = dp), pointer, dimension(:) :: tmp_yin_src_fld1  => null()
        real(kind = dp), pointer, dimension(:) :: tmp_yin_src_fld2  => null()
        real(kind = dp), pointer, dimension(:) :: tmp_yin_src_fld3  => null()
        real(kind = dp), pointer, dimension(:) :: tmp_yin_src_fld4  => null()
        real(kind = dp), pointer, dimension(:) :: tmp_yin_src_fld5  => null()
        real(kind = dp), pointer, dimension(:) :: tmp_yang_src_fld1 => null()
        real(kind = dp), pointer, dimension(:) :: tmp_yang_src_fld2 => null()
        real(kind = dp), pointer, dimension(:) :: tmp_yang_src_fld3 => null()
        real(kind = dp), pointer, dimension(:) :: tmp_yang_src_fld4 => null()
        real(kind = dp), pointer, dimension(:) :: tmp_yang_src_fld5 => null()
        real(kind=8), dimension(:)  , pointer :: area_data => null()
        real(kind=8), allocatable, dimension(:,:) :: glo_tmask 

        logical :: exist_file  
        integer(kind=4),save :: fid, vid(20), dimid(10), ncstat, nrec_heat_glb
        character(64) :: msg

        curr_method = "prepare_nemo_fields_from_yy_agcm_grid"
        store_time_seconds = cpl_elapsed_time_secs
        
        ! Loop over all coupler to ocean variables, producing the desired field
        !   on the ocean grid and placing it in storage
        do i = 1, n_cpl2ocn

            !~~~~~~~~~~~~~~~~~~
            ! Set the default paramenters 
            !~~~~~~~~~~~~~~~~~~
            ! this will effectively disable the dynamicMask
            src_dynmask_local=HUGE(src_dynmask_local) 
            dst_dynmask_local=HUGE(dst_dynmask_local) 

            correct_negative_to_zero = .false.
            make_default_remap=.true.

            nemo_output_name = trim(cpl2ocn_name(i))
            !~~~~~~~~~~~~~~~~~~
            ! Get input fields
            !~~~~~~~~~~~~~~~~~~
            select case ( nemo_output_name )
                case("O_OTaux1") ! x-component of wind stress over ocean
                    yin_src_info_varname  = "UFSO_atm_yin"
                    yang_src_info_varname = "UFSO_atm_yang"
                    yin_src_field_name    = "-UFSO_atm_yin"
                    yang_src_field_name   = "-UFSO_atm_yang"

                    rec_size = store_readRecord(name = "UFSO_atm_yin", gid = atm_gid, fdata = yin_src_field, &
                                                    idx=-1 )
                    rec_size = store_readRecord(name = "UFSO_atm_yang", gid = atm_gid, fdata = yang_src_field, &
                                                    idx=-1 )

                    ! apply negative sign to yin/yang fields
                    yin_src_field  = -1*yin_src_field
                    yang_src_field = -1*yang_src_field

                case("O_OTauy1") ! y-component of wind stress over ocean
                    yin_src_info_varname  = "VFSO_atm_yin"
                    yang_src_info_varname = "VFSO_atm_yang"
                    yin_src_field_name    = "-VFSO_atm_yin"
                    yang_src_field_name   = "-VFSO_atm_yang"

                    rec_size = store_readRecord(name = "VFSO_atm_yin", gid = atm_gid, fdata = yin_src_field, &
                                                    idx=-1 )
                    rec_size = store_readRecord(name = "VFSO_atm_yang", gid = atm_gid, fdata = yang_src_field, &
                                                    idx=-1 )

                    ! apply negative sign to yin/yang fields
                    yin_src_field  = -1*yin_src_field
                    yang_src_field = -1*yang_src_field

                case("O_ITaux1") ! x-component of wind stress over ice
                    yin_src_info_varname  = "UFSI_atm_yin"
                    yang_src_info_varname = "UFSI_atm_yang"
                    yin_src_field_name    = "-UFSI_atm_yin"
                    yang_src_field_name   = "-UFSI_atm_yang"

                    rec_size = store_readRecord(name = "UFSI_atm_yin", gid = atm_gid, fdata = yin_src_field, &
                                                    idx=-1 )
                    rec_size = store_readRecord(name = "UFSI_atm_yang", gid = atm_gid, fdata = yang_src_field, &
                                                    idx=-1 )

                    ! apply negative sign to yin/yang fields
                    yin_src_field  = -1*yin_src_field
                    yang_src_field = -1*yang_src_field

                case("O_ITauy1") ! y-component of wind stress over ice
                    yin_src_info_varname  = "VFSI_atm_yin"
                    yang_src_info_varname = "VFSI_atm_yang"
                    yin_src_field_name    = "-VFSI_atm_yin"
                    yang_src_field_name   = "-VFSI_atm_yang"

                    rec_size = store_readRecord(name = "VFSI_atm_yin", gid = atm_gid, fdata = yin_src_field, &
                                                    idx=-1 )
                    rec_size = store_readRecord(name = "VFSI_atm_yang", gid = atm_gid, fdata = yang_src_field, &
                                                    idx=-1 )

                    ! apply negative sign to yin/yang fields
                    yin_src_field  = -1*yin_src_field
                    yang_src_field = -1*yang_src_field

                case("O_QsrIce") ! solar heat flux over ice
                    yin_src_info_varname  = "FSGI_atm_yin"
                    yang_src_info_varname = "FSGI_atm_yang"
                    yin_src_field_name    = yin_src_info_varname
                    yang_src_field_name   = yang_src_info_varname

                    rec_size = store_readRecord(name = "FSGI_atm_yin", gid = atm_gid, fdata = yin_src_field, &
                                                    idx=-1 )
                    rec_size = store_readRecord(name = "FSGI_atm_yang", gid = atm_gid, fdata = yang_src_field, &
                                                    idx=-1 )

                case("O_QsrMix") ! mixed solar heat flux over ocean and ice
                    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
                    ! REVISIT THE USE OF SICN_atm here, the comments and use in the spectral
                    !   prepare_nemo* routine seem to be contradictory. We might want to get
                    !   the value from the PREVIOUS time step
                    !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
                    yin_src_info_varname  = "FSGO_atm_yin"
                    yang_src_info_varname = "FSGO_atm_yang"
                    yin_src_field_name    = "(1-SICN_atm)*FSGO_atm + SICN_atm*FSGI_atm (YIN)"
                    yang_src_field_name   = "(1-SICN_atm)*FSGO_atm + SICN_atm*FSGI_atm (YANG)"

                    ! YIN INPUTS
                    rec_size = store_readRecord(name = "FSGO_atm_yin", gid = atm_gid, fdata = tmp_yin_src_fld1, &
                                                    idx=-1 )
                    rec_size = store_readRecord(name = "FSGI_atm_yin", gid = atm_gid, fdata = tmp_yin_src_fld2, &
                                                    idx=-1 )
                    rec_size = store_readRecord(name = "SICN_atm_yin", gid = ocn_gid, fdata = tmp_yin_src_fld3, idx=-1)

                    ! YANG INPUTS
                    rec_size = store_readRecord(name = "FSGO_atm_yang", gid = atm_gid, fdata = tmp_yang_src_fld1, &
                                                    idx=-1 )
                    rec_size = store_readRecord(name = "FSGI_atm_yang", gid = atm_gid, fdata = tmp_yang_src_fld2, &
                                                    idx=-1 )
                    rec_size = store_readRecord(name = "SICN_atm_yang", gid = ocn_gid, fdata = tmp_yang_src_fld3, idx=-1)

                    ! Allocate space for actual inputs and then calculate them
                    allocate(yin_src_field(size(tmp_yin_src_fld1)), yang_src_field(size(tmp_yang_src_fld1)))

                    !               over ocean                            over ice
                    yin_src_field =  (1 - tmp_yin_src_fld3)*tmp_yin_src_fld1   + tmp_yin_src_fld3*tmp_yin_src_fld2
                    yang_src_field = (1 - tmp_yang_src_fld3)*tmp_yang_src_fld1 + tmp_yang_src_fld3*tmp_yang_src_fld2

                case("O_QnsIce") ! non-solar heat flux over ice
                    yin_src_info_varname  = "BEGI_atm_yin"
                    yang_src_info_varname = "BEGI_atm_yang"
                    yin_src_field_name    = "BEGI_atm_yin - FSGI_atm_yin"
                    yang_src_field_name   = "BEGI_atm_yang - FSGI_atm_yang"

                    ! YIN INPUTS
                    rec_size = store_readRecord(name = "BEGI_atm_yin", gid = atm_gid, fdata = tmp_yin_src_fld1, &
                                                    idx=-1 )
                    rec_size = store_readRecord(name = "FSGI_atm_yin", gid = atm_gid, fdata = tmp_yin_src_fld2, &
                                                    idx=-1 )

                    ! YANG INPUTS
                    rec_size = store_readRecord(name = "BEGI_atm_yang", gid = atm_gid, fdata = tmp_yang_src_fld1, &
                                                    idx=-1 )
                    rec_size = store_readRecord(name = "FSGI_atm_yang", gid = atm_gid, fdata = tmp_yang_src_fld2, &
                                                    idx=-1 )

                    allocate(yin_src_field(size(tmp_yin_src_fld1)), yang_src_field(size(tmp_yang_src_fld1)))
                    yin_src_field = tmp_yin_src_fld1 - tmp_yin_src_fld2
                    yang_src_field = tmp_yang_src_fld1 - tmp_yang_src_fld2

                case("O_QnsMix") ! mixed non-solar heat flux over ocean and ice
                    ! REVISIT THE USE OF SICN_atm HERE - DO WE WANT THE PREVIOUS TIME STEP (see comments in
                    !   spectral prepare_nemo* fields
                    yin_src_info_varname  = "FSGO_atm_yin"
                    yang_src_info_varname = "FSGO_atm_yang"
                    yin_src_field_name    = "(1-SICN_atm)*(BEGO_atm-FSGO_atm) + SICN_atm*(BEGI_atm-FSGI_atm) (YIN)"
                    yang_src_field_name   = "(1-SICN_atm)*(BEGO_atm-FSGO_atm) + SICN_atm*(BEGI_atm-FSGI_atm) (YANG)"

                    ! YIN INPUTS
                    rec_size = store_readRecord(name = "FSGO_atm_yin", gid = atm_gid, fdata = tmp_yin_src_fld1, &
                                                    idx=-1 )
                    rec_size = store_readRecord(name = "BEGO_atm_yin", gid = atm_gid, fdata = tmp_yin_src_fld2, &
                                                    idx=-1 )
                    rec_size = store_readRecord(name = "FSGI_atm_yin", gid = atm_gid, fdata = tmp_yin_src_fld3, &
                                                    idx=-1 )
                    rec_size = store_readRecord(name = "BEGI_atm_yin", gid = atm_gid, fdata = tmp_yin_src_fld4, &
                                                    idx=-1 )
                    rec_size = store_readRecord(name = "SICN_atm_yin", gid = ocn_gid, fdata = tmp_yin_src_fld5, idx=-1)

                    ! YANG INPUTS
                    rec_size = store_readRecord(name = "FSGO_atm_yang", gid = atm_gid, fdata = tmp_yang_src_fld1, &
                                                    idx=-1 )
                    rec_size = store_readRecord(name = "BEGO_atm_yang", gid = atm_gid, fdata = tmp_yang_src_fld2, &
                                                    idx=-1 )
                    rec_size = store_readRecord(name = "FSGI_atm_yang", gid = atm_gid, fdata = tmp_yang_src_fld3, &
                                                    idx=-1 )
                    rec_size = store_readRecord(name = "BEGI_atm_yang", gid = atm_gid, fdata = tmp_yang_src_fld4, &
                                                    idx=-1 )
                    rec_size = store_readRecord(name = "SICN_atm_yang", gid = ocn_gid, fdata = tmp_yang_src_fld5, idx=-1)

                    allocate(yin_src_field(size(tmp_yin_src_fld1)), yang_src_field(size(tmp_yang_src_fld1)))
                    yin_src_field = (1 - tmp_yin_src_fld5)*(tmp_yin_src_fld2 - tmp_yin_src_fld1) +&   ! over ocean
                                    tmp_yin_src_fld5*(tmp_yin_src_fld4 - tmp_yin_src_fld3)            ! over ice

                    yang_src_field = (1 - tmp_yang_src_fld5)*(tmp_yang_src_fld2 - tmp_yang_src_fld1) +& ! over ocean
                                    tmp_yang_src_fld5*(tmp_yang_src_fld4 - tmp_yang_src_fld3)           ! over ice

                case("OTotRain") ! total liquid precip over ocean (rain)
                    yin_src_info_varname  = "RAIN_atm_yin"
                    yang_src_info_varname = "RAIN_atm_yang"
                    yin_src_field_name    = yin_src_info_varname
                    yang_src_field_name   = yang_src_info_varname
                    correct_negative_to_zero = .true.

                    rec_size = store_readRecord(name = "RAIN_atm_yin", gid = atm_gid, fdata = yin_src_field, &
                                                    idx=-1 )
                    rec_size = store_readRecord(name = "RAIN_atm_yang", gid = atm_gid, fdata = yang_src_field, &
                                                    idx=-1 )

                case("OTotSnow") ! solid precip over ocean (snow)
                    yin_src_info_varname  = "SNOW_atm_yin"
                    yang_src_info_varname = "SNOW_atm_yang"
                    yin_src_field_name    = yin_src_info_varname
                    yang_src_field_name   = yang_src_info_varname
                    correct_negative_to_zero = .true.

                    rec_size = store_readRecord(name = "SNOW_atm_yin", gid = atm_gid, fdata = yin_src_field, &
                                                    idx=-1 )
                    rec_size = store_readRecord(name = "SNOW_atm_yang", gid = atm_gid, fdata = yang_src_field, &
                                                    idx=-1 )

                case("OTotEvap") ! total evaporation over ocean
                    ! REVISIT THE USE OF SICN HERE - DO WE WANT THE PREVIOUS TIMESTEP (see comments in spectral prepare nemo
                    !   routine)
                    yin_src_info_varname  = "RAIN_atm_yin"
                    yang_src_info_varname = "RAIN_atm_yang"
                    yin_src_field_name    = "RAIN_atm+SNOW_atm - (BWGI_atm*SICN_atm + BWGO_atm*(1-SICN_atm)) (YIN)"
                    yang_src_field_name   = "RAIN_atm+SNOW_atm - (BWGI_atm*SICN_atm + BWGO_atm*(1-SICN_atm)) (YANG)"

                    ! YIN INPUTS
                    rec_size = store_readRecord(name = "RAIN_atm_yin", gid = atm_gid, fdata = tmp_yin_src_fld1, &
                                                    idx=-1 )
                    rec_size = store_readRecord(name = "SNOW_atm_yin", gid = atm_gid, fdata = tmp_yin_src_fld2, &
                                                    idx=-1 )
                    rec_size = store_readRecord(name = "BWGO_atm_yin", gid = atm_gid, fdata = tmp_yin_src_fld3, &
                                                    idx=-1 )
                    rec_size = store_readRecord(name = "BWGI_atm_yin", gid = atm_gid, fdata = tmp_yin_src_fld4, &
                                                    idx=-1 )
                    rec_size = store_readRecord(name = "SICN_atm_yin", gid = ocn_gid, fdata = tmp_yin_src_fld5, idx=-1)

                    ! YANG INPUTS
                    rec_size = store_readRecord(name = "RAIN_atm_yang", gid = atm_gid, fdata = tmp_yang_src_fld1, &
                                                    idx=-1 )
                    rec_size = store_readRecord(name = "SNOW_atm_yang", gid = atm_gid, fdata = tmp_yang_src_fld2, &
                                                    idx=-1 )
                    rec_size = store_readRecord(name = "BWGO_atm_yang", gid = atm_gid, fdata = tmp_yang_src_fld3, &
                                                    idx=-1 )
                    rec_size = store_readRecord(name = "BWGI_atm_yang", gid = atm_gid, fdata = tmp_yang_src_fld4, &
                                                    idx=-1 )
                    rec_size = store_readRecord(name = "SICN_atm_yang", gid = ocn_gid, fdata = tmp_yang_src_fld5, idx=-1)

                    allocate(yin_src_field(size(tmp_yin_src_fld1)), yang_src_field(size(tmp_yang_src_fld1)))
                    yin_src_field = tmp_yin_src_fld1 + tmp_yin_src_fld2 - &
                                    (tmp_yin_src_fld4*tmp_yin_src_fld5 + tmp_yin_src_fld3*(1-tmp_yin_src_fld5))

                    yang_src_field = tmp_yang_src_fld1 + tmp_yang_src_fld2 - &
                                    (tmp_yang_src_fld4*tmp_yang_src_fld5 + tmp_yang_src_fld3*(1-tmp_yang_src_fld5))

                case("OIceEvap") ! solid evaporation over ice (sublimation)
                    yin_src_info_varname  = "BWGI_atm_yin"
                    yang_src_info_varname = "BWGI_atm_yang"
                    yin_src_field_name    = "RAIN_atm_yin + SNOW_atm_yin - BWGI_atm_yin"
                    yang_src_field_name   = "RAIN_atm_yang + SNOW_atm_yang - BWGI_atm_yang"

                    ! YIN INPUTS
                    rec_size = store_readRecord(name = "RAIN_atm_yin", gid = atm_gid, fdata = tmp_yin_src_fld1, &
                                                    idx=-1 )
                    rec_size = store_readRecord(name = "SNOW_atm_yin", gid = atm_gid, fdata = tmp_yin_src_fld2, &
                                                    idx=-1 )
                    rec_size = store_readRecord(name = "BWGI_atm_yin", gid = atm_gid, fdata = tmp_yin_src_fld3, &
                                                    idx=-1 )
                    rec_size = store_readRecord(name = "SICN_atm_yin", gid = ocn_gid, fdata = tmp_yin_src_fld4, idx=-1)

                    ! YANG INPUTS
                    rec_size = store_readRecord(name = "RAIN_atm_yang", gid = atm_gid, fdata = tmp_yang_src_fld1, &
                                                    idx=-1 )
                    rec_size = store_readRecord(name = "SNOW_atm_yang", gid = atm_gid, fdata = tmp_yang_src_fld2, &
                                                    idx=-1 )
                    rec_size = store_readRecord(name = "BWGI_atm_yang", gid = atm_gid, fdata = tmp_yang_src_fld3, &
                                                    idx=-1 )
                    rec_size = store_readRecord(name = "SICN_atm_yang", gid = ocn_gid, fdata = tmp_yang_src_fld4, idx=-1)

                    allocate(yin_src_field(size(tmp_yin_src_fld1)), yang_src_field(size(tmp_yang_src_fld1)))
                    yin_src_field = tmp_yin_src_fld1 + tmp_yin_src_fld2 - tmp_yin_src_fld3
                    yang_src_field = tmp_yang_src_fld1 + tmp_yang_src_fld2 - tmp_yang_src_fld3

                    ! set to 0 where there is no ice
                    where ( tmp_yin_src_fld4 < 1.0E-10 )
                        yin_src_field = 0.0_8
                    end where
                    where ( tmp_yang_src_fld4 < 1.0E-10 )
                        yang_src_field = 0.0_8
                    end where

                case("O_Wind10") ! 10 meter wind speed over ocean
                    yin_src_info_varname  = "SWMX_atm_yin"
                    yang_src_info_varname = "SWMX_atm_yang"
                    yin_src_field_name    = yin_src_info_varname
                    yang_src_field_name   = yang_src_info_varname

                    rec_size = store_readRecord(name = "SWMX_atm_yin", gid = atm_gid, fdata = yin_src_field , &
                                                    idx=-1 )
                    rec_size = store_readRecord(name = "SWMX_atm_yang", gid = atm_gid, fdata = yang_src_field, &
                                                    idx=-1 )

                case("O_dQnsdT") ! non_solar sensitivity to temp over sea ice
                    yin_src_info_varname  = "SLIM_atm_yin"
                    yang_src_info_varname = "SLIM_atm_yang"
                    yin_src_field_name    = yin_src_info_varname
                    yang_src_field_name   = yang_src_info_varname

                    rec_size = store_readRecord(name = "SLIM_atm_yin", gid = atm_gid, fdata = yin_src_field, &
                                                    idx=-1 )
                    rec_size = store_readRecord(name = "SLIM_atm_yang", gid = atm_gid, fdata = yang_src_field, &
                                                    idx=-1 )
                    ! Set the dynamic mask for O_dQnsdT
                    src_dynmask_local= 0.0_8
                    dst_dynmask_local= 0.0_8

                case("O_Runoff") ! runoff into ocean
                    if ( cpl_river_route ) then
                      ! prevent the default atm -> ocn remap after this case block
                      make_default_remap=.false. 
                      correct_negative_to_zero = .true.
                      
                      ! remap atm runoff to river grid and run routing scheme
                      call route_rivers_and_remap(correct_neg2zero = correct_negative_to_zero, &
                                                  store_time_seconds = store_time_seconds, &
                                                  nemo_field = nemo_target_field)

                      ! runoff spreading
                      call run_runoff_spreading(nemo_target_field = nemo_target_field)

                      ! store the result after spreading
                      gid = filter_group_ID(nemo_output_name, atm_gid)
                      call store_AppendRecord(nemo_output_name, gid, nemo_target_field, create = .true., verbosity=cpl_verbosity)

                      ! write the rivers history file, cpl_history_riv.nc
                      call write_rivers_history()
                    else
                      ! ZERO OUT THE VALUES
                      !   GEM does not have an internal routing routine
                      yin_src_info_varname  = "RAIN_atm_yin"  ! for now just use rain field for info on the regrid
                      yang_src_info_varname = "RAIN_atm_yang"
                      yin_src_field_name    = "zero"
                      yang_src_field_name   = "zero"
  
                      allocate(yin_src_field(nlon_a_with_olap*nlat_a), yang_src_field(nlon_a_with_olap*nlat_a)) 
                      yin_src_field(:)  = 0
                      yang_src_field(:) = 0
                    endif

                case("O_AtmCO2") ! co2 concentration (from atm)
                    yin_src_info_varname  = "CO2_atm_yin"
                    yang_src_info_varname = "CO2_atm_yang"
                    yin_src_field_name    = "co2_mmr2ppm*CO2_atm_yin"
                    yang_src_field_name   = "co2_mmr2ppm*CO2_atm_yang"

                    rec_size = store_readRecord(name = "CO2_atm_yin", gid = atm_gid, fdata = yin_src_field, &
                                                    idx=-1 )
                    rec_size = store_readRecord(name = "CO2_atm_yang", gid = atm_gid, fdata = yang_src_field, &
                                                    idx=-1 )

                    ! convert to ppm
                    yin_src_field  = co2_mmr2ppm*yin_src_field
                    yang_src_field = co2_mmr2ppm*yang_src_field

                case("O_MSLP")   ! mean sea level pressure
                    yin_src_info_varname  = "PMSL_atm_yin"
                    yang_src_info_varname = "PMSL_atm_yang"
                    yin_src_field_name    = "PMSL_atm_yin multiply by 100."
                    yang_src_field_name   = "PMSL_atm_yang multiply by 100."

                    rec_size = store_readRecord(name = "PMSL_atm_yin", gid = atm_gid, fdata = yin_src_field, &
                                                    idx=-1 )
                    rec_size = store_readRecord(name = "PMSL_atm_yang", gid = atm_gid, fdata = yang_src_field, &
                                                    idx=-1 )

                    ! convert from hPa to Pa
                    yin_src_field  = yin_src_field*100.
                    yang_src_field = yang_src_field*100.

                case default
                    write(stderr,*) curr_method, ": Unknown field name --> ", trim(cpl2ocn_name(i)), " <--"
                    flush(stderr)
                    call err_exit(curr_method, -99)
            end select

            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            ! Regrid and put into storage
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            ! NOTE: we currently copy the use of filter_group_ID from the spectral system..
            !   but work should be done to assess the need
            if (make_default_remap ) then
              call local_yinyang2monogrid(yin_src_info_var  = yin_src_info_varname,       &
                                          yin_src_fld_name  = yin_src_field_name,         &
                                          yin_src_fld       = yin_src_field,              &
                                          yang_src_info_var = yang_src_info_varname,      &
                                          yang_src_fld_name = yang_src_field_name,        &
                                          yang_src_fld      = yang_src_field,             &
                                          mono_fld          = nemo_target_field,          &
                                          mono_fld_size     = size_ocn_grid,              &
                                          mono_fld_name     = nemo_output_name,           &
                                          correct_neg2zero  = correct_negative_to_zero,   &
                                          yyg_crctn_type    = trim(yyg_correction_type),  &
                                          src_dynmask_value = src_dynmask_local, &
                                          dst_dynmask_value = dst_dynmask_local)
              gid = filter_group_ID(nemo_output_name, atm_gid)
              call store_AppendRecord(nemo_output_name, gid, nemo_target_field, create = .true., verbosity=cpl_verbosity)
            endif


            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            ! Clean up var specific fields
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            if ( associated(yin_src_field) )        deallocate(yin_src_field)
            if ( associated(yang_src_field) )       deallocate(yang_src_field)
            if ( associated(nemo_target_field) )    deallocate(nemo_target_field)
            if ( associated(tmp_target_field1) )    deallocate(tmp_target_field1)
            if ( associated(tmp_target_field2) )    deallocate(tmp_target_field2)
            if ( associated(tmp_target_field3) )    deallocate(tmp_target_field3)
            if ( associated(tmp_yin_src_fld1) )     deallocate(tmp_yin_src_fld1)
            if ( associated(tmp_yin_src_fld2) )     deallocate(tmp_yin_src_fld2)
            if ( associated(tmp_yin_src_fld3) )     deallocate(tmp_yin_src_fld3)
            if ( associated(tmp_yin_src_fld4) )     deallocate(tmp_yin_src_fld4)
            if ( associated(tmp_yin_src_fld5) )     deallocate(tmp_yin_src_fld5)
            if ( associated(tmp_yang_src_fld1) )    deallocate(tmp_yang_src_fld1)
            if ( associated(tmp_yang_src_fld2) )    deallocate(tmp_yang_src_fld2)
            if ( associated(tmp_yang_src_fld3) )    deallocate(tmp_yang_src_fld3)
            if ( associated(tmp_yang_src_fld4) )    deallocate(tmp_yang_src_fld4)
            if ( associated(tmp_yang_src_fld5) )    deallocate(tmp_yang_src_fld5)
        end do

        ! calculate the integral of the fields associated with the head budget
        !
        if (write_heat_budgets) then
          ! ATM and OCN constant
          allocate(tmp_yang_src_fld1(atm_nlon*atm_nlat) ,tmp_yin_src_fld1(atm_nlon*atm_nlat))
          tmp_yang_src_fld1 = reshape( atm_panel_weights_yang * atm_cell_areas_yang * (1 - atm_fland_yang),(/ atm_nlon*atm_nlat/))
          tmp_yin_src_fld1  = reshape( atm_panel_weights_yin  * atm_cell_areas_yin  * (1 - atm_fland_yin) ,(/ atm_nlon*atm_nlat/))
          value_YY_glb = sum( tmp_yang_src_fld1 + tmp_yin_src_fld1 ) * 1e-15

          allocate( tmp_target_field1(nemo_jpiglo*nemo_jpjglo) )
          allocate( glo_tmask(nemo_jpiglo,nemo_jpjglo) )
          glo_tmask=nemo_tmask
          if (olap_o.ne.0.) then !overlap column present, remove them from the global integral
             glo_tmask(int(olap_o/2),:)=0.
             glo_tmask(nlon_o+olap_o,:)=0.
          endif
          tmp_target_field1  = reshape (nemo_e1t * nemo_e2t * glo_tmask, (/nemo_jpiglo*nemo_jpjglo/))
          value_ORCA_glb = sum( tmp_target_field1 )

          ! Create the file and have the variables definition
          inquire(file =  "cpl_heat_budget.nc", exist = exist_file)
          if (.not.exist_file) then

            ncstat = nf90_create("cpl_heat_budget.nc", ior(NF90_NETCDF4,NF90_CLOBBER), fid)
            ncstat = nf90_def_dim(fid, "time", NF90_UNLIMITED, dimid(0))
            ncstat = nf90_def_var(fid, "time", NF90_INT, (/ dimid(0) /), vid(1) )
            write(msg,'(a, i4.4, a, i2.2, a, i2.2)'),"seconds since ",sim_start_year,"-",sim_start_month,"-",sim_start_day
            ncstat = nf90_put_att( fid, vid(1), "units", trim(msg))
             ! atm 
            ncstat = nf90_def_var(fid, "Area_YY_glb", NF90_DOUBLE, vid(2) )
            ncstat = nf90_put_att( fid, vid(2), "units", "1e15 m²")
            ncstat = nf90_def_var(fid, "BEGO_glb", NF90_DOUBLE, (/ dimid(0) /), vid(3) )
            ncstat = nf90_put_att( fid, vid(3), "long_name", "Total heat flux over ocean")
            ncstat = nf90_put_att( fid, vid(3), "units", "PW")
            ncstat = nf90_def_var(fid, "BEGI_glb", NF90_DOUBLE, (/ dimid(0) /), vid(4) )
            ncstat = nf90_put_att( fid, vid(4), "long_name", "Total heat flux over Sea Ice")
            ncstat = nf90_put_att( fid, vid(4), "units", "PW")
            ncstat = nf90_def_var(fid, "FSGO_glb", NF90_DOUBLE, (/ dimid(0) /), vid(5) )
            ncstat = nf90_put_att( fid, vid(5), "long_name", "Solar Flux Over Ocean")
            ncstat = nf90_put_att( fid, vid(5), "units", "PW")
            ncstat = nf90_def_var(fid, "FGSI_glb", NF90_DOUBLE, (/ dimid(0) /), vid(6) )
            ncstat = nf90_put_att( fid, vid(6), "long_name", "Solar Flux Over Sea Ice")
            ncstat = nf90_put_att( fid, vid(6), "units", "PW")
            ncstat = nf90_def_var(fid, "PCPN_melt_glb", NF90_DOUBLE, (/ dimid(0) /), vid(7) )
            ncstat = nf90_put_att( fid, vid(7), "long_name", "Latent heat flux due to melting of snow")
            ncstat = nf90_put_att( fid, vid(7), "units", "PW")
             !
             ! ocn
            ncstat = nf90_def_var(fid, "Area_ORCA_glb", NF90_DOUBLE, vid(8) )
            ncstat = nf90_put_att( fid, vid(8), "units", "1e15 m²")
            ncstat = nf90_def_var(fid, "O_QnsMix_glb", NF90_DOUBLE, (/ dimid(0) /), vid(9) )
            ncstat = nf90_put_att( fid, vid(9), "long_name", "Non-Solar Heat Flux Over Ocean and Ice")
            ncstat = nf90_put_att( fid, vid(9), "units", "PW")
            ncstat = nf90_def_var(fid, "O_QnsIce_glb", NF90_DOUBLE, (/ dimid(0) /), vid(10) )
            ncstat = nf90_put_att( fid, vid(10), "long_name", "Non-Solar Heat Flux Over Ice")
            ncstat = nf90_put_att( fid, vid(10), "units", "PW")
            ncstat = nf90_def_var(fid, "O_QsrMix_glb", NF90_DOUBLE, (/ dimid(0) /), vid(11) )
            ncstat = nf90_put_att( fid, vid(11), "long_name", "Solar Heat Flux Over Ocean and Ice")
            ncstat = nf90_put_att( fid, vid(11), "units", "PW")
            ncstat = nf90_def_var(fid, "O_QsrIce_glb", NF90_DOUBLE, (/ dimid(0) /), vid(12) )
            ncstat = nf90_put_att( fid, vid(12), "long_name", "Solar Heat Flux Over Ice")
            ncstat = nf90_put_att( fid, vid(12), "units", "PW")
            ncstat = nf90_def_var(fid, "O_QmeltPCPN_glb", NF90_DOUBLE, (/ dimid(0) /), vid(13) )
            ncstat = nf90_put_att( fid, vid(13), "long_name", "Latent heat flux due to melting of snow")
            ncstat = nf90_put_att( fid, vid(13), "units", "PW")
            ncstat = nf90_def_var(fid, "hc_corr_glb", NF90_DOUBLE, (/ dimid(0) /), vid(14) )
            ncstat = nf90_put_att( fid, vid(14), "long_name", "Heat Flux correction due to Heat Content of the water mass fluxes")
            ncstat = nf90_put_att( fid, vid(14), "units", "PW")
            ncstat = nf90_enddef(fid)
            ncstat = nf90_put_var(fid, vid(2), value_YY_glb)
            ncstat = nf90_put_var(fid, vid(8), value_YY_glb)


            ncstat = nf90_close(fid)
            nrec_heat_glb=0
          endif

          nrec_heat_glb = nrec_heat_glb+1
          ncstat = nf90_open("cpl_heat_budget.nc", NF90_WRITE, fid)
          ! remove cpl_time_step_secs/2 to have the time axis in the middle of the time step
          ncstat = nf90_put_var(fid, vid(1), cpl_elapsed_time_secs-int(cpl_time_step_secs/2), start=(/nrec_heat_glb/))
          ! atm ( panel_weights * area * ( 1 - fland ) )
          rec_size = store_readRecord(name = "SICN_atm_yang", gid = ocn_gid, fdata = tmp_yang_src_fld2, idx=-1 )
          rec_size = store_readRecord(name = "SICN_atm_yin" , gid = ocn_gid, fdata = tmp_yin_src_fld2,  idx=-1 )
          ! BEGO
          rec_size = store_readRecord(name = "BEGO_atm_yang", gid = atm_gid, fdata = tmp_yang_src_fld3, idx=-1 )
          rec_size = store_readRecord(name = "BEGO_atm_yin" , gid = atm_gid, fdata = tmp_yin_src_fld3,  idx=-1 )
          value_YY_glb = sum(tmp_yang_src_fld3 * ( 1 - tmp_yang_src_fld2 ) * tmp_yang_src_fld1 + &
                          tmp_yin_src_fld3  * ( 1 - tmp_yin_src_fld2 )  * tmp_yin_src_fld1 ) * 1e-15
          ncstat = nf90_put_var(fid, vid(3), value_YY_glb, start=(/nrec_heat_glb/))
          ! BEGI
          rec_size = store_readRecord(name = "BEGI_atm_yang", gid = atm_gid, fdata = tmp_yang_src_fld3, idx=-1 )
          rec_size = store_readRecord(name = "BEGI_atm_yin" , gid = atm_gid, fdata = tmp_yin_src_fld3,  idx=-1 )
          value_YY_glb = sum(tmp_yang_src_fld3 * tmp_yang_src_fld2 * tmp_yang_src_fld1 + &
                          tmp_yin_src_fld3  * tmp_yin_src_fld2 * tmp_yin_src_fld1 ) * 1e-15
          ncstat = nf90_put_var(fid, vid(4), value_YY_glb, start=(/nrec_heat_glb/))
          ! FSGO
          rec_size = store_readRecord(name = "FSGO_atm_yang", gid = atm_gid, fdata = tmp_yang_src_fld3, idx=-1 )
          rec_size = store_readRecord(name = "FSGO_atm_yin" , gid = atm_gid, fdata = tmp_yin_src_fld3,  idx=-1 )
          value_YY_glb = sum(tmp_yang_src_fld3 * ( 1 - tmp_yang_src_fld2 ) * tmp_yang_src_fld1 + &
                          tmp_yin_src_fld3  * ( 1 - tmp_yin_src_fld2 )  * tmp_yin_src_fld1 ) * 1e-15
          ncstat = nf90_put_var(fid, vid(5), value_YY_glb, start=(/nrec_heat_glb/))
          ! FSGI
          rec_size = store_readRecord(name = "FSGI_atm_yang", gid = atm_gid, fdata = tmp_yang_src_fld3, idx=-1 )
          rec_size = store_readRecord(name = "FSGI_atm_yin" , gid = atm_gid, fdata = tmp_yin_src_fld3,  idx=-1 )
          value_YY_glb = sum(tmp_yang_src_fld3 * tmp_yang_src_fld2 * tmp_yang_src_fld1 + &
                          tmp_yin_src_fld3  * tmp_yin_src_fld2 * tmp_yin_src_fld1 ) * 1e-15
          ncstat = nf90_put_var(fid, vid(6), value_YY_glb, start=(/nrec_heat_glb/))
          ! melt(PCPN)
          rec_size = store_readRecord(name = "SNOW_atm_yang", gid = atm_gid, fdata = tmp_yang_src_fld3, idx=-1 )
          rec_size = store_readRecord(name = "SNOW_atm_yin" , gid = atm_gid, fdata = tmp_yin_src_fld3,  idx=-1 )
          value_YY_glb = sum(tmp_yang_src_fld3 * ( 1 - tmp_yang_src_fld2 ) * tmp_yang_src_fld1 + &
                          tmp_yin_src_fld3  * ( 1 - tmp_yin_src_fld2 )  * tmp_yin_src_fld1 ) * 1e-15 * Lfub
          ncstat = nf90_put_var(fid, vid(7), value_YY_glb, start=(/nrec_heat_glb/))
          ! ocn
          rec_size = store_readRecord("OIceFrc", ocn_gid, tmp_target_field2, idx=-1)
          ! O_QnsMix * nemo_tmask * ( nemo_e1t * nemo_e2t )
          rec_size = store_readRecord("O_QnsMix", atm_gid, tmp_target_field3, idx=-1)
          value_ORCA_glb = sum( tmp_target_field1 * tmp_target_field3) * 1e-15
          ncstat = nf90_put_var(fid, vid(9), value_ORCA_glb, start=(/nrec_heat_glb/))
          rec_size = store_readRecord("O_QnsIce", atm_gid, tmp_target_field3, idx=-1)
          value_ORCA_glb = sum( tmp_target_field1 * tmp_target_field2 * tmp_target_field3) * 1e-15
          ncstat = nf90_put_var(fid, vid(10), value_ORCA_glb, start=(/nrec_heat_glb/))
          rec_size = store_readRecord("O_QsrMix", atm_gid, tmp_target_field3, idx=-1)
          value_ORCA_glb = sum( tmp_target_field1 * tmp_target_field3) * 1e-15
          ncstat = nf90_put_var(fid, vid(11), value_ORCA_glb, start=(/nrec_heat_glb/))
          rec_size = store_readRecord("O_QsrIce", atm_gid, tmp_target_field3, idx=-1)
          value_ORCA_glb = sum( tmp_target_field1 * tmp_target_field2 * tmp_target_field3) * 1e-15
          ncstat = nf90_put_var(fid, vid(12), value_ORCA_glb, start=(/nrec_heat_glb/))
          rec_size = store_readRecord("OTotSnow", atm_gid, tmp_target_field3, idx=-1)
          value_ORCA_glb = sum( tmp_target_field1 * (1-tmp_target_field2) * tmp_target_field3) * 1e-15 * Lfub
          ncstat = nf90_put_var(fid, vid(13), value_ORCA_glb, start=(/nrec_heat_glb/))
          !
          ncstat = nf90_close(fid)

          if ( associated(tmp_yin_src_fld1) )     deallocate(tmp_yin_src_fld1)
          if ( associated(tmp_yin_src_fld2) )     deallocate(tmp_yin_src_fld2)
          if ( associated(tmp_yin_src_fld3) )     deallocate(tmp_yin_src_fld3)
          if ( associated(tmp_yang_src_fld1) )    deallocate(tmp_yang_src_fld1)
          if ( associated(tmp_yang_src_fld2) )    deallocate(tmp_yang_src_fld2)
          if ( associated(tmp_yang_src_fld3) )    deallocate(tmp_yang_src_fld3)
          if ( associated(tmp_target_field1) ) deallocate(tmp_target_field1)
          if ( associated(tmp_target_field2) ) deallocate(tmp_target_field2)
          if ( associated(tmp_target_field3) ) deallocate(tmp_target_field3)
          if ( associated(area_data) ) deallocate(area_data)
          if ( allocated(glo_tmask) ) deallocate(glo_tmask)


        endif



        ! Calculate the budget of the heat content of [E-P-R] to add it to O_Qnsmix 
        ! to compensate the heat fluxes of (-)[E-P-R] added in NEMO.
        ! This is done after the loop over cpl2ocn_name(idx1) because few different fields are needed. 
        if (balance_hc_watermass) then

            ! heat content of snow 
            rec_size = store_readRecord("OTotSnow", atm_gid, tmp_target_field1, idx=-1)
            rec_size = store_readRecord("O_TepIce", ocn_gid, tmp_target_field3, idx=-1)
            if ( associated(nemo_target_field) ) deallocate(nemo_target_field)
            allocate( nemo_target_field(nemo_jpiglo*nemo_jpjglo) )
            nemo_target_field = rcp*min(0.,tmp_target_field3 - 273.15_8) * (-tmp_target_field1)

            ! Global heat - Runoff
            rec_size = store_readRecord("O_SSTSST", ocn_gid, tmp_target_field3, idx=-1)
            rec_size = store_readRecord("O_Runoff", atm_gid, tmp_target_field1, idx=-1)
            nemo_target_field = nemo_target_field + rcp*max(0.,tmp_target_field3 - 273.15_8) * (-tmp_target_field1)
        
            ! heat content of water
            rec_size = store_readRecord("OTotEvap", atm_gid, tmp_target_field1, idx=-1)
            rec_size = store_readRecord("OTotRain", atm_gid, tmp_target_field2, idx=-1)
            nemo_target_field = nemo_target_field + rcp*max(0.,tmp_target_field3 - 273.15_8) * (tmp_target_field1-tmp_target_field2)

            ! calculate the global integral 
            if ( associated(area_data) ) deallocate(area_data)
            if ( allocated(glo_tmask) ) deallocate(glo_tmask)
            allocate( area_data(nemo_jpiglo*nemo_jpjglo) )
            allocate( glo_tmask(nemo_jpiglo,nemo_jpjglo) )
            glo_tmask=nemo_tmask
            if (olap_o.ne.0.) then !overlap column present, remove them from the global integral
               glo_tmask(int(olap_o/2),:)=0.
               glo_tmask(nlon_o+olap_o,:)=0.
            endif
            area_data  = reshape (nemo_e1t * nemo_e2t * glo_tmask, (/nemo_jpiglo*nemo_jpjglo/))
            hc_global_sum = sum(area_data*nemo_target_field)

            ! Calculate temperature change, Delta t, such that increasing Rain/snow by Delta t
            ! and decreasing Evap by Delta t would cause zero heat fluxes due to E-P-R.
            tmp_target_field1=tmp_target_field1+tmp_target_field2 ! Evap+Rain
            rec_size = store_readRecord("OTotSnow", atm_gid, tmp_target_field2, idx=-1)
            tmp_target_field1=tmp_target_field1+tmp_target_field2 ! Evap+Rain+Snow
            hc_global_deltat = 0. 
            if (sum(area_data*tmp_target_field1) .ne. 0.) hc_global_deltat = (hc_global_sum / rcp) / sum(area_data*tmp_target_field1)

            ! Change O_QnsMix by the heat of Rain at +Delta t and Evap at -Delta t,
            ! so Rain enters SST + Delta t and Evap removes at SST - Delta t.
            rec_size = store_readRecord("O_QnsMix", atm_gid, tmp_target_field3, idx=-1)
            nemo_target_field = tmp_target_field3 + ( hc_global_deltat * rcp * tmp_target_field1 )

            if ( verbose > 0 ) then
                write(6,'(a,3(a,g18.8),g18.8)') curr_method,': hc_global_sum =', hc_global_sum/sum(area_data),   &
                                              & 'hc_global_deltat=',hc_global_deltat,                            &
                                              & ' ,qns_global_sum[org/corr] =',sum(area_data*tmp_target_field3)/sum(area_data),      &
                                              & sum(area_data*nemo_target_field)/sum(area_data)
                flush(6)
            endif
      
            if (write_heat_budgets) then
              ncstat = nf90_open("cpl_heat_budget.nc", NF90_WRITE, fid)
              ncstat = nf90_put_var(fid, vid(14), sum(area_data*nemo_target_field - area_data*tmp_target_field3)  * 1e-15, start=(/nrec_heat_glb/))
              ncstat = nf90_close(fid)
            endif
            !Store O_QnsMix again (Pop last record to not have double the data )
            call store_PopRecord('O_QnsMix', atm_gid)
            call store_AppendRecord('O_QnsMix', atm_gid, nemo_target_field, verbosity=cpl_verbosity)

            !Correct O_QnsIce using OIceFrc (Snow only)
            rec_size = store_readRecord("O_QnsIce", atm_gid, tmp_target_field3, idx=-1)
            ! Correction on Snow only
            rec_size = store_readRecord("OTotSnow", atm_gid, tmp_target_field1, idx=-1)
            ! Using  OIceFrc for partially covered grid cell 
            rec_size = store_readRecord("OIceFrc", ocn_gid, tmp_target_field2, idx=-1)
            nemo_target_field = tmp_target_field3 + ( hc_global_deltat * rcp * tmp_target_field1 ) * tmp_target_field2
            call store_PopRecord('O_QnsIce', atm_gid)
            call store_AppendRecord('O_QnsIce', atm_gid, nemo_target_field, verbosity=cpl_verbosity)
            if ( verbose > 0 ) then
                write(6,'(a,a,g18.8,g18.8)') curr_method, &
                                              & ': qns_ice_sum[org/corr] =',sum(area_data*tmp_target_field3 * tmp_target_field2) &
                                              & /sum(area_data * tmp_target_field2),      &
                                              & sum(area_data*nemo_target_field * tmp_target_field2) & 
                                              & /sum(area_data * tmp_target_field2)
                call flush(6)
            endif
            !--- Clean up
            if ( associated(tmp_target_field1) ) deallocate(tmp_target_field1)
            if ( associated(tmp_target_field2) ) deallocate(tmp_target_field2)
            if ( associated(tmp_target_field3) ) deallocate(tmp_target_field3)
            if ( associated(nemo_target_field) ) deallocate(nemo_target_field)
            if ( associated(area_data) ) deallocate(area_data)
            if ( allocated(glo_tmask) ) deallocate(glo_tmask)
        endif

        !~~~~~~~~~
        ! CLEAN UP
        !~~~~~~~~~
        deallocate(curr_method)

        contains
            subroutine local_yinyang2monogrid(yin_src_info_var, yin_src_fld_name, yin_src_fld,    &
                                              yang_src_info_var, yang_src_fld_name, yang_src_fld, &
                                              mono_fld, mono_fld_size, mono_fld_name,              &
                                              correct_neg2zero, yyg_crctn_type,                   &
                                              src_dynmask_value,dst_dynmask_value )
                !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
                ! Regrid source yin/yang fields onto a mono grid (e.g., ocean, river) via:
                !
                !   1. preprocessing the fields according to the yyg correction method
                !
                !   2. regrid the preprocessed fields:
                !       yin  -> mono_yin
                !       yang -> mono_yang
                !
                !   3. sum the mono_* fields to fully populate global mono field
                !       mono_global = mono_yin + mono_yang
                !
                !   4. apply correction to global field to account to potential double
                !       counting along the yyg seam, where the correction is derived
                !       according to the yyg correction method
                !
                !   5. (if desired) correct negative values to 0
                !
                !   TODO:
                !       - try to avoid allocations
                !
                !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

                implicit none

                ! INPUTS
                character(*),                  intent(in) :: yin_src_info_var, yang_src_info_var ! used to get grid information
                character(*),                  intent(in) :: yin_src_fld_name, yang_src_fld_name ! set ESMF field name
                character(*),                  intent(in) :: mono_fld_name
                character(*),                  intent(in) :: yyg_crctn_type
                logical,                       intent(in) :: correct_neg2zero
                integer(kind=4),               intent(in) :: mono_fld_size
                real(kind = dp), dimension(1:(atm_nlon*atm_nlat)), intent(in) :: yin_src_fld, yang_src_fld  ! source values on yin/yang grids
                real(kind=8), intent(in) , optional :: src_dynmask_value,dst_dynmask_value 

                ! OUTPUTS
                real(kind = dp), pointer, dimension(:), intent(out) :: mono_fld

                ! LOCAL
                type(cpl_vinfo_t) :: mono_dest_var_info
                character(:), allocatable :: crctn_varname
                integer                                :: atm_fld_size
                real(kind = dp), pointer, dimension(:) :: mono_yin_contribution
                real(kind = dp), pointer, dimension(:) :: mono_yang_contribution
                real(kind = dp), pointer, dimension(:) :: seam_correction
                real(kind = dp), dimension(1:(atm_nlon*atm_nlat)) :: preprocd_yin_fld
                real(kind = dp), dimension(1:(atm_nlon*atm_nlat)) :: preprocd_yang_fld
                real(kind=8) src_dynmask_local,dst_dynmask_local

                !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
                ! Get the optional dynamic mask 
                !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

                if (present(src_dynmask_value)) then
                    src_dynmask_local=src_dynmask_value
                else
                    ! dynamic mask feature is disable if src_dynmask_value is not present in src_data
                    src_dynmask_local=HUGE(src_dynmask_local) 
                endif

                if (present(dst_dynmask_value)) then
                    dst_dynmask_local=dst_dynmask_value
                else
                    ! dynamic mask feature is disable if dst_dynmask_value is not present in dst_data
                    dst_dynmask_local=HUGE(dst_dynmask_local) 
                endif

                !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
                ! Make sure we have a valid configuration
                !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
                if ( olap_a /= 0 ) then
                    write(stderr,*) "local_yinyang2monogrid: Yin-Yang -> Orca grid currently doesn't support olap_a /= 0!"
                    flush(stderr)
                    call err_exit("local_yinyang2monogrid",-1)
                end if

                !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
                ! Get the destination regrid information
                !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
                mono_dest_var_info = find_cpl_vinfo(name = trim(mono_fld_name))
                atm_fld_size  = atm_nlon*atm_nlat ! needs to be updated if olap /= 0

                !~~~~~~~~~~~~~~~~~~~
                ! Preprocess fields
                !~~~~~~~~~~~~~~~~~~~
                call preprocess_yyg_fields( inp_yin_fld = yin_src_fld, inp_yang_fld = yang_src_fld, &
                                            pp_yin_fld = preprocd_yin_fld, pp_yang_fld = preprocd_yang_fld, &
                                            arr_size = atm_fld_size, yyg_crctn_type = yyg_crctn_type)

                !~~~~~~~~~~~~~~~~~~~~
                ! Regrid Yin -> Orca
                !~~~~~~~~~~~~~~~~~~~~
                call regrid_Field(src_name      = yin_src_info_var, &
                                  src_data      = preprocd_yin_fld, &
                                  src_fld_name  = yin_src_fld_name, &
                                  dst_name      = mono_fld_name, &
                                  dst_data      = mono_yin_contribution, &
                                  method        = mono_dest_var_info%regrid%method, &
                                  norm_type     = mono_dest_var_info%regrid%norm_opt, &
                                  use_src_mask  = mono_dest_var_info%regrid%use_src_mask, &
                                  use_dst_mask  = mono_dest_var_info%regrid%use_dst_mask, &
                                  missing_value = 0.0_8, & 
                                  src_dynmask_value=src_dynmask_local, &
                                  dst_dynmask_value=dst_dynmask_local, &
                                  verbosity = cpl_verbosity)

                !~~~~~~~~~~~~~~~~~~~~~
                ! Regrid Yang -> Orca
                !~~~~~~~~~~~~~~~~~~~~~
                call regrid_Field(src_name      = yang_src_info_var, &
                                  src_data      = preprocd_yang_fld, &
                                  src_fld_name  = yang_src_fld_name, &
                                  dst_name      = mono_fld_name, &
                                  dst_data      = mono_yang_contribution, &
                                  method        = mono_dest_var_info%regrid%method, &
                                  norm_type     = mono_dest_var_info%regrid%norm_opt, &
                                  use_src_mask  = mono_dest_var_info%regrid%use_src_mask, &
                                  use_dst_mask  = mono_dest_var_info%regrid%use_dst_mask, &
                                  missing_value = 0.0_8, & 
                                  src_dynmask_value=src_dynmask_local, &
                                  dst_dynmask_value=dst_dynmask_local, &
                                  verbosity = cpl_verbosity)

                !~~~~~~~~~~~~~~~~~~~~~~~
                ! Get/derive correction
                !~~~~~~~~~~~~~~~~~~~~~~~
                call get_yyg_seam_correction(dst_var_info   = mono_dest_var_info, &
                                             yin_src_var    = yin_src_info_var, &
                                             yang_src_var   = yang_src_info_var, &
                                             dst_size       = mono_fld_size, &
                                             atm_size       = atm_fld_size, &
                                             correction     = seam_correction, &
                                             yyg_crctn_type = yyg_crctn_type)

                !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
                ! Sum Yin/Yang contributions and apply correction to smooth out seam
                !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
                allocate(mono_fld(mono_fld_size)) ! try to avoid allocating this
                mono_fld = ( mono_yin_contribution + mono_yang_contribution ) / seam_correction

                !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
                ! Correct negative values to zero
                !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
                if ( correct_neg2zero ) then
                    where (mono_fld < 0) mono_fld = 0
                end if

                !~~~~~~~~~~
                ! Clean up
                !~~~~~~~~~~
                deallocate(mono_yin_contribution)
                deallocate(mono_yang_contribution)
                deallocate(seam_correction)
            end subroutine local_yinyang2monogrid

            subroutine preprocess_yyg_fields( inp_yin_fld, inp_yang_fld, pp_yin_fld, pp_yang_fld, arr_size, &
                                                yyg_crctn_type)
                use com_cpl, only: atm_panel_weights_yin_1d, atm_panel_weights_yang_1d
                implicit none

                ! INPUTS
                integer,                              intent(in) :: arr_size
                real(kind = dp), dimension(arr_size), intent(in) :: inp_yin_fld
                real(kind = dp), dimension(arr_size), intent(in) :: inp_yang_fld
                character(*),                         intent(in) :: yyg_crctn_type

                ! OUTPUTS
                real(kind = dp), dimension(arr_size), intent(out) :: pp_yin_fld
                real(kind = dp), dimension(arr_size), intent(out) :: pp_yang_fld

                ! LOCAL
                character(22) :: method
                method = "preprocess_yyg_fields"

                select case ( trim(yyg_crctn_type) )
                    case("goddard_weighting")
                        if ( size(atm_panel_weights_yin_1d)  /= arr_size .or. &
                             size(atm_panel_weights_yang_1d) /= arr_size) then
                            write(stderr,*) method, ": goddard_weighting size mismatch!"
                            write(stderr,*) "   the size of the goddard weight arrays are", size(atm_panel_weights_yin_1d),&
                                            size(atm_panel_weights_yang_1d)
                            write(stderr,*) "   but the input yin/yang fields are", arr_size
                            flush(stderr)
                            call err_exit(method,-1)
                        end if

                        ! reduce the overlaps between the yin/yang fields by mutliplying them by the goddard weights
                        pp_yin_fld  = inp_yin_fld*atm_panel_weights_yin_1d
                        pp_yang_fld = inp_yang_fld*atm_panel_weights_yang_1d
                    case("full_seam_ones")

                        ! no preprocessing necessary, as we are using the full overlap region
                        pp_yin_fld  = inp_yin_fld
                        pp_yang_fld = inp_yang_fld

                    case default
                        write(stderr,*) method, ": Unsupported correction type! --> ", trim(yyg_crctn_type), " <--"
                        flush(stderr)
                        call err_exit(method,-2)
                end select
            end subroutine preprocess_yyg_fields

            subroutine get_yyg_seam_correction( dst_var_info, yin_src_var, yang_src_var, &
                                                    dst_size, atm_size, correction, yyg_crctn_type)
                !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
                ! For the given variable, get its seam correction by
                !   either pulling it from storage, or by deriving it
                !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
                use com_cpl, only: atm_panel_weights_yin_1d, atm_panel_weights_yang_1d
                implicit none

                ! INPUTS
                type(cpl_vinfo_t), intent(in) :: dst_var_info
                character(*),      intent(in) :: yin_src_var
                character(*),      intent(in) :: yang_src_var
                integer(kind=4),   intent(in) :: dst_size
                integer,           intent(in) :: atm_size
                character(*),      intent(in) :: yyg_crctn_type

                ! OUTPUT
                ! Note: we need to use a pointer here to satisfy existing interfaces :(
                real(kind = dp), pointer, dimension(:), intent(out) :: correction

                ! LOCAL
                type(cpl_vinfo_t), pointer :: crctn_var_info ! UGH.. this needs to be a pointer to satisfy interfaces (TODO: refactor out all these improper pointers)
                character(:), allocatable :: method, crctn_varname
                integer :: rec_size
                real(kind = dp), pointer, dimension(:) :: yin_crctn_contribution
                real(kind = dp), pointer, dimension(:) :: yang_crctn_contribution
                real(kind = dp), dimension(atm_size)   :: yin_crctn_src
                real(kind = dp), dimension(atm_size)   :: yang_crtcn_src
                real(kind = dp), dimension(atm_size)   :: wrk_array

                method = "get_seam_correction"
                crctn_varname  = trim(dst_var_info%name)//"_crctn"

                !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
                ! Create a correction variable in the varlist
                !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
                ! Note: this is allows us to use the built in regrid tool
                !   and get accurate print outs
                allocate(crctn_var_info)
                if ( .not. cpl_var_name_exists(name = crctn_varname) ) then
                    call copy_cpl_vinfo_t(dst_var_info, crctn_var_info)
                    crctn_var_info%name      = crctn_varname
                    crctn_var_info%ccc_name  = ""
                    crctn_var_info%long_name = ""
                    crctn_var_info%units     = ""
                    crctn_var_info%tag       = cpl_var_new_tag(100)
                    call add_cpl_var(crctn_var_info, exists = 2, verbosity=cpl_verbosity) ! abort if name exists
                end if

                !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
                ! Pull correction from storage if it exists
                !   else derive it and put into storage
                !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
                if ( store_GetIndex(crctn_varname, anygid) > 0 ) then

                    rec_size = store_readRecord(name = crctn_varname, gid = anygid, fdata = correction, idx = -1)
                    if ( rec_size /= dst_size ) then
                        write(stderr,*) method, ": size mismatch! expected", dst_size, &
                                " but got", rec_size, " when extracting correction for "//trim(dst_var_info%name)
                        flush(stderr)
                        call err_exit(method, -1)
                    end if

                else
                    write(stdout,*) method, ": deriving "//trim(crctn_varname)//" for correction method"
                    write(stdout,*) "   "//yyg_crctn_type
                    flush(stdout)

                    ! Derive correction
                    select case(yyg_crctn_type)
                        case("goddard_weighting")
                            ! Remap the goddard weights themselves to get the seam correction
                            ! --- Yin contribution
                            call regrid_Field(src_name      = "GMSK_atm_yin", &
                                              src_data      = atm_panel_weights_yin_1d, &
                                              src_fld_name  = "GMSK_atm_yang", &
                                              dst_name      = crctn_varname, &
                                              dst_data      = yin_crctn_contribution, &
                                              dst_fld_name  = crctn_varname, &
                                              method        = crctn_var_info%regrid%method, &
                                              norm_type     = crctn_var_info%regrid%norm_opt, &
                                              use_src_mask  = crctn_var_info%regrid%use_src_mask, &
                                              use_dst_mask  = crctn_var_info%regrid%use_dst_mask, &
                                              missing_value = 0.0_8, &
                                              verbosity = cpl_verbosity)

                            ! --- Yan portion
                            call regrid_Field(src_name      = "GMSK_atm_yang", &
                                              src_data      = atm_panel_weights_yang_1d, &
                                              src_fld_name  = "GMSK_atm_yang", &
                                              dst_name      = crctn_varname, &
                                              dst_data      = yang_crctn_contribution, &
                                              dst_fld_name  = crctn_varname, &
                                              method        = crctn_var_info%regrid%method, &
                                              norm_type     = crctn_var_info%regrid%norm_opt, &
                                              use_src_mask  = crctn_var_info%regrid%use_src_mask, &
                                              use_dst_mask  = crctn_var_info%regrid%use_dst_mask, &
                                              missing_value = 0.0_8, &
                                              verbosity = cpl_verbosity)
                        case("full_seam_ones")
                            ! Remap a field of ones to get the seam correction
                            !   Note that we need to use registered source vars
                            !   to satisfy the regrid_field checks... which is why we
                            !   use yin_src_var and yang_src_var
                            wrk_array(:) = 1.0_dp

                            ! --- Yin portion
                            call regrid_Field(src_name      = yin_src_var, &
                                              src_data      = wrk_array, &
                                              src_fld_name  = "ones_yin", &
                                              dst_name      = crctn_varname, &
                                              dst_data      = yin_crctn_contribution, &
                                              dst_fld_name  = crctn_varname, &
                                              method        = crctn_var_info%regrid%method, &
                                              norm_type     = crctn_var_info%regrid%norm_opt, &
                                              use_src_mask  = crctn_var_info%regrid%use_src_mask, &
                                              use_dst_mask  = crctn_var_info%regrid%use_dst_mask, &
                                              missing_value = 0.0_8, &
                                              verbosity = cpl_verbosity)

                            ! --- Yan portion
                            call regrid_Field(src_name      = yang_src_var, &
                                              src_data      = wrk_array, &
                                              src_fld_name  = "ones_yang", &
                                              dst_name      = crctn_varname, &
                                              dst_data      = yang_crctn_contribution, &
                                              dst_fld_name  = crctn_varname, &
                                              method        = crctn_var_info%regrid%method, &
                                              norm_type     = crctn_var_info%regrid%norm_opt, &
                                              use_src_mask  = crctn_var_info%regrid%use_src_mask, &
                                              use_dst_mask  = crctn_var_info%regrid%use_dst_mask, &
                                              missing_value = 0.0_8, &
                                              verbosity = cpl_verbosity)


                        case default
                            write(stderr,*) method, ": Unsupported correction type! --> ", trim(yyg_crctn_type), " <--"
                            flush(stderr)
                            call err_exit(method, -2)
                    end select

                    allocate(correction(dst_size))
                    correction = yin_crctn_contribution + yang_crctn_contribution

                    ! Replace any zeros (resulting from masking)
                    where ( correction <= 0.0_dp ) correction = 1.0_dp

                    ! Put into storage for later usage
                    call store_AppendRecord(crctn_varname, anygid, correction, create = .true., verbosity=cpl_verbosity)
                end if

                !~~~~~~~~~
                ! Cleanup
                !~~~~~~~~~
                deallocate(method, crctn_varname)
                deallocate(crctn_var_info)
            end subroutine get_yyg_seam_correction

            subroutine route_rivers_and_remap( correct_neg2zero, store_time_seconds, nemo_field )
              !input
              logical, intent(in) :: correct_neg2zero
              integer(kind = idp), intent(in) :: store_time_seconds

              !output
              real(kind = dp), pointer, dimension(:), intent(out) :: nemo_field
              
              !local 
              real(kind = dp), pointer, dimension(:) :: tmp_yin_src_fld1  => null()
              real(kind = dp), pointer, dimension(:) :: tmp_yin_src_fld2  => null()
              real(kind = dp), pointer, dimension(:) :: tmp_yin_src_fld3  => null()
              real(kind = dp), pointer, dimension(:) :: tmp_yang_src_fld1 => null()
              real(kind = dp), pointer, dimension(:) :: tmp_yang_src_fld2 => null()
              real(kind = dp), pointer, dimension(:) :: tmp_target_field1 => null()
              real(kind = dp), pointer, dimension(:) :: tmp_target_field2 => null()
              character(80) :: yin_src_field_name     ! define name of ESMF field for logging
              character(32) :: yin_src_info_varname   ! used to access src grid information
              character(80) :: yang_src_field_name    ! define name of ESMF field for logging
              character(32) :: yang_src_info_varname  ! used to access src grid information
              character(32) :: riv_output_name
              integer :: rec_size

              ! routing routine use two fields from GEM and remap them on the rivers' grid (not the ocean)
              ! remap the first variable ROF_atm
              yin_src_info_varname  = "ROF_atm_yin"
              yang_src_info_varname = "ROF_atm_yang"
              yin_src_field_name    = yin_src_info_varname
              yang_src_field_name   = yang_src_info_varname
              rec_size = store_readRecord(name = "ROF_atm_yin", gid = atm_gid, fdata = tmp_yin_src_fld1, &
                                              idx=-1 )
              rec_size = store_readRecord(name = "ROF_atm_yang", gid = atm_gid, fdata = tmp_yang_src_fld1, &
                                              idx=-1 )
              riv_output_name="ROF"
              if ( .not. cpl_var_name_exists("ROF") ) then
                call define_cpl_var_by_name("ROF", "riv")
              endif

              ! the routing required the total runoff per unit grid cell area (NOT per unit land area)
              tmp_yang_src_fld1=tmp_yang_src_fld1*reshape(atm_fland_yang,(/ atm_nlon*atm_nlat/))
              tmp_yin_src_fld1=tmp_yin_src_fld1*reshape(atm_fland_yin,(/ atm_nlon*atm_nlat/))
              call local_yinyang2monogrid(yin_src_info_var  = yin_src_info_varname,       &
                                          yin_src_fld_name  = yin_src_field_name,         &
                                          yin_src_fld       = tmp_yin_src_fld1,           &
                                          yang_src_info_var = yang_src_info_varname,      &
                                          yang_src_fld_name = yang_src_field_name,        &
                                          yang_src_fld      = tmp_yang_src_fld1,          &
                                          mono_fld          = tmp_target_field1,         &
                                          mono_fld_size     = size_rvr_grid,              &
                                          mono_fld_name     = riv_output_name,            &
                                          correct_neg2zero  = correct_neg2zero,   &
                                          yyg_crctn_type    = trim(yyg_correction_type) )
              total_runoff = reshape(tmp_target_field1(1:size_rvr_grid), shape(total_runoff))

              ! remap the second variable ROFO_atm
              yin_src_info_varname  = "ROFO_atm_yin"
              yang_src_info_varname = "ROFO_atm_yang"
              yin_src_field_name    = yin_src_info_varname
              yang_src_field_name   = yang_src_info_varname
              rec_size = store_readRecord(name = "ROFO_atm_yin", gid = atm_gid, fdata = tmp_yin_src_fld2, &
                                              idx=-1 )
              rec_size = store_readRecord(name = "ROFO_atm_yang", gid = atm_gid, fdata = tmp_yang_src_fld2, &
                                              idx=-1 )
              riv_output_name="ROFO"
              if ( .not. cpl_var_name_exists("ROFO") ) then
                call define_cpl_var_by_name("ROFO", "riv")
              endif
              ! the routing required the overland runoff per unit grid cell area (NOT per unit land area)
              tmp_yang_src_fld2=tmp_yang_src_fld2*reshape(atm_fland_yang,(/ atm_nlon*atm_nlat/))
              tmp_yin_src_fld2=tmp_yin_src_fld2*reshape(atm_fland_yin,(/ atm_nlon*atm_nlat/))
              call local_yinyang2monogrid(yin_src_info_var  = yin_src_info_varname,       &
                                          yin_src_fld_name  = yin_src_field_name,         &
                                          yin_src_fld       = tmp_yin_src_fld2,           &
                                          yang_src_info_var = yang_src_info_varname,      &
                                          yang_src_fld_name = yang_src_field_name,        &
                                          yang_src_fld      = tmp_yang_src_fld2,          &
                                          mono_fld          = tmp_target_field2,         &
                                          mono_fld_size     = size_rvr_grid,              &
                                          mono_fld_name     = riv_output_name,            &
                                          correct_neg2zero  = correct_neg2zero,   &
                                          yyg_crctn_type    = trim(yyg_correction_type) )
              overland_runoff = reshape(tmp_target_field2(1:size_rvr_grid), shape(overland_runoff))

              ! Calculate runoff at continental edges on the river grid
              call river_routing(                fout = output_ocean_flux,  &
                                    previous_gw_store = river_state%gw_storage, &
                                    previous_sw_store = river_state%sw_storage, &
                                  previous_sw_outflow = river_state%sw_outflow, &
                                   previous_sw_inflow = river_state%sw_inflow, &
                                       previous_depth = river_state%river_depth, &
                                  previous_gw_outflow = river_state%gw_output, &
                                                  rof = total_runoff, &
                                                 rofo = overland_runoff, &
                                  ocean_fraction_mask = river_grid_flno_mask, &
                                   lake_fraction_mask = river_state%lake_frac_mask, &
                                                slope = river_state%slope, &
                                                width = river_state%width, &
                                    geodesic_distance = river_state%geodesic_distance, &
                                       flow_direction = river_state%flow_direction, &
                                             gw_delay = river_state%gw_delay, &
                                        neighbour_lat = river_state%neighbour_lat, &
                                        neighbour_lon = river_state%neighbour_lon, &
                                            cell_area = river_grid_areas, &
                                         basin_number = river_state%basin_num, &
                                        coupling_freq = cpl_atm_freq, &
                                      day_of_the_year = cpl_day_of_year)

              ! Regrid runoff at continental edges to ocean grid
              ! -- first define/get the regrid id
              call find_regrid_id(id = tmp_regrid_id, &
                                  src_grid_name = "CPL River Route Grid", &
                                  dst_grid_name = "ORCA1 T Grid", &
                                  regrid_method = "conservative", &
                                  use_src_mask  = .false., &
                                  use_dst_mask  = .true., &
                                  src_mask_values = (/0/), &
                                  dst_mask_values = (/0/), &
                                  src_grid_id = id_river_grid, &
                                  dst_grid_id = id_ocn_grid, &
                                  create = .true., &
                                  verbosity = cpl_verbosity)

              ! -- execute River Grid -> OCN
              allocate( tmp_target_field3(max(size_rvr_grid,size_ocn_grid)) )
              tmp_target_field3(:) = 0
              ! divise by the ocean_fraction_mask to now be in m² of ocean (fout is in m² of grid cell).
              where (river_grid_flno_mask.ne.0.) output_ocean_flux=output_ocean_flux/river_grid_flno_mask
              tmp_target_field3(1:size_rvr_grid) = reshape(output_ocean_flux, (/size_rvr_grid/))
              call regrid_FieldById(id_regrid = tmp_regrid_id, wrk = tmp_target_field3, &
                                      src_olap = 0, dst_olap = olap_o, missing_value = 0.0_dp, &
                                      verbosity = cpl_verbosity)

              ! Store in wrk2 to be stored below
              allocate( nemo_field(size_ocn_grid) )
              nemo_field = tmp_target_field3(1:size_ocn_grid)

              deallocate(tmp_target_field1)
              deallocate(tmp_target_field2)
              deallocate(tmp_target_field3)
              deallocate(tmp_yin_src_fld1)
              deallocate(tmp_yin_src_fld2)
              deallocate(tmp_yang_src_fld1)
              deallocate(tmp_yang_src_fld2)

            end subroutine route_rivers_and_remap

            subroutine run_runoff_spreading( nemo_target_field )
              ! take in nemo_target_field and modify in place
              real(kind = dp), pointer, dimension(:), intent(inout) :: nemo_target_field

              ! field pointers for river spreading
              real(kind=8), dimension(:,:), pointer :: rnf_in    => null()
              real(kind=8), dimension(:,:), pointer :: rnf_out   => null()
              real(kind=8), dimension(:,:), pointer :: rnf_tmask => null()
              real(kind=8), dimension(:,:), pointer :: rnf_area  => null()

              if ( size(nemo_target_field) /= nemo_jpiglo*nemo_jpjglo ) then
                write(6,*)"run_runoff_spreading: runoff_spreading grid size mismatch"
                write(6,*)"    expected size_ocn_gri = ",nemo_jpiglo*nemo_jpjglo
                write(6,*)"    found size_ocn_gri = ",size(nemo_target_field)
                call xit("run_runoff_spreading",-2)
              endif

              if ( associated(rnf_in) ) deallocate(rnf_in)
              allocate( rnf_in(nemo_jpiglo,nemo_jpjglo) )
              if ( associated(rnf_out) ) deallocate(rnf_out)
              allocate( rnf_out(nemo_jpiglo,nemo_jpjglo) )
              if ( associated(rnf_tmask) ) deallocate(rnf_tmask)
              allocate( rnf_tmask(nemo_jpiglo,nemo_jpjglo) )
              if ( associated(rnf_area) ) deallocate(rnf_area)
              allocate( rnf_area(nemo_jpiglo,nemo_jpjglo) )

              rnf_tmask = nemo_tmask
              rnf_area  = nemo_e1t * nemo_e2t

              rnf_in = reshape(nemo_target_field, (/nemo_jpiglo,nemo_jpjglo/) )
              if ( use_runoff_spreading ) then
                call runoff_spreading(rnf_in, rnf_tmask, rnf_area, rnf_out)
              else
                rnf_out = rnf_in
              endif

              nemo_target_field = reshape(rnf_out, (/nemo_jpiglo*nemo_jpjglo/) )
              deallocate (rnf_in, rnf_out, rnf_tmask, rnf_area)

            end subroutine run_runoff_spreading

            subroutine write_rivers_history()
              logical :: exist_riv_out  ! detect if cpl_history_riv file exist
              integer(kind=4),save :: fid, vid(20), dimid(10)
              integer, save :: nrec  ! RD: do we need save here? 

              ! -----------------------------------------
              ! create the riv fields in the history file and write the 1st record (zeroes)
              ! 
              inquire(file =  "cpl_history_riv.nc", exist = exist_riv_out)
              ! Create the grid and the first entry
              if (.not.exist_riv_out) then
        
                ! open the file and add dimension
                call ncdf_open(fid, "cpl_history_riv.nc", "create")
                nrec=1
                call ncdf_add_dim(fid, dimid(1), "nlon_riv", size(river_state%lons,1))
                call ncdf_add_dim(fid, dimid(2), "nlat_riv", size(river_state%lats,2))
                call ncdf_add_dim(fid, dimid(3), "time", 0 )
                !--- Define and assign longitude/latitude
                !call ncdf_add_var(fid, vid(1), "time", (/ dimid(3) /), vals=(/ cpl_elapsed_time_secs /))
                !call ncdf_add_att(fid, vid(1), "units", "seconds since 1900-01-01")
                call ncdf_add_var(fid, vid(2), "lon_riv", dimid(1:2), vals=river_state%lons)
                call ncdf_add_att(fid, vid(2), "long_name", "Riv Cell Center Longitude")
                call ncdf_add_att(fid, vid(2), "units", "degrees_east")
                call ncdf_add_var(fid, vid(3), "lat_riv", dimid(1:2), vals=river_state%lats)
                call ncdf_add_att(fid, vid(3), "long_name", "Riv Cell Center Latitude")
                call ncdf_add_att(fid, vid(3), "units", "degrees_north")
                call ncdf_add_var(fid, vid(4), "area_riv", dimid(1:2), vals=river_grid_areas)
                call ncdf_add_att(fid, vid(4), "long_name", "areas of gcm cells")
                call ncdf_add_att(fid, vid(4), "units", "m2")
                call ncdf_add_var(fid, vid(5), "ocean_fraction_mask", dimid(1:2), vals=river_grid_flno_mask)
                call ncdf_add_att(fid, vid(5), "long_name", "fraction of land")
                call ncdf_add_att(fid, vid(5), "units", "-")
                call ncdf_add_var(fid, vid(6), "lake_fraction_mask", dimid(1:2), vals=river_state%lake_frac_mask)
                call ncdf_add_att(fid, vid(6), "long_name", "fraction of land in lakes")
                call ncdf_add_att(fid, vid(6), "units", "-")

                ! put only the first record here
                call ncdf_add_var(fid, vid(7), "ROF", dimid(1:3), vals=total_runoff)
                call ncdf_add_att(fid, vid(7), "long_name", "total runoff per unit grid cell area")
                call ncdf_add_att(fid, vid(7), "units", "kg/m2.s")

                call ncdf_add_var(fid, vid(8), "ROFO", dimid(1:3), vals=overland_runoff)
                call ncdf_add_att(fid, vid(8), "long_name", "overland runoff per unit grid cell area")
                call ncdf_add_att(fid, vid(8), "units", "kg/m2.s")

                call ncdf_add_var(fid, vid(9), "FOUT", dimid(1:3), vals=output_ocean_flux)
                call ncdf_add_att(fid, vid(9), "long_name", "flux at the mouth of rivers")
                call ncdf_add_att(fid, vid(9), "units", "kg/m2.s")

                call ncdf_close(fid)
              endif
              if ( write_history_river.and.nrec.gt.1) then
                ! -----------------------------------------
                ! save the riv fields in the history file
                ! 
                    ! Put the 2nd, 3rd, 4th,... records
                    call ncdf_open(fid, "cpl_history_riv.nc", "write")
                    !call ncdf_write_var(fid, vid(1), vals=(/cpl_elapsed_time_secs/), nt=nrec)
                    call ncdf_write_var(fid, vid(7), vals=total_runoff, nt=nrec)
                    call ncdf_write_var(fid, vid(8), vals=overland_runoff, nt=nrec)
                    call ncdf_write_var(fid, vid(9), vals=output_ocean_flux, nt=nrec)
                    call ncdf_close(fid)
              endif
              nrec=nrec+1
            end subroutine write_rivers_history

    end subroutine prepare_nemo_fields_from_yy_agcm_grid

    subroutine prepare_yy_grid_agcm_fields_from_nemo()
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        !> @author
        !> Clint Seinen
        !
        !> Prepare AGCM fields, on the Yin-Yang grid, from nemo fields
        !
        !   Notes:
        !       - when looping over the variables, we skip
        !           yang fields, because we produce both the
        !           yin and yang fields at the same time when we
        !           key off the yin fields.
        !       - it would be good if we didn't need to rely on
        !           hard coded use of the nemo_namsbc_cpl_cldes array...
        !
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        implicit none

        ! LOCAL
        character(:), allocatable :: curr_method
        character(32) :: yin_output_name
        character(32) :: yang_output_name
        character(32) :: src_field_name   ! used to define name of ESMF field, for output reasons (can be anything)
        character(32) :: src_info_varname ! used by regrid routines to get information about source grid (must be a registered variable)
        integer :: i, j, gid, rec_size
        integer(kind = idp) :: store_time_seconds

        logical :: correct_negative_to_zero
        real(kind=8) src_dynmask_local,dst_dynmask_local

        ! field pointers
        real(kind = dp), pointer, dimension(:) :: yin_target_fld        => null()
        real(kind = dp), pointer, dimension(:) :: yang_target_fld       => null()
        real(kind = dp), pointer, dimension(:) :: nemo_src_fld          => null()
        real(kind = dp), pointer, dimension(:) :: tmp_src_fld1 => null()
        real(kind = dp), pointer, dimension(:) :: tmp_src_fld2 => null()

        curr_method = "prepare_yy_grid_agcm_fields_from_nemo"
        store_time_seconds  = cpl_elapsed_time_secs

        ! Loop over all coupler to atmosphere variables, producing fields
        !   on each grid, and putting them into storage
        do i = 1, n_cpl2atm
            if ( is_yang_field(cpl2atm_name(i)) ) then
                ! skip yang fields, as they get prepped alongside yin fields
                cycle
            end if

            correct_negative_to_zero = .false.

            ! this will effectively disable the dynamicMask
            src_dynmask_local=HUGE(src_dynmask_local) 
            dst_dynmask_local=HUGE(dst_dynmask_local) 

            !~~~~~~~~~~~~~~~~~~
            ! Get input fields
            !~~~~~~~~~~~~~~~~~~
            select case( trim(cpl2atm_name(i)) )
                case ("GT_atm_yin") ! ground temp
                    yin_output_name  = "GT_atm_yin"
                    yang_output_name = "GT_atm_yang"

                    ! Ground temp used depends on nemo's sn_snd_temp%cldes values
                    select case (trim(nemo_namsbc_cpl_cldes(1)))
                        case ("oce only", "oce and ice")
                            ! NEMO sends O_SSTSST to define temp over whole ocean cell
                            src_field_name   = "O_SSTSST"
                            src_info_varname = "O_SSTSST"
                            rec_size = store_readRecord(name = "O_SSTSST", gid = ocn_gid, fdata = nemo_src_fld, &
                                                            idx=-1 )
                        case default
                            write(stderr,*) curr_method, ": unsupported sea surface temp description! --> ", &
                                                trim(nemo_namsbc_cpl_cldes(1))," <--"
                            flush(stderr)
                            call err_exit(curr_method,-1)
                    end select

                case ("GTIO_atm_yin") ! ground temp
                    yin_output_name  = "GTIO_atm_yin"
                    yang_output_name = "GTIO_atm_yang"

                    ! Ground temp used depends on nemo's sn_snd_temp%cldes values
                    select case (trim(nemo_namsbc_cpl_cldes(1)))
                        case ( "oce and ice" )
                            ! NEMO sends O_TepIce to define temp over sea-ice cell
                            src_field_name   = "O_TepIce"
                            src_info_varname = "O_TepIce"
                            rec_size = store_readRecord(name = "O_TepIce", gid = ocn_gid, fdata = nemo_src_fld, &
                                                            idx=-1 )
                            ! Set the dynamic mask for O_dQnsdT
                            src_dynmask_local= 0.0_8
                            dst_dynmask_local= 0.0_8

                        case default
                            write(stderr,*) curr_method, ": unsupported ground temperature over sea-ice description! --> ", &
                                                trim(nemo_namsbc_cpl_cldes(1))," <--"
                            flush(stderr)
                            call err_exit(curr_method,-1)
                    end select

                case ("SIC_atm_yin") ! sea ice thickness (by mass)
                    yin_output_name  = "SIC_atm_yin"
                    yang_output_name = "SIC_atm_yang"
                    src_info_varname = "OIceTck"
                    correct_negative_to_zero = .true.

                    ! processing of the sent value depends on the sn_snd_thick%cldes values as
                    !   the agcm expects kg/m^2
                    select case ( trim(nemo_namsbc_cpl_cldes(3)) )
                        case ("weighted iwe and swe")
                            ! ice thickness is given as ice water equivalent over entire cell
                            !   i.e. (frac_ice*height_ice*ice_density) - no processing necessary
                            src_field_name = "OIceTck"
                            rec_size = store_readRecord(name = "OIceTck", gid = ocn_gid, fdata = nemo_src_fld, &
                                                            idx=-1 )
                        case default
                            write(stderr,*) curr_method, ": unsupported ice/snow thickness description! -->", &
                                                trim(nemo_namsbc_cpl_cldes(3)), " <--"
                            flush(stderr)
                            call err_exit(curr_method,-2)
                    end select

                case ("SICN_atm_yin") ! sea ice fraction
                    yin_output_name  = "SICN_atm_yin"
                    yang_output_name = "SICN_atm_yang"
                    src_info_varname = "OIceFrc"
                    src_field_name   = "OIceFrc"
                    correct_negative_to_zero = .true.
                    rec_size = store_readRecord(name = "OIceFrc", gid = ocn_gid, fdata = nemo_src_fld, &
                                                    idx=-1 )
                case ("SNO_atm_yin") ! snow thickness
                    yin_output_name  = "SNO_atm_yin"
                    yang_output_name = "SNO_atm_yang"
                    src_info_varname = "OSnwTck"
                    correct_negative_to_zero = .true.

                    ! processing of the sent value depends on the sn_snd_thick%cldes values
                    select case ( trim(nemo_namsbc_cpl_cldes(3)) )
                        case ("weighted iwe and swe")
                            ! snow thickness is given as snow water equivalent over entire cell
                            !   i.e. (frac_ice*height_snow*snow_dens) but atmosphere wants height
                            !   OVER ICE. Divide out ice frac.
                            src_field_name = "OSnwTck divby OIceFrc"
                            rec_size = store_readRecord(name = "OSnwTck", gid = ocn_gid, fdata = tmp_src_fld1, &
                                                            idx=-1 )
                            rec_size = store_readRecord(name = "OIceFrc", gid = ocn_gid, fdata = tmp_src_fld2, &
                                                            idx=-1 )
                            allocate(nemo_src_fld(rec_size))
                            do j = 1, rec_size
                                if ( tmp_src_fld2(j) > 0 ) then
                                    nemo_src_fld(j) = tmp_src_fld1(j)/tmp_src_fld2(j)
                                else
                                    nemo_src_fld(j) = 0
                                end if
                            end do
                        case default
                            write(stderr,*) curr_method, ": unsupported ice/snow thickness description! -->", &
                                                trim(nemo_namsbc_cpl_cldes(3)), " <--"
                            flush(stderr)
                            call err_exit(curr_method,-3)
                    end select

                case ("CO2flx_atm_yin") ! co2 flux
                    yin_output_name  = "CO2flx_atm_yin"
                    yang_output_name = "CO2flx_atm_yang"
                    src_info_varname = "O_CO2FLX"
                    src_field_name   = "O_CO2FLX*0.044011*-1.0"
                    rec_size = store_readRecord(name = "O_CO2FLX", gid = ocn_gid, fdata = nemo_src_fld, &
                                                    idx=-1 )

                    ! convert from (mol C m-2 s-1) to (kg CO2 m-2 s-1) and change sign
                    nemo_src_fld = nemo_src_fld * 0.044011 * (-1.0)
                case default
                    write(stderr,*) curr_method, ": Unknown field name --> ", trim(cpl2atm_name(i)), " <--"
                    flush(stderr)
                    call err_exit(curr_method, -99)
            end select

            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            ! Regrid and put into storage
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            ! NOTE: we currently copy the use of filter_group_ID from the spectral system..
            !   but work should be done to assess the need
            call local_orca2yinyang(src_info_var     = src_info_varname,  &
                                    src_fld_name     = src_field_name,    &
                                    src_fld          = nemo_src_fld,      &
                                    yin_fld          = yin_target_fld,    &
                                    yin_fld_name     = yin_output_name,   &
                                    yang_fld         = yang_target_fld,   &
                                    yang_fld_name    = yang_output_name,  &
                                    correct_neg2zero = correct_negative_to_zero, & 
                                    src_dynmask_value = src_dynmask_local, &
                                    dst_dynmask_value = dst_dynmask_local)
            gid = filter_group_ID(yin_output_name, ocn_gid)
            call store_AppendRecord(yin_output_name, gid, yin_target_fld, create = .true., verbosity=cpl_verbosity)
            gid = filter_group_ID(yang_output_name, ocn_gid)
            call store_AppendRecord(yang_output_name, gid, yang_target_fld, create = .true., verbosity=cpl_verbosity)

            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            ! Clean up var specific fields
            !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
            if ( associated(yin_target_fld) )   deallocate(yin_target_fld)
            if ( associated(yang_target_fld) )  deallocate(yang_target_fld)
            if ( associated(nemo_src_fld) )     deallocate(nemo_src_fld)
            if ( associated(tmp_src_fld1) )     deallocate(tmp_src_fld1)
            if ( associated(tmp_src_fld2) )     deallocate(tmp_src_fld2)

        end do

        !~~~~~~~~~
        ! CLEAN UP
        !~~~~~~~~~
        deallocate(curr_method)

        contains
            function is_yang_field(field_name)
                ! logical function to identify a field as a yang field
                implicit none
                character(*), intent(in) :: field_name
                logical :: is_yang_field
                integer :: j
                character(:), allocatable :: yang_char_id

                yang_char_id  = "_atm_yang"
                is_yang_field = .false.
                j = 0

                ! check if the yang string is in the name
                j = index(field_name, yang_char_id)
                if ( j > 0 ) then
                    ! string was found
                    is_yang_field = .true.
                end if

                deallocate(yang_char_id)
                return
            end function is_yang_field

            subroutine local_orca2yinyang(src_info_var, src_fld_name, src_fld,            &
                                          yin_fld, yin_fld_name, yang_fld, yang_fld_name, &
                                          correct_neg2zero,                               &
                                          src_dynmask_value,dst_dynmask_value )
                implicit none

                ! INPUTS
                character(*),                  intent(in) :: src_info_var ! variable that will be used to learn about the source grid
                character(*),                  intent(in) :: src_fld_name ! name to send into regrid operations that defines the ESMF field
                real(kind = dp), dimension(:), intent(in) :: src_fld      ! source field values on orca grid
                character(*),                  intent(in) :: yin_fld_name
                character(*),                  intent(in) :: yang_fld_name
                logical,                       intent(in) :: correct_neg2zero ! if true, after regrid, change negative values to 0
                real(kind=8),       intent(in) , optional :: src_dynmask_value,dst_dynmask_value 

                ! OUTPUTS
                ! TODO: make these allocatable arrays when we can
                real(kind = dp), pointer, dimension(:), intent(out) :: yin_fld
                real(kind = dp), pointer, dimension(:), intent(out) :: yang_fld

                ! LOCAL
                type(cpl_vinfo_t) :: yin_dest_var_info
                type(cpl_vinfo_t) :: yang_dest_var_info
                real(kind=8) src_dynmask_local,dst_dynmask_local

                !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
                ! Get the optional dynamic mask 
                !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

                if (present(src_dynmask_value)) then
                    src_dynmask_local=src_dynmask_value
                else
                    ! dynamic mask feature is disable if src_dynmask_value is not present in src_data
                    src_dynmask_local=HUGE(src_dynmask_local) 
                endif

                if (present(dst_dynmask_value)) then
                    dst_dynmask_local=dst_dynmask_value
                else
                    ! dynamic mask feature is disable if dst_dynmask_value is not present in dst_data
                    dst_dynmask_local=HUGE(dst_dynmask_local) 
                endif

                !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
                ! Get destination variable information to set the regrid options
                !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
                yin_dest_var_info   = find_cpl_vinfo(name = trim(yin_fld_name))
                yang_dest_var_info  = find_cpl_vinfo(name = trim(yang_fld_name))

                !~~~~~~~~~~~~~~~~~~~~
                ! Regrid to Yin grid
                !~~~~~~~~~~~~~~~~~~~~
                call regrid_Field(src_name = src_info_var, src_data = src_fld, src_fld_name = src_fld_name, &
                                  dst_name = yin_fld_name, dst_data = yin_fld, &
                                  method        = yin_dest_var_info%regrid%method, &
                                  norm_type     = yin_dest_var_info%regrid%norm_opt, &
                                  use_src_mask  = yin_dest_var_info%regrid%use_src_mask, &
                                  use_dst_mask  = yin_dest_var_info%regrid%use_dst_mask, &
                                  missing_value = 0.0_8, & 
                                  src_dynmask_value=src_dynmask_local, &
                                  dst_dynmask_value=dst_dynmask_local, &
                                  verbosity = cpl_verbosity)

                !~~~~~~~~~~~~~~~~~~~~
                ! Regrid to Yang grid
                !~~~~~~~~~~~~~~~~~~~~
                call regrid_Field(src_name = src_info_var, src_data = src_fld, src_fld_name = src_fld_name, &
                                  dst_name = yang_fld_name, dst_data = yang_fld, &
                                  method        = yang_dest_var_info%regrid%method, &
                                  norm_type     = yang_dest_var_info%regrid%norm_opt, &
                                  use_src_mask  = yang_dest_var_info%regrid%use_src_mask, &
                                  use_dst_mask  = yang_dest_var_info%regrid%use_dst_mask, &
                                  missing_value = 0.0_8, & 
                                  src_dynmask_value=src_dynmask_local, &
                                  dst_dynmask_value=dst_dynmask_local, &
                                  verbosity = cpl_verbosity)


                ! If desired, correct negative values to 0
                if ( correct_neg2zero ) then
                    where ( yin_fld  < 0 ) yin_fld  = 0
                    where ( yang_fld < 0 ) yang_fld = 0
                end if
            end subroutine local_orca2yinyang
    end subroutine prepare_yy_grid_agcm_fields_from_nemo

    subroutine prepare_nemo_fields_from_mono_agcm_grid()
      !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
      ! Prepare fields for transfer from the coupler to NEMO from single AGCM grid
      !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
      implicit none

      !--- Local
      integer :: idx1, idx2, ix, iy, nx, ny, nwrds, gid, grid_id, verbose=1
      real(kind=8) :: avalr8, bvalr8, cvalr8, rofo_val
      real(kind=8), pointer :: wrk1(:) => null()
      real(kind=8), pointer :: wrk2(:) => null()
      real(kind=8), pointer :: wrk3(:) => null()
      real(kind=8), pointer :: wrk4(:) => null()
      real(kind=8), pointer :: wrk5(:) => null()
      real(kind=dp), dimension(:), allocatable :: work_buff
      character(64) :: src_fld_name
      integer(kind=8) :: store_time
      integer :: tmp_regrid_id
      integer :: max_buff_size

      real(kind=8), dimension(:,:), pointer :: rnf_in    => null()
      real(kind=8), dimension(:,:), pointer :: rnf_out   => null()
      real(kind=8), dimension(:,:), pointer :: rnf_tmask => null()
      real(kind=8), dimension(:,:), pointer :: rnf_area  => null()
      real(kind=8), dimension(:)  , pointer :: area_data => null()
      real(kind=8), allocatable, dimension(:,:) :: glo_tmask 
      real hc_global_sum, hc_global_deltat
      real(kind=8) ::  rcp = 3991.86795711963_8           !: ocean specific heat           [J/Kelvin/kg]

      !--- ESMF error string
      character(:), allocatable :: curr_method

      !--- Should the CICE related flux fields (OTopMlt, OBotMlt, OIceEvap, OISubMSn)
      !--- passed to NEMO be grid box mean or per unit area
      logical :: cice_flux_per_unit_area

      ! netcdf write fariable
      logical :: exist_riv_out  ! detect if cpl_history_riv file exist
      integer(kind=4),save :: fid, vid(20), dimid(10)
      integer, save :: nrec

      curr_method = "prepare_nemo_fields_from_mono_agcm_grid"

      nullify(wrk1, wrk2, wrk3, wrk4, wrk5)
      nullify(rnf_in, rnf_out, rnf_tmask, rnf_area, area_data)

      !--- This may go away in the future but keep it for the time being
      cice_flux_per_unit_area = .false.

      !--- The current time according to the coupler
      store_time = cpl_elapsed_time_secs

      !--- NOTE: In the following wrk1,2,3,4 will be reallocated by the
      !---       subroutines store_readRecord and regrid_Field (dst_name only)
      !---       on each call so it is not necessary to allocate them here

      !--- Add a storage field for each variable sent from the coupler to NEMO

      do idx1=1,n_cpl2ocn

        !--- This is the name associated with the ESMF field created in the ccc_esmf
        !--- module that will contain the source data
        src_fld_name = " "

        !--- The array wrk2 must contain the desired field on the NEMO grid
        !--- after the following case statement ends
        select case (trim(adjustl(cpl2ocn_name(idx1))))
          case ("O_OTaux1")
            !--- Atmosphere-Ocean wind stress (jpr_otx1)
            !--- Interpolated from AGCM variable OUFS_atm

            !--- Get field data from internal storage
            nwrds = store_readRecord("UFSO_atm", atm_gid, wrk1, idx=-1)
            call  ReadRecord_nemo_err("UFSO_atm", -1)

            !--- Sign change for wind stress between ocean and atm
            wrk1 = -wrk1

            !--- Interpolate this onto the OCN grid
            call local_regrid_Field("UFSO_atm", wrk1, "O_OTaux1", wrk2, src_fld_name)

          case ("O_OTauy1")
            !--- Atmosphere-Ocean wind stress (jpr_oty1)
            !--- Interpolated from AGCM variable OVFS_atm

            !--- Get field data from internal storage
            nwrds = store_readRecord("VFSO_atm", atm_gid, wrk1, idx=-1)
            call  ReadRecord_nemo_err("VFSO_atm", -1)

            !--- Sign change for wind stress between ocean and atm
            wrk1 = -wrk1

            !--- Interpolate this onto the OCN grid
            call local_regrid_Field("VFSO_atm", wrk1, "O_OTauy1", wrk2, src_fld_name)

          case ("O_OTaux2")
            !--- Atmosphere-Ocean wind stress (jpr_otx2)
            !--- Interpolated from AGCM variable OUFS_atm

            write(stderr,*) curr_method, ": Invalid wind stress field request for O_OTaux2"
            write(stderr,*)"    If this is really what you want then edit field_ops.F90"
            call xit(curr_method,-1)

            !--- Get field data from internal storage
            nwrds = store_readRecord("OUFS_atm", atm_gid, wrk1, idx=-1)
            call  ReadRecord_nemo_err("OUFS_atm", -1)

            !--- Sign change for wind stress between ocean and atm
            wrk1 = -wrk1

            !--- Interpolate this onto the OCN grid
            call local_regrid_Field("OUFS_atm", wrk1, "O_OTaux2", wrk2, src_fld_name)

          case ("O_OTauy2")
            !--- Atmosphere-Ocean wind stress (jpr_oty2)
            !--- Interpolated from AGCM variable OVFS_atm

            write(stderr,*) curr_method, ": Invalid wind stress field request for O_OTauy2"
            write(stderr,*) "    If this is really what you want then edit field_ops.F90"
            call xit(curr_method,-1)

            !--- Get field data from internal storage
            nwrds = store_readRecord("OVFS_atm", atm_gid, wrk1, idx=-1)
            call  ReadRecord_nemo_err("OVFS_atm", -1)

            !--- Sign change for wind stress between ocean and atm
            wrk1 = -wrk1

            !--- Interpolate this onto the OCN grid
            call local_regrid_Field("OVFS_atm", wrk1, "O_OTauy2", wrk2, src_fld_name)

          case ("O_ITaux1")
            !--- Atmosphere-Ice wind stress (jpr_itx1)
            !--- Interpolated from AGCM variable OUFS_atm

            !--- Get field data from internal storage
            nwrds = store_readRecord("UFSI_atm", atm_gid, wrk1, idx=-1)
            call  ReadRecord_nemo_err("UFSI_atm", -1)

            !--- Sign change for wind stress between ocean and atm
            wrk1 = -wrk1

            !--- Interpolate this onto the OCN grid
            call local_regrid_Field("UFSI_atm", wrk1, "O_ITaux1", wrk2, src_fld_name)

            if ( .false. .and. store_GetIndex("OIceFrc", ocn_gid) > 0 ) then
              !--- Get most recent sea ice fraction on the NEMO grid
              nwrds = store_readRecord("OIceFrc", ocn_gid, wrk1, idx=-1)
              call  ReadRecord_nemo_err("OIceFrc", -1)

              !--- Determine grid box mean over ice covered cells
              wrk2 = wrk1*wrk2
            endif

          case ("O_ITauy1")
            !--- Atmosphere-Ice wind stress (jpr_ity1)
            !--- Interpolated from AGCM variable OVFS_atm

            !--- Get field data from internal storage
            nwrds = store_readRecord("VFSI_atm", atm_gid, wrk1, idx=-1)
            call  ReadRecord_nemo_err("VFSI_atm", -1)

            !--- Sign change for wind stress between ocean and atm
            wrk1 = -wrk1

            !--- Interpolate this onto the OCN grid
            call local_regrid_Field("VFSI_atm", wrk1, "O_ITauy1", wrk2, src_fld_name)

            if ( .false. .and. store_GetIndex("OIceFrc", ocn_gid) > 0 ) then
              !--- Get most recent sea ice fraction on the NEMO grid
              nwrds = store_readRecord("OIceFrc", ocn_gid, wrk1, idx=-1)
              call  ReadRecord_nemo_err("OIceFrc", -1)

              !--- Determine grid box mean over ice covered cells
              wrk2 = wrk1*wrk2
            endif

          case ("O_ITaux2")
            !--- Atmosphere-Ice wind stress (jpr_itx2)
            !--- Interpolated from AGCM variable OUFS_atm

            write(stderr,*) curr_method, ": Invalid wind stress field request for O_ITaux2"
            write(stderr,*) "    If this is really what you want then edit field_ops.F90"
            call xit(curr_method,-1)

            !--- Get field data from internal storage
            nwrds = store_readRecord("OUFS_atm", atm_gid, wrk1, idx=-1)
            call  ReadRecord_nemo_err("OUFS_atm", -1)

            !--- Sign change for wind stress between ocean and atm
            wrk1 = -wrk1

            !--- Interpolate this onto the OCN grid
            call local_regrid_Field("OUFS_atm", wrk1, "O_ITaux2", wrk2, src_fld_name)

            if ( .false. .and. store_GetIndex("OIceFrc", ocn_gid) > 0 ) then
              !--- Get most recent sea ice fraction on the NEMO grid
              nwrds = store_readRecord("OIceFrc", ocn_gid, wrk1, idx=-1)
              call  ReadRecord_nemo_err("OIceFrc", -1)

              !--- Determine grid box mean over ice covered cells
              wrk2 = wrk1*wrk2
            endif

          case ("O_ITauy2")
            !--- Atmosphere-Ice wind stress (jpr_ity2)
            !--- Interpolated from AGCM variable OVFS_atm

            write(stderr,*) curr_method, ": Invalid wind stress field request for O_ITauy2"
            write(stderr,*) "    If this is really what you want then edit field_ops.F90"
            call xit(curr_method,-1)

            !--- Get field data from internal storage
            nwrds = store_readRecord("OVFS_atm", atm_gid, wrk1, idx=-1)
            call  ReadRecord_nemo_err("OVFS_atm", -1)

            !--- Sign change for wind stress between ocean and atm
            wrk1 = -wrk1

            !--- Interpolate this onto the OCN grid
            call local_regrid_Field("OVFS_atm", wrk1, "O_ITauy2", wrk2, src_fld_name)

            if ( .false. .and. store_GetIndex("OIceFrc", ocn_gid) > 0 ) then
              !--- Get most recent sea ice fraction on the NEMO grid
              nwrds = store_readRecord("OIceFrc", ocn_gid, wrk1, idx=-1)
              call  ReadRecord_nemo_err("OIceFrc", -1)

              !--- Determine grid box mean over ice covered cells
              wrk2 = wrk1*wrk2
            endif

          case ("O_QsrOce")
            !--- Solar heat flux over ocean (jpr_qsroce=13)
            !--- Interpolated from AGCM variable FSGO_atm

            !--- Get field data from internal storage
            nwrds = store_readRecord("FSGO_atm", atm_gid, wrk1, idx=-1)
            call  ReadRecord_nemo_err("FSGO_atm", -1)

            !--- Interpolate this onto the OCN grid
            call local_regrid_Field("FSGO_atm", wrk1, "O_QsrOce", wrk2, src_fld_name)

          case ("O_QsrIce")
            !--- Solar heat flux over ice (jpr_qsrice=14)
            !--- Interpolated from AGCM variable FSGI_atm

            !--- Get field data from internal storage
            nwrds = store_readRecord("FSGI_atm", atm_gid, wrk1, idx=-1)
            call  ReadRecord_nemo_err("FSGI_atm", -1)

            !--- Interpolate this onto the OCN grid
            call local_regrid_Field("FSGI_atm", wrk1, "O_QsrIce", wrk2, src_fld_name)

          case ("O_QsrMix")
            !--- Mixed Solar heat flux over ocean (jpr_qsrmix=15)
            !--- Interpolated from AGCM variable OFSG_atm

            !--- Get field data from internal storage
            !--- Solar over open water
            nwrds = store_readRecord("FSGO_atm", atm_gid, wrk1, idx=-1)
            call  ReadRecord_nemo_err("FSGO_atm", -1)
            !--- Solar over ocean ice
            nwrds = store_readRecord("FSGI_atm", atm_gid, wrk2, idx=-1)
            call  ReadRecord_nemo_err("FSGI_atm", -1)
            !--- Sea ice fraction
            !--- SICN_atm was interpolated from ocean data at the previous time step
            !--- and so is associated with ocn_gid since that was the data origin
            !--- SICN is held constant in the AGCM over its coupling interval so this
            !--- value should be consistent with FSGO and FSGI
            if ( atm_forcing_from_file ) then
                 nwrds = store_readRecord("SICN_atm", atm_gid, wrk3, idx=-1)
            else
                 nwrds = store_readRecord("SICN_atm", ocn_gid, wrk3,idx=-1)
            endif
            call  ReadRecord_nemo_err("SICN_atm", -1)

            !--- O_QsrMix = (1-SICN_atm)*FSGO_atm + SICN_atm*FSGI_atm
            wrk1 = (1.0_8-wrk3)*wrk1 + wrk3*wrk2

            !--- Interpolate this onto the OCN grid
            call local_regrid_Field("FSGO_atm", wrk1, "O_QsrMix", wrk2, src_fld_name)

          case ("O_QnsOce")
            !--- Non-Solar heat flux over ocean (jpr_qnsoce=16)
            !--- Interpolated from AGCM variables (BEGO_atm - FSGO_atm)

            !--- Get field data from internal storage
            nwrds = store_readRecord("FSGO_atm", atm_gid, wrk1, idx=-1)
            call  ReadRecord_nemo_err("FSGO_atm", -1)
            nwrds = store_readRecord("BEGO_atm", atm_gid, wrk2, idx=-1)
            call  ReadRecord_nemo_err("BEGO_atm", -1)

            src_fld_name = "BEGO_atm-FSGO_atm"

            !--- O_QnsOce = BEGO_atm - FSGO_atm
            wrk1 = wrk2 - wrk1

            !--- Interpolate this onto the OCN grid
            call local_regrid_Field("BEGO_atm", wrk1, "O_QnsOce", wrk2, src_fld_name)

          case ("O_QnsIce")
            !--- Non-Solar heat flux over ice (jpr_qnsice=17)
            !--- Interpolated from AGCM variables (BEGI_atm - FSGI_atm)

            !--- Get field data from internal storage
            nwrds = store_readRecord("FSGI_atm", atm_gid, wrk1, idx=-1)
            call  ReadRecord_nemo_err("FSGI_atm", -1)
            nwrds = store_readRecord("BEGI_atm", atm_gid, wrk2, idx=-1)
            call  ReadRecord_nemo_err("BEGI_atm", -1)

            src_fld_name = "BEGI_atm-FSGI_atm"

            !--- O_QnsIce = BEGI_atm - FSGI_atm
            wrk1 = wrk2 - wrk1

            !--- Interpolate this onto the OCN grid
            call local_regrid_Field("BEGI_atm", wrk1, "O_QnsIce", wrk2, src_fld_name)

          case ("O_QnsMix")
            !--- Mixed Non-Solar heat flux over ocean (jpr_qnsmix=18)
            !--- Interpolated from AGCM variables (BEGO_atm - OFSG_atm)

            !--- Get field data from internal storage
            nwrds = store_readRecord("FSGO_atm", atm_gid, wrk1, idx=-1)
            call  ReadRecord_nemo_err("FSGO_atm", -1)
            nwrds = store_readRecord("BEGO_atm", atm_gid, wrk2, idx=-1)
            call  ReadRecord_nemo_err("BEGO_atm", -1)

            nwrds = store_readRecord("FSGI_atm", atm_gid, wrk3, idx=-1)
            call  ReadRecord_nemo_err("FSGI_atm", -1)
            nwrds = store_readRecord("BEGI_atm", atm_gid, wrk4, idx=-1)
            call  ReadRecord_nemo_err("BEGI_atm", -1)

            !--- Sea ice fraction
            !--- SICN_atm was interpolated from ocean data at the previous time step
            !--- and so is associated with ocn_gid since that was the data origin
            !--- SICN is held constant in the AGCM over its coupling interval so this
            !--- value should be consistent with FSGO and FSGI
            if ( atm_forcing_from_file ) then
                 nwrds = store_readRecord("SICN_atm", atm_gid, wrk5, idx=-1)
            else
                 nwrds = store_readRecord("SICN_atm", ocn_gid, wrk5,idx=-1)
            endif
            call  ReadRecord_nemo_err("SICN_atm", -1)

            src_fld_name = "O_QnsMix"

            !--- O_QnsOce = BEGO_atm - FSGO_atm
            !--- O_QnsIce = BEGI_atm - FSGI_atm
            !--- O_QnsMix = (1-SICN_atm)*O_QnsOce + SICN_atm*O_QnsIce
            wrk1 = wrk2 - wrk1
            wrk3 = wrk4 - wrk3
            wrk1 = (1.0_8-wrk5)*wrk1 + wrk5*wrk3

            !--- Interpolate this onto the OCN grid
            call local_regrid_Field("FSGO_atm", wrk1, "O_QnsMix", wrk2, src_fld_name)

          case ("OTotRain")
            !--- Total liquid precipitation (jpr_rain=19)
            !--- Interpolated from AGCM variable RAIN_atm

            !--- Get field data from internal storage
            nwrds = store_readRecord("RAIN_atm", atm_gid, wrk1, idx=-1)
            call  ReadRecord_nemo_err("RAIN_atm", -1)

            !--- Interpolate this onto the OCN grid
            call local_regrid_Field("RAIN_atm", wrk1, "OTotRain", wrk2, src_fld_name)

            !--- Rain rate must be zero or positive
            !--- Interpolation can result in small negative values
            if ( any(wrk2 .lt. 0.0) ) then
              write(stdout,'(a)') &
                curr_method, ": Adjusting negative interpolated rain values."
              where ( wrk2 < 0.0 ) wrk2 = 0.0
            endif

          case ("OTotSnow")
            !--- Total solid precipitation (jpr_snow=20)
            !--- Interpolated from AGCM variable ???? SNO_atm or SNOW_atm ????

            !--- Get field data from internal storage
            nwrds = store_readRecord("SNOW_atm", atm_gid, wrk1, idx=-1)
            call  ReadRecord_nemo_err("SNOW_atm", -1)

            !--- Interpolate this onto the OCN grid
            call local_regrid_Field("SNOW_atm", wrk1, "OTotSnow", wrk2, src_fld_name)

            !--- Snow rate must be zero or positive
            !--- Interpolation can result in small negative values
            if ( any(wrk2 .lt. 0.0) ) then
              write(stdout,'(a)') &
                curr_method, ": Adjusting negative interpolated snow values."
              where ( wrk2 < 0.0 ) wrk2 = 0.0
            endif

          case ("OTotEvap")
            !--- Total evaporation (jpr_tevp=21)
            !--- Interpolated from AGCM variables (RAIN+SNOW-BWGO-BWGI)

            !--- Get field data from internal storage
            nwrds = store_readRecord("RAIN_atm", atm_gid, wrk1, idx=-1)
            call  ReadRecord_nemo_err("RAIN_atm", -1)
            nwrds = store_readRecord("SNOW_atm", atm_gid, wrk2, idx=-1)
            call  ReadRecord_nemo_err("SNOW_atm", -1)
            nwrds = store_readRecord("BWGO_atm", atm_gid, wrk3, idx=-1)
            call  ReadRecord_nemo_err("BWGO_atm", -1)
            nwrds = store_readRecord("BWGI_atm", atm_gid, wrk4, idx=-1)
            call  ReadRecord_nemo_err("BWGI_atm", -1)
            if ( atm_forcing_from_file ) then
                 nwrds = store_readRecord("SICN_atm", anygid, wrk5, idx=-1)
            else
                 nwrds = store_readRecord("SICN_atm", ocn_gid, wrk5,idx=-1)
            endif
            call  ReadRecord_nemo_err("SICN_atm", -1)

            src_fld_name = "RAIN_atm+SNOW_atm-BWGO_atm-BWGI_atm"

            !--- Evaluate total evaporation on the agcm grid
            !--- O_TotEvap = RAIN_atm + SNOW_atm - ( BWGI_atm*SICN_atm + BWGO_atm*(1-SICN_atm))
            wrk3 = wrk3*(1.0_8-wrk5)   !--- BWGO_atm*(1-SICN_atm)
            wrk4 = wrk4*wrk5           !--- BWGI_atm*SICN_atm
            wrk1 = wrk1 + wrk2 - wrk3 - wrk4

            !--- Interpolate this onto the OCN grid
            call local_regrid_Field("RAIN_atm", wrk1, "OTotEvap", wrk2, src_fld_name)

          case ("OIceEvap")
            !--- Evaporation over ice (jpr_ievp=22)
            !--- Interpolated from AGCM variable (RAIN + SNOW - BWGI_atm)

            !--- Get field data from internal storage
            nwrds = store_readRecord("BWGI_atm", atm_gid, wrk1, idx=-1)
            call  ReadRecord_nemo_err("BWGI_atm", -1)
            nwrds = store_readRecord("RAIN_atm", atm_gid, wrk2, idx=-1)
            call  ReadRecord_nemo_err("RAIN_atm", -1)
            nwrds = store_readRecord("SNOW_atm", atm_gid, wrk3, idx=-1)
            call  ReadRecord_nemo_err("SNOW_atm", -1)
            if ( atm_forcing_from_file ) then
                 nwrds = store_readRecord("SICN_atm", atm_gid, wrk4, idx=-1)
            else
                 nwrds = store_readRecord("SICN_atm", ocn_gid, wrk4,idx=-1)
            endif

            !--- RAIN + SNOW - BWGI
            wrk1 = wrk2 + wrk3 - wrk1
            ! set to 0 where there is no ice
            where ( wrk4 <= 0.0_8 )
                wrk1 = 0.0_8
            end where

            !--- Interpolate this onto the OCN grid
            call local_regrid_Field("BWGI_atm", wrk1, "OIceEvap", wrk2, src_fld_name)

            if ( cice_flux_per_unit_area ) then
              if ( store_GetIndex("OIceFrc", ocn_gid) > 0 ) then
                !--- Get sea ice fraction from the previous time step on the NEMO grid
                nwrds = store_readRecord("OIceFrc", ocn_gid, wrk1, idx=-1)
                call  ReadRecord_nemo_err("OIceFrc", -1)

                !--- Multiply by ice fraction on the NEMO grid
                wrk2 = wrk1 * wrk2
              endif
            endif

          case ("OSubMPre")
            !--- Sublimation - liquid precip - solid precip  (jpr_sbpr=23)
            !--- Interpolated from AGCM variables (-BWGI_atm)

            !--- Get field data from internal storage
            nwrds = store_readRecord("BWGI_atm", atm_gid, wrk1, idx=-1)
            call  ReadRecord_nemo_err("BWGI_atm", -1)

            src_fld_name = "-BWGI_atm"

            !--- Calculate submimation minus total precip over sea ice on the agcm grid as
            !--- -BWGI_atm
            wrk1 = -wrk1

            !--- Interpolate this onto the OCN grid
            call local_regrid_Field("BWGI_atm", wrk1, "OSubMPre", wrk2, src_fld_name)

          case ("OISubMSn")
            !--- Ice freshwater budget  (jpr_semp=24)
            !--- Interpolated from AGCM variables (RAIN_atm - BWGI_atm)

            !--- Get field data from internal storage
            nwrds = store_readRecord("BWGI_atm", atm_gid, wrk1, idx=-1)
            call  ReadRecord_nemo_err("BWGI_atm", -1)
            nwrds = store_readRecord( "RAIN_atm", atm_gid, wrk2, idx=-1)
            call  ReadRecord_nemo_err("RAIN_atm", -1)

            src_fld_name = "RAIN_atm - BWGI_atm"

            !--- Calculate ice freshwater budget on the agcm grid as
            !--- RAIN_atm - BWGI_atm
            wrk1 = wrk2 - wrk1

            !--- Interpolate this onto the OCN grid
            call local_regrid_Field("BWGI_atm", wrk1, "OISubMSn", wrk2, src_fld_name)

            if ( cice_flux_per_unit_area ) then
              if ( store_GetIndex("OIceFrc", ocn_gid) > 0 ) then
                !--- Get sea ice fraction from the previous time step on the NEMO grid
                nwrds = store_readRecord("OIceFrc", ocn_gid, wrk1, idx=-1)
                call  ReadRecord_nemo_err("OIceFrc", -1)

                !--- Multiply by ice fraction on the NEMO grid
                wrk2 = wrk1 * wrk2
              endif
            endif

          case ("OOEvaMPr")
            !--- Ocean freshwater budget  (jpr_oemp=25)
            !--- Interpolated from AGCM variable -BWGO_atm

            !--- Get field data from internal storage
            nwrds = store_readRecord("BWGO_atm", atm_gid, wrk1, idx=-1)
            call  ReadRecord_nemo_err("BWGO_atm", -1)

            !--- BWGO is P-E whereas OOEvaMPr is E-P
            wrk1 = -wrk1

            !--- Interpolate this onto the OCN grid
            call local_regrid_Field("BWGO_atm", wrk1, "OOEvaMPr", wrk2, src_fld_name)

          case ("O_Wind10")
            !--- 10 meter wind (jpr_w10m=26)
            !--- Interpolated from AGCM variable SWMX_atm

            !--- Get field data from internal storage
            nwrds = store_readRecord("SWMX_atm", atm_gid, wrk1, idx=-1)
            call  ReadRecord_nemo_err("SWMX_atm", -1)

            !--- Interpolate this onto the OCN grid
            call local_regrid_Field("SWMX_atm", wrk1, "O_Wind10", wrk2, src_fld_name)

          case ("O_dQnsdT")
            !--- non-Solar sensitivity over ice (jpr_dqnsdt=27)
            !--- Interpolated from AGCM variable SLIM_atm

            !--- Get field data from internal storage
            nwrds = store_readRecord("SLIM_atm", atm_gid, wrk1, idx=-1)
            call  ReadRecord_nemo_err("SLIM_atm", -1)

            !--- Interpolate this onto the OCN grid
            call local_regrid_Field("SLIM_atm", wrk1, "O_dQnsdT", wrk2, src_fld_name, & 
                src_dynmask_value=0.0_8,dst_dynmask_value= 0.0_8 )

            if ( store_GetIndex("SLIMlw_atm", anygid) > 0 ) then
              !--- Also interpolate component terms of O_dQnsdT that are passed from the atm
              nwrds = store_readRecord("SLIMlw_atm", atm_gid, wrk1, idx=-1)
              if ( nwrds > 0 ) then
                call local_regrid_Field("SLIMlw_atm", wrk1, "O_dQlwdT", wrk3, src_fld_name, & 
                src_dynmask_value=0.0_8,dst_dynmask_value= 0.0_8 )
                gid = filter_group_ID("O_dQlwdT", atm_gid)
                call store_AppendRecord("O_dQlwdT", gid, wrk3, create=.true., verbosity=cpl_verbosity)
              endif
            endif

            if ( store_GetIndex("SLIMsh_atm", anygid) > 0 ) then
              nwrds = store_readRecord("SLIMsh_atm", atm_gid, wrk1, idx=-1)
              if ( nwrds > 0 ) then
                call local_regrid_Field("SLIMsh_atm", wrk1, "O_dQshdT", wrk3, src_fld_name, &
                src_dynmask_value=0.0_8,dst_dynmask_value= 0.0_8 )
                gid = filter_group_ID("O_dQshdT", atm_gid)
                call store_AppendRecord("O_dQshdT", gid, wrk3, create=.true., verbosity=cpl_verbosity)
              endif
            endif

            if ( store_GetIndex("SLIMlh_atm", anygid) > 0 ) then
              nwrds = store_readRecord("SLIMlh_atm", atm_gid, wrk1, idx=-1)
              if ( nwrds > 0 ) then
                call local_regrid_Field("SLIMlh_atm", wrk1, "O_dQlhdT", wrk3, src_fld_name, & 
                src_dynmask_value=0.0_8,dst_dynmask_value= 0.0_8 )
                gid = filter_group_ID("O_dQlhdT", atm_gid)
                call store_AppendRecord("O_dQlhdT", gid, wrk3, create=.true., verbosity=cpl_verbosity)
              endif
            endif

            !--- Also interpolate Sea Ice Temperature as known by the agcm, if present
            if ( store_GetIndex("GTICE_atm", anygid) > 0 ) then
              nwrds = store_readRecord("GTICE_atm", atm_gid, wrk1, idx=-1)
              if ( nwrds > 0 ) then
                if ( atm_forcing_from_file ) then
                  nwrds = store_readRecord("SICN_atm", anygid, wrk3, idx=-1)
                else
                  nwrds = store_readRecord("SICN_atm", ocn_gid, wrk3, idx=-1)
                endif
                if ( nwrds > 0 ) then
                  if ( .not. cpl_var_name_exists("GTICE_ocn") ) then
                    call define_cpl_var_by_name("GTICE_ocn", "ocn")
                  endif
                  !--- wrk1 = GTICE_atm * SICN_atm
                  wrk1 = wrk1*wrk3
                  call local_regrid_Field("GTICE_atm", wrk1, "GTICE_ocn", wrk4, src_fld_name)
                  !--- wrk3 = SICN_atm
                  call local_regrid_Field("GTICE_atm", wrk3, "GTICE_ocn", wrk5, src_fld_name)
                  where (wrk5 >  0.0) wrk4 = wrk4/wrk5
                  where (wrk5 <= 0.0) wrk4 = 0.0_8
                  gid = filter_group_ID("GTICE_ocn", atm_gid)
                  call store_AppendRecord("GTICE_ocn", gid, wrk4, create=.true., verbosity=cpl_verbosity)
                endif
              endif
            endif

            if ( bulk_in_cpl ) then
              !--- Evaluate O_dQnsdT using a bulk formulation
              !--- Overwrite wrk2 with the value from bulk_dqnsdt
              write(stdout,*) curr_method, ": Using bulk formulation for O_dQnsdT"
              flush(stdout)
              call bulk_dqnsdt(wrk2, wrk3, wrk4, wrk5)

              if ( .not. cpl_var_name_exists("bulk_dQnsdT") ) then
                call define_cpl_var_by_name("bulk_dQnsdT", "ocn")
              endif
              gid = filter_group_ID("bulk_dQnsdT", atm_gid)
              call store_AppendRecord("bulk_dQnsdT", gid, wrk2, create=.true., verbosity=cpl_verbosity)

              if ( .not. cpl_var_name_exists("bulk_dQlhdT") ) then
                call define_cpl_var_by_name("bulk_dQlhdT", "ocn")
              endif
              gid = filter_group_ID("bulk_dQlhdT", atm_gid)
              call store_AppendRecord("bulk_dQlhdT", gid, wrk3, create=.true., verbosity=cpl_verbosity)

              if ( .not. cpl_var_name_exists("bulk_dQlwdT") ) then
                call define_cpl_var_by_name("bulk_dQlwdT", "ocn")
              endif
              gid = filter_group_ID("bulk_dQlwdT", atm_gid)
              call store_AppendRecord("bulk_dQlwdT", gid, wrk4, create=.true., verbosity=cpl_verbosity)

              if ( .not. cpl_var_name_exists("bulk_dQshdT") ) then
                call define_cpl_var_by_name("bulk_dQshdT", "ocn")
              endif
              gid = filter_group_ID("bulk_dQshdT", atm_gid)
              call store_AppendRecord("bulk_dQshdT", gid, wrk5, create=.true., verbosity=cpl_verbosity)
            endif

          case ("O_Runoff")
            !--- Runoff (jpr_rnf=28)

            if ( cpl_river_route ) then
                ! Create buffer space (used to hold input/output from regrid ops)
                max_buff_size = max(size_atm_grid, size_ocn_grid, size_rvr_grid)
                if ( allocated(work_buff) ) then
                    if ( size(work_buff) < max_buff_size ) then
                        deallocate(work_buff)
                        allocate(work_buff(max_buff_size))
                    endif
                else
                    allocate(work_buff(max_buff_size))
                endif

                ! -----------------------------------------
                ! create the riv fields in the history file and write the 1st record (from restart)
                ! 
                inquire(file =  "cpl_history_riv.nc", exist = exist_riv_out)
                ! Create the grid and the first entry
                if (.not.exist_riv_out) then
                
                  ! open the file and add dimension
                  call ncdf_open(fid, "cpl_history_riv.nc", "create")
                  call ncdf_add_dim(fid, dimid(1), "nlon_riv", size(river_state%lons,1))
                  call ncdf_add_dim(fid, dimid(2), "nlat_riv", size(river_state%lats,2))
                  call ncdf_add_dim(fid, dimid(3), "time", 0 )
                  !--- Define and assign longitude/latitude
                  call ncdf_add_var(fid, vid(1), "lon_riv", dimid(1:2), vals=river_state%lons)
                  call ncdf_add_att(fid, vid(1), "long_name", "Riv Cell Center Longitude")
                  call ncdf_add_att(fid, vid(1), "units", "degrees_east")
                  call ncdf_add_var(fid, vid(2), "lat_riv", dimid(1:2), vals=river_state%lats)
                  call ncdf_add_att(fid, vid(2), "long_name", "Riv Cell Center Latitude")
                  call ncdf_add_att(fid, vid(2), "units", "degrees_north")
                  call ncdf_add_var(fid, vid(3), "area_riv", dimid(1:2), vals=river_grid_areas)
                  call ncdf_add_att(fid, vid(3), "long_name", "areas of gcm cells")
                  call ncdf_add_att(fid, vid(3), "units", "m2")
                  call ncdf_add_var(fid, vid(4), "ocean_fraction_mask", dimid(1:2), vals=river_grid_flno_mask)
                  call ncdf_add_att(fid, vid(4), "long_name", "fraction of land")
                  call ncdf_add_att(fid, vid(4), "units", "-")
                  call ncdf_add_var(fid, vid(5), "lake_fraction_mask", dimid(1:2), vals=river_state%lake_frac_mask)
                  call ncdf_add_att(fid, vid(5), "long_name", "fraction of land in lakes")
                  call ncdf_add_att(fid, vid(5), "units", "-")

                  ! put only the first record here
                  call ncdf_add_var(fid, vid(6), "ROF", dimid(1:3), vals=total_runoff)
                  call ncdf_add_att(fid, vid(6), "long_name", "total runoff per unit grid cell area")
                  call ncdf_add_att(fid, vid(6), "units", "kg/m2.s")

                  call ncdf_add_var(fid, vid(7), "ROFO", dimid(1:3), vals=overland_runoff)
                  call ncdf_add_att(fid, vid(7), "long_name", "overland runoff per unit grid cell area")
                  call ncdf_add_att(fid, vid(7), "units", "kg/m2.s")

                  call ncdf_add_var(fid, vid(8), "FOUT", dimid(1:3), vals=output_ocean_flux)
                  call ncdf_add_att(fid, vid(8), "long_name", "flux at the mouth of rivers")
                  call ncdf_add_att(fid, vid(8), "units", "kg/m2.s")

                  call ncdf_close(fid)
                  nrec=1
                endif


                ! Regrid agcm runoff values to river routing grid
                ! -- get arrays of runoff over land
                nwrds = store_readRecord("ROFO_atm", atm_gid, wrk1, idx=-1)
                call ReadRecord_nemo_err("ROFO_atm", -1)
                nwrds = store_readRecord("ROF_atm", atm_gid, wrk3, idx=-1)
                call ReadRecord_nemo_err("ROF_atm", -1)

                ! -- first define/get the regrid id
                call find_regrid_id(id = tmp_regrid_id, &
                                    src_grid_name = "AGCM Grid", &
                                    dst_grid_name = "CPL_River_Route_Grid", &
                                    regrid_method = "conservative", &
                                    use_src_mask = .false., &
                                    use_dst_mask = .false., &
                                    src_mask_values = (/0/), &
                                    dst_mask_values = (/1/), &
                                    src_grid_id = id_atm_grid, &
                                    dst_grid_id = id_river_grid, &
                                    create = .true., &
                                    verbosity = cpl_verbosity)

                ! -- execute AGCM -> River Grid
                ! -- -- total runoff
                work_buff(:) = 0.
                ! the routing required the total runoff per unit grid cell area (NOT per unit land area)
                work_buff(1:size_atm_grid) = wrk3(1:size_atm_grid)*atm_fland(1:size_atm_grid)
                call regrid_FieldById(id_regrid = tmp_regrid_id, wrk = work_buff, &
                                       src_olap = 1, dst_olap = 0, missing_value = 0.0_dp, &
                                       verbosity = cpl_verbosity)
                total_runoff = reshape(work_buff(1:size_rvr_grid), shape(total_runoff))

                ! -- -- overland runoff
                work_buff(:) = 0.
                ! the routing required the overland runoff per unit grid cell area (NOT per unit land area)
                work_buff(1:size_atm_grid) = wrk1(1:size_atm_grid)*atm_fland(1:size_atm_grid)
                call regrid_FieldById(id_regrid = tmp_regrid_id, wrk = work_buff,&
                                        src_olap = 1, dst_olap = 0, missing_value = 0.0_dp, &
                                        verbosity = cpl_verbosity)
                overland_runoff = reshape(work_buff(1:size_rvr_grid), shape(overland_runoff))

                ! Calculate runoff at continental edges on the river grid
                call river_routing(               fout = output_ocean_flux,  &
                                     previous_gw_store = river_state%gw_storage, &
                                     previous_sw_store = river_state%sw_storage, &
                                   previous_sw_outflow = river_state%sw_outflow, &
                                    previous_sw_inflow = river_state%sw_inflow, &
                                        previous_depth = river_state%river_depth, &
                                   previous_gw_outflow = river_state%gw_output, &
                                                   rof = total_runoff, &
                                                  rofo = overland_runoff, &
                                   ocean_fraction_mask = river_grid_flno_mask, &
                                    lake_fraction_mask = river_state%lake_frac_mask, &
                                                 slope = river_state%slope, &
                                                 width = river_state%width, &
                                     geodesic_distance = river_state%geodesic_distance, &
                                        flow_direction = river_state%flow_direction, &
                                              gw_delay = river_state%gw_delay, &
                                         neighbour_lat = river_state%neighbour_lat, &
                                         neighbour_lon = river_state%neighbour_lon, &
                                             cell_area = river_grid_areas, &
                                          basin_number = river_state%basin_num, &
                                         coupling_freq = cpl_atm_freq, &
                                       day_of_the_year = cpl_day_of_year)

                ! Regrid runoff at continental edges to ocean grid
                ! -- first define/get the regrid id
                call find_regrid_id(id = tmp_regrid_id, &
                                    src_grid_name = "CPL_River_Route_Grid", &
                                    dst_grid_name = "ORCA1 T Grid", &
                                    regrid_method = "conservative", &
                                    use_src_mask  = .false., &
                                    use_dst_mask  = .true., &
                                    src_mask_values = (/0/), &
                                    dst_mask_values = (/0/), &
                                    src_grid_id = id_river_grid, &
                                    dst_grid_id = id_ocn_grid, &
                                    create = .true., &
                                    verbosity = cpl_verbosity)

                ! -----------------------------------------
                ! save the riv fields in the history file
                ! 
                if ( write_history_river.and.exist_riv_out ) then
                    ! Put the 2nd, 3rd, 4th,... records
                    nrec=nrec+1
                    call ncdf_open(fid, "cpl_history_riv.nc", "write")
                    call ncdf_write_var(fid, vid(6), vals=total_runoff, nt=nrec)
                    call ncdf_write_var(fid, vid(7), vals=overland_runoff, nt=nrec)
                    call ncdf_write_var(fid, vid(8), vals=output_ocean_flux, nt=nrec)
                    call ncdf_close(fid)
                endif

                ! -- execute River Grid -> OCN
                work_buff(:) = 0
                ! divise by the ocean_fraction_mask to now be in m² of ocean (fout is in m² of grid cell).
                where (river_grid_flno_mask.ne.0.) output_ocean_flux=output_ocean_flux/river_grid_flno_mask
                work_buff(1:size_rvr_grid) = reshape(output_ocean_flux, (/size_rvr_grid/))
                call regrid_FieldById(id_regrid = tmp_regrid_id, wrk = work_buff, &
                                        src_olap = 0, dst_olap = olap_o, missing_value = 0.0_dp, &
                                        verbosity = cpl_verbosity)

                ! Store in wrk2 to be stored below
                allocate(wrk2(size_ocn_grid))
                wrk2(1:size_ocn_grid) = work_buff(1:size_ocn_grid)
            else
                ! Sending runoff directly from atmosphere
                !--- Get field data from internal storage
                nwrds = store_readRecord("RIVO_atm", atm_gid, wrk1, idx=-1)
                call ReadRecord_nemo_err("RIVO_atm", -1)

                !--- Interpolate this onto the OCN grid
                call local_regrid_Field("RIVO_atm", wrk1, "O_Runoff", wrk2, src_fld_name)

            end if

            if ( size(wrk2) /= nemo_jpiglo*nemo_jpjglo ) then
              write(stderr,*) curr_method, ": runoff_spreading grid size mismatch"
              write(stderr,*) "    expected nx*ny = ",nemo_jpiglo*nemo_jpjglo
              write(stderr,*) "       found nx*ny = ",size(wrk2)
              call xit(curr_method,-2)
            endif

            if ( associated(rnf_in) ) deallocate(rnf_in)
            allocate( rnf_in(nemo_jpiglo,nemo_jpjglo) )
            if ( associated(rnf_out) ) deallocate(rnf_out)
            allocate( rnf_out(nemo_jpiglo,nemo_jpjglo) )
            if ( associated(rnf_tmask) ) deallocate(rnf_tmask)
            allocate( rnf_tmask(nemo_jpiglo,nemo_jpjglo) )
            if ( associated(rnf_area) ) deallocate(rnf_area)
            allocate( rnf_area(nemo_jpiglo,nemo_jpjglo) )

            rnf_tmask = nemo_tmask
            rnf_area  = nemo_e1t * nemo_e2t

            write(stdout,'(2(a,g18.8))')"O_Runoff: Before runoff_spreading min=", &
                    minval(wrk2),"  max=",maxval(wrk2)

            rnf_in = reshape(wrk2, (/nemo_jpiglo,nemo_jpjglo/) )
            if ( use_runoff_spreading ) then
              call runoff_spreading(rnf_in, rnf_tmask, rnf_area, rnf_out)
            else
              rnf_out = rnf_in 
            endif
            wrk2 = reshape(rnf_out, (/nemo_jpiglo*nemo_jpjglo/) )

            write(stdout,'(2(a,g18.8))')"O_Runoff:  After runoff_spreading min=", &
                    minval(wrk2),"  max=",maxval(wrk2)
            flush(stdout)

            !--- Clean up
            deallocate( rnf_in, rnf_out, rnf_tmask, rnf_area )

            if ( zero_runoff_sent_to_ocean ) then
              !--- The user has requested that zero runoff sent to the ocean
              wrk2(:) = 0.0
              write(stdout,*) curr_method, ": O_Runoff is zeroed before being sent to NEMO"
              write(stdout,*) curr_method, ": Avg value of RIVO_atm sent from the AGCM is ",sum(wrk1)/size(wrk1)
              flush(stdout)
            endif

          case ("OCalving")
            !--- Calving (jpr_cal=29)
            !--- Calving is counted in runoff so always send zero

            if ( associated(wrk2) ) deallocate(wrk2)
            allocate( wrk2(size_ocn_grid) )
            wrk2(:) = 0.0

          case ("O_TauMod")
            !--- Wind stress amplitude (jpr_taum=30)
            !--- Interpolated from AGCM variables sqrt(UFSO_atm^2 + VFSO_atm^2)

            !--- Get field data from internal storage
            if ( store_GetIndex("UFSO_atm", atm_gid) > 0 ) then
              !--- UFSO_atm exists in storage, assume VFSO_atm does as well
              nwrds = store_readRecord("UFSO_atm", atm_gid, wrk1, idx=-1)
              call  ReadRecord_nemo_err("UFSO_atm", -1)
              nwrds = store_readRecord("VFSO_atm", atm_gid, wrk2, idx=-1)
              call  ReadRecord_nemo_err("VFSO_atm", -1)

              !--- Calculate wind stress amplitude on the agcm grid
              wrk1 = sqrt(wrk1**2 + wrk2**2)
              src_fld_name = "sqrt(UFSO_atm^2+VFSO_atm^2)"

            else if ( store_GetIndex("OUFS_atm", atm_gid) > 0 ) then
              !--- OUFS_atm and OVFS_atm are non-tiled fields which were use before
              !--- UFSO_atm and VFSO_atm (tiled fields) were avaialable

              !--- OUFS_atm exists in storage, assume OVFS_atm does as well
              nwrds = store_readRecord("OUFS_atm", atm_gid, wrk1, idx=-1)
              call  ReadRecord_nemo_err("OUFS_atm", -1)
              nwrds = store_readRecord("OVFS_atm", atm_gid, wrk2, idx=-1)
              call  ReadRecord_nemo_err("OVFS_atm", -1)

              !--- Calculate wind stress amplitude on the agcm grid
              wrk1 = sqrt(wrk1**2 + wrk2**2)

              src_fld_name = "sqrt(OUFS_atm^2+OVFS_atm^2)"

            else
              write(stderr,*) curr_method, ": Neither UFSO_atm nor OUFS_atm exist in storage."
              call xit(curr_method,-2)
            endif

            !--- This should actually be calculated from the remapped field for consistency
            !--- Interpolate this onto the OCN grid
            call local_regrid_Field("UFSO_atm", wrk1, "O_TauMod", wrk2, src_fld_name)

          case ("O_AtmCO2")
            !--- CO2 concentration sent from the atm to NEMO (jpr_co2=31) in [ppm]

            !--- Get field data from internal storage
            nwrds = store_readRecord("CO2_atm", atm_gid, wrk1, idx=-1)
            call  ReadRecord_nemo_err("CO2_atm", -1)

            write(stdout,'(2(a,g18.8))')"CO2_atm: Received from AGCM  min=",minval(wrk1),"  max=",maxval(wrk1)

            !--- Convert from mass mixing ratio to ppm
            wrk1 = co2_mmr2ppm * wrk1

            !--- Interpolate this onto the OCN grid
            call local_regrid_Field("CO2_atm", wrk1, "O_AtmCO2", wrk2, src_fld_name)

            write(stdout,'(2(a,g18.8))')"O_AtmCO2: Sent to NEMO  min=",minval(wrk2),"  max=",maxval(wrk2)
            flush(stdout)

          case ("O_MSLP")
            !--- Mean sea level pressure sent from the atm to NEMO (jpr_mslp=34)

            !--- Get field data from internal storage
            nwrds = store_readRecord("PMSL_atm", atm_gid, wrk1, idx=-1)
            call  ReadRecord_nemo_err("PMSL_atm", -1)

            write(stdout,'(2(a,g18.8))')"PMSL_atm: Received from AGCM  min=",minval(wrk1),"  max=",maxval(wrk1)

            !--- Convert from hPa to Pa 
            wrk1 = wrk1*100. 

            !--- Interpolate this onto the OCN grid
            call local_regrid_Field("PMSL_atm", wrk1, "O_MSLP", wrk2, src_fld_name)

            write(stdout,'(2(a,g18.8))')"O_MSLP: Sent to NEMO  min=",minval(wrk2),"  max=",maxval(wrk2)
            flush(stdout)

          case ("OTopMlt")
            !--- top melt (jpr_topm=32)
            !--- net flux minus conductive flux at the top of the ice
            !--- Interpolated from AGCM variable BEGI_atm

            !--- Get field data from internal storage
            nwrds = store_readRecord("BEGI_atm", atm_gid, wrk1, idx=-1)
            call  ReadRecord_nemo_err("BEGI_atm", -1)

            !--- Interpolate this onto the NEMO grid
            call local_regrid_Field("BEGI_atm", wrk1, "OTopMlt", wrk2, src_fld_name)

            if ( cice_flux_per_unit_area ) then
              if ( store_GetIndex("OIceFrc", ocn_gid) > 0 ) then
                !--- Get sea ice fraction from the previous time step on the NEMO grid
                nwrds = store_readRecord("OIceFrc", ocn_gid, wrk1, idx=-1)
                call  ReadRecord_nemo_err("OIceFrc", -1)

                !--- Multiply by ice fraction on the NEMO grid
                wrk2 = wrk1 * wrk2
              endif
            endif

          case ("OBotMlt")
            !--- bottom melt (jpr_botm=33)
            !--- conductive flux at the top of the ice (positive down)
            !--- Interpolated from AGCM variable -HSEA_atm

            !--- Get field data from internal storage
            nwrds = store_readRecord("HSEA_atm", atm_gid, wrk1, idx=-1)
            call  ReadRecord_nemo_err("HSEA_atm", -1)

            !??? Should this be -HSEA_atm ???
            src_fld_name = "HSEA_atm"

            !--- Interpolate this onto the NEMO grid
            call local_regrid_Field("HSEA_atm", wrk1, "OBotMlt", wrk2, src_fld_name)

            if ( cice_flux_per_unit_area ) then
              if ( store_GetIndex("OIceFrc", ocn_gid) > 0 ) then
                !--- Get sea ice fraction from the previous time step on the NEMO grid
                nwrds = store_readRecord("OIceFrc", ocn_gid, wrk1, idx=-1)
                call  ReadRecord_nemo_err("OIceFrc", -1)

                !--- Multiply by ice fraction on the NEMO grid
                wrk2 = wrk1 * wrk2
              endif
            endif

          case default
            !--- Only the field names listed above are currently recognized
            !--- Add additional cases as required
            write(stderr,'(3a)') &
              curr_method, ': Unknown field name --> ',trim(cpl2ocn_name(idx1)),' <--'
            flush(stderr)
            call err_exit(curr_method,-1)
        end select

        if ( verbose > 5 ) then
          call print_var_stats(wrk2, name=cpl2ocn_name(idx1), &
                               pfx=curr_method//": "//trim(cpl2ocn_name(idx1)))
        endif

        !--- Add this data to internal storage
        !--- These fields are associated with the atm group because they were
        !--- interpolated from data that was received from the agcm
        gid = filter_group_ID(cpl2ocn_name(idx1), atm_gid)
        call store_AppendRecord(cpl2ocn_name(idx1), gid, wrk2, create=.true., verbosity=cpl_verbosity)

        !--- Clean up
        if ( associated(wrk1) )     deallocate(wrk1)
        if ( associated(wrk2) )     deallocate(wrk2)
        if ( associated(wrk3) )     deallocate(wrk3)
        if ( associated(wrk4) )     deallocate(wrk4)
        if ( associated(wrk5) )     deallocate(wrk5)
        if ( allocated(work_buff) ) deallocate(work_buff)
      enddo

      ! Calculate the the budget of the heat content of [E-P-R] to add it to O_Qnsmix 
      ! to compensate the heat fluxes of (-)[E-P-R] added in NEMO.
      ! This is done after the loop over cpl2ocn_name(idx1) because few different fields are needed. 
      if (balance_hc_watermass) then

         ! heat content of snow 
         nwrds = store_readRecord("O_TepIce", ocn_gid, wrk3, idx=-1)
         nwrds = store_readRecord("OTotSnow", atm_gid, wrk1, idx=-1)
         if ( associated(wrk4) ) deallocate(wrk4)
         allocate( wrk4(nemo_jpiglo*nemo_jpjglo) )
         wrk4 = rcp*min(0.,wrk3 - 273.15_8) * (-wrk1)

         ! Global heat - Runoff
         nwrds = store_readRecord("O_SSTSST", ocn_gid, wrk3, idx=-1)
         nwrds = store_readRecord("O_Runoff", atm_gid, wrk2, idx=-1)
         wrk4 = wrk4 - rcp*max(0., wrk3 - 273.15_8)*wrk2
        
         ! heat content of water
         nwrds = store_readRecord("OTotEvap", atm_gid, wrk2, idx=-1)
         nwrds = store_readRecord("OTotRain", atm_gid, wrk1, idx=-1)
         wrk4 = wrk4 + rcp*max(0.,wrk3 - 273.15_8) * (wrk2-wrk1)

         ! calculate the global integral 
         if ( associated(area_data) ) deallocate(area_data)
         if ( allocated(glo_tmask) )  deallocate(glo_tmask)
         allocate( area_data(nemo_jpiglo*nemo_jpjglo) )
         allocate( glo_tmask(nemo_jpiglo,nemo_jpjglo) )
         glo_tmask=nemo_tmask
         if (olap_o.ne.0.) then !overlap column present, remove them from the global integral
           glo_tmask(int(olap_o/2),:)=0.
           glo_tmask(nlon_o+olap_o,:)=0.
         endif
         area_data  = reshape (nemo_e1t * nemo_e2t * glo_tmask, (/nemo_jpiglo*nemo_jpjglo/))
         hc_global_sum = sum(area_data*wrk4)

         ! Calculate temperature change, Delta t, such that increasing Rain by Delta t
         ! and decreasing Evap by Delta t would cause zero heat fluxes due to E-P-R.
         hc_global_deltat = (hc_global_sum / rcp) / sum(area_data*(wrk1+wrk2))

         ! Change O_QnsMix by the heat of Rain at +Delta t and Evap at -Delta t,
         ! so Rain enters SST + Delta t and Evap removes at SST - Delta t.
         nwrds = store_readRecord("O_QnsMix", atm_gid, wrk3, idx=-1)
         wrk4 = wrk3 + ( hc_global_deltat * rcp * (wrk2 + wrk1) )

         if ( verbose > 0 ) then
           write(6,'(3(a,g18.8),g18.8)')'prepare_nemo_fields: hc_global_sum =', hc_global_sum/sum(area_data), & 
            & 'hc_global_deltat=',hc_global_deltat,'qns_global_sum[org/corr] = ',sum(area_data*wrk3)/sum(area_data), sum(area_data*wrk4)/sum(area_data)
           flush(6)
         endif

         !Store O_QnsMix again (Pop last record to not have double the data )
         call store_PopRecord('O_QnsMix', atm_gid)
         call store_AppendRecord('O_QnsMix', atm_gid, wrk4, verbosity=cpl_verbosity)

         !Correct O_QnsIce using OIceFrc (Snow only)
         nwrds = store_readRecord("O_QnsIce", atm_gid, wrk3, idx=-1)
         ! Correction on Snow only
         nwrds = store_readRecord("OTotSnow", atm_gid, wrk1, idx=-1)
         ! Using  OIceFrc for partially covered grid cell 
         nwrds = store_readRecord("OIceFrc", ocn_gid, wrk2, idx=-1)
         wrk4 = wrk3 + ( hc_global_deltat * rcp * wrk1 ) * wrk2
         call store_PopRecord('O_QnsIce', atm_gid)
         call store_AppendRecord('O_QnsIce', atm_gid, wrk4, verbosity=cpl_verbosity)
         if ( verbose > 0 ) then
             write(6,'(a,a,g18.8,g18.8)') curr_method, &
              & ': qns_ice_sum[org/corr] =',sum(area_data*wrk3 * wrk2) /sum(area_data * wrk2),      &
                                          & sum(area_data*wrk4 * wrk2) /sum(area_data * wrk2)
             call flush(6)
         endif

         !--- Clean up
         if ( associated(wrk1) ) deallocate(wrk1)
         if ( associated(wrk2) ) deallocate(wrk2)
         if ( associated(wrk3) ) deallocate(wrk3)
         if ( associated(wrk4) ) deallocate(wrk4)
         if ( associated(wrk5) ) deallocate(wrk5)
         if ( associated(area_data) ) deallocate(area_data)
         if ( allocated(glo_tmask) )  deallocate(glo_tmask)
      endif

      deallocate(curr_method)
      contains

        subroutine ReadRecord_nemo_err(name, err)
          character(*) :: name
          integer :: err
          if ( nwrds < 0 ) then
            !--- The field was not found in storage
            write(stderr,*) curr_method, ": ",trim(cpl2ocn_name(idx1)), &
                " ...",trim(name)," is missing from storage."
            call xit(curr_method,err)
          endif
        end subroutine ReadRecord_nemo_err

    end subroutine prepare_nemo_fields_from_mono_agcm_grid

    !***************************************************************************
    !--- Prepare fields for transfer from the coupler to the AGCM
    !***************************************************************************
    subroutine prepare_mono_grid_agcm_fields_from_nemo()

      implicit none

      !--- Local
      integer :: idx1, nwrds, gid, verbose=1
      integer :: nx_hist, ny_hist
      integer(kind=8) :: store_time
      real(kind=8), pointer :: wrk1(:) => null()
      real(kind=8), pointer :: wrk2(:) => null()
      real(kind=8), pointer :: wrk3(:) => null()
      real(kind=8), pointer :: wrk4(:) => null()
      real(kind=8) :: sea_ice_density, snow_density
      character(64) :: src_fld_name
      character(256) :: strnga, strngb
      character(:), allocatable :: curr_method

      curr_method = "prepare_mono_grid_agcm_fields_from_nemo"
      store_time = cpl_elapsed_time_secs

      !--- NOTE: In the following wrk1,2 will be reallocated by the
      !---       subroutines store_readRecord and regrid_Field (dst_name only)
      !---       on each call so it is not necessary to allocate them here

      !--- Add a storage field for each variable sent from cpl to atm

      do idx1=1,n_cpl2atm

        !--- This is the name associated with the ESMF field created in the ccc_esmf
        !--- module that will contain the source data
        src_fld_name = " "

        select case (trim(adjustl(cpl2atm_name(idx1))))
          case ("GTIO_atm")
            ! Ground temperature over ice from the ocean
            !   NOTE: mimiking old method
            !       https://gitlab.science.gc.ca/scrd105/CanCPL/blob/fed78aa1a3e4a3efd989858ae40d95013d2e01f8/src/comm/field_ops.F90#L1915-1922
            select case ( trim(adjustl(nemo_namsbc_cpl_cldes(1))) )
                case ("oce and ice")
                    ! get temperature over ice
                    nwrds = store_readRecord("O_TepIce", ocn_gid, wrk1, idx=-1)
                    call ReadRecord_agcm_err("O_TepIce", -1)

                    ! get ice fraction
                    nwrds = store_readRecord("OIceFrc", ocn_gid, wrk3, idx=-1)
                    call ReadRecord_agcm_err("OIceFrc", -1)

                    ! Effectively mask with ice fraction to avoid open water
                    where(wrk3 <= 0.0_8) wrk1 = 0.0_8

                    ! Now interpolate BOTH onto the AGCM grid
                    call local_regrid_Field("O_TepIce", wrk1, "GTIO_atm", wrk2,src_dynmask_value=0.0_8,dst_dynmask_value= 0.0_8) ! masked ice temp
                    call local_regrid_Field("OIceFrc",  wrk3, "GTIO_atm", wrk4) ! ice frac

                    ! Make sure 0.0_8 is put over the open ocean cells of the destination field
                    where (wrk4 <= 0.0_8) wrk2 = 0.0_8

                case default
                    write(6,*)"prepare_agcm_fields: Unsupported value of sn_snd_temp%cldes --> ", &
                              trim(nemo_namsbc_cpl_cldes(1)),' <--'
                    flush(6)
                    call xit("prepare_agcm_fields",-99)
            end select

          case ("GT_atm")
            !--- Ground temperature
            !--- Interpolated from NEMO variable O_SSTSST or O_TepMix

            !--- nemo_namsbc_cpl_cldes(1) is sn_snd_temp%cldes sent from NEMO
            select case ( trim(adjustl(nemo_namsbc_cpl_cldes(1))) )
              case ("oce only")
                !--- NEMO sends O_SSTSST = tsn+273.15
                !--- O_SSTSST is SST defined over the entire ocean including under sea ice
                !xxx nwrds = store_readRecord("O_SSTSST", ocn_gid, wrk1, time=store_time)
                nwrds = store_readRecord("O_SSTSST", ocn_gid, wrk1, idx=-1)
                call  ReadRecord_agcm_err("O_SSTSST", -1)
                src_fld_name = "O_SSTSST"

              case ("weighted oce and ice")
                !--- NEMO sends O_SSTSST = (tsn+273.15)*(1-fr_i) and O_TepIce = tn_ice*fr_i
                !--- Combine these 2 fields to get a mixed surface temperature which is
                !--- sea surface temperature over open water and ice surface temperature
                !--- over ice covered areas
                !xxx nwrds = store_readRecord("O_SSTSST", ocn_gid, wrk1, time=store_time)
                nwrds = store_readRecord("O_SSTSST", ocn_gid, wrk1, idx=-1)
                call  ReadRecord_agcm_err("O_SSTSST", -1)
                !xxx nwrds = store_readRecord("O_TepIce", ocn_gid, wrk2, time=store_time)
                nwrds = store_readRecord("O_TepIce", ocn_gid, wrk2, idx=-1)
                call  ReadRecord_agcm_err("O_TepIce", -1)
                wrk1 = wrk1 + wrk2
                src_fld_name = "O_SSTSST and O_TepIce"

              case ("oce and ice")
                !--- NEMO sends O_SSTSST = (tsn+273.15) and O_TepIce = tn_ice
                !--- Use O_SSTSST as is
                !xxx nwrds = store_readRecord("O_SSTSST", ocn_gid, wrk1, time=store_time)
                nwrds = store_readRecord("O_SSTSST", ocn_gid, wrk1, idx=-1)
                call  ReadRecord_agcm_err("O_SSTSST", -1)
                src_fld_name = "O_SSTSST"

              case ("mixed oce-ice")
                !--- NEMO sends O_TepMix = (tsn+273.15)*(1-fr_i) + tn_ice*fr_i
                !--- This is a mixed surface temperature which is sea surface
                !--- temperature over open water and ice surface temperature
                !--- over ice covered areas
                !xxx nwrds = store_readRecord("O_TepMix", ocn_gid, wrk1, time=store_time)
                nwrds = store_readRecord("O_TepMix", ocn_gid, wrk1, idx=-1)
                call  ReadRecord_agcm_err("O_TepMix", -1)
                src_fld_name = "O_TepMix"

              case default
                write(stderr,*) curr_method, ": Invalid description for O_SSTSST --> ", &
                          trim(nemo_namsbc_cpl_cldes(1)),' <--'
                flush(stderr)
                call xit(curr_method,-1)

            end select

            !--- Interpolate this onto the ATM grid
            call local_regrid_Field("O_SSTSST", wrk1, "GT_atm", wrk2, src_fld_name)

          case ("SICN_atm")
            !--- Sea ice fraction
            !--- Interpolated from NEMO variable OIceFrc

            if ( nemo_nn_ice > 0 ) then
              !--- Sea ice is used in NEMO and should be found in storage
              !--- Get field data from internal storage
              !xxx nwrds = store_readRecord("OIceFrc", ocn_gid, wrk1, time=store_time)
              nwrds = store_readRecord("OIceFrc", ocn_gid, wrk1, idx=-1)
              call  ReadRecord_agcm_err("OIceFrc", -1)

              !--- Interpolate this onto the ATM grid
              call local_regrid_Field("OIceFrc", wrk1, "SICN_atm", wrk2, src_fld_name)

            else
              !--- Sea ice is not used in NEMO
              !--- Create an array that is identically zero for SICN_atm
              if ( associated(wrk2) ) deallocate(wrk2)
              allocate( wrk2(size_atm_grid) )
              wrk2(:) = 0.0
            endif

            !--- Interpolation can lead to small negative values
            where ( wrk2 < 0.0 ) wrk2 = 0.0
            where ( wrk2 > 1.0 ) wrk2 = 1.0

          case ("SIC_atm")
            !--- Interpolated from NEMO variable OIceTck
            !--- if sn_snd_thick%cldes = 'ice and snow' then
            !---     OIceTck = Sea ice thickness
            !--- if sn_snd_thick%cldes = 'weighted ice and snow' then
            !---     OIceTck = Cell average sea ice thickness
            !--- if sn_snd_thick%cldes = 'weighted iwe and swe'
            !---     OIceTck = Sea ice water equivalent

            !--- Get field data from internal storage
            !xxx nwrds = store_readRecord("OIceTck", ocn_gid, wrk1, time=store_time)
            nwrds = store_readRecord("OIceTck", ocn_gid, wrk1, idx=-1)
            call  ReadRecord_agcm_err("OIceTck", -1)

            !--- nemo_namsbc_cpl_cldes(3) is sn_snd_thick%cldes sent from NEMO
            select case ( trim(adjustl(nemo_namsbc_cpl_cldes(3))) )
              case ("ice and snow")
                !--- OIceTck is the non-averaged sea ice thickness (ht_i in NEMO)
                !--- Convert sea ice thickness (meters) to cell average sea ice water
                !--- equivalent (kg m-2) by multiply by sea ice density (kg m-3) and
                !--- sea ice fraction.
                !--- The constant sea ice density used in NEMO/LIM2 is rhoic = 900 kg m-3
                !--- OIceFrc will have been transfered from the ocean along with OIceTck
                !--- so both these fields will be present for the current time (store_time)
                !xxx nwrds = store_readRecord("OIceFrc", ocn_gid, wrk2, time=store_time)
                nwrds = store_readRecord("OIceFrc", ocn_gid, wrk2, idx=-1)
                call  ReadRecord_agcm_err("OIceFrc", -1)
                sea_ice_density = 900.0
                wrk1 = wrk1 * wrk2 * sea_ice_density

              case ("weighted ice and snow")
                !--- OIceTck is the cell averaged sea ice thickness (fr_i*ht_i in NEMO)
                !--- Convert sea ice thickness (meters) to sea ice water equivalent (kg m-2)
                !--- by multiply by sea ice density (kg m-3)
                !--- The constant sea ice density used in NEMO/LIM2 is rhoic = 900 kg m-3
                sea_ice_density = 900.0
                wrk1 = wrk1 * sea_ice_density

              case ("weighted iwe and swe")
                !--- OIceTck is the sea ice water equivalent (rhoic*fr_i*ht_i in NEMO)
                !--- This is what SIC_atm should be. No processing is required.

              case default
                write(stderr,*) curr_method, ": Invalid description for OIceTck --> ", &
                          trim(nemo_namsbc_cpl_cldes(3)),' <--'
                flush(stderr)
                call xit(curr_method,-3)

            end select

            src_fld_name = "OIceTck-IWE"

            !--- Interpolate this onto the ATM grid
            call local_regrid_Field("OIceTck", wrk1, "SIC_atm", wrk2, src_fld_name)

            !--- Interpolation can lead to small negative values
            where ( wrk2 < 0.0 ) wrk2 = 0.0

          case ("SNO_atm")
            !--- Interpolated from NEMO variable OSnwTck
            !--- if sn_snd_thick%cldes = 'ice and snow' then
            !---     OSnwTck = Snow thickness
            !--- if sn_snd_thick%cldes = 'weighted ice and snow' then
            !---     OSnwTck = Cell average snow thickness
            !--- if sn_snd_thick%cldes = 'weighted iwe and swe'
            !---     OSnwTck = Snow water equivalent

            !--- Get field data from internal storage
            !xxx nwrds = store_readRecord("OSnwTck", ocn_gid, wrk1, time=store_time)
            nwrds = store_readRecord("OSnwTck", ocn_gid, wrk1, idx=-1)
            call  ReadRecord_agcm_err("OSnwTck", -1)
            write(stdout,'(2(a,g18.8))')"SNO_atm: Received OSnwTck from NEMO  min=",minval(wrk1),"  max=",maxval(wrk1)
            write(stdout,*)"SNO_atm: desc = ",trim(adjustl(nemo_namsbc_cpl_cldes(3)))

            !--- nemo_namsbc_cpl_cldes(3) is sn_snd_thick%cldes sent from NEMO
            select case ( trim(adjustl(nemo_namsbc_cpl_cldes(3))) )
              case ("ice and snow")
                !--- OSnwTck is the non-averaged snow thickness over sea ice (hs_i in NEMO)
                !--- Convert snow thickness (meters) to cell average snow water
                !--- equivalent (kg m-2) by multiply by snow density (kg m-3) and
                !--- sea ice fraction.
                !--- The constant snow density used in NEMO/LIM2 is rhosn = 330 kg m-3
                !--- OIceFrc will have been transfered from the ocean along with OSnwTck
                !--- so both these fields will be present for the current time (store_time)
                !xxx nwrds = store_readRecord("OIceFrc", ocn_gid, wrk2, time=store_time)
                nwrds = store_readRecord("OIceFrc", ocn_gid, wrk2, idx=-1)
                call  ReadRecord_agcm_err("OIceFrc", -1)
                snow_density = 330.0
                wrk1 = wrk1 * wrk2 * snow_density

                !--- Interpolate this onto the ATM grid
                call local_regrid_Field("OSnwTck", wrk1, "SNO_atm", wrk2, src_fld_name)

              case ("weighted ice and snow")
                !--- OSnwTck is the cell averaged snow thickness over sea ice (fr_i*hs_i in NEMO)
                !--- Convert snow thickness (meters) to snow water equivalent (kg m-2)
                !--- by multiply by snow density (kg m-3)
                !--- The constant snow density used in NEMO/LIM2 is rhosn = 330 kg m-3
                snow_density = 330.0
                wrk1 = wrk1 * snow_density

                !--- Interpolate this onto the ATM grid
                call local_regrid_Field("OSnwTck", wrk1, "SNO_atm", wrk2, src_fld_name)

              case ("weighted iwe and swe")
                !--- OSnwTck is the snow water equivalent over sea ice (rhosn*fr_i*hs_i in NEMO)
                !--- The AGCM wants snow mass per unit area over sea ice fraction (ie not cell average)
                !--- So we need to divide by OIceFrc where it is non-zero
                nwrds = store_readRecord("OIceFrc", ocn_gid, wrk3, idx=-1)
                call  ReadRecord_agcm_err("OIceFrc", -1)

                !--- Interpolate this onto the ATM grid, interpolating numerator
                !--- and denominator prior to dividing by ice fraction
                call local_regrid_Field("OSnwTck", wrk1, "SNO_atm", wrk2, src_fld_name)
                call local_regrid_Field("OIceFrc", wrk3, "SNO_atm", wrk4, src_fld_name)
                where (wrk4 >  0.0_8) wrk2 = wrk2/wrk4
                where (wrk4 <= 0.0_8) wrk2 = 0.0_8

              case default
                write(stderr,*) curr_method, ": Invalid description for OSnwTck --> ", &
                          trim(nemo_namsbc_cpl_cldes(3)),' <--'
                flush(stderr)
                call xit(curr_method,-4)
            end select

            src_fld_name = "OSnwTck-SWE"

            !--- Interpolation can lead to small negative values
            where ( wrk2 < 0.0 ) wrk2 = 0.0
            write(stdout,'(2(a,g18.8))')"SNO_atm: Sending SNO_atm to AGCM  min=",minval(wrk2),"  max=",maxval(wrk2)

          case ("CO2flx_atm")
            !--- CO2 flux received from NEMO and sent to the AGCM
            !--- Interpolated from NEMO variable O_CO2FLX
            nwrds = store_readRecord("O_CO2FLX", ocn_gid, wrk1, idx=-1)
            call  ReadRecord_agcm_err("O_CO2FLX", -1)

            write(stdout,'(2(a,g18.8))')"O_CO2FLX: Received from NEMO  min=",minval(wrk1),"  max=",maxval(wrk1)

            !--- Convert from (mol C m-2 s-1) to (kg CO2 m-2 s-1), and switch to +ve up (*-1)
            wrk1 = wrk1*0.044011*-1.0

            !--- Interpolate this onto the ATM grid
            call local_regrid_Field("O_CO2FLX", wrk1, "CO2flx_atm", wrk2, src_fld_name)

            write(stdout,'(2(a,g18.8))')"CO2flx_atm: Sent to AGCM  min=",minval(wrk2),"  max=",maxval(wrk2)

          case ("RES_atm")
            !--- Residual over lakes
            !--- This is not used when coupled with NEMO

            !--- Send a zero field
            if ( associated(wrk2) ) deallocate(wrk2)
            allocate( wrk2(size_atm_grid) )
            wrk2(:) = 0.0

          case default
            !--- Only the field names listed above are currently recognized
            !--- Add additional cases as required
            write(stderr,'(3a)') &
              curr_method, ': Unknown field name --> ',trim(cpl2atm_name(idx1)),' <--'
            flush(stderr)
            call xit(curr_method,-90)
        end select

        if ( verbose > 5 ) then
          call print_var_stats(wrk2, name=cpl2atm_name(idx1), &
                               pfx=curr_method//": "//trim(cpl2atm_name(idx1)))
        endif

        !--- Append this data to internal storage
        !--- These fields are associated with the ocn group because they were
        !--- interpolated from data that was received from the ocean
        gid = filter_group_ID(cpl2atm_name(idx1), ocn_gid)
        call store_AppendRecord(cpl2atm_name(idx1), gid, wrk2, create=.true., verbosity=cpl_verbosity)

        !--- Clean up
        if ( associated(wrk1) ) deallocate(wrk1)
        if ( associated(wrk2) ) deallocate(wrk2)
        if ( associated(wrk3) ) deallocate(wrk3)
        if ( associated(wrk4) ) deallocate(wrk4)

      enddo
      deallocate(curr_method)

      contains

        subroutine ReadRecord_agcm_err(name, err)
          character(*) :: name
          integer :: err
          if ( nwrds < 0 ) then
            !--- The field was not found in storage
            write(stderr,*)"prepare_agcm_fields: ",trim(cpl2atm_name(idx1)), &
                " ...",trim(name)," is missing from storage."
            call xit("prepare_agcm_fields",err)
          endif
        end subroutine ReadRecord_agcm_err

    end subroutine prepare_mono_grid_agcm_fields_from_nemo

    subroutine local_regrid_field(src_name, src_data, dst_name, dst_data, src_fld_name,src_dynmask_value,dst_dynmask_value)
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
        ! Local interface for call to regrid_Field(byname)
        !
        !   Note that 'src_fld_name' is typically used when
        !   the src_data is some intermediate array (i.e.
        !   maybe a sum of two vars) and we want to make that
        !   clear. The reason why we can't just change
        !   src_name, is because src_name is used to get
        !   info about the source grid from the cpl_var_list,
        !   so it needs to be a variable that exists within the
        !   list, which wouldn't include these intermediate vars
        !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

        ! inputs/outputs
        character(*), intent(in   )           :: src_name, dst_name
        character(*), intent(in   ), optional :: src_fld_name ! field that can be used to alter the name ESMF uses for the source
        real(kind=8), intent(in) , optional :: src_dynmask_value,dst_dynmask_value 
        real(kind=8), intent(inout), pointer  :: src_data(:), dst_data(:)

        ! local
        type(cpl_vinfo_t) :: var_info
        character(64) :: local_src_fld_name
        real(kind=8) src_dynmask_local,dst_dynmask_local

        ! check for explicit src field name to use when creating the ESMF field
        if ( present(src_fld_name) .and. ( len_trim(src_fld_name) >= 1 )) then
            local_src_fld_name = trim(src_fld_name)
        else
            local_src_fld_name = trim(src_name)
        endif

        if (present(src_dynmask_value)) then
            src_dynmask_local=src_dynmask_value
        else
            ! dynamic mask feature is disable if src_dynmask_value is not present in src_data
            src_dynmask_local=HUGE(src_dynmask_local) 
        endif

        if (present(dst_dynmask_value)) then
            dst_dynmask_local=dst_dynmask_value
        else
            ! dynamic mask feature is disable if dst_dynmask_value is not present in dst_data
            dst_dynmask_local=HUGE(dst_dynmask_local) 
        endif

        ! get regrid info for the destination variable (defined in nl_coupler_par)
        var_info = find_cpl_vinfo(name = trim(adjustl(dst_name)))

        ! regrid!
        call regrid_Field(src_name, src_data, dst_name, dst_data,             &
                              method          = var_info%regrid%method,       &
                              norm_type       = var_info%regrid%norm_opt,     &
                              use_src_mask    = var_info%regrid%use_src_mask, &
                              use_dst_mask    = var_info%regrid%use_dst_mask, &
                              src_fld_name    = trim(local_src_fld_name),     &
                              missing_value   = 0.0_8,                        &
                              src_dynmask_value=src_dynmask_local,            &
                              dst_dynmask_value=dst_dynmask_local,            &
                              verbosity = cpl_verbosity)
    end subroutine local_regrid_field

    subroutine replace_field(name, nt, wrk)
      character(*), intent(in)    :: name
      integer,      intent(in)    :: nt
      real(kind=8), intent(inout) :: wrk(:)

      !--- Local
      integer(kind=4) :: fid_hist = -1
      integer :: nx_hist, ny_hist
      real(kind=8), pointer :: hist_data(:,:) => null()
      character(256) :: hist_file

      write(stdout,*)"replace_field: ",trim(name),"   nt=",nt," cpl_elapsed_time_secs=", &
                  cpl_elapsed_time_secs
      flush(stdout)

      hist_file = " "
      hist_file = "/fs/dev/crb/had02/data/bcpl21__t462_2451_m01_saved_hist.001"

      !--- Open the history file
      call ncdf_open(fid_hist, trim(hist_file), mode="read")

      !--- Read data for the variable at time slice nt
      call ncdf_read_var(fid_hist, trim(name), hist_data, nt=nt)

      !--- Close the history file
      call ncdf_close(fid_hist)

      !--- Verify dimension sizes
      nx_hist = size(hist_data,dim=1)
      ny_hist = size(hist_data,dim=2)
      if ( nx_hist*ny_hist /= size(wrk) ) then
        write(stderr,*)"replace_field: Size mismatch reading ",trim(name)," from ",trim(hist_file)
        write(stderr,*)"               nx_hist, ny_hist, size(wrk): ",nx_hist,ny_hist,size(wrk)
        flush(stderr)
        call xit("replace_field",-1)
      endif

      write(stdout,*)"replace_field: input wrk array min, max, avg: ", &
                minval(wrk),maxval(wrk),sum(wrk)/real(size(wrk),kind=8)
      write(stdout,*)"replace_field: local hist_data min, max, avg: ", &
                minval(hist_data),maxval(hist_data),sum(hist_data)/real(size(hist_data),kind=8)

      !--- Overwrite the user suppled wrk array
      wrk = reshape(hist_data, (/nx_hist*ny_hist/))
      deallocate( hist_data )

      write(stdout,*)"replace_field: output ",trim(name),"   min, max, avg: ", &
                minval(wrk),maxval(wrk),sum(wrk)/real(size(wrk),kind=8)
      flush(stdout)

    end subroutine replace_field

end module field_ops
