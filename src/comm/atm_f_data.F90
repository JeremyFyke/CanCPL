module atm_f_data

  use com_cpl
  use ccc_io
  use store

  implicit none

  private

  public :: read_atm_forcing_data

  !--- Keep track of the first year/day for which boundary conditions are read
  integer, save :: specified_bc_start_year = -1
  integer, save :: specified_bc_start_day = -1

  contains

    !***************************************************************************
    !--- Read atm forcing data from a file
    !***************************************************************************
    subroutine read_atm_forcing_data()

      !--- Local
      integer :: nwrds, gid, verbose=6
      real(kind=8), pointer :: wrk1(:)
      integer(kind=8) :: store_time

      !--- first and second dimension of input arrays
      integer :: lon, lat

      !--- Fields to be returned from read_spec_bc
      real, allocatable :: gt(:,:), sic(:,:), sicn(:,:), res(:,:)

      !--- Field to be input, possibly modified, and returned from read_spec_bc
      real, allocatable :: sno(:,:), gc(:,:)

      !--- current year and day of year at which to interpolate
      integer :: year, day

      !--- Toggle to determine if we abort when fields are not found in storage
      logical :: abort_if_missing=.false.

      !--- Validate the integer flag indicating the type of boundary data
      if ( specified_bc < 1 .or. specified_bc > 4 ) then
        write(6,*)"read_atm_forcing_data: specified_bc=",specified_bc," is out of range."
        call xit ("read_atm_forcing_data",-1)
      endif

      !--- Ensure the file name is supplied for the forcing data file
      if (len_trim(specified_bc_file).le.0) then
        write(6,*)"read_atm_forcing_data: specified_bc_file is blank."
        call xit("read_atm_forcing_data",-2)
      endif

      if (trim(adjustl(specified_bc_file)) .eq. "AN") then
        !--- The "AN" file only contains monthly averaged climatologies
        if (specified_bc .ne. 1) then
          write(6,*)"read_atm_forcing_data: Attempting to read AN file with specified_bc=", &
              specified_bc
          call xit ("read_atm_forcing_data",-3)
        endif
      endif

      lon = nlon_a + olap_a
      lat = nlat_a

      !--- The current time according to the coupler
      store_time = cpl_elapsed_time_secs

      !--- Determine the current year and day of the year
      !--- read_spec_bc will only interpolate down to a day
      year = cpl_year
      day  = cpl_day_of_year

      if ( specified_bc_start_year < 0 ) specified_bc_start_year = year
      if ( specified_bc_start_day < 0 )  specified_bc_start_day  = day

write(6,*)"read_atm_forcing_data: coupler year=",year,"  day=",day
call flush(6)

      !--- Allocate arrays passed to read_spec_bc
      allocate( gt(lon,lat), sic(lon,lat), sicn(lon,lat), &
               res(lon,lat), sno(lon,lat),   gc(lon,lat) )

      !--- Initialize arrays passed to read_spec_bc
      gt   = 0.0
      sic  = 0.0
      sicn = 0.0
      res  = 0.0

      !--- Initialize SNO
      nwrds = -1
      if ( store_GetIndex("SNO_atm",anygid) > 0 ) then
        !--- Get SNO from internal storage
        !--- This will be the value sent from the AGCM on the previous time step
        !--- NOTE store_readRecord will return nwrds=-1 if storage for SNO_atm is
        !---      initialized but does not contain any records
        nwrds = store_readRecord("SNO_atm", anygid, wrk1, idx=-1)
      endif

      if ( nwrds < 0 ) then
        !--- The field was not found in storage
        if ( abort_if_missing ) then
          write(6,*)"read_atm_forcing_data: SNO_atm is missing from storage."
          call xit("read_atm_forcing_data",-4)
        else
          nwrds = lon*lat
          if ( associated(wrk1) ) deallocate(wrk1)
          allocate( wrk1(nwrds) )
          wrk1=0.0
        endif
      endif

      if ( nwrds == lon*lat ) then
        sno(1:lon,1:lat) = reshape( wrk1, (/lon,lat/) )
      else
        write(6,*)"read_atm_forcing_data: Size of SNO_atm is incorrect."
        write(6,*)"       expected size of SNO_atm = ",lon*lat
        write(6,*)"          found size of SNO_atm = ",nwrds
        call xit("read_atm_forcing_data",-5)
      endif

      !--- Initialize GC
      nwrds = -1
      if ( store_GetIndex("GC_atm",anygid) > 0 ) then
        !--- Get GC from internal storage
        !--- This will be the value sent from the AGCM on the previous time step
        !--- NOTE store_readRecord will return nwrds=-1 if storage for GC_atm is
        !---      initialized but does not contain any records
        nwrds = store_readRecord("GC_atm", anygid, wrk1, idx=-1)
      endif

      if ( nwrds < 0 ) then
        !--- The field was not found in storage
        if ( abort_if_missing ) then
          write(6,*)"read_atm_forcing_data: GC_atm is missing from storage."
          call xit("read_atm_forcing_data",-7)
        else
          nwrds = lon*lat
          if ( associated(wrk1) ) deallocate(wrk1)
          allocate( wrk1(nwrds) )
          wrk1=0.0
          if ( associated(atm_lmask) ) then
            !--- Use the land mask broadcast by the AGCM to inialize GC land points
            if ( size(atm_lmask) == size(wrk1) ) then
              where (atm_lmask==1) wrk1=-1.0
            else
              write(6,*)"read_atm_forcing_data: Size mismatch between atm_lmask and GC"
              write(6,*)"   size(atm_lmask) = ",size(atm_lmask)
              write(6,*)"   size(GC)        = ",size(wrk1)
              call xit("read_atm_forcing_data",-6)
            endif
          endif
        endif
      endif

      if ( nwrds == lon*lat ) then
        gc(1:lon,1:lat) = reshape( wrk1, (/lon,lat/) )
      else
        write(6,*)"read_atm_forcing_data: Size of GC_atm is incorrect."
        write(6,*)"       expected size of GC_atm = ",lon*lat
        write(6,*)"          found size of GC_atm = ",nwrds
        call xit("read_atm_forcing_data",-8)
      endif

      !--- Read the specified boundary conditions from a file and
      !--- interpolate to the current day
      call read_spec_bc(gt,sic,sicn,res,sno,gc,lon,lat,year,day, &
                        specified_bc,specified_bc_file,verbose)

      !--- Write the fields returned from read_spec_bc to internal storage
      !--- These fields are associated with the ocn group because if the ocean was
      !--- coupled they would have been interpolated from data that was received
      !--- from the ocean
      if ( associated(wrk1) ) deallocate(wrk1)
      allocate( wrk1(lon*lat) )

      !--- Ground temperature
      wrk1(1:lon*lat) = reshape( gt, (/lon*lat/) )
      gid = filter_group_ID("GT_atm", atm_gid)
      call store_AppendRecord("GT_atm", gid, wrk1, create=.true.)

      !--- Sea ice fraction
      wrk1(1:lon*lat) = reshape( sicn, (/lon*lat/) )
      gid = filter_group_ID("SICN_atm", atm_gid)
      call store_AppendRecord("SICN_atm", gid, wrk1, create=.true.)

      !--- Sea ice thickness over sea ice (aka sea ice water equivalent)
      wrk1(1:lon*lat) = reshape( sic, (/lon*lat/) )
      gid = filter_group_ID("SIC_atm", atm_gid)
      call store_AppendRecord("SIC_atm", gid, wrk1, create=.true.)

      !--- Snow thickness over sea ice (aka snow water equivalent)
      wrk1(1:lon*lat) = reshape( sno, (/lon*lat/) )
      gid = filter_group_ID("SNO_atm", atm_gid)
      call store_AppendRecord("SNO_atm", gid, wrk1, create=.true.)

      !--- Ground cover mask
      wrk1(1:lon*lat) = reshape( gc, (/lon*lat/) )
      gid = filter_group_ID("GC_atm", atm_gid)
      call store_AppendRecord("GC_atm", gid, wrk1, create=.true.)

call store_ListStorage()

      !--- Clean up
      deallocate( gt, sic, sicn, res, sno, gc )
      if ( associated(wrk1) ) deallocate(wrk1)

    end subroutine read_atm_forcing_data

    !***********************************************************************
    !--- Read specified boundary conditions for GT,SIC and SICN from a file.
    !--- This subroutine is from the file cpl_read_spec_bc.F which was/is
    !--- part of the CanESM4.2 ocean code
    !--- Larry Solheim ...Jun,2016
    !***********************************************************************
    subroutine read_spec_bc(gt,sic,sicn,res,sno,gc,lon,lat,year,day, &
                            specified_bc,specified_bc_file,verbose)
      !--- Input/Output

      !--- Fields to be returned
      real :: gt(lon,lat), sic(lon,lat), sicn(lon,lat), res(lon,lat)

      !--- Field to be input, possibly modified, and returned
      real :: sno(lon,lat), gc(lon,lat)

      !--- first and second dimension of input arrays
      integer :: lon, lat

      !--- current year and day of year at which to interpolate
      integer :: year, day

      !--- An integer flag to indicate the type of boundary data
      !--- to be read from the file
      !--- specified_bc = 1 ...Monthly climatology
      !--- specified_bc = 2 ...Daily climatology
      !--- specified_bc = 3 ...multi-year monthly data
      !--- specified_bc = 4 ...multi-year daily data
      integer :: specified_bc

      !--- Name of a file containing the boundary data
      character*(*) :: specified_bc_file

      !--- provide debugging/diagnostic info when verbose > 0
      integer :: verbose

      !--- local
      logical :: remote, ok, check_ice
      character(len=512) :: strng
      character(len=512) :: caller_file_name = __FILE__
      integer :: caller_line
      integer :: mon1, mon2
      integer :: i, j, k, month, dom, year_offset
      integer :: nf21=21, nf22=22, nf23=23
      integer :: useyear, usemonth, timestmp
      real :: clim_time(3,1:14), tmp_time(3), gavg, sicmax
      real :: w1, w2, den, dd
      integer :: nc4to8
      external   nc4to8

      !--- Day of the year corresponding to the start of each month
      integer, parameter, dimension(12) :: som = &
        (/ 1, 32, 60, 91, 121, 152, 182, 213, 244, 274, 305, 335 /)

      !--- Day of the year corresponding to the end of each month
      integer, parameter, dimension(12) :: eom = &
        (/31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334, 365 /)

      !--- These are the ibuf2 values read from monthly climatology files
      !--- First and last elements are repeats of Dec and Jan respectively
      integer, parameter, dimension(14) :: mom = &
        (/350,16,46,75,106,136,167,197,228,259,289,320,350,16/)

      !--- These are ibuf2 values read from monthly climatology files
      integer, parameter, dimension(12) :: mmd = &
        (/16,46,75,106,136,167,197,228,259,289,320,350/)

      integer, parameter :: maxx=131328  !--- 256x513
      integer :: ibuf(8),idat(maxx)
      common /icom/ ibuf,idat

      !--- Extra variables required for calls to PHSIL6
      real :: gtrol(lon,lat), sicrol(lon,lat), sicnrol(lon,lat)
      real :: gtrom(lon,lat), sicrom(lon,lat), sicnrom(lon,lat)
      real :: maskrow(lon,lat), dsicrow(lon,lat)
      integer :: ilg, il1, il2, ib2rom, ib2rol, iyear, iday, mday
      integer :: curr_mon
      real :: delt, gmt

      !--- SICN_CRT is the minimum value of SICN for which a grid box
      !--- is considered to be ice covered.
      !--- Historically, in the agcm SICN_CRT=0.175 for climatologies whereas
      !--- for multi-year boundary conditions SICN_CRT=0.15
      !--- In coupled runs, always fix SICN_CRT=0.15
      real, parameter :: sicn_crt = 0.15

      !--- Dummy arguments passed back from SPWCON11
      real :: fvort, pii

      !--- Common block used to define GTFSW in current routine
      !--- These values are defined by the call to SPWCON11
      real ::         csno, cpack, gtfsw, rkhi, sbc, snomax
      common /param3/ csno, cpack, gtfsw, rkhi, sbc, snomax

      real, allocatable, dimension(:,:,:) :: &
          wrk3d_gt, wrk3d_sic, wrk3d_sicn
      real, allocatable, dimension(:,:) :: wrk2d

      !.......Check on input values
      if (year.lt.1) then
        write(6,*)'READ_SPEC_BC: year=',year,' is out of range.'
        call xit("READ_SPEC_BC",-1)
      endif
      if (day.lt.1 .or. day.gt.365) then
        write(6,*)'READ_SPEC_BC: day=',day,' is out of range.'
        call xit("READ_SPEC_BC",-2)
      endif
      if (specified_bc.lt.1 .or. specified_bc.gt.4) then
        write(6,*)'READ_SPEC_BC: specified_bc=',specified_bc &
          ,' is out of range.'
         call xit("READ_SPEC_BC",-3)
      endif

      !.......Allocate local space
      allocate( WRK3D_GT(LON,LAT,14) )
      allocate( WRK3D_SIC(LON,LAT,14) )
      allocate( WRK3D_SICN(LON,LAT,14) )
      allocate( wrk2d(lon,lat) )

      !--- Initialize common blocks used by PHSIL6
      call spwcon11 (fvort,pii)

      if (verbose.gt.10) then
        strng=' '
        write(strng,'(a,6g16.8)') &
          ' csno, cpack, gtfsw, rkhi, sbc, snomax: ', &
            csno, cpack, gtfsw, rkhi, sbc, snomax
        caller_line      = __LINE__
        call dbg_out(strng, caller_file_name, caller_line)
      endif

      !.......................................................................
      !.......Read GT/SIC/SICN from different files, depending on specified_bc
      !.......................................................................

      if (specified_bc .eq. 1) then
        !-------------------------------------------------------
        !--- Monthly averaged climatological boundary conditions
        !-------------------------------------------------------

        if (verbose.gt.0) then
          write(strng,'(2a)') &
            "*** Reading Monthly Climatological BC from file " &
            ,trim(specified_bc_file)
          caller_line      = __LINE__
          call dbg_out(strng, caller_file_name, caller_line)
        endif

        !--- open the file containing monthly averaged GT,SIC,SICN
        call cc_open(nf21,specified_bc_file,remote,verbose)

        !--- The current day of the year is iday
        iday=day

        !--- Set delt and gmt such that phsil6 will interpolate to
        !--- the middle of the current day
        delt=0.0
        gmt=43200.0  !--- seconds in the current day

        !--- Define dimension sizes and array limits for PHSIL6
        ilg=lon*lat
        il1=1
        il2=ilg

        !--- Determine mday, the first mid month value after the current day
        !--- and define mon1 and mon2, the two months to interpolate between
        !--- Determine weights for linear interpolation between mid month values
        w1=0.0
        w1=0.0
        mday=0
        mon1=0
        mon2=0
        do k=1,12
          if (k.eq.1) then
            mon1=12
            mon2=1
            if ( (iday.ge.mmd(mon1) .and. iday.le.365) .or. &
                 (iday .ge. 1 .and. iday.lt.mmd(mon2)) ) then
              mday=mmd(mon2)
              dd=(gmt+delt)/86400.0
              den=365 - mmd(mon1) + mmd(mon2)
              if (iday.ge.mmd(mon1) .and. iday.le.365) then
                !--- Last half of Dec
                w2=(float(iday-mmd(mon1))+dd)/den
              else
                !--- First half of Jan
                w2=(float(365-mmd(mon1)+iday)+dd)/den
              endif
              w1=1.0-w2
              exit
            endif
          else
            mon1=k-1
            mon2=k
            if ( iday.ge.mmd(mon1) .and. iday.lt.mmd(mon2)) then
              mday=mmd(mon2)
              dd=(gmt+delt)/86400.0
              den=mmd(mon2)-mmd(mon1)
              w2=(float(iday-mmd(mon1))+dd)/den
              w1=1.0-w2
              exit
            endif
          endif
        enddo
        if (mday.eq.0) call xit('READ_SPEC_BC',-11)

        !--- Determine the current month
        if (iday.ge.som(mon1) .and. iday.le.eom(mon1)) then
          curr_mon=mon1
        else if (iday.ge.som(mon2) .and. iday.le.eom(mon2)) then
          curr_mon=mon2
        else
          curr_mon=0
        endif

        if (verbose.gt.10) then
          strng=' '
          write(strng,'(a,i4,a,i3,a,3i5,a,2g16.8)') &
            ' year=',year,'  day=',day,'  mon1,mon2,mday: ', &
            mon1,mon2,mday,'  w1,w2: ',w1,w2
          caller_line      = __LINE__
          call dbg_out(strng, caller_file_name , caller_line, &
                       year=year, mon=curr_mon)
        endif

        !--- Define the land mask maskrow (-1=land, 0=ocean) from gc
        do j=1,lat
          do i=1,lon
            if (gc(i,j) .lt. -0.5) then
              !--- Land
              maskrow(i,j) = -1.0
            else
              !--- Ocean or lake (with or without ice)
              maskrow(i,j) = 0.0
            endif
          enddo
        enddo

        !--- Get data from the monthly climatology file for GT, SIC and SICN
        !--- for the two months required for interpolation
        !--- gtrom, sicrom, sicnrom will contain previous mid month data
        !--- gtrol, sicrol, sicnrol will contain next mid month data (ie for mday)

        !--- gtrom --- previous mid month value
        rewind(nf21)
        call getfld2(nf21,gtrom,-1,mmd(mon1), &
                     nc4to8("  GT"),1,ibuf,maxx,ok)
        if (.not. ok) call xit('READ_SPEC_BC',-12)
        if (verbose.gt.1) then
          gavg = sum(gtrom)/size(gtrom)
          strng=' '
          write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8,a,g16.8)') &
            ibuf(1:8),'  avg=',gavg
          caller_line      = __LINE__
          call dbg_out(strng, caller_file_name, caller_line)
        endif

        !--- gtrol --- next mid month value
        rewind(nf21)
        call getfld2(nf21,gtrol,-1,mmd(mon2), &
                     nc4to8("  GT"),1,ibuf,maxx,ok)
        if (.not. ok) call xit('READ_SPEC_BC',-13)
        if (verbose.gt.1) then
          gavg = sum(gtrol)/size(gtrol)
          strng=' '
          write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8,a,g16.8)') &
            ibuf(1:8),'  avg=',gavg
          caller_line      = __LINE__
          call dbg_out(strng, caller_file_name, caller_line)
        endif

        !--- sicrom --- previous mid month value
        rewind(nf21)
        call getfld2(nf21,sicrom,-1,mmd(mon1), &
                     nc4to8(" SIC"),1,ibuf,maxx,ok)
        if (.not. ok) call xit('READ_SPEC_BC',-14)
        if (verbose.gt.1) then
          gavg = sum(sicrom)/size(sicrom)
          strng=' '
          write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8,a,g16.8)') &
            ibuf(1:8),'  avg=',gavg
          caller_line      = __LINE__
          call dbg_out(strng, caller_file_name, caller_line)
        endif

        !--- sicrol --- next mid month value
        rewind(nf21)
        call getfld2(nf21,sicrol,-1,mmd(mon2), &
                     nc4to8(" SIC"),1,ibuf,maxx,ok)
        if (.not. ok) call xit('READ_SPEC_BC',-15)
        if (verbose.gt.1) then
          gavg = sum(sicrol)/size(sicrol)
          strng=' '
          write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8,a,g16.8)') &
            ibuf(1:8),'  avg=',gavg
          caller_line      = __LINE__
          call dbg_out(strng, caller_file_name, caller_line)
        endif

        !--- sicnrom --- previous mid month value
        rewind(nf21)
        call getfld2(nf21,sicnrom,-1,mmd(mon1), &
                     nc4to8("SICN"),1,ibuf,maxx,ok)
        if (.not. ok) call xit('READ_SPEC_BC',-16)
        if (verbose.gt.1) then
          gavg = sum(sicnrom)/size(sicnrom)
          strng=' '
          write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8,a,g16.8)') &
            ibuf(1:8),'  avg=',gavg
          caller_line      = __LINE__
          call dbg_out(strng, caller_file_name, caller_line)
        endif

        !--- sicnrol --- next mid month value
        rewind(nf21)
        call getfld2(nf21,sicnrol,-1,mmd(mon2), &
                     nc4to8("SICN"),1,ibuf,maxx,ok)
        if (.not. ok) call xit('READ_SPEC_BC',-17)
        if (verbose.gt.1) then
          gavg = sum(sicnrol)/size(sicnrol)
          strng=' '
          write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8,a,g16.8)') &
            ibuf(1:8),'  avg=',gavg
          caller_line      = __LINE__
          call dbg_out(strng, caller_file_name, caller_line)
        endif

        !--- Interpolate GT to the current day so that input
        !--- points are defined with reasonable values
        !--- Ocean points are overwritten in PHSIL6
        gt(:,:) = w1*gtrom(:,:) + w2*gtrol(:,:)

        !--- Zero out SIC and SICN so that they will be zero over land
        !--- Ocean point are overwritten in PHSIL6
        sic(:,:)  = 0.0
        sicn(:,:) = 0.0

        if (verbose.gt.5) then
          gavg = sum(gt)/size(gt)
          strng=' '
          write(strng,'(a,i4,a,i3,a,g16.8)') &
           ' BEFORE PHSIL: year=',year,'  day=',day,'  avg   GT=',gavg
          caller_line      = __LINE__
          call dbg_out(strng, caller_file_name, caller_line)
          gavg = sum(sic)/size(sic)
          strng=' '
          write(strng,'(a,i4,a,i3,a,g16.8)') &
           ' BEFORE PHSIL: year=',year,'  day=',day,'  avg  SIC=',gavg
          caller_line      = __LINE__
          call dbg_out(strng, caller_file_name, caller_line)
          gavg = sum(sicn)/size(sicn)
          strng=' '
          write(strng,'(a,i4,a,i3,a,g16.8)') &
           ' BEFORE PHSIL: year=',year,'  day=',day,'  avg SICN=',gavg
          caller_line      = __LINE__
          call dbg_out(strng, caller_file_name, caller_line)
        endif

        !--- Zero out dsicrow (not used) prior to the call to PHSIL6
        dsicrow(:,:) = 0.0

        call phsil6 (  gt,   gtrol,   gtrom, &
                      sic,  sicrol,  sicrom, &
                     sicn, sicnrol, sicnrom, &
                     maskrow, gc, dsicrow, &
                     ilg,il1,il2,delt,gmt,iday,mday,sicn_crt)

        !--- phsil6 does not set gt over ocean ice points and so if the input
        !--- gt is below the freezing point of ocean water it will remain there
        !--- This is a problem because the value of gt returned to the atm should
        !--- be SST (ie not ground temp over the ice but sst below the ice)
        do j=1,lat
          do i=1,lon
            !--- Leave land points unmodified
            if ( gc(i,j) .lt. -0.5 ) cycle

            !--- Ensure that ocean surface temperature is not below the
            !--- the freezing point of sea water (GTFSW) at any ocean point
            gt(i,j) = max( gtfsw, gt(i,j) )

            if(sicn(i,j).ge.sicn_crt) then
              !--- Ice covered ocean grid cell
              !--- Under ice GT must be exactly the freezing point of sea water
              gt(i,j) = gtfsw
            endif
          enddo
        enddo

        if (verbose.gt.5) then
          gavg = sum(gt)/size(gt)
          strng=' '
          write(strng,'(a,i4,a,i3,a,g16.8)') &
           ' AFTER PHSIL: year=',year,'  day=',day,'  avg   GT=',gavg
          caller_line      = __LINE__
          call dbg_out(strng, caller_file_name, caller_line, &
                       year=year, mon=curr_mon)
          gavg = sum(sic)/size(sic)
          strng=' '
          write(strng,'(a,i4,a,i3,a,g16.8)') &
           ' AFTER PHSIL: year=',year,'  day=',day,'  avg  SIC=',gavg
          caller_line      = __LINE__
          call dbg_out(strng, caller_file_name, caller_line, &
                       year=year, mon=curr_mon)
          gavg = sum(sicn)/size(sicn)
          strng=' '
          write(strng,'(a,i4,a,i3,a,g16.8)') &
           ' AFTER PHSIL: year=',year,'  day=',day,'  avg SICN=',gavg
          caller_line      = __LINE__
          call dbg_out(strng, caller_file_name, caller_line, &
                       year=year, mon=curr_mon)
        endif

        if (verbose.gt.5) then
          strng=' '
          write(strng,'(a,i4,a,i3,a,1p4g16.8)') &
           ' AFTER PHSIL: year=',year,'  day=',day, &
           '  gc,gt,sic,sicn at (34,9): ', &
           gc(34,9),gt(34,9),sic(34,9),sicn(34,9)
          caller_line      = __LINE__
          call dbg_out(strng, caller_file_name, caller_line, &
                       year=year, mon=curr_mon)
          strng=' '
          write(strng,'(a,i4,a,i3,a,1p4g16.8)') &
           ' AFTER PHSIL: year=',year,'  day=',day, &
           '  gtrom,sicrom,sicnrom at (34,9): ', &
           gtrom(34,9),sicrom(34,9),sicnrom(34,9)
          caller_line      = __LINE__
          call dbg_out(strng, caller_file_name, caller_line, &
                       year=year, mon=curr_mon)
          strng=' '
          write(strng,'(a,i4,a,i3,a,1p4g16.8)') &
           ' AFTER PHSIL: year=',year,'  day=',day, &
           '  gtrol,sicrol,sicnrol at (34,9): ', &
           gtrol(34,9),sicrol(34,9),sicnrol(34,9)
          caller_line      = __LINE__
          call dbg_out(strng, caller_file_name, caller_line, &
                       year=year, mon=curr_mon)
        endif

        if (trim(adjustl(specified_bc_file)) .ne. "AN") then
          !--- Do not close the "AN" file but close all others
          !--- Close the file containing specified boundary conditions
          !--- If this file was "access"ed by cc_open above then the link
          !--- (or copy) will remain in the cwd and it will not need to be
          !--- "access"ed again (as long as the cwd exists).
          close(nf21)
        endif

      endif  !--- Monthly Climatologies

      !.......................................................................

      if (specified_bc .eq. 2) then
        !-----------------------------------------------------
        !--- Daily averaged climatological boundary conditions
        !-----------------------------------------------------

        if (verbose.gt.0) then
          write(strng,'(2a)') &
            "*** Reading Daily Climatological BC from file " &
            ,trim(specified_bc_file)
          caller_line      = __LINE__
          call dbg_out(strng, caller_file_name, caller_line)
        endif

        !--- open the file containing monthly averaged GT,SIC,SICN
        if (len_trim(specified_bc_file) .le. 0) then
          !--- the file name must be supplied by the user
          call xit("READ_SPEC_BC",-21)
        endif
        call cc_open(nf21,specified_bc_file,remote,verbose)

        !--- For climatological data the ibuf2 value is simply
        !--- the day of the year
        timestmp = day

        !--- Read daily average GT, SIC, SICN from a file
        rewind(nf21)
        call getfld2(nf21,gt,-1,timestmp,nc4to8("  GT"), &
                     1,ibuf,maxx,ok)
        if (.not. ok) call xit("READ_SPEC_BC",-22)

        if (verbose.gt.1) then
          strng=' '
          write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8)')ibuf(1:8)
          caller_line      = __LINE__
          call dbg_out(strng, caller_file_name, caller_line)
        endif

        rewind(nf21)
        call getfld2(nf21,sic,-1,timestmp,nc4to8(" SIC"), &
                     1,ibuf,maxx,ok)
        if (.not. ok) call xit("READ_SPEC_BC",-23)

        if (verbose.gt.1) then
          strng=' '
          write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8)')ibuf(1:8)
          caller_line      = __LINE__
          call dbg_out(strng, caller_file_name, caller_line)
        endif

        rewind(nf21)
        call getfld2(nf21,sicn,-1,timestmp,nc4to8("SICN"), &
                     1,ibuf,maxx,ok)
        if (.not. ok) call xit("READ_SPEC_BC",-24)

        if (verbose.gt.1) then
          strng=' '
          write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8)')ibuf(1:8)
          caller_line      = __LINE__
          call dbg_out(strng, caller_file_name, caller_line)
        endif

        !--- Close the file containing specified boundary conditions
        !--- If this file was "access"ed by cc_open above then the link
        !--- (or copy) will remain in the cwd and it will not need to be
        !--- "access"ed again (as long as the cwd exists).
        close(nf21)

        !--- Adjust GC values over ocean points so that GC indicates
        !--- open water (GC=0) when SICN =< SICN_CRT and indicates ice
        !--- covered ocean (GC=1) when SICN > SICN_CRT
        do j=1,lat
          do i=1,lon
            !--- Leave land and lake points unmodified
            if ( (gc(i,j) .lt. -0.5) .or. (gc(i,j) .gt. 1.5) ) cycle
            !--- Adjust GC to be consistent with SICN
            if(sicn(i,j).ge.sicn_crt) then
              !--- Ice covered ocean grid cell
              gc(i,j) = 1.0
            else
              !--- Open water ocean grid cell
              gc(i,j)  = 0.0
              !--- Force SNO to be zero over open water
              !--- This will avoid sporadic floating point errors in
              !--- class resulting from zero divides by rhosno
              sno(i,j) = 0.0
            endif
            !--- Ensure that ocean surface temperature is not below the
            !--- the freezing point of sea water (GTFSW) at any ocean point
            gt(i,j) = max( gtfsw, gt(i,j) )
          enddo
        enddo

      endif  !--- Daily Climatologies

      !.......................................................................

      if (specified_bc .eq. 3) then
        !-------------------------------------------------------
        !--- Monthly multi-year boundary conditions
        !-------------------------------------------------------

        if (verbose.gt.0) then
          write(strng,'(2a)') &
            "*** Reading monthly multi-year SST/SIC/SICN from file " &
            ,trim(specified_bc_file)
          caller_line      = __LINE__
          call dbg_out(strng, caller_file_name, caller_line)
        endif

        if (len_trim(specified_bc_file) .le. 0) then
          !--- the file name must be supplied by the user
          call xit("READ_SPEC_BC",-31)
        endif

        !--- open the file containing monthly averaged multi-year SST
        strng=trim(adjustl(specified_bc_file))//"_gt"
        call cc_open(nf21,strng,remote,verbose)
        rewind nf21

        !--- open the file containing monthly averaged multi-year SIC
        strng=trim(adjustl(specified_bc_file))//"_sic"
        call cc_open(nf22,strng,remote,verbose)
        rewind nf22

        !--- open the file containing monthly averaged multi-year SICN
        strng=trim(adjustl(specified_bc_file))//"_sicn"
        call cc_open(nf23,strng,remote,verbose)
        rewind nf23

        !--- The current day of the year is iday
        iday=day

        !--- The current year is iyear
        !--- specified_bc_year_offset is defined in com_cpl
        if ( specified_bc_years_in_loop > 0 ) then
!TODO--- Define year_offset such that the multi year boundary conditions will repeat
!TODO--- every specified_bc_years_in_loop years
write(6,*)"read_spec_bc: specified_bc_years_in_loop > 0 is not yet supported."
call xit("READ_SPEC_BC",-90)
          year_offset = (year - specified_bc_start_year) + specified_bc_year_offset
        else
          year_offset = specified_bc_year_offset
        endif
        iyear = year + year_offset - 1

        !--- Set delt and gmt such that phsil6 will interpolate to
        !--- the middle of the current day
        delt=0.0
        gmt=43200.0  !--- seconds in the current day

        !--- Define dimension sizes and array limits for PHSIL6
        ilg=lon*lat
        il1=1
        il2=ilg

write(6,*)"read_spec_bc: iyear,iday=",iyear,iday
call flush(6)

        !--- Determine mday, the first mid month value after the current day
        !--- and define mon1 and mon2, the two months to interpolate between
        !--- Determine weights for linear interpolation between mid month values
        w1=0.0
        w1=0.0
        mday=0
        mon1=0
        mon2=0
        do k=1,12
          if (k.eq.1) then
            mon1=12
            mon2=1
            if ( (iday.ge.mmd(mon1) .and. iday.le.365) .or. &
                 (iday .ge. 1 .and. iday.lt.mmd(mon2)) ) then
              mday=mmd(mon2)
              dd=(gmt+delt)/86400.0
              den=365 - mmd(mon1) + mmd(mon2)
              if (iday.ge.mmd(mon1) .and. iday.le.365) then
                !--- Last half of Dec
                w2=(float(iday-mmd(mon1))+dd)/den
              else
                !--- First half of Jan
                w2=(float(365-mmd(mon1)+iday)+dd)/den
              endif
              w1=1.0-w2
              exit
            endif
          else
            mon1=k-1
            mon2=k
            if ( iday.ge.mmd(mon1) .and. iday.lt.mmd(mon2)) then
              mday=mmd(mon2)
              dd=(gmt+delt)/86400.0
              den=mmd(mon2)-mmd(mon1)
              w2=(float(iday-mmd(mon1))+dd)/den
              w1=1.0-w2
              exit
            endif
          endif
        enddo
        if (mday.eq.0) call xit('READ_SPEC_BC',-32)

        !--- Determine the ibuf(2) values of the *rom and *rol records to be
        !--- read from the muti year GT, SIC and SICN data files
        if (mon1.eq.12) then
          !--- The first month is Dec of the previous year
          ib2rom = (iyear-1)*1000000 + mon1*10000 + 100
        else
          !--- The first month is mon1 of the current year
          ib2rom = iyear*1000000 + mon1*10000 + 100
        endif
        !--- The second month is always mon2 of the current year
        ib2rol = iyear*1000000 + mon2*10000 + 100

        if (verbose.gt.10) then
          strng=' '
          write(strng,'(a,i4,a,i3,a,3i5,a,2g16.8)') &
            ' year=',year,'  day=',day,'  mon1,mon2,mday: ', &
            mon1,mon2,mday,'  w1,w2: ',w1,w2
          caller_line      = __LINE__
          call dbg_out(strng, caller_file_name, caller_line)
        endif

        !--- Define the land mask maskrow (-1=land, 0=ocean) from gc
        do j=1,lat
          do i=1,lon
            if (gc(i,j) .lt. -0.5) then
              !--- Land
              maskrow(i,j) = -1.0
            else
              !--- Ocean or lake (with or without ice)
              maskrow(i,j) = 0.0
            endif
          enddo
        enddo

        !--- Get data from the monthly climatology file for GT, SIC and SICN
        !--- for the two months required for interpolation
        !--- gtrom, sicrom, sicnrom will contain previous mid month data
        !--- gtrol, sicrol, sicnrol will contain next mid month data (ie for mday)

        !--- gtrom --- previous mid month data
        rewind(nf21)
        call getfld2(nf21,gtrom,-1,ib2rom, &
                     nc4to8("  GT"),1,ibuf,maxx,ok)
        if (.not. ok) call xit('READ_SPEC_BC',-33)
        if (verbose.gt.1) then
          gavg = sum(gtrom)/size(gtrom)
          strng=' '
          write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8,a,g16.8)') &
            ibuf(1:8),'  avg=',gavg
          caller_line      = __LINE__
          call dbg_out(strng, caller_file_name, caller_line)
        endif

        !--- gtrol --- next mid month data
        rewind(nf21)
        call getfld2(nf21,gtrol,-1,ib2rol, &
                     nc4to8("  GT"),1,ibuf,maxx,ok)
        if (.not. ok) call xit('READ_SPEC_BC',-34)
        if (verbose.gt.1) then
          gavg = sum(gtrol)/size(gtrol)
          strng=' '
          write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8,a,g16.8)') &
            ibuf(1:8),'  avg=',gavg
          caller_line      = __LINE__
          call dbg_out(strng, caller_file_name, caller_line)
        endif

        !--- sicrom --- previous mid month data
        rewind(nf22)
        call getfld2(nf22,sicrom,-1,ib2rom, &
                     nc4to8(" SIC"),1,ibuf,maxx,ok)
        if (.not. ok) call xit('READ_SPEC_BC',-35)
        if (verbose.gt.1) then
          gavg = sum(sicrom)/size(sicrom)
          strng=' '
          write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8,a,g16.8)') &
            ibuf(1:8),'  avg=',gavg
          caller_line      = __LINE__
          call dbg_out(strng, caller_file_name, caller_line)
        endif

        !--- sicrol --- next mid month data
        rewind(nf22)
        call getfld2(nf22,sicrol,-1,ib2rol, &
                     nc4to8(" SIC"),1,ibuf,maxx,ok)
        if (.not. ok) call xit('READ_SPEC_BC',-36)
        if (verbose.gt.1) then
          gavg = sum(sicrol)/size(sicrol)
          strng=' '
          write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8,a,g16.8)') &
            ibuf(1:8),'  avg=',gavg
          caller_line      = __LINE__
          call dbg_out(strng, caller_file_name, caller_line)
        endif

        !--- sicnrom --- previous mid month data
        rewind(nf23)
        call getfld2(nf23,sicnrom,-1,ib2rom, &
                     nc4to8("SICN"),1,ibuf,maxx,ok)
        if (.not. ok) call xit('READ_SPEC_BC',-37)
        if (verbose.gt.1) then
          gavg = sum(sicnrom)/size(sicnrom)
          strng=' '
          write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8,a,g16.8)') &
            ibuf(1:8),'  avg=',gavg
          caller_line      = __LINE__
          call dbg_out(strng, caller_file_name, caller_line)
        endif

        !--- sicnrol --- next mid month data
        rewind(nf23)
        call getfld2(nf23,sicnrol,-1,ib2rol, &
                     nc4to8("SICN"),1,ibuf,maxx,ok)
        if (.not. ok) call xit('READ_SPEC_BC',-38)
        if (verbose.gt.1) then
          gavg = sum(sicnrol)/size(sicnrol)
          strng=' '
          write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8,a,g16.8)') &
            ibuf(1:8),'  avg=',gavg
          caller_line      = __LINE__
          call dbg_out(strng, caller_file_name, caller_line)
        endif

        !--- Close the files containing specified boundary conditions
        !--- If these files were "access"ed by cc_open above then the link
        !--- (or copy) will remain in the cwd and they will not need to be
        !--- "access"ed again (as long as the cwd exists).
        close(nf21)
        close(nf22)
        close(nf23)

        !--- Interpolate GT to the current day so that input
        !--- points are defined with reasonable values
        !--- Ocean points are overwritten in PHSIL6
        gt(:,:) = w1*gtrom(:,:) + w2*gtrol(:,:)

        !--- Zero out SIC and SICN so that they will be zero over land
        !--- Ocean point are overwritten in PHSIL6
        sic(:,:)  = 0.0
        sicn(:,:) = 0.0

        if (verbose.gt.5) then
          gavg = sum(gt)/size(gt)
          strng=' '
          write(strng,'(a,i4,a,i3,a,g16.8)') &
           ' BEFORE PHSIL: year=',year,'  day=',day,'  avg   GT=',gavg
          caller_line      = __LINE__
          call dbg_out(strng, caller_file_name, caller_line)
          gavg = sum(sic)/size(sic)
          strng=' '
          write(strng,'(a,i4,a,i3,a,g16.8)') &
           ' BEFORE PHSIL: year=',year,'  day=',day,'  avg  SIC=',gavg
          caller_line      = __LINE__
          call dbg_out(strng, caller_file_name, caller_line)
          gavg = sum(sicn)/size(sicn)
          strng=' '
          write(strng,'(a,i4,a,i3,a,g16.8)') &
           ' BEFORE PHSIL: year=',year,'  day=',day,'  avg SICN=',gavg
          caller_line      = __LINE__
          call dbg_out(strng, caller_file_name, caller_line)
        endif

        !--- Zero out dsicrow (not used) prior to the call to PHSIL6
        dsicrow(:,:) = 0.0

        call phsil6 (  gt,   gtrol,   gtrom, &
                      sic,  sicrol,  sicrom, &
                     sicn, sicnrol, sicnrom, &
                     maskrow, gc, dsicrow, &
                     ilg,il1,il2,delt,gmt,iday,mday,sicn_crt)

        !--- phsil6 does not set gt over ocean ice points and so if the input
        !--- gt is below the freezing point of ocean water it will remain there
        !--- This is a problem because the value of gt returned to the atm should
        !--- be SST (ie not ground temp over the ice but sst below the ice)
        do j=1,lat
          do i=1,lon
            !--- Leave land points unmodified
            if ( gc(i,j) .lt. -0.5 ) cycle

            !--- Ensure that ocean surface temperature is not below the
            !--- the freezing point of sea water (GTFSW) at any ocean point
            gt(i,j) = max( gtfsw, gt(i,j) )

            if(sicn(i,j).ge.sicn_crt) then
              !--- Ice covered ocean grid cell
              !--- Under ice GT must be exactly the freezing point of sea water
              gt(i,j) = gtfsw
            endif
          enddo
        enddo

        if (verbose.gt.5) then
          gavg = sum(gt)/size(gt)
          strng=' '
          write(strng,'(a,i4,a,i3,a,g16.8)') &
           ' AFTER PHSIL: year=',year,'  day=',day,'  avg   GT=',gavg
          caller_line      = __LINE__
          call dbg_out(strng, caller_file_name, caller_line)
          gavg = sum(sic)/size(sic)
          strng=' '
          write(strng,'(a,i4,a,i3,a,g16.8)') &
           ' AFTER PHSIL: year=',year,'  day=',day,'  avg  SIC=',gavg
          caller_line      = __LINE__
          call dbg_out(strng, caller_file_name, caller_line)
          gavg = sum(sicn)/size(sicn)
          strng=' '
          write(strng,'(a,i4,a,i3,a,g16.8)') &
           ' AFTER PHSIL: year=',year,'  day=',day,'  avg SICN=',gavg
          caller_line      = __LINE__
          call dbg_out(strng, caller_file_name, caller_line)
        endif

      endif  !--- Monthly multi-year boundary conditions

      !.......................................................................

      if (specified_bc .eq. 4) then
        !-------------------------------------------------------
        !--- Daily multi-year boundary conditions
        !-------------------------------------------------------

        !--- Given the day of the year determine the corresponding
        !--- month and day of the month
        month=0
        dom=0
        do i=1,12
          if (som(i).le.day .and. eom(i).ge.day) then
            month = i
            dom   = 1 + day - som(i)
            exit
          endif
        enddo
        if (month.lt.1 .or. month.gt.12) call xit("READ_SPEC_BC",-41)
        if (dom.lt.1 .or. dom.gt.31)     call xit("READ_SPEC_BC",-42)

        !--- Determine the timestamp (ibuf2 value) of the records to
        !--- be read from the daily data files
        timestmp = year*1000000 + month*10000 + dom*100

        if (verbose.gt.0) then
          write(strng,'(3a,i12)') &
            "*** Reading daily multi-year SST/SIC/SICN from file " &
            ,trim(specified_bc_file) &
            ,'   ibuf2=',timestmp
          caller_line      = __LINE__
          call dbg_out(strng, caller_file_name, caller_line)
          write(strng,'(a,3g12.4)')" day,month,dom: ",day,month,dom
          caller_line      = __LINE__
          call dbg_out(strng, caller_file_name, caller_line)
        endif

        if (len_trim(specified_bc_file) .le. 0) then
          !--- the file name must be supplied by the user
          call xit("READ_SPEC_BC",-43)
        endif

        !--- open the file containing daily averaged multi-year GT
        strng=trim(adjustl(specified_bc_file))//"_gt"
        call cc_open(nf21,strng,remote,verbose)
        rewind nf21

        call getfld2(nf21,gt,-1,timestmp, &
                     nc4to8("  GT"),1,ibuf,maxx,ok)
        if (.not. ok) call xit("READ_SPEC_BC",-44)
        close(nf21)

        if (verbose.gt.1) then
          gavg = sum(GT)/size(GT)
          strng=' '
          write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8,a,g12.4)') &
            ibuf(1:8),'  avg=',gavg
          caller_line      = __LINE__
          call dbg_out(strng, caller_file_name, caller_line)
        endif

        !--- open the file containing daily averaged multi-year SIC
        strng=trim(adjustl(specified_bc_file))//"_sic"
        call cc_open(nf21,strng,remote,verbose)
        rewind nf21

        call getfld2(nf21,sic,-1,timestmp, &
                     nc4to8(" SIC"),1,ibuf,maxx,ok)
        if (.not. ok) call xit("READ_SPEC_BC",-45)
        close(nf21)

        if (verbose.gt.1) then
          gavg = sum(SIC)/size(SIC)
          strng=' '
          write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8,a,g12.4)') &
            ibuf(1:8),'  avg=',gavg
          caller_line      = __LINE__
          call dbg_out(strng, caller_file_name, caller_line)
        endif

        !--- open the file containing daily averaged multi-year SICN
        strng=trim(adjustl(specified_bc_file))//"_sicn"
        call cc_open(nf21,strng,remote,verbose)
        rewind nf21

        call getfld2(nf21,sicn,-1,timestmp, &
                     nc4to8("SICN"),1,ibuf,maxx,ok)
        if (.not. ok) call xit("READ_SPEC_BC",-46)
        close(nf21)

        if (verbose.gt.1) then
          gavg = sum(SICN)/size(SICN)
          strng=' '
          write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8,a,g12.4)') &
            ibuf(1:8),'  avg=',gavg
          caller_line      = __LINE__
          call dbg_out(strng, caller_file_name, caller_line)
        endif

        !--- Adjust GC values over ocean points so that GC indicates
        !--- open water (GC=0) when SICN =< SICN_CRT and indicates ice
        !--- covered ocean (GC=1) when SICN > SICN_CRT
        do j=1,lat
          do i=1,lon
            !--- Leave land and lake points unmodified
            if ( (gc(i,j) .lt. -0.5) .or. (gc(i,j) .gt. 1.5) ) cycle
            !--- Adjust GC to be consistent with SICN
            if(sicn(i,j).ge.sicn_crt) then
              !--- Ice covered ocean grid cell
              gc(i,j) = 1.0
            else
              !--- Open water ocean grid cell
              gc(i,j)  = 0.0
              !--- Force SNO to be zero over open water
              !--- This will avoid sporadic floating point errors in
              !--- class resulting from zero divides by rhosno
              sno(i,j) = 0.0
            endif
            !--- Ensure that ocean surface temperature is not below the
            !--- the freezing point of sea water (GTFSW) at any ocean point
            gt(i,j) = max( gtfsw, gt(i,j) )
          enddo
        enddo

      endif  !--- Daily multi-year boundary conditions

      !.......................................................................
      !--- Force SNO to be zero over open water
      do j=1,lat
        do i=1,lon
          !--- Leave land points and ocean ice points unmodified
          if ( (gc(i,j) .lt. -0.5) .or. (gc(i,j) .gt. 0.5) ) cycle

          !--- No ice, open water ocean grid cell
          sno(i,j) = 0.0
        enddo
      enddo

      check_ice = .false.
      if (check_ice) then
        !--- Adjust values of SIC so they are consistent with those of SICN
        !--- Limit ice thickness to 6 meters
        do i=1,lon
          do j=1,lat

            if (gc(i,j) .lt. -0.5) then
              !--- Ensure both SIC and SICN are zero over land
              sic (i,j)=0.0
              sicn(i,j)=0.0 !--- also make inflated values consistent
            endif

            if (sicn(i,j) .le. 0.0) then
              !--- Ensure SIC=0 when SICN=0
              sic(i,j)=0.0
            endif

            if (sicn(i,j) .lt. sicn_crt) then
              !--- When SICN < SICN_CRT set SIC = a number between 0 and 30
              sic(i,j) = min(sic(i,j),30.0)
            endif

            if (sicn(i,j) .eq. sicn_crt) then
              !--- When SICN = SICN_CRT set SIC = SIC_CRT = 45
              sic(i,j) = 45.0
            endif

            if (sicn(i,j) .gt. sicn_crt) then
              !--- When SICN > SICN_CRT set SIC = a number greater than SIC_CRT
              sic(i,j) = max(sic(i,j),45.0)

              !--- Ensure SIC will produce a maximum ice thickness of 6m
              !--- ice thickness:       h = SIC/(rho_ice*SICN)
              !--- ice density:   rho_ice = 913 kg/m**3
              sicmax=6.0*913.0*sicn(i,j)
              sic(i,j) = min(sic(i,j),sicmax)
            endif

          enddo
        enddo
      endif

      !--- Zero out the RES field
      res(:,:)=0.0

      !--- Clean up
      deallocate( wrk3d_gt )
      deallocate( wrk3d_sic )
      deallocate( wrk3d_sicn )
      deallocate( wrk2d )

    end subroutine read_spec_bc

    !***********************************************************************
    ! Write coupler debugging output to a text file
    !***********************************************************************
    subroutine dbg_out(msg, caller, line, year, mon)
      character*(*) :: msg, caller
      integer :: line
      integer, optional :: year, mon

      !--- Local
      character(256),save :: runid=' ', fout=' '
      integer, save :: NFDBG = 557
      logical, save :: first_call=.true.

      character(256) :: usr_home, fname
      character(10)  :: curr_date=' ', curr_time=' '

      !--- Set runid
#ifdef _RUNID_
      !--- The user has supplied a value for _RUNID_
#define QUOTEMAC(x) #x
#define QUOTEMACVAL(x) QUOTEMAC(x)
      runid= QUOTEMACVAL(_RUNID_)
#else
      runid=' '
#endif

      if (first_call) then
        first_call = .false.

        !--- Determine the output file name
        if ( present(year) .and. present(mon) ) then
          write(fname,'(a,i4.4,a,i2.2)')'dbg_out_cpl_',year,'_m',mon
        else if ( present(year) ) then
          write(fname,'(a,i4.4)')'dbg_out_cpl_',year
        else if (present(mon) ) then
          write(fname,'(a,i2.2)')'dbg_out_cpl_m',mon
        else
          fname='dbg_out_cpl'
        endif
        if (len_trim(runid).gt.0) then
          fname=trim(fname)//'_'//trim(adjustl(runid))
        endif

        usr_home=' '
        call getenv('HOME', usr_home)
        if (len_trim(usr_home).gt.0) then
          !--- If we can get the value of the environment variable HOME
          !--- then create the debug output file relative to the
          !--- invoking users home dir
          fout=trim(adjustl(usr_home))//'/tmp/'//trim(adjustl(fname))
        else
          !--- Otherwise the debug output file goes into the cwd
          fout=trim(adjustl(fname))
        endif

        !--- Create the output file, overwriting any existing file
        open(NFDBG,file=trim(fout),form='formatted',position='REWIND')
        call date_and_time(curr_date, curr_time)
        write(NFDBG,'(4a)')" DATE: ",curr_date,"   TIME: ",curr_time
        close(NFDBG)

      endif

      open(NFDBG,file=trim(fout),form='formatted',position='APPEND')
      if (len_trim(msg).gt.0) then
        write(NFDBG,'(2a,i6,1x,a)')trim(caller),':',line,trim(msg)
      else
        write(NFDBG,'(2a,i6)')trim(caller),':',line
      endif
      close(NFDBG)

    end subroutine dbg_out

end module atm_f_data
