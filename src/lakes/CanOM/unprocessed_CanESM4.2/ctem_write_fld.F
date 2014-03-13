#include "CPP_I"
#include "CPP_I_coupler"
      subroutine ctem_write_fld(ryear,rday,fcok,ctem_write_type,
     &                          ctem_local_file,year,month,verbose)
c***********************************************************************
c Write daily CTEM data to a file.
c
c Larry Solheim Nov,2011
c***********************************************************************

        implicit none

        interface
          subroutine dbg_out(msg, caller, line, year, mon)
            character*(*) :: msg, caller
            integer :: line
            integer, optional :: year, mon
          end subroutine dbg_out
        end interface

        !--- Atm grid size macros (_LON_,_LAT_) are defined in CPP_I_coupler
        integer, parameter :: lon= _LON_ , lat= _LAT_

        !--- Input/Output

        !--- current year and day of year
        real    :: ryear, rday
        integer ::  year,  day

        !--- Surface carbon flux (diagnostic)
        real :: fcok(lon,lat)

        !--- ctem_write_type is currently not used but may be in the future
        integer :: ctem_write_type

        !--- Name of a file to contain the boundary data
        character*(*) :: ctem_local_file

        !--- The year and month read is returned
        integer :: month

        !--- provide debugging/diagnostic info when verbose > 0
        integer :: verbose

        !--- local
        logical :: remote, ok
        character(len=512) :: strng
        character(len=512) :: caller_file_name = 
     &  __FILE__
        integer :: caller_line
        integer :: idx1, idx2, idx3, dom, ib2, iuout
        integer :: newunit
        real :: gavg
        integer :: nc4to8
        external   nc4to8

        !--- Day of the year corresponding to the start of each month
        integer, parameter, dimension(12) :: som =
     &    (/ 1, 32, 60, 91, 121, 152, 182, 213, 244, 274, 305, 335 /)

        !--- Day of the year corresponding to the end of each month
        integer, parameter, dimension(12) :: eom =
     &    (/31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334, 365 /)

        !--- Length of each month
        integer, parameter, dimension(12) :: lom =
     &    (/ 31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31 /)

        integer, parameter :: maxx=131328  !--- 256x513
        integer :: ibuf(8),idat(maxx)
        common /icom/ ibuf,idat

c.......ctem.h contains definitions for all arrays that are required to hold
c       the data that will be sent back to the atmosphere by ctem_send_fld.
c       These arrays are written to a data file by this routine.
c         FCANMXARY(lon, lat, ic+1)    in common /CTEM14/  output name "FCAN"
c          ZOLNCARY(lon, lat, ic)      in common /CTEM14/  output name "ZOLN"
c           AILCARY(lon, lat, ic)      in common /CTEM14/  output name " AIL"
c         CMASVGARY(lon, lat, ic)      in common /CTEM14/  output name "CMAS"
c         ALVISCARY(lon, lat, ic+1)    in common /CTEM14/  output name "ALVC"
c         ALNIRCARY(lon, lat, ic+1)    in common /CTEM14/  output name "ALNC"
c           CURFRAC(lon, lat, icc)     in common /CTEM11/  output name "FRAC"
c          AILCGARY(lon, lat, icc)     in common /CTEM14/  output name "ALIG"
c           SLAIARY(lon, lat, icc)     in common /CTEM14/  output name "SLAI"
c          RMATCARY(lon, lat, ic, ig)  in common /CTEM14/  output name "RMAT"
c        RMATCTMARY(lon, lat, icc, ig) in common /CTEM14/  output name "RMTC"
c           PAICARY(lon, lat, ic)      in common /CTEM14/  output name "PAIC"
c          SLAICARY(lon, lat, ic)      in common /CTEM14/  output name "SLAC"
c           CFNBARY(lon, lat)          in common /CTEM14/  output name "CFNB"
c              FCOK(lon, lat)          sub parameter list  output name "FCOK"
c
c       The following dimension sizes are also define as parameters in ctem.h
c       icc = 9
c        ig = 3
c        ic = 4

#include "ctem.h"

        real, allocatable, dimension(:,:) :: wrk2d

c.......Get an available unit number for the CTEM output data
        iuout = newunit(20)

c.......year/day as integer
        year=nint(ryear)
        day=nint(rday)

c.......Check on input values
        if (year.lt.1) then
          write(6,*)'CTEM_WRITE_FLD: year=',year,' is out of range.'
          call xit("CTEM_WRITE_FLD",-1)
        endif
        if (day.lt.1 .or. day.gt.365) then
          write(6,*)'CTEM_WRITE_FLD: day=',day,' is out of range.'
          call xit("CTEM_WRITE_FLD",-2)
        endif
!--- ctem_write_type may be used at a later date
!--- (e.g. are we writing a climatology or multi year data)
!-keep-        if (ctem_write_type.lt.1 .or. ctem_write_type.gt.2) then
!-keep-          write(6,*)'CTEM_WRITE_FLD: ctem_write_type=',ctem_write_type
!-keep-     &      ,' is out of range.'
!-keep-           call xit("CTEM_WRITE_FLD",-3)
!-keep-        endif
        if (len_trim(ctem_local_file) .le. 0) then
          !--- the file name must be supplied by the user
          call xit("CTEM_WRITE_FLD",-4)
        endif

c.......Allocate local space
        allocate( wrk2d(lon,lat) )

c.......................................................................

        !--- Given the day of the year determine the corresponding
        !--- month and day of the month
        month=0
        dom=0
        do idx1=1,12
          if (som(idx1).le.day .and. eom(idx1).ge.day) then
            month = idx1
            dom   = 1 + day - som(idx1)
            exit
          endif
        enddo
        if (month.lt.1 .or. month.gt.12) then
          write(6,*)'ctem_write_fld: month = ',month,' is out of range.'
          call xit("CTEM_WRITE_FLD",-5)
        endif
        if (dom.lt.1 .or. dom.gt.lom(month)) then
          write(6,*)'ctem_write_fld: dom = ',dom,' is out of range.'
          call xit("CTEM_WRITE_FLD",-6)
        endif

        !--- Determine the timestamp (ibuf2 value) of the records to be written
        ib2 = year*1000000 + month*10000 + dom*100

        if (verbose.gt.0) then
          write(strng,'(3a,i12)')
     &      "*** Writing CTEM fields to file "
     &      ,trim(ctem_local_file),'   ibuf2=',ib2
          caller_line = __LINE__
          call dbg_out(strng,caller_file_name,caller_line,year,month)
          if (verbose.gt.1) write(6,*)trim(strng)
          write(strng,'(a,4i6)')" year,day,month,dom: ",
     &                            year,day,month,dom
          caller_line = __LINE__
          call dbg_out(strng,caller_file_name,caller_line,year,month)
          if (verbose.gt.1) write(6,*)trim(strng)
        endif

        !--- Open the local file containing CTEM data
        !--- Always append to this file
        open(iuout,file=trim(ctem_local_file),
     &       form='unformatted',position='append')

c.......................................................................
c       Write CTEM fields for the current time to the output file
c
c       The order of fields written by ctem_write_fld must be identical
c       to that read by ctem_read_fld
c.......................................................................

        !--- Write FCANMXARY(lon, lat, ic+1)
        do idx1=1,ic+1
          wrk2d(1:lon,1:lat) = FCANMXARY(1:lon,1:lat,idx1)
          call setlab(ibuf,nc4to8("GRID"),ib2,nc4to8("FCAN"),idx1,
     &                lon,lat,0,1)
          call putfld2(iuout,wrk2d,ibuf,maxx)

          if (verbose.gt.1) then
            gavg = sum(wrk2d)/size(wrk2d)
            strng=' '
            write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8,a,1pg16.8)')
     &        ibuf(1:8),'  avg=',gavg
            caller_line      = __LINE__
            call dbg_out(strng,caller_file_name,caller_line,year,month)
            if (verbose.gt.2) write(6,*)trim(strng)
          endif
        enddo

        !--- Write ZOLNCARY(lon, lat, ic)
        do idx1=1,ic
          wrk2d(1:lon,1:lat) = ZOLNCARY(1:lon,1:lat,idx1)
          call setlab(ibuf,nc4to8("GRID"),ib2,nc4to8("ZOLN"),idx1,
     &                lon,lat,0,1)
          call putfld2(iuout,wrk2d,ibuf,maxx)

          if (verbose.gt.1) then
            gavg = sum(wrk2d)/size(wrk2d)
            strng=' '
            write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8,a,1pg16.8)')
     &        ibuf(1:8),'  avg=',gavg
            caller_line      = __LINE__
            call dbg_out(strng,caller_file_name,caller_line,year,month)
            if (verbose.gt.2) write(6,*)trim(strng)
          endif
        enddo

        !--- Write AILCARY(lon, lat, ic)
        do idx1=1,ic
          wrk2d(1:lon,1:lat) = AILCARY(1:lon,1:lat,idx1)
          call setlab(ibuf,nc4to8("GRID"),ib2,nc4to8(" AIL"),idx1,
     &                lon,lat,0,1)
          call putfld2(iuout,wrk2d,ibuf,maxx)

          if (verbose.gt.1) then
            gavg = sum(wrk2d)/size(wrk2d)
            strng=' '
            write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8,a,1pg16.8)')
     &        ibuf(1:8),'  avg=',gavg
            caller_line      = __LINE__
            call dbg_out(strng,caller_file_name,caller_line,year,month)
            if (verbose.gt.2) write(6,*)trim(strng)
          endif
        enddo

        !--- Write CMASVGARY(lon, lat, ic)
        do idx1=1,ic
          wrk2d(1:lon,1:lat) = CMASVGARY(1:lon,1:lat,idx1)
          call setlab(ibuf,nc4to8("GRID"),ib2,nc4to8("CMAS"),idx1,
     &                lon,lat,0,1)
          call putfld2(iuout,wrk2d,ibuf,maxx)

          if (verbose.gt.1) then
            gavg = sum(wrk2d)/size(wrk2d)
            strng=' '
            write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8,a,1pg16.8)')
     &        ibuf(1:8),'  avg=',gavg
            caller_line      = __LINE__
            call dbg_out(strng,caller_file_name,caller_line,year,month)
            if (verbose.gt.2) write(6,*)trim(strng)
          endif
        enddo

        !--- Write ALVISCARY(lon, lat, ic+1)
        do idx1=1,ic+1
          wrk2d(1:lon,1:lat) = ALVISCARY(1:lon,1:lat,idx1)
          call setlab(ibuf,nc4to8("GRID"),ib2,nc4to8("ALVC"),idx1,
     &                lon,lat,0,1)
          call putfld2(iuout,wrk2d,ibuf,maxx)

          if (verbose.gt.1) then
            gavg = sum(wrk2d)/size(wrk2d)
            strng=' '
            write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8,a,1pg16.8)')
     &        ibuf(1:8),'  avg=',gavg
            caller_line      = __LINE__
            call dbg_out(strng,caller_file_name,caller_line,year,month)
            if (verbose.gt.2) write(6,*)trim(strng)
          endif
        enddo

        !--- Write ALNIRCARY(lon, lat, ic+1)
        do idx1=1,ic+1
          wrk2d(1:lon,1:lat) = ALNIRCARY(1:lon,1:lat,idx1)
          call setlab(ibuf,nc4to8("GRID"),ib2,nc4to8("ALNC"),idx1,
     &                lon,lat,0,1)
          call putfld2(iuout,wrk2d,ibuf,maxx)

          if (verbose.gt.1) then
            gavg = sum(wrk2d)/size(wrk2d)
            strng=' '
            write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8,a,1pg16.8)')
     &        ibuf(1:8),'  avg=',gavg
            caller_line      = __LINE__
            call dbg_out(strng,caller_file_name,caller_line,year,month)
            if (verbose.gt.2) write(6,*)trim(strng)
          endif
        enddo

        !--- Write CURFRAC(lon, lat, icc)
        do idx1=1,icc
          wrk2d(1:lon,1:lat) = CURFRAC(1:lon,1:lat,idx1)
          call setlab(ibuf,nc4to8("GRID"),ib2,nc4to8("FRAC"),idx1,
     &                lon,lat,0,1)
          call putfld2(iuout,wrk2d,ibuf,maxx)

          if (verbose.gt.1) then
            gavg = sum(wrk2d)/size(wrk2d)
            strng=' '
            write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8,a,1pg16.8)')
     &        ibuf(1:8),'  avg=',gavg
            caller_line      = __LINE__
            call dbg_out(strng,caller_file_name,caller_line,year,month)
            if (verbose.gt.2) write(6,*)trim(strng)
          endif
        enddo

        !--- Write AILCGARY(lon, lat, icc)
        do idx1=1,icc
          wrk2d(1:lon,1:lat) = AILCGARY(1:lon,1:lat,idx1)
          call setlab(ibuf,nc4to8("GRID"),ib2,nc4to8("ALIG"),idx1,
     &                lon,lat,0,1)
          call putfld2(iuout,wrk2d,ibuf,maxx)

          if (verbose.gt.1) then
            gavg = sum(wrk2d)/size(wrk2d)
            strng=' '
            write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8,a,1pg16.8)')
     &        ibuf(1:8),'  avg=',gavg
            caller_line      = __LINE__
            call dbg_out(strng,caller_file_name,caller_line,year,month)
            if (verbose.gt.2) write(6,*)trim(strng)
          endif
        enddo

        !--- Write SLAIARY(lon, lat, icc)
        do idx1=1,icc
          wrk2d(1:lon,1:lat) = SLAIARY(1:lon,1:lat,idx1)
          call setlab(ibuf,nc4to8("GRID"),ib2,nc4to8("SLAI"),idx1,
     &                lon,lat,0,1)
          call putfld2(iuout,wrk2d,ibuf,maxx)

          if (verbose.gt.1) then
            gavg = sum(wrk2d)/size(wrk2d)
            strng=' '
            write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8,a,1pg16.8)')
     &        ibuf(1:8),'  avg=',gavg
            caller_line      = __LINE__
            call dbg_out(strng,caller_file_name,caller_line,year,month)
            if (verbose.gt.2) write(6,*)trim(strng)
          endif
        enddo

        !--- Write RMATCARY(lon, lat, ic, ig)
        do idx1=1,ig
          do idx2=1,ic
            !--- idx3 will be used for the ibuf4 value, which will encode the
            !--- 2 dimensions for ic and ig as follows (ic varying fastest)
            idx3 = 100*idx1 + idx2
            wrk2d(1:lon,1:lat) = RMATCARY(1:lon,1:lat,idx2,idx1)
            call setlab(ibuf,nc4to8("GRID"),ib2,nc4to8("RMAT"),idx3,
     &                  lon,lat,0,1)
            call putfld2(iuout,wrk2d,ibuf,maxx)

            if (verbose.gt.1) then
              gavg = sum(wrk2d)/size(wrk2d)
              strng=' '
              write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8,a,1pg16.8)')
     &          ibuf(1:8),'  avg=',gavg
              caller_line      = __LINE__
              call dbg_out(strng,caller_file_name,caller_line,
     &                     year,month)
              if (verbose.gt.2) write(6,*)trim(strng)
            endif
          enddo
        enddo

        !--- Write RMATCTMARY(lon, lat, icc, ig)
        do idx1=1,ig
          do idx2=1,icc
            !--- idx3 will be used for the ibuf4 value, which will encode the
            !--- 2 dimensions for icc and ig as follows (icc varying fastest)
            idx3 = 100*idx1 + idx2
            wrk2d(1:lon,1:lat) = RMATCTMARY(1:lon,1:lat,idx2,idx1)
            call setlab(ibuf,nc4to8("GRID"),ib2,nc4to8("RMTC"),idx3,
     &                  lon,lat,0,1)
            call putfld2(iuout,wrk2d,ibuf,maxx)

            if (verbose.gt.1) then
              gavg = sum(wrk2d)/size(wrk2d)
              strng=' '
              write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8,a,1pg16.8)')
     &          ibuf(1:8),'  avg=',gavg
              caller_line      = __LINE__
              call dbg_out(strng,caller_file_name,caller_line,
     &                     year,month)
              if (verbose.gt.2) write(6,*)trim(strng)
            endif
          enddo
        enddo

        !--- Write PAICARY(lon, lat, ic)
        do idx1=1,ic
          wrk2d(1:lon,1:lat) = PAICARY(1:lon,1:lat,idx1)
          call setlab(ibuf,nc4to8("GRID"),ib2,nc4to8("PAIC"),idx1,
     &                lon,lat,0,1)
          call putfld2(iuout,wrk2d,ibuf,maxx)

          if (verbose.gt.1) then
            gavg = sum(wrk2d)/size(wrk2d)
            strng=' '
            write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8,a,1pg16.8)')
     &        ibuf(1:8),'  avg=',gavg
            caller_line      = __LINE__
            call dbg_out(strng,caller_file_name,caller_line,year,month)
            if (verbose.gt.2) write(6,*)trim(strng)
          endif
        enddo

        !--- Write SLAICARY(lon, lat, ic)
        do idx1=1,ic
          wrk2d(1:lon,1:lat) = SLAICARY(1:lon,1:lat,idx1)
          call setlab(ibuf,nc4to8("GRID"),ib2,nc4to8("SLAC"),idx1,
     &                lon,lat,0,1)
          call putfld2(iuout,wrk2d,ibuf,maxx)

          if (verbose.gt.1) then
            gavg = sum(wrk2d)/size(wrk2d)
            strng=' '
            write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8,a,1pg16.8)')
     &        ibuf(1:8),'  avg=',gavg
            caller_line      = __LINE__
            call dbg_out(strng,caller_file_name,caller_line,year,month)
            if (verbose.gt.2) write(6,*)trim(strng)
          endif
        enddo

        !--- Write CFNBARY(lon, lat)
        wrk2d(1:lon,1:lat) = CFNBARY(1:lon,1:lat)
        call setlab(ibuf,nc4to8("GRID"),ib2,nc4to8("CFNB"),1,
     &              lon,lat,0,1)
        call putfld2(iuout,wrk2d,ibuf,maxx)

        if (verbose.gt.1) then
          gavg = sum(wrk2d)/size(wrk2d)
          strng=' '
          write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8,a,1pg16.8)')
     &      ibuf(1:8),'  avg=',gavg
          caller_line      = __LINE__
          call dbg_out(strng,caller_file_name,caller_line,year,month)
          if (verbose.gt.2) write(6,*)trim(strng)
        endif

        !--- Write FCOK(lon, lat)
        wrk2d(1:lon,1:lat) = FCOK(1:lon,1:lat)
        call setlab(ibuf,nc4to8("GRID"),ib2,nc4to8("FCOK"),1,
     &              lon,lat,0,1)
        call putfld2(iuout,wrk2d,ibuf,maxx)

        if (verbose.gt.1) then
          gavg = sum(wrk2d)/size(wrk2d)
          strng=' '
          write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8,a,1pg16.8)')
     &      ibuf(1:8),'  avg=',gavg
          caller_line      = __LINE__
          call dbg_out(strng,caller_file_name,caller_line,year,month)
          if (verbose.gt.2) write(6,*)trim(strng)
        endif

        !--- Close the file containing output CTEM data
        close(iuout)

        !--- Deallocate work space
        deallocate( wrk2d )

      end
