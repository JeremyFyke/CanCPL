#include "CPP_I"
#include "CPP_I_coupler"
      subroutine ctem_read_fld(ryear,rday,fcok,ctem_read_type,
     &                         ctem_read_file,verbose)
c***********************************************************************
c Read daily CTEM data from a file.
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

        !--- An integer flag to indicate the type of data
        !--- to be read from the file
        !--- ctem_read_type = 1 ...Daily climatology (365 daily averages)
        !--- ctem_read_type = 2 ...multi-year daily data
        integer :: ctem_read_type

        !--- Name of a file (or file prefix for multi-year data)
        !--- containing CTEM input data
        character(*) :: ctem_read_file

        !--- provide debugging/diagnostic info when verbose > 0
        integer :: verbose

        !--- local
        logical :: remote, ok
        character(len=512) :: strng
        character(len=512) :: caller_file_name = 
     &  __FILE__
        integer :: caller_line
        integer :: idx1, idx2, idx3, month, dom, ib2, iuin
        integer :: newunit
        real :: gavg
        integer :: nc4to8
        external   nc4to8

        !--- Local variable to contain the name of the input file
        character(len=512) :: local_read_file

        !--- This will be used to keep track of the year specified
        !--- by the ibuf2 value found in a climatology data file
        !--- This will allow ibuf2 values in YYYYMMDDHH format for
        !--- for both climatological and multi-year data
        integer, save :: year_file=-999

        !--- Work space
        real, allocatable, dimension(:,:) :: wrk2d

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
c       These arrays are ovewritten here with data read from a file.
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

c.......Get an available unit number for the CTEM input data
        iuin = newunit(20)

c.......year/day as integer
        year=nint(ryear)
        day=nint(rday)

c.......Check on input values
        if (year.lt.1) then
          write(6,*)'CTEM_READ_FLD: year=',year,' is out of range.'
          call xit("CTEM_READ_FLD",-1)
        endif
        if (day.lt.1 .or. day.gt.365) then
          write(6,*)'CTEM_READ_FLD: day=',day,' is out of range.'
          call xit("CTEM_READ_FLD",-2)
        endif
        if (ctem_read_type.lt.1 .or. ctem_read_type.gt.3) then
          write(6,*)'CTEM_READ_FLD: ctem_read_type=',ctem_read_type
     &      ,' is out of range.'
           call xit("CTEM_READ_FLD",-3)
        endif
        if (len_trim(ctem_read_file) .le. 0) then
          !--- the file name must be supplied by the user
          call xit("CTEM_READ_FLD",-4)
        endif

c.......Allocate local space
        allocate( wrk2d(lon,lat) )

c.......................................................................
c....... Read climatological or multi year data
c....... depending on the value of ctem_read_type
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
          write(6,*)'ctem_read_fld: month = ',month,' is out of range.'
          call xit("CTEM_READ_FLD",-5)
        endif
        if (dom.lt.1 .or. dom.gt.lom(month)) then
          write(6,*)'ctem_read_fld: dom = ',dom,' is out of range.'
          call xit("CTEM_READ_FLD",-6)
        endif

        !--- The string ctem_read_file will contain a complete file name
        !--- or a file name prefix, depending on the value of ctem_read_type
        if (ctem_read_type .eq. 1) then
          !--- When a climatology file is read, ctem_read_file
          !--- will contain the complete file name
          local_read_file = trim(ctem_read_file)
        else if (ctem_read_type .eq. 2) then
          !--- When monthly multi-year data is read, ctem_read_file will contain
          !--- the file name prefix. The file read will be that prefix with an
          !--- underscore, the current year and current month appened to it.
          !--- A single year of CTEM data is around 2GB at T63, therefore
          !--- multi-year files will quickly grow too large to handle.
          !--- These files are broken up into monthly segments to avoid this problem.
          strng=' '
          write(strng,'(a,i4.4,a,i2.2)')"_",year,"_m",month
          local_read_file = trim(ctem_read_file)//trim(strng)
        else if (ctem_read_type .eq. 3) then
          !--- When multi-year data is read is read from files containing a single
          !--- year of data per file, ctem_read_file will contain a file name prefix.
          !--- The file read will be that prefix followed by an underscore and then
          !--- the current year.
          strng=' '
          write(strng,'(a,i4.4)')"_",year
          local_read_file = trim(ctem_read_file)//trim(strng)
        endif

        !--- open the file containing CTEM data
        call ccopen(iuin,trim(local_read_file),remote,verbose)

        !--- rewind(iuin)

        if (ctem_read_type .eq. 1) then
          !---------------------------------
          !--- Daily climatological data ---
          !---------------------------------

          if (year_file .eq.-999) then
            !--- Read a single record from the input file
            !--- to get a value for year_file from ibuf2
            call getfld2(iuin,wrk2d,-1,-1,-1,-1,ibuf,maxx,ok)
            if (.not.ok) then
              if (verbose.gt.0) then
                write(strng,'(2a)')
     &            "Error reading first record in ",trim(local_read_file)
                caller_line      = __LINE__
                call dbg_out(strng, caller_file_name, caller_line,
     &                       year, month)
              endif
              write(6,'(2a)')
     &            "Error reading first record in ",trim(local_read_file)
              call xit("CTEM_READ_FLD",-7)
            endif
            year_file = ibuf(2)/1000000

            !--- Reposition the file to the start of the record just read
            backspace(iuin)
            backspace(iuin)

            if (verbose.gt.0) then
              write(strng,'(a,2i10)')
     &          "  ibuf(2),year_file = ",ibuf(2),year_file
              caller_line      = __LINE__
              call dbg_out(strng, caller_file_name, caller_line,
     &                     year, month)
            endif
          endif

          !--- For climatological data use year_file to determine
          !--- the ibuf2 value for records to be read
          ib2 = year_file*1000000 + month*10000 + dom*100

          if (verbose.gt.0) then
            write(strng,'(3a,i12)')
     &        "*** Reading daily Climatological CTEM fields from file "
     &        ,trim(local_read_file),'   ibuf2=',ib2
            caller_line      = __LINE__
            call dbg_out(strng, caller_file_name, caller_line,
     &                   year, month)
          endif

        else if (ctem_read_type .eq. 2) then
          !------------------------------------------------------
          !--- Daily multi-year data read from monthly files ---
          !------------------------------------------------------

          !--- Determine the timestamp (ibuf2 value) of the records to
          !--- be read from the daily data files
          ib2 = year*1000000 + month*10000 + dom*100

          if (verbose.gt.0) then
            write(strng,'(3a,i12)')
     &    "*** Reading daily multi-year CTEM fields from monthly files "
     &        ,trim(local_read_file),'   ibuf2=',ib2
            caller_line      = __LINE__
            call dbg_out(strng, caller_file_name, caller_line,
     &                   year, month)
            write(strng,'(a,3g12.4)')" day,month,dom: ",day,month,dom
            caller_line      = __LINE__
            call dbg_out(strng, caller_file_name, caller_line,
     &                   year, month)
          endif

        else if (ctem_read_type .eq. 3) then
          !-----------------------------------------------------
          !--- Daily multi-year data read from yearly files ---
          !-----------------------------------------------------

          !--- Determine the timestamp (ibuf2 value) of the records to
          !--- be read from the daily data files
          ib2 = year*1000000 + month*10000 + dom*100

          if (verbose.gt.0) then
            write(strng,'(3a,i12)')
     &    "*** Reading daily multi-year CTEM fields from yearly files "
     &        ,trim(local_read_file),'   ibuf2=',ib2
            caller_line      = __LINE__
            call dbg_out(strng, caller_file_name, caller_line,
     &                   year, month)
            write(strng,'(a,3g12.4)')" day,month,dom: ",day,month,dom
            caller_line      = __LINE__
            call dbg_out(strng, caller_file_name, caller_line,
     &                   year, month)
          endif

        endif

c........................................................................
c       Read CTEM fields for the current time (current ib2) from the file
c
c       The order of fields read by ctem_read_fld must be identical to
c       that written by ctem_write_fld
c........................................................................

        !--- Read FCANMXARY(lon, lat, ic+1)
        do idx1=1,ic+1
          call getfld2(iuin,wrk2d,nc4to8("GRID"),ib2,nc4to8("FCAN"),
     &                 idx1,ibuf,maxx,ok)
          if (.not. ok) call xit("CTEM_READ_FLD",-22)
          FCANMXARY(1:lon,1:lat,idx1) = wrk2d(1:lon,1:lat)

          if (verbose.gt.1) then
            gavg = sum(wrk2d)/size(wrk2d)
            strng=' '
            write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8,a,1pg16.8)')
     &        ibuf(1:8),'  avg=',gavg
            caller_line      = __LINE__
            call dbg_out(strng, caller_file_name, caller_line,
     &                   year, month)
          endif
        enddo

        !--- Read ZOLNCARY(lon, lat, ic)
        do idx1=1,ic
          call getfld2(iuin,wrk2d,nc4to8("GRID"),ib2,nc4to8("ZOLN"),
     &                 idx1,ibuf,maxx,ok)
          if (.not. ok) call xit("CTEM_READ_FLD",-22)
          ZOLNCARY(1:lon,1:lat,idx1) = wrk2d(1:lon,1:lat)

          if (verbose.gt.1) then
            gavg = sum(wrk2d)/size(wrk2d)
            strng=' '
            write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8,a,1pg16.8)')
     &        ibuf(1:8),'  avg=',gavg
            caller_line      = __LINE__
            call dbg_out(strng, caller_file_name, caller_line,
     &                   year, month)
          endif
        enddo

        !--- Read AILCARY(lon, lat, ic)
        do idx1=1,ic
          call getfld2(iuin,wrk2d,nc4to8("GRID"),ib2,nc4to8(" AIL"),
     &                 idx1,ibuf,maxx,ok)
          if (.not. ok) call xit("CTEM_READ_FLD",-22)
          AILCARY(1:lon,1:lat,idx1) = wrk2d(1:lon,1:lat)

          if (verbose.gt.1) then
            gavg = sum(wrk2d)/size(wrk2d)
            strng=' '
            write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8,a,1pg16.8)')
     &        ibuf(1:8),'  avg=',gavg
            caller_line      = __LINE__
            call dbg_out(strng, caller_file_name, caller_line,
     &                   year, month)
          endif
        enddo

        !--- Read CMASVGARY(lon, lat, ic)
        do idx1=1,ic
          call getfld2(iuin,wrk2d,nc4to8("GRID"),ib2,nc4to8("CMAS"),
     &                 idx1,ibuf,maxx,ok)
          if (.not. ok) call xit("CTEM_READ_FLD",-22)
          CMASVGARY(1:lon,1:lat,idx1) = wrk2d(1:lon,1:lat)

          if (verbose.gt.1) then
            gavg = sum(wrk2d)/size(wrk2d)
            strng=' '
            write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8,a,1pg16.8)')
     &        ibuf(1:8),'  avg=',gavg
            caller_line      = __LINE__
            call dbg_out(strng, caller_file_name, caller_line,
     &                   year, month)
          endif
        enddo

        !--- Read ALVISCARY(lon, lat, ic+1)
        do idx1=1,ic+1
          call getfld2(iuin,wrk2d,nc4to8("GRID"),ib2,nc4to8("ALVC"),
     &                 idx1,ibuf,maxx,ok)
          if (.not. ok) call xit("CTEM_READ_FLD",-22)
          ALVISCARY(1:lon,1:lat,idx1) = wrk2d(1:lon,1:lat)

          if (verbose.gt.1) then
            gavg = sum(wrk2d)/size(wrk2d)
            strng=' '
            write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8,a,1pg16.8)')
     &        ibuf(1:8),'  avg=',gavg
            caller_line      = __LINE__
            call dbg_out(strng, caller_file_name, caller_line,
     &                   year, month)
          endif
        enddo

        !--- Read ALNIRCARY(lon, lat, ic+1)
        do idx1=1,ic+1
          call getfld2(iuin,wrk2d,nc4to8("GRID"),ib2,nc4to8("ALNC"),
     &                 idx1,ibuf,maxx,ok)
          if (.not. ok) call xit("CTEM_READ_FLD",-22)
          ALNIRCARY(1:lon,1:lat,idx1) = wrk2d(1:lon,1:lat)

          if (verbose.gt.1) then
            gavg = sum(wrk2d)/size(wrk2d)
            strng=' '
            write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8,a,1pg16.8)')
     &        ibuf(1:8),'  avg=',gavg
            caller_line      = __LINE__
            call dbg_out(strng, caller_file_name, caller_line,
     &                   year, month)
          endif
        enddo

        !--- Read CURFRAC(lon, lat, icc)
        do idx1=1,icc
          call getfld2(iuin,wrk2d,nc4to8("GRID"),ib2,nc4to8("FRAC"),
     &                 idx1,ibuf,maxx,ok)
          if (.not. ok) call xit("CTEM_READ_FLD",-22)
          CURFRAC(1:lon,1:lat,idx1) = wrk2d(1:lon,1:lat)

          if (verbose.gt.1) then
            gavg = sum(wrk2d)/size(wrk2d)
            strng=' '
            write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8,a,1pg16.8)')
     &        ibuf(1:8),'  avg=',gavg
            caller_line      = __LINE__
            call dbg_out(strng, caller_file_name, caller_line,
     &                   year, month)
          endif
        enddo

        !--- Read AILCGARY(lon, lat, icc)
        do idx1=1,icc
          call getfld2(iuin,wrk2d,nc4to8("GRID"),ib2,nc4to8("ALIG"),
     &                 idx1,ibuf,maxx,ok)
          if (.not. ok) call xit("CTEM_READ_FLD",-22)
          AILCGARY(1:lon,1:lat,idx1) = wrk2d(1:lon,1:lat)

          if (verbose.gt.1) then
            gavg = sum(wrk2d)/size(wrk2d)
            strng=' '
            write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8,a,1pg16.8)')
     &        ibuf(1:8),'  avg=',gavg
            caller_line      = __LINE__
            call dbg_out(strng, caller_file_name, caller_line,
     &                   year, month)
          endif
        enddo

        !--- Read SLAIARY(lon, lat, icc)
        do idx1=1,icc
          call getfld2(iuin,wrk2d,nc4to8("GRID"),ib2,nc4to8("SLAI"),
     &                 idx1,ibuf,maxx,ok)
          if (.not. ok) call xit("CTEM_READ_FLD",-22)
          SLAIARY(1:lon,1:lat,idx1) = wrk2d(1:lon,1:lat)

          if (verbose.gt.1) then
            gavg = sum(wrk2d)/size(wrk2d)
            strng=' '
            write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8,a,1pg16.8)')
     &        ibuf(1:8),'  avg=',gavg
            caller_line      = __LINE__
            call dbg_out(strng, caller_file_name, caller_line,
     &                   year, month)
          endif
        enddo

        !--- Read RMATCARY(lon, lat, ic, ig)
        do idx1=1,ig
          do idx2=1,ic
            !--- idx3 will be used for the ibuf4 value, which will encode the
            !--- 2 dimensions for ic and ig as follows (ic varying fastest)
            idx3 = 100*idx1 + idx2
            call getfld2(iuin,wrk2d,nc4to8("GRID"),ib2,nc4to8("RMAT"),
     &                   idx3,ibuf,maxx,ok)
            if (.not. ok) call xit("CTEM_READ_FLD",-22)
            RMATCARY(1:lon,1:lat,idx2,idx1) = wrk2d(1:lon,1:lat)

            if (verbose.gt.1) then
              gavg = sum(wrk2d)/size(wrk2d)
              strng=' '
              write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8,a,1pg16.8)')
     &          ibuf(1:8),'  avg=',gavg
              caller_line      = __LINE__
              call dbg_out(strng, caller_file_name, caller_line,
     &                     year, month)
            endif
          enddo
        enddo

        !--- Read RMATCTMARY(lon, lat, icc, ig)
        do idx1=1,ig
          do idx2=1,icc
            !--- idx3 will be used for the ibuf4 value, which will encode the
            !--- 2 dimensions for icc and ig as follows (icc varying fastest)
            idx3 = 100*idx1 + idx2
            call getfld2(iuin,wrk2d,nc4to8("GRID"),ib2,nc4to8("RMTC"),
     &                   idx3,ibuf,maxx,ok)
            if (.not. ok) call xit("CTEM_READ_FLD",-22)
            RMATCTMARY(1:lon,1:lat,idx2,idx1) = wrk2d(1:lon,1:lat)

            if (verbose.gt.1) then
              gavg = sum(wrk2d)/size(wrk2d)
              strng=' '
              write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8,a,1pg16.8)')
     &          ibuf(1:8),'  avg=',gavg
              caller_line      = __LINE__
              call dbg_out(strng, caller_file_name, caller_line,
     &                     year, month)
            endif
          enddo
        enddo

        !--- Read PAICARY(lon, lat, ic)
        do idx1=1,ic
          call getfld2(iuin,wrk2d,nc4to8("GRID"),ib2,nc4to8("PAIC"),
     &                 idx1,ibuf,maxx,ok)
          if (.not. ok) call xit("CTEM_READ_FLD",-23)
          PAICARY(1:lon,1:lat,idx1) = wrk2d(1:lon,1:lat)

          if (verbose.gt.1) then
            gavg = sum(wrk2d)/size(wrk2d)
            strng=' '
            write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8,a,1pg16.8)')
     &        ibuf(1:8),'  avg=',gavg
            caller_line      = __LINE__
            call dbg_out(strng, caller_file_name, caller_line,
     &                   year, month)
          endif
        enddo

        !--- Read SLAICARY(lon, lat, ic)
        do idx1=1,ic
          call getfld2(iuin,wrk2d,nc4to8("GRID"),ib2,nc4to8("SLAC"),
     &                 idx1,ibuf,maxx,ok)
          if (.not. ok) call xit("CTEM_READ_FLD",-24)
          SLAICARY(1:lon,1:lat,idx1) = wrk2d(1:lon,1:lat)

          if (verbose.gt.1) then
            gavg = sum(wrk2d)/size(wrk2d)
            strng=' '
            write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8,a,1pg16.8)')
     &        ibuf(1:8),'  avg=',gavg
            caller_line      = __LINE__
            call dbg_out(strng, caller_file_name, caller_line,
     &                   year, month)
          endif
        enddo

        !--- Read CFNBARY(lon, lat)
        call getfld2(iuin,wrk2d,nc4to8("GRID"),ib2,nc4to8("CFNB"),
     &               1,ibuf,maxx,ok)
        if (.not. ok) call xit("CTEM_READ_FLD",-25)
        CFNBARY(1:lon,1:lat) = wrk2d(1:lon,1:lat)

        if (verbose.gt.1) then
          gavg = sum(wrk2d)/size(wrk2d)
          strng=' '
          write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8,a,1pg16.8)')
     &      ibuf(1:8),'  avg=',gavg
          caller_line      = __LINE__
          call dbg_out(strng, caller_file_name, caller_line,
     &                 year, month)
        endif

        !--- Read FCOK(lon, lat)
        call getfld2(iuin,wrk2d,nc4to8("GRID"),ib2,nc4to8("FCOK"),
     &               1,ibuf,maxx,ok)
        if (.not. ok) call xit("CTEM_READ_FLD",-26)
        FCOK(1:lon,1:lat) = wrk2d(1:lon,1:lat)

        if (verbose.gt.1) then
          gavg = sum(wrk2d)/size(wrk2d)
          strng=' '
          write(strng,'(2x,a4,1x,i10,1x,a4,1x,5i8,a,1pg16.8)')
     &      ibuf(1:8),'  avg=',gavg
          caller_line      = __LINE__
          call dbg_out(strng, caller_file_name, caller_line,
     &                 year, month)
        endif

        !--- Close the file containing input CTEM data
        !--- If this file was "access"ed by ccopen above then the link
        !--- (or copy) will remain in the cwd and it will not need to be
        !--- "access"ed again (as long as the cwd exists).
        close(iuin)

        !--- Deallocate work space
        deallocate( wrk2d )

      end
