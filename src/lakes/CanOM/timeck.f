cpp0 ---- Flags for selecting mpi and openmp for the ocean model.
cpp2 ==== Model-only section that defines model operation mode
cpp2 *** users should not change this section ***
cpp2 ---- Set the "using_mpi" flag if the coupler or ocean requires mpi.
cpp2 ---- Check to see if any of the options are set to run in
cpp2 ---- coupled mode. If so, set the coupler_mode flag
cpp4 ==== CGCM/OGCM/AGCM grid resolution co-ordination
cpp4 - this section not to be modified by the general user
cpp4 ---------------------------------------------------
cpp4 begin --- define appropriate dimensions depending
cpp4 on model resolution defined in CPP_I.
cpp3 ==== Flags for diagnosing OGCM/CGCM
cpp3 - not a standard tool -> Check with WGL
cpp3 - WGL Feb 25/09 -> This section can probably
cpp3 - go back to be hidden in the OGCm/CGCM source.
cpp3---------------------------------------------------
cpp3 begin --- ocean/coupler debug output flags
cpp3 ---- The fortran line defined here is inserted in any location
cpp3 ---- where the word "HERE" is inserted in the ocean code.
cpp3 ---- This option is used for debugging to output subprogram name
cpp3 ---- and line number (to stdout) as they are encounted.
cpp3 ---- Selects message/no_message at beginning and end of subroutines.
cpp3---------------------------------------------------
cpp3 begin --- optional output (of all mpi nodes)
cpp3 end --- optional output (of all mpi nodes)
cpp3---------------------------------------------------
cpp3 end --- ocean/coupler debug output flags
cpp3---------------------------------------------------
cpp5 ==== OGCM-specific flags
cpp5 - allowable options selected in section 1 will
cpp5 select/deselect these OGCM/CGCM source flags.
cpp5 - This section was not meant to be modified by general users
cpp5
cpp5---------------------------------------------------
cpp5 begin --- ocean model standard flags
cpp5 end --- ocean model standard flags
cpp5---------------------------------------------------
cpp5---------------------------------------------------
cpp5 begin --- ocean optimization test flags
cpp5 end --- ocean optimization test flags
cpp5---------------------------------------------------
cpp2---------------------------------------------------
cpp2 begin --- Define flags, if required.
cpp6 end --- CMOC ocean flags
cpp2---------------------------------------------------
      subroutine timeck(year,day,sec,itest)
      implicit none
      integer m_top
      common /top/ m_top
      integer nc4to8
c * August 19, 2002 - W.G. Lee
c
c * timeck checks to see if the input year, day and
c * seconds are integers. If not, it aborts.
c
c * If itest = 1, then the subroutine aborts
c * if day is outside of: 1,2,3 ... 365
c * or sec is outside of: 0,1,2 ... 86399
c
c * If itest = 0, then the year/day/sec
c * values will be adjusted so that day and
c * sec will fit the range:
c *
c * day is in range: 1,2,3 ... 365
c * sec is in range: 0,1,2 ... 86399
c -------------------------------------------------------------
      integer itest
      real year, day, sec, test
     
c -------------------------------------------------------------
c Test and abort if non-integers are found:
      test = sec - int(sec)
      if (test.ne.0) call XIT('TIMECK',-1)
      test = day - int(day)
      if (test.ne.0) call XIT('TIMECK',-2)
      test = year - int(year)
      if (test.ne.0) call XIT('TIMECK',-3)
c
      if (itest.eq.1) then
         if (sec.lt.0) call XIT('TIMECK',-11)
         if (sec.gt.86399) call XIT('TIMECK',-12)
         if (day.lt.1) call XIT('TIMECK',-13)
         if (day.gt.365) call XIT('TIMECK',-14)
      elseif (itest.eq.0) then
   10 if (sec.lt.0) then
            sec = sec + 86400
            day = day - 1
            goto 10
         endif
   20 if (sec.gt.86399) then
            sec = sec - 86400
            day = day + 1
            goto 20
         endif
   30 if (day.lt.1) then
            day = day + 365
            year = year - 1
            goto 10
         endif
   40 if (day.gt.365) then
            day = day - 365
            year = year + 1
            goto 40
         endif
      else
         call XIT('TIMECK',-22)
      endif
     
      return
      end
