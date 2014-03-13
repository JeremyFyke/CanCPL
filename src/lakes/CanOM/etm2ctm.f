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
      subroutine etm2ctm(eyear,emon,eday,ehour,emin,esec,
     1 cyear,cday,csec)
      implicit none
      integer m_top
      common /top/ m_top
      integer nc4to8
c * August 19, 2002 - W.G. Lee
c
c * etm2ctm converts compressed time (year,day,sec) from
c * expanded time (year,month,day,hour,minute,second)
c
c * If input values are non-integer, subroutine aborts.
c
c * output data are arranged so that:
c *
c * day is in the range: 1,2,3 ... 365
c * sec is in the range: 1,2,3 ... 86400
c ------------------------------------------------------------------
      integer mend, m
      real cyear, cday, csec
      real eyear, emon, eday, ehour, emin, esec
      real resid, day(12)
      data day /31.,28.,31.,30.,31.,30.,31.,31.,30.,31.,30.,31./
c ------------------------------------------------------------------
     
c * Determine total seconds from hours/minutes/seconds.
      csec = ehour * 3600.0 + emin * 60.0 + esec
c * Set year and month (if month is greater than 12 or less than
c * 1 then there needs to be an adjustment of the year.
      cyear = eyear
   10 if (emon.gt.12) then
         emon = emon - 12.0
         cyear = cyear + 1.0
         goto 10
      endif
   20 if (emon.lt.1) then
         emon = emon + 12.0
         cyear = cyear - 1.0
         goto 20
      endif
c * From input day and input month, determine output day.
      cday = eday
      if (emon.gt.1) then
         mend = int(emon) - 1
         do 50 m = 1,mend
            cday = cday + day(m)
   50 continue
      endif
c clean up data before returning final values
      call timeck (cyear, cday, csec, 0)
     
      return
      end
