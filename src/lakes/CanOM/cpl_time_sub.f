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
C =================================================================
      subroutine ctm2sec(cyear,cday,csec,sec)
c * Sept 27, 2002 - W.G. Lee
c
c * ctm2etm converts compact time (year,day,sec) to
c * total number of seconds.
c
c * If input values are non-integer, subroutine aborts.
c
c ------------------------------------------------------------------
      implicit none
      integer m
      real cyear, cday, csec
      real sec
      call timeck(cyear,cday,csec,1)
      sec = csec + (cday-1.0)*86400 + (cyear-1.0)*365.0*86400.0
      return
      end
C =================================================================
      subroutine sec2ctm(sec,cyear,cday,csec)
c * Sept 30, 2002 - W.G. Lee
c
c * sec2ctm converts from total number of seconds to
c * compact time (year,day,sec).
c
c * If input values are non-integer, subroutine aborts.
c
c ------------------------------------------------------------------
      implicit none
      integer m
      real cyear, cday, csec
      real sec, ysec, rem
      ysec = 365.0 * 86400.0
      cyear = int(sec/ysec)
      rem = sec - ysec*cyear
      cday = int(rem/86400.0)
      csec = rem - 86400.0*cday
      cyear = cyear + 1.0
      cday = cday + 1.0
      call timeck(cyear,cday,csec,0)
      return
      end
C =================================================================
      subroutine ctmintr(datain, ctmin, ntin,
     1 datout, ctmout, ntout, imcjmc, noption)
c * November 6, 2002 W.G. Lee
c Bug fix. DR discovered a problem if there was an interpolation
c time that exactly matches the input data. His correction was
c implemented.
c
c * September 30, 2002 W.G. Lee
c
c * ctmintr reads input data arrays and their associated
c * compact timestamp. It then uses linear interpolation to
c * determine an output array, given a set of output compact
c * timestamps.
c
c
c * Assumptions:
c *
c * - There must be at least 2 time levels of input data.
c * - Input timestamps/data must be order from lowest timestamp to
c * largest timestamp.
c
c
c * Output options:
c *
c * noption = 0 linearly interpolate, but if requested
c * data has a timestamp outside of the range
c * of input data, output the closest values.
c * noption = 1 linearly interpolate, but if requested
c * data has a timestamp outside of the
c * range of input data, abort.
c ------------------------------------------------------------------
      implicit none
      integer ij, nin, n
      integer imcjmc, ntin, ntout, noption
      real datain(imcjmc,ntin), ctmin(3,ntin)
      real datout(imcjmc,ntout), ctmout(3,ntout)
      real tin(1000), tout(1000)
      real deltat, facta, factb
      do 10 n = 1,ntin
         call ctm2sec(ctmin(1,n),ctmin(2,n),ctmin(3,n),tin(n))
   10 continue
      do 20 n = 2,ntin
         if (tin(n).le.tin(n-1)) call xit('ctmintr',-20)
   20 continue
      do 900 n = 1,ntout
         call ctm2sec(ctmout(1,n),ctmout(2,n),ctmout(3,n),tout(n))
         if (tout(n).lt.tin(1)) then
            if (noption.eq.1) then
               call xit('ctmintr',-1)
            else
               do 110 ij = 1,imcjmc
                  datout(ij,n) = datain(ij,1)
  110 continue
            endif
         else
            if (tout(n).gt.tin(ntin)) then
               if (noption.eq.1) then
                  call xit('ctmintr',-2)
               else
                  do 210 ij = 1,imcjmc
                     datout(ij,n) = datain(ij,ntin)
  210 continue
               endif
            else
               do 380 nin = 2, ntin
                  if ((tout(n).ge.tin(nin-1)) .and.
     & (tout(n).le.tin(nin))) then
                     deltat = tin(nin) - tin(nin-1)
                     facta = (tin(nin) - tout(n)) / deltat
                     factb = (tout(n) - tin(nin-1)) / deltat
                     do 310 ij = 1,imcjmc
                        datout(ij,n) = facta * datain(ij,nin-1)
     1 + factb * datain(ij,nin)
  310 continue
                     goto 900
                  endif
  380 continue
            endif
         endif
  900 continue
c ------------------------------------------------------------------
      return
      end
C =================================================================
