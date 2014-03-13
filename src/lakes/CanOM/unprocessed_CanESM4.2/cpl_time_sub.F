#include "CPP_I"
#include "CPP_I_ocean"

#ifdef coupler_cgcm
# ifdef coupler_sa

C This file contains the subroutines:
C  ctm2etm: converts compressed time to expanded time
C  etm2ctm: converts expanded time to compressed time
C
C  ctm2sec: converts compact time to total number of seconds.
C  sec2ctm: converts from total number of seconds to compact time.
C
C  timeck:  checks to see if the input year, day and seconds are integers in proper range
C  
C  ctmintr: linear interpolation subroutine for compact timestamp data
C
 
C =================================================================

      subroutine ctm2etm(cyear,cday,csec,
     1                   eyear,emon,eday,ehour,emin,esec)

c     * August 19, 2002  - W.G. Lee
c
c     * ctm2etm converts compressed time (year,day,sec) to
c     * expanded time (year,month,day,hour,minute,second)
c
c     * If input values are non-integer, subroutine aborts.
c
c     * Input data are re-arrange so that:
c     *
c     * day is in the range:  1,2,3 ...   365
c     * sec is in the range:  1,2,3 ... 86400
c     * NOTE: This means that the inputs are modified for 
c     *       the routine that calls ctm2etm!

c     ------------------------------------------------------------------

      implicit none 
  
      integer  m

      real     cyear,  cday,  csec
      real     eyear,  emon,  eday, ehour, emin, esec
      real     resid,  day(12)
     
      data     day  /31.,28.,31.,30.,31.,30.,31.,31.,30.,31.,30.,31./

c     ------------------------------------------------------------------

c     First clean up input data.

      call timeck (cyear, cday, csec, 0) 

c     From input seconds, determine output hours/minutes/seconds.

      ehour = int (csec/3600.0)
      resid = csec - ehour * 3600.0
      emin  = int (resid/60.0)
      esec  = resid - emin * 60.0

c     From input days, determine output month, day

      emon = 1.0
      eday = cday

      do 20 m = 1,11
         if (eday.gt.day(m)) then
            eday = eday - day(m)
            emon = emon + 1.0
         else
            goto 90
         endif
  20  continue

  90  eyear = cyear

      return
      end  


C =================================================================

      subroutine etm2ctm(eyear,emon,eday,ehour,emin,esec,
     1                   cyear,cday,csec)

c     * August 19, 2002  - W.G. Lee
c
c     * etm2ctm converts compressed time (year,day,sec) from
c     * expanded time (year,month,day,hour,minute,second)
c
c     * If input values are non-integer, subroutine aborts.
c
c     * output data are arranged so that:
c     *
c     * day is in the range:  1,2,3 ...   365
c     * sec is in the range:  1,2,3 ... 86400

c     ------------------------------------------------------------------

      implicit none 
  
      integer  mend,   m

      real     cyear,  cday,  csec
      real     eyear,  emon,  eday, ehour, emin, esec
      real     resid,  day(12)
     
      data     day  /31.,28.,31.,30.,31.,30.,31.,31.,30.,31.,30.,31./

c     ------------------------------------------------------------------

c     * Determine total seconds from hours/minutes/seconds.

      csec = ehour * 3600.0 + emin * 60.0 + esec

c     * Set year and month (if month is greater than 12 or less than
c     * 1 then there needs to be an adjustment of the year.
 
      cyear = eyear

  10  if (emon.gt.12) then
         emon  = emon - 12.0
         cyear = cyear + 1.0
         goto 10
      endif

  20  if (emon.lt.1) then
         emon  = emon  + 12.0
         cyear = cyear - 1.0
         goto 20
      endif

c     * From input day and input month, determine output day. 
   
      cday = eday

      if (emon.gt.1) then

         mend = int(emon) - 1
     
         do 50 m = 1,mend
            cday = cday + day(m)
  50     continue

      endif


c     clean up data before returning final values
  
      call timeck (cyear, cday, csec, 0)

      return
      end  



C =================================================================

      subroutine timeck(year,day,sec,itest)

c     * August 19, 2002  - W.G. Lee
c
c     * timeck checks to see if the input year, day and
c     * seconds are integers. If not, it aborts.
c
c     * If itest = 1, then the subroutine aborts  
c     * if day is outside of:   1,2,3 ...   365
c     * or sec is outside of:   0,1,2 ... 86399
c
c     * If itest = 0, then the year/day/sec
c     * values will be adjusted so that day and 
c     * sec will fit the range:
c     *
c     * day is in range:  1,2,3 ...   365
c     * sec is in range:  0,1,2 ... 86399

c     -------------------------------------------------------------
      implicit none 

      integer  itest
      real     year,  day,  sec,  test

c     -------------------------------------------------------------

c     Test and abort if non-integers are found:

      test = sec - int(sec)
      if (test.ne.0)   call                        XIT('TIMECK',-1)
      test = day  - int(day)
      if (test.ne.0)   call                        XIT('TIMECK',-2)
      test = year - int(year)
      if (test.ne.0)   call                        XIT('TIMECK',-3)

c
      if (itest.eq.1) then

         if (sec.lt.0)      call                   XIT('TIMECK',-11)
         if (sec.gt.86399)  call                   XIT('TIMECK',-12)
         if (day.lt.1)      call                   XIT('TIMECK',-13)
         if (day.gt.365)    call                   XIT('TIMECK',-14)
 
      elseif (itest.eq.0) then

   10    if (sec.lt.0) then
            sec = sec + 86400
            day = day - 1
            goto 10
         endif

   20    if (sec.gt.86399) then
            sec = sec - 86400
            day = day + 1
            goto 20
         endif

   30    if (day.lt.1) then
            day  = day  + 365  
            year = year - 1
            goto 10
         endif

   40    if (day.gt.365) then
            day  = day  - 365
            year = year + 1
            goto 40
         endif

      else

         call                                      XIT('TIMECK',-22)
                                     
      endif

      return 
      end

# endif
C =================================================================

      subroutine ctm2sec(cyear,cday,csec,sec)

c     * Sept 27, 2002  - W.G. Lee
c
c     * ctm2etm converts compact time (year,day,sec) to
c     * total number of seconds.                            
c
c     * If input values are non-integer, subroutine aborts.
c
c     ------------------------------------------------------------------

      implicit none 
  
      integer  m

      real     cyear, cday, csec
      real     sec
 
      call timeck(cyear,cday,csec,1)

      sec = csec + (cday-1.0)*86400 + (cyear-1.0)*365.0*86400.0

      return
      end  

C =================================================================

      subroutine sec2ctm(sec,cyear,cday,csec)

c     * Sept 30, 2002  - W.G. Lee
c
c     * sec2ctm converts from total number of seconds to
c     * compact time (year,day,sec).                            
c
c     * If input values are non-integer, subroutine aborts.
c
c     ------------------------------------------------------------------

      implicit none 
  
      integer  m

      real     cyear, cday, csec
      real     sec,   ysec, rem
 
      ysec  = 365.0 * 86400.0
      cyear = int(sec/ysec)
      rem   = sec - ysec*cyear
      cday  = int(rem/86400.0) 
      csec  = rem - 86400.0*cday

      cyear = cyear + 1.0
      cday  = cday  + 1.0

      call timeck(cyear,cday,csec,0)

      return
      end  

C =================================================================

      subroutine ctmintr(datain, ctmin,  ntin,
     1                   datout, ctmout, ntout, imcjmc, noption) 

c     * November   6, 2002     W.G. Lee
c                              Bug fix. DR discovered a problem if there was an interpolation
c                              time that exactly matches the input data. His correction was 
c                              implemented.
c
c     * September 30, 2002     W.G. Lee
c
c     * ctmintr reads input data arrays and their associated 
c     * compact timestamp. It then uses linear interpolation to 
c     * determine an output array, given a set of output compact    
c     * timestamps.
c
c
c     * Assumptions:
c     * 
c     * - There must be at least 2 time levels of input data.
c     * - Input timestamps/data must be order from lowest timestamp to
c     *   largest timestamp. 
c      
c
c     * Output options:
c     *
c     *    noption = 0    linearly interpolate, but if requested 
c     *                   data has a timestamp outside of the range
c     *                   of input data, output the closest values.
c     *    noption = 1    linearly interpolate, but if requested 
c     *                   data has a timestamp outside of the
c     *                   range of input data, abort.

c     ------------------------------------------------------------------

      implicit none 
 
      integer  ij,     nin,   n      
      integer  imcjmc, ntin,  ntout, noption

      real     datain(imcjmc,ntin),  ctmin(3,ntin)
      real     datout(imcjmc,ntout), ctmout(3,ntout)

      real     tin(1000), tout(1000)
      real     deltat,    facta,      factb


      do 10 n = 1,ntin
         call ctm2sec(ctmin(1,n),ctmin(2,n),ctmin(3,n),tin(n))
   10 continue

      do 20 n = 2,ntin
         if (tin(n).le.tin(n-1)) call    xit('ctmintr',-20)
   20 continue

      do 900 n = 1,ntout
 
         call ctm2sec(ctmout(1,n),ctmout(2,n),ctmout(3,n),tout(n))
 
         if (tout(n).lt.tin(1)) then
 
            if (noption.eq.1)  then
               call     xit('ctmintr',-1)
            else
               do 110 ij = 1,imcjmc
                  datout(ij,n) = datain(ij,1)
  110          continue
            endif
 
         else
       
            if (tout(n).gt.tin(ntin)) then
 
               if (noption.eq.1)  then
                  call     xit('ctmintr',-2)
               else
                  do 210 ij = 1,imcjmc
                     datout(ij,n) = datain(ij,ntin)
  210             continue
               endif
      
            else
 
               do 380 nin = 2, ntin
                  if ((tout(n).ge.tin(nin-1)) .and. 
     &                (tout(n).le.tin(nin)))  then
                     deltat =  tin(nin) - tin(nin-1)
                     facta  = (tin(nin) - tout(n))    / deltat
                     factb  = (tout(n)  - tin(nin-1)) / deltat
                     do 310 ij = 1,imcjmc
                        datout(ij,n) = facta * datain(ij,nin-1)
     1                               + factb * datain(ij,nin)     
  310                continue
                     goto 900
                  endif
  380          continue

            endif
         endif

  900 continue 

c     ------------------------------------------------------------------

      return
      end  


C =================================================================

#endif
