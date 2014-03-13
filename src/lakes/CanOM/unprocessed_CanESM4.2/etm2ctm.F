#include "CPP_I"
#include "CPP_I_ocean"

      subroutine etm2ctm(eyear,emon,eday,ehour,emin,esec,
     1                   cyear,cday,csec)
#include "top.h"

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

      integer  mend,   m

      real     cyear,  cday,  csec
      real     eyear,  emon,  eday, ehour, emin, esec
      real     resid,  day(12)
     
      data     day  /31.,28.,31.,30.,31.,30.,31.,31.,30.,31.,30.,31./

c     ------------------------------------------------------------------
      R_START_
#include "start.h" /* This contains executable statements */

c     * Determine total seconds from hours/minutes/seconds.

      csec = ehour * 3600.0 + emin * 60.0 + esec

c     * Set year and month (if month is greater than 12 or less than
c     * 1 then there needs to be an adjustment of the year.
 
      cyear = eyear

   10 if (emon.gt.12) then
         emon  = emon - 12.0
         cyear = cyear + 1.0
         goto 10
      endif

   20 if (emon.lt.1) then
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

#include "fini.h"
      R_FINI_
      return
      end  
