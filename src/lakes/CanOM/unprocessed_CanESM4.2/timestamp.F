c
c     timestamp outputs timestamp plus test which is passed as
c     input to this subroutine
c
#include "CPP_I"
#include "CPP_I_ocean"

      subroutine timestamp(outlab)
#include "top.h"
#include "ctmngr.h"
#include "param.h"

      character*40 outlab
      integer iyear, imon, iday, ihour, imin, isec

      R_START_
#include "start.h"  /* This contains executable statements */
      iyear = eyear
      imon  = emon
      iday  = eday
      ihour = ehour
      imin  = emin
      isec  = esec

      if (stdout > 0) write(stdout,6010) itt, iyear, imon, iday,
     &                                   ihour, imin, isec, outlab

 6010 format('ts=',i10,' :',i6,'/',i2.2,'/',i2.2,
     1                    i4.2,':',i2.2,':',i2.2,' ||| ',a40)

#include "fini.h"
      R_FINI_
      return
      end 
