#include "CPP_I"
#include "CPP_I_ocean"

      subroutine ewhmix(iwest,ieast,m,ndeep)
#include "top.h"
      integer iwest,ieast,m,ndeep, k
      real    tmp
#ifdef ewmix
c
c      WGL Mar 03/06 Patch to be sure cyclic boundary is 
c          dealt with correctly, just in case mixing changes 
c          a boundary value.
c
c      WGL Mar 22/04 Issue a warning and abort if cyclic bc 
c          points i=1 or i=imt are used in the computation.
c          Note original version for T63 has been removed.          
c------------------------------------------------------------
c       ewhmix does a complete horizontal mix of two
c       separated 'i' locations. Used to provide a diffusion
c       path from Med to Atl, for example.
c       Operations are done on the ta data slabs (tracers)
c------------------------------------------------------------
#include "param.h"
#include "slabs.h"
      R_START_
#include "start.h" /* This contains executable statements */
c
      if (iwest.eq.  1) call           xit('ewmix',-1)
      if (iwest.eq.imt) call           xit('ewmix',-2)
      if (ieast.eq.  1) call           xit('ewmix',-3)
      if (ieast.eq.imt) call           xit('ewmix',-4)

      do 10 k = 1, ndeep
         tmp = (ta(iwest,k,m) + ta(ieast,k,m)) * p5
         ta(iwest,k,m) = tmp
         ta(ieast,k,m) = tmp
         ta(1,k,m)     = ta(imc,k,m)
         ta(imt,k,m)   = ta(2,k,m)
 10   continue
c
#endif
#include "fini.h"
      R_FINI_
      return
      end

