#include "CPP_I"
#include "CPP_I_ocean"

      subroutine getsrf(tlev1)
#include "top.h"

#include "ocean.h"
#include "surface.h"
c     common /bufin/ bufsl(imt,km,nvar)

      integer i, ittp1, j, m, ndiskr

c-----------------------------------------------------------------------
c     note that at this point, the timestep counter itt is actually one
c     timestep behind from the current timestep being worked on
c     (when getsrf is called BEFORE ocn_3d/tmngr3).
c-----------------------------------------------------------------------
      R_START_
#include "start.h" /* This contains executable statements */
 
      ittp1  = itt+1
      ndiskr = mod(ittp1  ,ntlev) + 1

      do 2750 j = 1,jmt

         call oget2 (ndiskr,buffer,j)
        
         do 2745 m=1,nt            
            do 2746 i=2,imtm1
               tlev1(i,j,m) = buffer(i,1,m)
 2746       continue
            tlev1(  1,j,m) = tlev1(imtm1,j,m)
            tlev1(imt,j,m) = tlev1(    2,j,m)
 2745    continue
 2750 continue

#include "fini.h"
      R_FINI_
      return
      end
