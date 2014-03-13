#include "CPP_I"
#include "CPP_I_ocean"

      subroutine fkph3d_init
#include "top.h"
# ifdef constvmix3d
c     WGL June 22/00 add in 3D vertical eddy diffusivity option 
c         ### Note address slab array as: fkph3d(i,k,j) ###

c----------------------------------------------------------------------
c
c     Subroutine to input the 3D aray of vertical eddy diffusivities
c     Multiply by 10000 to convert from mks to cgs units
c----------------------------------------------------------------------
c

#include "param.h"
#include "cccma.h"
#include "coord.h"
#include "cvmix.h" 
#include "eddy3d.h"
#include "iounit.h"
#include "scalar.h"

      R_START_
#include "start.h"  /* This contains executable statements */

      do 300 k = 1,km

         call getfld2(ifkp3d,ccctmp,4HGRID,-1,4HVEDF,-1,
     &                ibuf,maxx,ok)
         IF(.NOT.OK) CALL           XIT('errVEDF',4)
 
         do 240 j = 1,jmc
            do 220 i = 1,imc
               fkph3d(i,k,j) = ccctmp(i,j) * 10000.0
  220       continue
            fkph3d(imt,k,j) = fkph3d(2,k,j)
  240    continue

  300 continue

#endif

#include "fini.h"
      R_FINI_
      return
      end
