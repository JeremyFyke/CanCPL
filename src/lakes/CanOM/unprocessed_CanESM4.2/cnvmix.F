#include "CPP_I"
#include "CPP_I_ocean"
      subroutine cnvmix (j)
#include "top.h"
      integer i,j,k,ks
      real    dense

#ifdef constvmix
 
c=====================================================================
c
c     set up coefficients for constant vertical diffusion
c
c=====================================================================
c
#include "param.h"
#include "cvmix.h"
# ifdef constvmix3d
c     WGL June 22/00 add in 3D vertical eddy diffusivity option
c         ### Note address slab array as: fkph3d(i,k,j) ###
# include "eddy3d.h"
#endif
# ifdef implicitvmix
#  include "levind.h"
#  include "index.h"
#  include "slabs.h"
#  include "temp.h"
# endif
      R_START_
#include "start.h" /* This contains executable statements */
c
      do 100 k=1,km
        do 90 i=1,imt
# ifdef constvmix3d
c     WGL June 22/00 add in 3D vertical eddy diffusivity option
c         ### Note address slab array as: fkph3d(i,k,j) ###
c
           vdc(i,k) = fkph3d(i,k,j)
# else
           vdc(i,k) = fkph
# endif
           vvc(i,k) = fkpm
 90     continue
100   continue
c
# ifdef implicitvmix
c
c         ks=1: compare lev. 1 to 2; 3 to 4; etc.
c         ks=2: compare lev. 2 to 3; 4 to 5; etc.
c
          do 200 ks=1,2
c
c           find density for entire slab for stability determination
c
#ifdef new_eos
            call statec2(t(1,1,jc,nm,1), t(1,1,jc,nm,2), tempik(1,1,1)
     $,                 ks)
#else
            call statec (t(1,1,jc,nm,1), t(1,1,jc,nm,2), tempik(1,1,1)
     $,                 ks)
#endif
c
c               set "heavy water" in land to insure stability there
c
                dense = 1.e15
                do 150 i=istart,iend
                  k = kmt(i,j) + 1
                  if (k .le. km) then
                    tempik(i,k,1) = dense
                  endif
150            continue
c
c               if unstable, set mixing to the limits
c
c
c     remove "do 180 m=1,nt" loop statements, because the inner loops
c     are not functions of "m"
c
c
                  do 170 k=ks,kmm1,2
                    do 160 i=istart,iend
                      if (tempik(i,k,1) .gt. tempik(i,k+1,1)) then
                        vdc(i,k) = vdclim
                        vvc(i,k) = vvclim
                      endif
160                continue
170              continue
c
c
200       continue
# endif
c
c
c     enhance vertical mixing in upper layers, simulating a
c     "mixed layer"
c
# ifdef constvmixvmxl
c
      do 300 k=1,kmxvvcmxl
        do 290 i=istart,iend
           if (vvc(i,k).ne.vvclim) then
              vvc(i,k)=vvcmxl(k)
           endif
 290    continue   
 300  continue
c
# endif
c
# ifdef constvmixdmxl
c
      do 400 k=1,kmxvdcmxl
        do 390 i=istart,iend
           if (vdc(i,k).ne.vdclim) then
              vdc(i,k)=vdcmxl(k)
           endif
 390    continue   
 400  continue
c
# endif
c
#endif
#include "fini.h"
      R_FINI_
      return
      end
c--------------------------------------------------------------------------
c    $Id: cnvmix.F,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c--------------------------------------------------------------------------
