#include "CPP_I"
#include "CPP_I_ocean"
      subroutine clinic(j)
#include "top.h"

c=======================================================================
c
c     clinic computes internal mode velocity at time level n+1 for jow j
c
c=======================================================================
c
#include "param.h"
#include "cdiag.h"
#include "chmix.h"
#include "cregin.h"
#include "ctask.h"
#include "cvbc.h"
#include "cvmix.h"
#include "emode.h"
#include "grdvar.h"
#include "index.h"
#include "levind.h"
#include "scalar.h"
#include "switch.h"
#include "slabs.h"
#include "temp.h"
#include "mpi_ocean.h"

#ifdef topostress
# include "cts.h"
#endif


c
      integer j, kz
      real ubar(imt), vbar(imt), ueng(imt), veng(imt), twodt(km)
      real fxa, fxb, fxc, t1, t2, r2dtuv, fx
c
#ifndef keepterms
c
c-----------------------------------------------------------------------
c     define operators using statement functions ...
c     otherwise they will be dimensioned in "slabs.h"
c-----------------------------------------------------------------------
c
      integer i,k
#include "fdifm.h"
#endif

      R_START_
#include "start.h" /* This contains executable statements */
c
c-----------------------------------------------------------------------
c     because the momentum advective coefficients are computed using the 
c     tracer advective coefficients, there is no need for the external
c     mode velocity computation here. The original Mom 1.1 code has
c     been removed.
c-----------------------------------------------------------------------
c
c
c

      if (j .eq. jsrow) then
c
c-----------------------------------------------------------------------
c       on the first row of a task:
c
c       1) compute advective coefficients at the south face of the
c          "u,v" box for the next row (jsrow+1)
c
c       2) compute density for the next row (jsrow+1) for ocean points
c          on the "t" grid
c
c       3) return
c-----------------------------------------------------------------------
c
c----------------------------------------------------------------------
c     "fvsu" is evaluated as the (horizontal) area-weighted average of 
c     "fvst" and "fvnt1"
c
c       calculate "fvsu" this way to insure that answers do not change
c       regardless of how "ntasks" is set
c
c       Original Mom 1.1 code has been replaced here
c
c----------------------------------------------------------------------
c
c
c       fxa = cst(j)*dyt(j)*cstr(j+1)*dytr(j+1)
c       fxb = cst(j+1)*dyt(j+1)*csur(j)*dyur(j)
c       do 200 k=1,km
c         do 190 i=2,imtm1
c           fvsu(i,k) = p25*dxur(i)*((fvnt1(i,k)+fvst(i,k)*fxa)*dxt(i)
c    $                  +(fvnt1(i+1,k)+fvst(i+1,k)*fxa)*dxt(i+1))*fxb
c190      continue
c200    continue
c       fxa = csu(j)*dyu(j)*csur(j+1)*dyur(j+1)
c       do 220 k=1,km
c         do 210 i=2,imtm1
c           fvsu(i,k) = fvsu(i,k)*fxa
c210      continue
c220    continue
c
c

#ifdef new_eos
        call state2(t(1,1,jp,nc,1), t(1,1,jp,nc,2), rhos)
#else
        call state (t(1,1,jp,nc,1), t(1,1,jp,nc,2), rhos)
#endif
c
#include "fini.h"
        R_FINI_
        return
c       ======
c
c     else
      endif
c
c-----------------------------------------------------------------------
c     "fuw" and "fvn" are computed as the (horizontal) area-weighted 
c     averages of "fuwt1"&"fuwt2" and "fvnt1"&"fvnt2", respectively
c
c     (replace Mom 1.1 code)
c
c       on all but the first row of a task:
c
c       1) calculate advective coefficients "fuw" at the west face of
c          the "u,v" box & "fvn" at the north face of the "u,v" box
c          by combining external & internal modes with a grid factor
c
c       2) initialize velocities
c-----------------------------------------------------------------------
c
c
c-----------------------------------------------------------------------
c     compute density on ocean points of "t" grid row j+1
c-----------------------------------------------------------------------
c
#ifdef new_eos
      call state2(t(1,1,jp,nc,1), t(1,1,jp,nc,2), rhon)
#else
      call state (t(1,1,jp,nc,1), t(1,1,jp,nc,2), rhon)
#endif
 
c
c-----------------------------------------------------------------------
c     "w" is computed as the (horizontal) area-weighted average of 
c     neighboring "w"s for the "t" grid points
c
c     (replace Mom 1.1 code)
c
c         compute vertical velocity at the bottoms of u,v boxes
c-----------------------------------------------------------------------
c
c         compute divergence of mass at each level
c
          fxa = csdyt(j+1)
          fxb = csdyt(j)
          fxc = csdyur(j)
          do 900 k=1,km
            do 890 i=istart,iend
              w(i,k) = p25*dxur(i)*fxc*((wnorth(i,k)*dxt(i)
     $                 +wnorth(i+1,k)*dxt(i+1))*fxa+(wsouth(i,k)*dxt(i)
     $                 +wsouth(i+1,k)*dxt(i+1))*fxb)
890         continue
900       continue
c
c
c
c-----------------------------------------------------------------------
c         set vertical velocity at the surface to zero (rigid-lid)
c         set vertical velocity at level k=km to zero
c         note: vertical velocity may be non zero at physical bottom
c         (if kmu(i,j) < km & there is a bottom slope).
c-----------------------------------------------------------------------
c
          do 1100 i=istart,iend
            w(i,0)  = c0
            w(i,km) = c0
1100      continue
c
c-----------------------------------------------------------------------
c         compute hydrostatic pressure gradient
c-----------------------------------------------------------------------
c
c         compute it at the first level
c
          fxa = grav*dzw(0)*csur(j)
          fxb = grav*dzw(0)*dyu2r(j)
          do 1200 i=istart-1,iend
            t1        = rhon(i+1,1) - rhos(i  ,1)
            t2        = rhon(i  ,1) - rhos(i+1,1)
            dpdx(i,1) = (t1-t2)*fxa*dxu2r(i)
            dpdy(i,1) = (t1+t2)*fxb
1200      continue
c
c         compute the change in pressure gradient between levels
c
          fxa = grav*csur(j)*p5
          fxb = grav*dyu4r(j)
          do 1300 k=2,km
            do 1280 i=istart-1,iend+1
              tempik(i,k,1) = rhon(i,k-1) + rhon(i,k)
              tempik(i,k,2) = rhos(i,k-1) + rhos(i,k)
1280        continue
            do 1290 i=istart-1,iend
              t1        = tempik(i+1,k,1) - tempik(i  ,k,2)
              t2        = tempik(i  ,k,1) - tempik(i+1,k,2)
              dpdx(i,k) = fxa*(t1-t2)*dzw(k-1)*dxu2r(i)
              dpdy(i,k) = fxb*(t1+t2)*dzw(k-1)
1290        continue
1300      continue
c
c         integrate downward from the first level
c
          do 1400 k=1,kmm1
            do 1390 i=istart-1,iend
              dpdx(i,k+1) = dpdx(i,k) + dpdx(i,k+1)
              dpdy(i,k+1) = dpdy(i,k) + dpdy(i,k+1)
1390        continue
1400      continue
c
            do 1500 k=1,km
#ifdef cyclic
              dpdx(imt,k) = dpdx(2,k)
              dpdy(imt,k) = dpdy(2,k)
#else
              dpdx(imt,k) = c0
              dpdy(imt,k) = c0
#endif
1500        continue
c
c-----------------------------------------------------------------------
c         calculate quantities for the computation of
c         vertical diffusion and advection of momentum
c-----------------------------------------------------------------------
c
          do 1600 k=1,kmm1
            do 1590 i=istart,iend
              vmf(i,k,1) = vvc(i,k)*(u(i,k,jc,nm) - u(i,k+1,jc,nm))
     $                     *dzwr(k)
              vmf(i,k,2) = vvc(i,k)*(v(i,k,jc,nm) - v(i,k+1,jc,nm))
     $                     *dzwr(k)
              fwb1(i,k) = w(i,k)*(u(i,k,jc,nc) + u(i,k+1,jc,nc))
              fwb2(i,k) = w(i,k)*(v(i,k,jc,nc) + v(i,k+1,jc,nc))
1590        continue
1600      continue
c
c-----------------------------------------------------------------------
c         set k=0 elements to reflect wind stress
c         set level "kz" for a no bottom drag condition.
c         set k=0 elements of vertical advection array to the rigid lid
c         condition (w(0) = 0). also assume w(km)=0. If "kz" < "km"
c         and there is a bottom slope, w(kz) may be non zero.
c-----------------------------------------------------------------------
c
          do 1700 i=istart,iend
            vmf(i,0,1) = smf(i,1)
            vmf(i,0,2) = smf(i,2)
            kz         = kmu(i,j)
            vmf(i,kz,1)= bmf(i,1)
            vmf(i,kz,2)= bmf(i,2)
            fwb1(i,0)  = c0
            fwb2(i,0)  = c0
            fwb1(i,km) = c0
            fwb2(i,km) = c0
1700      continue
c
c
c-----------------------------------------------------------------------
c         construct auxiliary arrays for to prevent unnecessary
c         computation.
c-----------------------------------------------------------------------
c
          do 1800 k=1,km
            do 1790 i=istart,iend+1
              aux1(i,k) = p5*fuw(i,k)*(u(i-1,k,jc,nc) + u(i,k,jc,nc))
              aux2(i,k) = p5*fuw(i,k)*(v(i-1,k,jc,nc) + v(i,k,jc,nc))
#ifdef consthmix
#  ifdef topostress
              aux3(i,k) = dxt4r(i)*(u(i,k,jc,nm) - u(i-1,k,jc,nm) -
     $                    tsu(i,j)*gm(i,k,jc) + tsu(i-1,j)*gm(i-1,k,jc))
              aux4(i,k) = dxt4r(i)*(v(i,k,jc,nm) - v(i-1,k,jc,nm) -
     $                    tsv(i,j)*gm(i,k,jc) + tsv(i-1,j)*gm(i-1,k,jc))
#  else
              aux3(i,k) = dxt4r(i)*(u(i,k,jc,nm) - u(i-1,k,jc,nm))
              aux4(i,k) = dxt4r(i)*(v(i,k,jc,nm) - v(i-1,k,jc,nm))
#  endif
#endif
1790        continue
1800      continue

c-----------------------------------------------------------------------
c         set up for the coriolis term:
c         use tau timestep for explicit trtmnt ... or
c         use tau-1 timestep for implicit treatment with remainder of
c         term to be added later
c-----------------------------------------------------------------------

c     WGL Oct 29/03  Semi-implicit treatment of coriolis commented out
c                    as this option is only needed if delta x > 5 degrees
c         if (acor .eq. c0) then
            lcor = nc
c         else
c           lcor = nm
c         endif

c-----------------------------------------------------------------------
c         if momentum terms are defined as arrays, then calculate
c         them here otherwise statement functions will be used
c-----------------------------------------------------------------------

#ifdef keepterms
          do 1880 k=1,km
            do 1870 i=istart,iend
#include "fdifm.h"
1870        continue
1880      continue
#endif
c
c-----------------------------------------------------------------------
c         construct the forcing terms for momentum
c-----------------------------------------------------------------------
c
          do 1900 k=1,km
            do 1890 i=istart,iend
              ua(i,k) = (UUx(i,k) + VUy(i,k) + WUz(i,k)
     $                 + Uxx(i,k) + Uyy(i,k) + Umet(i,k)
#ifndef nohilats
     $                 + UVtan(i,k)
#endif
#ifdef implicitvmix
     $                 + Uzz(i,k)*(c1-aidif)
#else
     $                 + Uzz(i,k)
#endif
     $                 + fV(i,k) - dpdx(i,k) + sourcu(i,k))*gm(i,k,jc)
c
              va(i,k) = (UVx(i,k) + VVy(i,k) + WVz(i,k)
     $                 + Vxx(i,k) + Vyy(i,k) + Vmet(i,k)
#ifndef nohilats
     $                 - UUtan(i,k)
#endif
#ifdef implicitvmix
     $                 + Vzz(i,k)*(c1-aidif)
#else
     $                 + Vzz(i,k)
#endif
     $                 - fU(i,k) - dpdy(i,k) + sourcv(i,k))*gm(i,k,jc)
1890        continue
1900      continue

      !!!RTM
      !if (j == 49) then
      ! k = 1; i = 170
      ! write(mynode+50,*) 
      ! write(mynode+50,*) ' (1) ua(170,1): ', ua(i,k)
      ! write(mynode+50,*) 'jc: ',jc,' nc: ',nc
      ! write(mynode+50,*) 'u(i,k,jc,nc):', u(i,k,jc,nc)
      ! write(mynode+50,*) 'u(i,k,jm,nc):', u(i,k,jm,nc)
      ! write(mynode+50,*) 'u(i,k,jp,nc):', u(i,k,jp,nc)
      ! write(mynode+50,*) 'aux1(i,k):', aux1(i,k)
      ! write(mynode+50,*) 'aux1(i+1,k):', aux1(i+1,k)
      ! write(mynode+50,*) 'fuw(i,k):', fuw(i,k)
      ! write(mynode+50,*) 'u(i-1,k,jc,nc):' ,u(i-1,k,jc,nc)
      ! write(mynode+50,*) 'fvsu(i,k):',fvsu(i,k), ' fvn(i,k):', fvn(i,k)
      ! write(mynode+50,*) 'csur(j): ',csur(j), ' dyu2r(j): ',dyu2r(j)
      ! write(mynode+50,*) 'UUx(i,k): ', UUx(i,k),' VUy(i,k): ',VUy(i,k)
      ! write(mynode+50,*) 'WUz(i,k): ',WUz(i,k),' Uxx(i,k): ',Uxx(i,k)
      ! write(mynode+50,*) 'Uyy(i,k): ',Uyy(i,k),' Umet(i,k): ',Umet(i,k)
      ! write(mynode+50,*) 'UVtan(i,k): ',UVtan(i,k)
      ! write(mynode+50,*) 'Uzz(i,k)*(c1-aidif): ',Uzz(i,k)*(c1-aidif)
      ! write(mynode+50,*) 'Uzz(i,k): ',Uzz(i,k),' fV(i,k): ',fV(i,k)
      ! write(mynode+50,*) 'dpdx(i,k) : ',dpdx(i,k) 
      ! write(mynode+50,*) 'sourcu(i,k): ',sourcu(i,k)
      ! write(mynode+50,*) 'gm(i,k,jc): ',gm(i,k,jc)
      !endif
      !!!RTM

#ifdef implicitvmix
c
c-----------------------------------------------------------------------
c         solve vertical diffusion implicitly
c-----------------------------------------------------------------------
c
c        update the velocity without implicit vertical diffusion
c
          do 1930 k=1,km
            twodt(k) = c2dtuv
            do 1920 i=istart,iend
              ua(i,k) = u(i,k,jc,nm) + c2dtuv*ua(i,k)
              va(i,k) = v(i,k,jc,nm) + c2dtuv*va(i,k)
1920        continue
1930      continue


c         add in the implicit vertical diffusion
c
          call invtri (ua, smf(1,1), bmf(1,1), vvc, twodt, kmu
     $,                gm(1,1,jc), istart, iend, j)
          call invtri (va, smf(1,2), bmf(1,2), vvc, twodt, kmu
     $,                gm(1,1,jc), istart, iend, j)
c
c         compute residual implicit vertical diffusion
c
          r2dtuv = c1/c2dtuv

c         convert back to time change of velocity

          do 1990 k=1,km
            do 1980 i=istart,iend
              ua(i,k) = r2dtuv*(ua(i,k) - u(i,k,jc,nm))
              va(i,k) = r2dtuv*(va(i,k) - v(i,k,jc,nm))
1980        continue
1990      continue
#endif
c
c-----------------------------------------------------------------------
c         form time change of vertically averaged forcing
c-----------------------------------------------------------------------
c
c         integrate time change vertically
c
          do 2000 i=istart,iend
            zu(i,j) = c0
            zv(i,j) = c0
2000      continue
          do 2100 k=1,km
            fx = c2dtsf*dzt(k)
            do 2090 i=istart,iend
              zu(i,j) = zu(i,j) + ua(i,k)*fx
              zv(i,j) = zv(i,j) + va(i,k)*fx
2090        continue
2100      continue

c
c         form vertical average
c
          do 2300 i=istart,iend
            zu(i,j) = zu(i,j)*hr(i,j)
            zv(i,j) = zv(i,j)*hr(i,j)
2300      continue

c-----------------------------------------------------------------------
c         compute new velocities (with incorrect vertical means)
c         also, add in remainder of coriolis term if treated implicitly
c-----------------------------------------------------------------------

c     WGL Oct 29/03  Semi-implicit treatment of coriolis commented out
c                    as this option is only needed if delta x > 5 degrees
c         if (acor .eq. c0) then
c           do 2800 k=1,km
c             do 2790 i=istart,iend
c               ua(i,k) = u(i,k,jc,nm) + c2dtuv*ua(i,k)
c               va(i,k) = v(i,k,jc,nm) + c2dtuv*va(i,k)
c2790         continue
c2800       continue
c         else
c           fx    = c2dtuv*acor*c2*omega*sine(j)
c           detmr = c1/(c1 + fx*fx)
c           do 2900 k=1,km
c             do 2890 i=istart,iend
c               t1 = (ua(i,k)+fx*va(i,k))*detmr
c               t2 = (va(i,k)-fx*ua(i,k))*detmr
c               ua(i,k) = u(i,k,jc,nm) + c2dtuv*t1
c               va(i,k) = v(i,k,jc,nm) + c2dtuv*t2
c2890         continue
c2900       continue
c         endif

            do 2800 k=1,km
              do 2790 i=istart,iend
                ua(i,k) = u(i,k,jc,nm) + c2dtuv*ua(i,k)
                va(i,k) = v(i,k,jc,nm) + c2dtuv*va(i,k)
2790          continue
2800        continue

c-----------------------------------------------------------------------
c         subtract incorrect vertical means to get internal modes.
c         these means are due to ignoring horizontal gradients of the
c         surface pressure
c-----------------------------------------------------------------------

          do 3000 i=istart,iend
            ubar(i) = c0
            vbar(i) = c0
3000      continue
          do 3100 k=1,km
            do 3090 i=istart,iend
              ubar(i) = ubar(i) + ua(i,k)*dzt(k)
              vbar(i) = vbar(i) + va(i,k)*dzt(k)
3090        continue
3100      continue
          do 3200 i=istart,iend
            ubar(i) = ubar(i)*hr(i,j)
            vbar(i) = vbar(i)*hr(i,j)
3200      continue
          do 3300 k=1,km
            do 3290 i=istart,iend
              ua(i,k) = ua(i,k) - gm(i,k,jc)*ubar(i)
              va(i,k) = va(i,k) - gm(i,k,jc)*vbar(i)
3290        continue
3300      continue
c
c
#ifdef fourfil 
c-----------------------------------------------------------------------
c     fourier filter u and v at high latitudes
c-----------------------------------------------------------------------
c
#ifdef cyclic
      do 3780 k=1,km
        ua(1,k)   = ua(imum1,k)
        va(1,k)   = va(imum1,k)
        ua(imu,k) = ua(2,k)
        va(imu,k) = va(2,k)
3780  continue
#endif
c
      call filuv (j)
c
#endif
c-----------------------------------------------------------------------
c     transfer quantities computed to the north of the present row
c     to be defined at the south in the computation of the next row
c-----------------------------------------------------------------------
c
      if (j .ne. jerow) then
c       fx = csu(j)*dyu(j)*csur(j+1)*dyur(j+1)
        do 3800 k=1,km
          do 3790 i=1,imt
c           fvsu(i,k) = fvn(i,k)*fx
            fvsu(i,k) = fvn(i,k)
3790      continue
3800    continue
      endif
c
#ifdef cyclic
c
c     set cyclic boundary conditions
c
      zu(imu,j) = zu(2,j)
      zv(imu,j) = zv(2,j)
      zu(1,j)   = zu(imum1,j)
      zv(1,j)   = zv(imum1,j)
c
      do 4000 k=1,km
        ua(1,k)   = ua(imum1,k)
        va(1,k)   = va(imum1,k)
        ua(imu,k) = ua(2,k)
        va(imu,k) = va(2,k)
4000  continue
c
#endif
c
#include "fini.h"
      R_FINI_
      return
      end
 
c--------------------------------------------------------------------------
c    $Id: clinic.F,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c--------------------------------------------------------------------------
