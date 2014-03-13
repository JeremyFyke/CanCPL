#include "CPP_I"
#include "CPP_I_ocean"

      subroutine pwprimix (j)


#ifdef pwpmix
#include "top.h"
c=======================================================================
c
c     time level:
c     input tracer and velocity profiles are evaluated at time level 
c     tau, surface fluxes come from tau or tau-1.
c
c
c     local arrays:
c
c     zgrid (imt,0:kmp1)= vert.levels of tracers on jp (<=0)         (m)
c     hwide (imt,0:kmp1)= layer thicknesses on jp      (>=0)         (m)
c
c     hmlt  (imt)       = mixed layer depth on "t-grid" on next row (m)
c
c     khmlt (imt)       = mixed layer depth level
c
c     dVsqt (imt)       = (velocity shear re sfc)**2
c                                 at grid levels                 (m2/s2)
c     drhot (imt)       = density difference bet. ML and level below
c
c     Ribt  (imt)       = bulk Ri number 
c
c     LRI               = logical mixing process switch
c
c=======================================================================
c
c
c
# include "param.h"
# include "accel.h"
# include "ccc_time_avg.h"
# include "cdiag.h"
# include "chmix.h"
c
# ifdef isopycmix
#  include "cisop.h"
# endif
c
# include "coord.h"
# include "cregin.h"
# include "ctask.h"
# include "ctmngr.h"
# include "cvbc.h"
# include "cvmix.h"
# include "emode.h"
# include "grdvar.h"
# include "index.h"
# include "iounit.h"
# include "levind.h"
# include "scalar.h"       
# include "slabs.h"
# include "switch.h"
# include "temp.h"
c
# ifdef upwind3
#  include "upwnd.h"
# endif
c
# include "pwpmixcom.h"
c        
      integer j
      logical LRI               ! mixing process switch
c
# ifdef pwpmixri
      data LRI  /.true./ 
# else
      data LRI  /.false./
# endif  /* pwpmixri */



c
c-----------------------------------------------------------------------
c     local arrays
c-----------------------------------------------------------------------
c

c KZ 1999/11/05
c Arrays needed because of stuff moved from clinic
c
      real ubar(imt), vbar(imt), ueng(imt), veng(imt)

c Arrays needed for density calculations
c
      real to(km), so(km), c(km,9), sigo(km)

c Variables/arrays needed for the convection adjustment (after Rahmstorf)
c
      real rhoup(imt,km), rholo(imt,km)
      integer lctot(imt)
      real temp(imt,km)  ! temporary array for temperature (C)
c
      real trasumt, trasums, trasumu, trasumv
     $,    tramixt, tramixs, tramixu, tramixv

c Variables/arrays needed for the Rb adjustment (after PWP)
c
      real hmlt(imt), dVsqt(imt), drhot(imt)
     $,    Ribt(imt)

      integer khmlt(imt)

c
c-----------------------------------------------------------------------
c     statement function
c-----------------------------------------------------------------------
c
      dens (tq, sq, k) = (c(k,1) + (c(k,4) + c(k,7)*sq)*sq +
     $                   (c(k,3) + c(k,8)*sq + c(k,6)*tq)*tq)*tq +
     $                   (c(k,2) + (c(k,5) + c(k,9)*sq)*sq)*sq

      R_START_
#include "start.h"  /* This contains executable statements */
c-----------------------------------------------------------------------
c     set jerlov water type (needed for solar penetration, otherwise
c     dummy array)
c-----------------------------------------------------------------------
c    A.   convectively adjust water column if gravitationally unstable
c         using full explicit convection adjustment - Rahmstorfs scheme 
c         Note that, in addition, momentum also gets mixed as in PWP.
c-----------------------------------------------------------------------

c     because the Unesco equation of state is not valid below -2C, the
c     minimum temperature is set to -2C here for the first "ktchk"
c     vertical levels (see "param.h"; currently ktchk is set to km)

      do 1303 k=1,ktchk
         do 1304 i=1,imt
            temp(i,k) = max(-2.0,ta(i,k,1))
 1304    enddo   
 1303 enddo   
           
c
c       find density of entire row for stability determination
c
      do 1311 l=1,km-1
         do 1312 i=1,imt
            l1=l+1
            tup = temp(i,l1)   - to(l1)
            sup =   ta(i,l1,2) - so(l1)
            tlo = temp(i, l)   - to(l1)
            slo =   ta(i, l,2) - so(l1)
            rhoup(i,l1) = dens (tup, sup, l1)
            rholo(i,l)  = dens (tlo ,slo ,l1)
 1312    enddo
 1311 enddo
c
c Start the main loop
c
      do 1305 i=1,imt
c
         kcon      = kmt(i,j)
         lctot(i)  = 0
c
c KZ 1999/11/02
c lconalast and lconblast have to be reset before the check for kcon=0,
c otherwise lcven(i,j) over land points to the east of a ventilated ocean
c point get the same value as lcven(i,j) for this ocean point.
c
         lconalast = 0
         lconblast = 0
c
         if (kcon .eq. 0) goto 1305
         lcon      = 0
c
c         1. initial search for uppermost unstable pair; if none is
c            found, move on to next column
c
         do 1307 k=kcon-1,1,-1
            if (rholo(i,k) .gt. rhoup(i,k+1)) lcon = k
 1307    enddo
c
         if (lcon .eq. 0) goto 1310
c
 1319    lcona = lcon
         lconb = lcon + 1
c
c         2. mix the first two unstable layers
c
         dztsum = dztxcl(lcona) + dztxcl(lconb)
c        
         trasumt       = ta(i,lcona,1)*dztxcl(lcona) + 
     &                   ta(i,lconb,1)*dztxcl(lconb)
         trasums       = ta(i,lcona,2)*dztxcl(lcona) + 
     &                   ta(i,lconb,2)*dztxcl(lconb)
         trasumu       = ua(i,lcona)*dztxcl(lcona) + 
     &                   ua(i,lconb)*dztxcl(lconb)
         trasumv       = va(i,lcona)*dztxcl(lcona) +
     &                   va(i,lconb)*dztxcl(lconb)
c
         tramixt       = trasumt / dztsum
         tramixs       = trasums / dztsum
         tramixu       = trasumu / dztsum
         tramixv       = trasumv / dztsum
c
         ttt           = max(-2.0,tramixt)
c
         ta(i,lcona,1) = tramixt
         ta(i,lconb,1) = tramixt
         temp(i,lcona) = ttt
         temp(i,lconb) = ttt
         ta(i,lcona,2) = tramixs
         ta(i,lconb,2) = tramixs
         ua(i,lcona)   = tramixu
         ua(i,lconb)   = tramixu
         va(i,lcona)   = tramixv
         va(i,lconb)   = tramixv
c
c         3. test layer below lconb
c
 1306    continue
         if (lconb .eq. kcon) goto 1308
c
         l1 = lconb + 1
         rholo(i,lconb) = dens (temp(i,lconb)-to(l1)
     &,                         ta(i,lconb,2)-so(l1), l1)
c
         if (rholo(i,lconb) .gt. rhoup(i,l1)) then
            lconb = lconb+1
            dztsum = dztsum + dztxcl(lconb)
c
            trasumt    = trasumt + ta(i,lconb,1)*dztxcl(lconb)
            trasums    = trasums + ta(i,lconb,2)*dztxcl(lconb)
            trasumu    = trasumu + ua(i,lconb)*dztxcl(lconb)
            trasumv    = trasumv + va(i,lconb)*dztxcl(lconb)
c
            tramixt    = trasumt / dztsum
            tramixs    = trasums / dztsum
            tramixu    = trasumu / dztsum
            tramixv    = trasumv / dztsum
c
            ttt = max(-2.0,tramixt)
c
            do 1315 lmix=lcona,lconb
               ta(i,lmix,1) = tramixt
               temp(i,lmix) = ttt
               ta(i,lmix,2) = tramixs
               ua(i,lmix)   = tramixu
               va(i,lmix)   = tramixv
 1315       enddo
c
            goto 1306
         end if
c
c         4. test layer above lcona
c
 1308    continue
         if (lcona .gt. 1) then
            l1 = lcona-1
            rholo(i,l1) = dens(temp(i,l1)-to(lcona) 
     &,                        ta(i,l1,2)-so(lcona),lcona)
            rhoup(i,lcona) = dens(temp(i,lcona)-to(lcona)
     &,                           ta(i,lcona,2)-so(lcona),lcona)
            if (rholo(i,lcona-1) .gt. rhoup(i,lcona)) then
               lcona = lcona-1
               dztsum = dztsum + dztxcl(lcona)
c
               trasumt    = trasumt + ta(i,lcona,1)*dztxcl(lcona)
               trasums    = trasums + ta(i,lcona,2)*dztxcl(lcona)
               trasumu    = trasumu + ua(i,lcona)*dztxcl(lcona)
               trasumv    = trasumv + va(i,lcona)*dztxcl(lcona)
c
               tramixt    = trasumt / dztsum 
               tramixs    = trasums / dztsum
               tramixu    = trasumu / dztsum
               tramixv    = trasumv / dztsum
c
               ttt = max(-2.0,tramixt)
c
               do 1318 lmix=lcona,lconb
                  ta(i,lmix,1) = tramixt
                  temp(i,lmix) = ttt
                  ta(i,lmix,2) = tramixs
                  ua(i,lmix)   = tramixu
                  va(i,lmix)   = tramixv
 1318          enddo
c
               goto 1306
            end if
         end if
c
c         5. remember the total number of levels mixed by convection
c            in this water column, as well as the ventilated column
c
c KZ 1999/06/17 remember the extent of the last ventilating convection
c
         lctot(i) = lctot(i) + lconb - lcona + 1
         if (lcona .eq. 1) then
            lconalast=lcona
            lconblast=lconb
         endif

c
c         6. resume search if step 3. and 4. have been passed and this
c            unstable part of the water column has thus been removed,
c            i.e. find further unstable areas further down the column
c
         if (lconb .eq. kcon) goto 1310
         lcon = lconb
c
 1302    continue
         lcon = lcon + 1
c
         if (lcon .eq. kcon) goto 1310
c
         if (rholo(i,lcon) .le. rhoup(i,lcon+1)) goto 1302
c
         goto 1319

 1310    continue

c Get the mixed layer depth after convection adjustment
c and accumulate t,s,u,v within ML for use in Rb adjustment
c
         if (lconalast .eq. 1) then
            khmlt(i) = lconblast
            hmlt(i)  = zw(lconblast)*r100

            if (lconblast.eq.kcon) goto 1305
c
            trasumt    = 0.
            trasums    = 0.
            trasumu    = 0.
            trasumv    = 0.
            dztsum     = 0.
c
            do 1330 lmix = 1,lconblast
               dztsum  = dztsum  + dztxcl(lmix)
               trasumt = trasumt + ta(i,lmix,1)*dztxcl(lmix)
               trasums = trasums + ta(i,lmix,2)*dztxcl(lmix)
               trasumu = trasumu + ua(i,lmix)  *dztxcl(lmix)
               trasumv = trasumv + va(i,lmix)  *dztxcl(lmix)
 1330       continue
c
         else
            khmlt(i)   = 1
            hmlt(i)    = zw(1)*r100
c
            dztsum     = dztxcl(1)
            trasumt    = ta(i,1,1)*dztxcl(1)
            trasums    = ta(i,1,2)*dztxcl(1)
            trasumu    = ua(i,1)  *dztxcl(1)
            trasumv    = va(i,1)  *dztxcl(1)
c
         endif
c
c-----------------------------------------------------------------------
c    B.   Mix and extend the surface mixed layer if the water column is
c         dynamically unstable (bulk Richardson number criterion).
c-----------------------------------------------------------------------
c
c
c         kconm1 = kcon -1
c         
c         do 2010 k=khmlt(i),kconm1
c            kp1 = k+1
cc
c            rhohk      = dens (temp(i,k)-to(k),ta(i,k,2)-so(k), kp1)
c            rhohkp1    = dens (temp(i,kp1)-to(kp1)
c     &,                                  ta(i,kp1,2)-so(kp1), kp1)
c            drhot(i)   = rhohkp1 - rhohk
c            rhoref     = (sigo(kp1)+1000.0)*r1000
c            dVsqt(i)   = ((ua(i,k)-ua(i,kp1))**2+(va(i,k)-va(i,kp1))**2)
cc
c            Ribt(i)    = (grav * zw(k) * drhot(i)) /
c     &                         (rhoref * (dVsqt(i) + epsln))
cc
c            if (Ribt(i).ge.Ricr) goto 2020
cc
cc If unstable, entrain one more level into the mixed layer
cc
c            dztsum     = dztsum  + dztxcl(kp1) 
c            trasumt    = trasumt + ta(i,kp1,1)*dztxcl(kp1)
c            trasums    = trasums + ta(i,kp1,2)*dztxcl(kp1)
c            trasumu    = trasumu + ua(i,kp1)  *dztxcl(kp1)
c            trasumv    = trasumv + va(i,kp1)  *dztxcl(kp1)
cc
c            tramixt    = trasumt / dztsum
c            tramixs    = trasums / dztsum
c            tramixu    = trasumu / dztsum
c            tramixv    = trasumv / dztsum
cc
c            ttt = max(-2.0,tramixt)
c
c            do 2040 lmix = 1,kp1
c               ta(i,lmix,1) = tramixt
c               temp(i,lmix) = ttt
c               ta(i,lmix,2) = tramixs
c               ua(i,lmix)   = tramixu
c               va(i,lmix)   = tramixv
c 2040       continue
cc
c 2010    continue
cc
c 2020    khmlt(i) = k
c         hmlt(i)  = zw(k)*r100

c KZ 1999/11/03
c some runtime diagnostics
c
c
c         if (itt.eq.159) then
c            write(stdout,*)'pwprimix : i, j = ',i,j
c            write(stdout,*)'    khmlt, hmlt = ',khmlt(i),hmlt(i)
c         endif
c
c

c
 1305 enddo  /* i = 1, imt */
c


c
c-----------------------------------------------------------------------
c     zero out hmlt on very first row
c-----------------------------------------------------------------------
c
      if (j .eq. 1) then
c
         do 2150 i=1,imt
            hmlt(i)  = 0.
            khmlt(i) = 0 
 2150    continue
c
      endif
c

c
# ifdef convectout
c KZ 1999/07/03
c Adding khmlacc code to accumulate ML depth level for time-averaging later
c in ccc_time_average.F; use eots to avoid overestimating khmlt because of 
c passing twice every nmix timestep.
c

      if (eots) then
         do 2310 i = 1,imt
            khmlacc(i,j) = khmlacc(i,j) + khmlt(i)
 2310    continue
      endif

# endif  /* convectout */

c-----------------------------------------------------------------------
c-----------------------------------------------------------------------
c KZ Oct 1999
c Do (ua,va) stuff and filtering here instead of in clinic.F
c-----------------------------------------------------------------------
c-----------------------------------------------------------------------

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

c
c-----------------------------------------------------------------------
c         compute new velocities (with incorrect vertical means)
c         also, add in remainder of coriolis term if treated implicitly
c-----------------------------------------------------------------------
c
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
c-----------------------------------------------------------------------
c         compute total change in k.e. for the internal mode on diag-
c         nostic timesteps. also construct d/dt of momentum and add the
c         implicit part of the coriolis term into the momentum term
c         balance. the external mode parts of both will be added after
c         the calculation for the external mode
c-----------------------------------------------------------------------
c

# ifdef fourfil 
c-----------------------------------------------------------------------
c     fourier filter u and v at high latitudes
c-----------------------------------------------------------------------
c
#  ifdef cyclic
      do 3780 k=1,km
        ua(1,k)   = ua(imum1,k)
        va(1,k)   = va(imum1,k)
        ua(imu,k) = ua(2,k)
        va(imu,k) = va(2,k)
3780  continue
#  endif
c
      call filuv (j)
c
# endif

c
# ifdef cyclic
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

# endif

c-----------------------------------------------------------------------
c KZ Oct 1999
c Do tracer stuff and filtering here instead of in tracer.F
c-----------------------------------------------------------------------
c-----------------------------------------------------------------------

c
c-----------------------------------------------------------------------
c         integrate total changes in t,s and squared t,s on diagnostic
c         timesteps over longitudinal strips of ocean points
c-----------------------------------------------------------------------
c
          if (diagts .and. eots) then
            do 1500 m=1,nt
              do 1490 k=1,km
                fx = cst(j)*dyt(j)*dzt(k)/(c2dtts*dtxcel(k))
                do 1480 i=2,imtm1
                  boxfx           = fx*dxt(i)*fm(i,k,jc)
                  sddt            = (ta(i,k,m)-t(i,k,jc,nm,m))*boxfx
                  svar            = (ta(i,k,m)**2-t(i,k,jc,nm,m)**2)
     $                              *boxfx
                  n               = 0
                  termbtj(k,1,m,n,j) = termbtj(k,1,m,n,j) + sddt
                  tvarj(k,m,n,j)     = tvarj(k,m,n,j)     + svar
                  n     = nhreg*(mskvr(k)-1) + mskhr(i,j)
                  if (n .gt. 0 .and. mskhr(i,j) .gt. 0) then
                    termbtj(k,1,m,n,j) = termbtj(k,1,m,n,j) + sddt
                    tvarj(k,m,n,j)     = tvarj(k,m,n,j)     + svar
                  endif
1480            continue
1490          continue
1500        continue
          endif

c
# ifdef fourfil

c-----------------------------------------------------------------------
c     fourier filter tracers at high latitudes
c-----------------------------------------------------------------------

#  ifdef cyclic

c     set cyclic boundary conditions on newly computed tracers
c
      do 1600 m=1,nt
        do 1590 k=1,km
          ta(1  ,k,m) = ta(imtm1,k,m)
          ta(imt,k,m) = ta(2    ,k,m)
1590    continue
1600  continue
#  endif
      call filt (j)
c
# endif
c
c-----------------------------------------------------------------------
c     transfer quantities computed to the north of the present row
c     to be defined to the south in the computation of the next row
c-----------------------------------------------------------------------
c
      if (j .ne. jerow) then
c       fx = cst(j)*dyt(j)*cstr(j+1)*dytr(j+1)
c
        do 1800 k=1,km
          do 1790 i=1,imt
            fuwt1(i,k) = fuwt2(i,k)
c           fvst(i,k) = fvn(i,k)*fx
            fvst(i,k) = fvn(i,k)
            fvnt1(i,k) = fvnt2(i,k)
c
# ifdef upwind3
           do m=1,nt
            tplusys(i,k,m) = tplusyn(i,k,m)
            tmnusys(i,k,m) = tmnusyn(i,k,m)
           enddo
# endif
            rhos(i,k) = rhon(i,k)
1790      continue
1800    continue
      endif
# ifdef cyclic
c
c     set cyclic boundary conditions on newly computed tracers
c
      do 1900 m=1,nt
        do 1890 k=1,km
          ta(1  ,k,m) = ta(imtm1,k,m)
          ta(imt,k,m) = ta(2    ,k,m)
1890    continue
1900  continue
# endif
c
# if !defined northpole
c
c-----------------------------------------------------------------------
c     set new velocities at northern wall to zero since no pass through
c     clinic is made for this row
c-----------------------------------------------------------------------
c
      if (j .eq. jmtm1) then
        do 2000 k=1,km
          do 1990 i=1,imt
            ua(i,k) = c0
            va(i,k) = c0
1990      continue
2000    continue
      endif
# endif

c   
#endif  /* pwpmix */
c
#include "fini.h"
      R_FINI_
      return
      end
c
