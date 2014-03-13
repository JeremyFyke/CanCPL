#include "CPP_I"
#include "CPP_I_ocean"
      subroutine isop0 (j)

#ifdef isopycmix
#include "top.h"
 
c-------------------------------------------------------------------------
c     five components of the second-rank isopycnal tracer mixing diffusion 
c     tensor are  computed. components (xx) and (yy) are assumed to be 
c     unity, whereas components (xy) and (yx) are assumed to be zero. 
c     "isop0" is called from "step".
c
c     reference:
c       Gent, P.R. and McWilliams, J.C. 1990 {Isopycnal Mixing in Ocean
c        Circulation Models,} J. Phys. Oceanogr. 20, 150.
c
c     written by: gokhan danabasoglu
c     date: June 6, 1993
c-------------------------------------------------------------------------
c
c
#include "param.h"
#include "accel.h"
#include "cisop.h"
#include "coord.h"
#include "ctask.h"
#include "grdvar.h"
#include "levind.h"
#ifdef precalc_rossby
# include "rossby.h"
#endif
#include "scalar.h"
#include "slabs.h"
#include "switch.h"
c
c     include "tapert" if horizontal diffusity is spatially varying
c
#ifdef taperhrzvd
#include "chmix.h"
#endif

      real, parameter :: c1e10=1.0e10, eps=1.0e-25
#ifdef isopycmixspatialvar
      real, parameter :: fbcws=2.e2, rsbymn=15000.e2, rsbymx=100000.e2,
     $           ztovmn=c0, ztovmd=p5*(c1-ztovmn)
#endif
      integer i,j, k, m
      real    funcsn, fxa, fxb, fxc, fxd, rsbyrd, slope, vertsc, z2vmdr
      real    ztov2, ztover

      R_START_
#include "start.h" /* This contains executable statements */
c
c     in the first time step of a run, initialize all the variables to
c     zero for the first row of a task 
c
      if (first .and. j.eq.jsrow) then

        do 20 k=1,km
          do 10 i=1,imt
            fk1(i,k,3) = c0
            fk2(i,k,3) = c0
#ifdef isopycmixspatialvar
            dciso1(i,k) = c0
            dciso2(i,k) = c0
#endif
  10      continue
  20    continue

        do 70 k=1,km
          do 40 m=1,nrpl
            do 30 i=1,imt
              rhoipc(i,k,m) = c0
              rhoipn(i,k,m) = c0
              rhoips(i,k,m) = c0
  30        continue
  40      continue
c  WGL Mar 6/03
c         do 60 m=1,3
            do 50 i=1,imt
c             fk3(i,k,m) = c0
              fk3(i,k,1) = c0
              fk3(i,k,2) = c0
              fk3(i,k,3) = c0
  50        continue
c 60      continue
  70    continue

c
c       REMARK: throughout the computations, "fk3(.,1,.)" computed at the
c               center of the top face of the first vertical level (i.e., 
c               at the ocean surface) will stay as zero, representing no 
c               diffusion of tracers through the ocean surface. 
c
c    WGL Mar 6/03
c       do 100 m=1,3
          do 90 k=1,kmp1
            do 80 i=1,imt
              e(i,k,1) = c0
              e(i,k,2) = c0
              e(i,k,3) = c0
c             e(i,k,m) = c0
  80        continue
  90      continue
c100    continue

        do 150 m=1,nt
          do 140 k=1,km
            do 130 i=1,imt
              es(i,k,m) = c0
 130        continue
 140      continue
 150    continue

      endif

c
c     for the first row of a task ...
c
      if (j .eq. jsrow) then

c
c     load densities for rows "j" and "j+1"
c
#ifdef new_eos
        call statei2(t(1,1,jc,nm,1),t(1,1,jc,nm,2),rhoipc)
        call statei2(t(1,1,jp,nm,1),t(1,1,jp,nm,2),rhoipn)
#else
        call statei (t(1,1,jc,nm,1),t(1,1,jc,nm,2),rhoipc)
        call statei (t(1,1,jp,nm,1),t(1,1,jp,nm,2),rhoipn)
#endif
c    WGL added following line to allow 2dgm to work, but not necessary for old
c    Oct 19/06
#ifdef new_eos
        call statei2(t(1,1,jm,nm,1),t(1,1,jm,nm,2),rhoips)
#else
        call statei (t(1,1,jm,nm,1),t(1,1,jm,nm,2),rhoips)
#endif

c
c     compute the (yz) component of the tensor at the center of the
c     southern face of the "t" grid box for the next row, "j+1". note that
c     the (yz) component of the tensor will be actually computed at the
c     center of the northern face of the "t" grid box for row "j".
c
        go to 1000 

      else

c
c     for all of the other rows, shift slabwise rows of densities
c
        do 200 m=1,nrpl
          do 190 k=1,km
            do 180 i=1,imt
              rhoips(i,k,m) = rhoipc(i,k,m)
              rhoipc(i,k,m) = rhoipn(i,k,m)
 180        continue
 190      continue
 200    continue

      endif

c
c     load densities for row "j+1"
c
#ifdef new_eos
      call statei2(t(1,1,jp,nm,1),t(1,1,jp,nm,2),rhoipn)
#else
      call statei (t(1,1,jp,nm,1),t(1,1,jp,nm,2),rhoipn)
#endif
c     
c     in order to compute "fk1(.,.,3)", (xz) component of the tensor,
c     evaluate the density gradients. both "fk1" and the density
c     gradients are obtained at the center of the eastern face of the
c     "t" grid box as indicated by "X" below.
c
c            lat/lon view               depth/lon view
c        u,v j   -> +-------+           +-------+ <- zw(k-1)
c                   |       |           |       |
c        t,s j   -> |   i   X           |   i   X <- zt(k)
c                   |       |           |       |
c        u,v j-1 -> +-------+           +-------+ <- zw(k)
c
c     first compute "e(.,.,3)". the top and bottom levels will be 
c     considered later. note that the gradients are multiplied by
c     "c1e10" to keep the exponents in range. note that no masks
c     are used in the computation of "e(.,.,3)", because it will be
c     later multiplied by "e(.,.,1)" which involves masks.
c
      do 400 k=2,kmm1
        m = kisrpl(k)
c       fxd = c1e10*p5*dzt2r(k)
c       fxd = c1e10*dzt4r(k)
        fxd = dzt4rc(k)
        do 390 i=1,imtm1
          e(i,k,3) = fxd*(rhoipc(i,k-1,m)-rhoipc(i,k+1,m)
     >               +rhoipc(i+1,k-1,m)-rhoipc(i+1,k+1,m))
 390    continue
 400  continue 

c
c     now consider the top level, assuming that the surface density
c     values are the same as the ones at "k"=1
c
c
      k = 1
      m = kisrpl(k)
c     fxd = c1e10*p5*dzt2r(k)
c     fxd = c1e10*dzt4r(k)
      fxd = dzt4rc(k)
      do 500 i=1,imtm1
        e(i,k,3) = fxd*(rhoipc(i+1,k,m)-rhoipc(i+1,k+1,m)
     >                 +rhoipc(i,k,m)-rhoipc(i,k+1,m))
 500  continue
c
c     finally, consider the bottom level. the extrapolative estimator is
c     used to compute the ocean bottom densities. 
c
c     REMARK: whenever the extrapolative estimator is used, we assume
c             that at least two vertical levels of data are available.
c             This assumption implies that the minimum depth at all
c             horizontal locations should be at least two vertical levels.
c
      do 590 i=1,imtm1
        e(i,km,3) = c0
 590  continue

      do 600 i=1,imtm1
#ifdef kmijp_opt
c  WGL Mar 6/03
        k = kmip1(i,j)
#else
        k = min(kmt(i,j),kmt(i+1,j))
#endif
        if (k .ne. 0) then
c         fxe = dzw(k-1)+dzw(k)
c  fxe not used WGL apr 30/03
          m = kisrpl(k)
c          fxa = p5*(rhoipc(i,k-1,m)+rhoipc(i+1,k-1,m))
c          fxb = p5*(rhoipc(i,k,m)+rhoipc(i+1,k,m))
cC  WGL following is FPs fix
c          e(i,k,3) = dzt2r(k)*c1e10*(fxa-fxb)
c clean up a bit. WGL apr30/03
          fxa = rhoipc(i,k-1,m)+rhoipc(i+1,k-1,m)
          fxb = rhoipc(i,k,m)+rhoipc(i+1,k,m)
C  WGL following is FPs fix
c         e(i,k,3) = dzt4r(k)*c1e10*(fxa-fxb)
          e(i,k,3) = dzt4rc(k)*(fxa-fxb)
c
        endif
 600  continue

c
c     next, compute "e(.,.,1)" and "e(.,.,2)"
c
      do 700 k=1,km
        m = kisrpl(k)
        do 690 i=1,imtm1
          e(i,k,1) = fm(i,k,jc)*fm(i+1,k,jc)*cstr(j)*dxur(i)*c1e10
     >               *(rhoipc(i+1,k,m)-rhoipc(i,k,m))
          e(i,k,2) = dyt4r(j)*c1e10*(rhoipn(i,k,m)-rhoips(i,k,m)
     >               +rhoipn(i+1,k,m)-rhoips(i+1,k,m))
 690    continue
 700  continue

c
c     if any one of the 4 neighboring corner grid points is a land point,
c     set "e(i,k,2)" to zero artifically. note that "e(i,k,2)" will be used
c     only in the slope check.
c
      do 750 k=1,km
        do 740 i=1,imtm1
c         olmask = fm(i,k,jm)*fm(i,k,jp)*fm(i+1,k,jm)*fm(i+1,k,jp)
c         if (olmask .eq. c0)  e(i,k,2) = c0
c     WGL Mar 5/03
          e(i,k,2) = e(i,k,2)*
     1              fm(i,k,jm)*fm(i,k,jp)*fm(i+1,k,jm)*fm(i+1,k,jp)
 740    continue
 750  continue

c
c     impose the boundary conditions at "i"=1 and "imt"
c
      do 800 k=1,km
#ifdef cyclic
        e(imt,k,1) = e(2,k,1)
        e(imt,k,2) = e(2,k,2)
        e(imt,k,3) = e(2,k,3)
#else
        e(1,k,1) = c0
        e(1,k,2) = c0
        e(1,k,3) = c0
        e(imt,k,1) = c0
        e(imt,k,2) = c0
        e(imt,k,3) = c0
#endif
 800  continue

c
c     compute "fk1", using "slmxr" to limit slope of mixing in the
c     vertical to guard against numerical instabilities. 
c
c     WGL Mar 5/03
c     slmxm set in cisop and blkdta May 13/03 WGL
c     slmxm = -c1 / slmxr
#ifdef precalc_rossby
      rsbyrd = rossby(j)
#else
      rsbyrd = fbcws/(c2*omega*abs(sin(phit(j)))+eps)
      rsbyrd = max(rsbyrd,rsbymn)
      rsbyrd = min(rsbyrd,rsbymx)
#endif
      z2vmdr = c1/(c2*ztovmd)
      ztov2  = ztovmn+ztovmd

      do 900 k=1,km
#ifdef isopycmixspatialvar
        do 890 i=1,imt
          fxa = c0
          fxd = c0
          fxb = sign(1.,e(i,k,3))/(abs(e(i,k,3))+eps)
          slope = fxb*sqrt(e(i,k,1)**2+e(i,k,2)**2)
c         slope = fxb*sqrt(e(i,k,1)*e(i,k,1)+e(i,k,2)*e(i,k,2))
          if (slope .le. c0) then
c  WGL Mar 05/03
c           rsbyrd = fbcws/(c2*omega*abs(sin(phit(j)))+eps)
c           rsbyrd = max(rsbyrd,rsbymn)
c           rsbyrd = min(rsbyrd,rsbymx)
            vertsc = -rsbyrd*slope
            ztover = min(zt(k)/(vertsc+eps),1.)
            if (ztover .le. ztovmn)  go to 889
c           funcsn = (ztover-(ztovmn+ztovmd))/(c2*ztovmd)
c   WGL Mar 05/03 
            funcsn = (ztover-ztov2) * z2vmdr
            fxd = p5*(sin(funcsn*pi)+c1)
c     WGL Mar 5/03
c         endif
c         if (slope.le.c0 .and. slope.ge.(-c1/slmxr)) then
c    Note:  slmxm = -c1/slmxr
            if (slope.ge.slmxm) then
#ifdef new_iso_slope1
               fxa = p5 + p5*tanh(1000.0*slope+4.0)
#else
               fxa = p5*(c1+tanh((slope+slopec)/dslope))
#endif
            endif
          endif
 889      dciso1(i,k) = fxa*fxd
          fk1(i,k,3) = -fxb*e(i,k,1)*dciso1(i,k)
 890    continue
#else
        do 880 i=1,imt
          chkslp = -sqrt(e(i,k,1)**2+e(i,k,2)**2)*slmxr
c         chkslp = -sqrt(e(i,k,1)*e(i,k,1)+e(i,k,2)*e(i,k,2))*slmxr
c*dtxcel(k)
          if (e(i,k,3) .gt. chkslp)  e(i,k,3) = chkslp
 880    continue
        do 890 i=1,imt
          fk1(i,k,3) = (-e(i,k,1)*e(i,k,3)*fzisop(k))/(e(i,k,3)**2+eps)
c         fk1(i,k,3) = (-e(i,k,1)*e(i,k,3)*fzisop(k))/
c    &                 (e(i,k,3)*e(i,k,3)+eps)
 890    continue
#endif
 900  continue

1000  continue

c     
c     in order to compute "fk2(.,.,3)", (yz) component of the tensor,
c     evaluate the density gradients. both "fk2" and the density
c     gradients are obtained at the center of the northern face of the
c     "t" grid box as indicated by "X" below.
c
c            lat/lon view               depth/lon view
c        u,v j   -> +---X---+           +-------+ <- zw(k-1)
c                   |       |           |       |
c        t,s j   -> |   i   |           |   X   | <- zt(k)
c                   |       |           |       |
c        u,v j-1 -> +-------+           +-------+ <- zw(k)
c
c     first compute "e(.,.,3)". the top and bottom levels will be 
c     considered later. note that the gradients are multiplied by
c     "c1e10" to keep the exponents in range. note that no masks
c     are used in the computation of "e(.,.,3)", because it will be
c     later multiplied by "e(.,.,2)" which involves masks.
c
      do 1100 k=2,kmm1
        m = kisrpl(k)
c       fxd = c1e10*p5*dzt2r(k)
c       fxd = c1e10*dzt4r(k)
        fxd = dzt4rc(k)
        do 1090 i=2,imtm1
          e(i,k,3) = fxd*(rhoipc(i,k-1,m)-rhoipc(i,k+1,m)
     >               +rhoipn(i,k-1,m)-rhoipn(i,k+1,m))
1090    continue
1100  continue


c
c     now consider the top level, assuming that the surface density
c     values are the same as the ones at "k"=1
c
      k = 1
      m = kisrpl(k)
c       fxd = c1e10*p5*dzt2r(k)
c       fxd = c1e10*dzt4r(k)
        fxd = dzt4rc(k)
      do 1200 i=1,imtm1
        e(i,k,3) = fxd*(rhoipn(i,k,m)-rhoipn(i,k+1,m)
     >                 +rhoipc(i,k,m)-rhoipc(i,k+1,m))
1200  continue
 
c
c     finally, consider the bottom level. the extrapolative estimator is
c     used to compute the ocean bottom densities. 
c
      do 1290 i=2,imtm1
        e(i,km,3) = c0
1290  continue

      do 1300 i=2,imtm1
#ifdef kmijp_opt
c  WGL Mar 6/03
        k = kmjp1(i,j)
#else
        k = min(kmt(i,j),kmt(i,j+1))
#endif          
        if (k .ne. 0) then
c         fxe = dzw(k-1)+dzw(k)
c  fxe not used WGL apr 30/03
          m = kisrpl(k)
c  Clean up a bit apr30/03 wgl
c          fxa = p5*(rhoipc(i,k-1,m)+rhoipn(i,k-1,m))
c          fxb = p5*(rhoipc(i,k,m)+rhoipn(i,k,m))
cC     WGL : Following line is FPs fix
c         e(i,k,3) = dzt2r(k)*c1e10*(fxa-fxb)

          fxa = rhoipc(i,k-1,m)+rhoipn(i,k-1,m)
          fxb = rhoipc(i,k,m)+rhoipn(i,k,m)
C     WGL : Following line is FPs fix
c         e(i,k,3) = dzt4r(k)*c1e10*(fxa-fxb)
          e(i,k,3) = dzt4rc(k)*(fxa-fxb)
c
        endif
1300  continue

c
c     next, compute "e(.,.,1)" and "e(.,.,2)"
c
      do 1400 k=1,km
        m = kisrpl(k)
        do 1390 i=2,imtm1
          e(i,k,1) = csur(j)*dxt4r(i)*c1e10*(rhoipn(i+1,k,m)
     >               -rhoipn(i-1,k,m)+rhoipc(i+1,k,m)-rhoipc(i-1,k,m))
          e(i,k,2) = fm(i,k,jc)*fm(i,k,jp)*dyur(j)*c1e10
     >               *(rhoipn(i,k,m)-rhoipc(i,k,m))   
1390    continue
1400  continue

c
c     if any one of the 4 neighboring corner grid points is a land point,
c     set "e(i,k,1)" to zero artifically. note that "e(i,k,1)" will be used
c     only in the slope check.
c
      do 1450 k=1,km
        do 1440 i=2,imtm1
c         olmask = fm(i-1,k,jp)*fm(i+1,k,jp)*fm(i-1,k,jc)*fm(i+1,k,jc)
c         if (olmask .eq. c0)  e(i,k,1) = c0
c     WGL Mar 05/03
          e(i,k,1) = e(i,k,1) *
     1               fm(i-1,k,jp)*fm(i+1,k,jp)*fm(i-1,k,jc)*fm(i+1,k,jc)
1440    continue
1450  continue

c
c     impose the boundary conditions at "i"=1 and "imt"
c
      do 1500 k=1,km
#ifdef cyclic
        e(1,k,1) = e(imtm1,k,1)
        e(1,k,2) = e(imtm1,k,2)
        e(1,k,3) = e(imtm1,k,3)
        e(imt,k,1) = e(2,k,1)
        e(imt,k,2) = e(2,k,2)
        e(imt,k,3) = e(2,k,3)
#else
        e(1,k,1) = c0
        e(1,k,2) = c0
        e(1,k,3) = c0
        e(imt,k,1) = c0
        e(imt,k,2) = c0
        e(imt,k,3) = c0
#endif
1500  continue

c
c     compute "fk2", using "slmxr" to limit slope of mixing in the
c     vertical to guard against numerical instabilities. 
c
c     WGL Mar 5/03
c     slmxm = -c1 / slmxr This is done in blkdta.F now WGL May 12/03
#ifdef precalc_rossby
      rsbyrd = rossby(j)
#else
      rsbyrd = fbcws/(abs(fcor(j))+eps)        
      rsbyrd = max(rsbyrd,rsbymn)
      rsbyrd = min(rsbyrd,rsbymx)
#endif
      z2vmdr = c1/(c2*ztovmd)
      ztov2  = ztovmn+ztovmd

      do 1600 k=1,km
#ifdef isopycmixspatialvar
        do 1590 i=1,imt
          fxa = c0
          fxd = c0
          fxb = sign(1.,e(i,k,3))/(abs(e(i,k,3))+eps)
          slope = fxb*sqrt(e(i,k,1)**2+e(i,k,2)**2)
c         slope = fxb*sqrt(e(i,k,1)*e(i,k,1)+e(i,k,2)*e(i,k,2))
          if (slope .le. c0) then
c    WGL Mar 05/03
c           rsbyrd = fbcws/(abs(fcor(j))+eps)
c           rsbyrd = max(rsbyrd,rsbymn)
c           rsbyrd = min(rsbyrd,rsbymx)
            vertsc = -rsbyrd*slope
            ztover = min(zt(k)/(vertsc+eps),1.)
            if (ztover .le. ztovmn)  go to 1589
c           funcsn = (ztover-(ztovmn+ztovmd))/(c2*ztovmd)
c   WGL Mar 05/03
            funcsn = (ztover-ztov2)*z2vmdr

            fxd = p5*(sin(funcsn*pi)+c1)
c      WGL Mar 5/03
c         endif
c         if (slope.le.c0 .and. slope.ge.(-c1/slmxr)) then
c           fxa = p5*(c1+tanh((slope+slopec)/dslope))
c         endif
            if (slope.ge.slmxm) then
#ifdef new_iso_slope1
               fxa = p5 + p5*tanh(1000.0*slope+4.0)
#else
               fxa = p5*(c1+tanh((slope+slopec)/dslope))
#endif
            endif
          endif
1589      dciso2(i,k) = fxa*fxd
          fk2(i,k,3) = -fxb*e(i,k,2)*dciso2(i,k)
1590    continue
#else
        do 1580 i=1,imt
          chkslp = -sqrt(e(i,k,1)**2+e(i,k,2)**2)*slmxr
c         chkslp = -sqrt(e(i,k,1)*e(i,k,1)+e(i,k,2)*e(i,k,2))*slmxr
c*dtxcel(k)
          if (e(i,k,3) .gt. chkslp)  e(i,k,3) = chkslp
1580    continue
        do 1590 i=1,imt
          fk2(i,k,3) = (-e(i,k,2)*e(i,k,3)*fzisop(k))/(e(i,k,3)**2+eps)
c         fk2(i,k,3) = (-e(i,k,2)*e(i,k,3)*fzisop(k))/
     &                 (e(i,k,3)*e(i,k,3)+eps)
1590    continue
#endif
1600  continue

C     if (j .eq. jsrow)  return
cccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c     in order to compute "fk3(.,.,1:3)", (zx), (zy), and (zz) components
c     of the tensor, evaluate the density gradients. both "fk3" and the 
c     density gradients are obtained at the center of the top face of the
c     "t" grid box as indicated by "X" below.
c
c            lat/lon view               depth/lon view
c        u,v j   -> +-------+           +---X---+ <- zw(k-1)
c                   |       |           |       |
c        t,s j   -> |   X   |           |   i   | <- zt(k)
c                   |       |           |       |
c        u,v j-1 -> +-------+           +-------+ <- zw(k)
c
c     recall that the top level has been already initialized. 
c     note that the gradients are multiplied by "c1e10" to keep the
c     exponents in range.
c
      do 1800 k=2,km
        m = kisrpl(k)
        do 1790 i=2,imtm1
          e(i,k,3) = dzwr(k-1)*fm(i,k-1,jc)*fm(i,k,jc)*c1e10
     >               *(rhoipc(i,k-1,m)-rhoipc(i,k,m))
          e(i,k,1) = cstr(j)*dxt4r(i)*c1e10
     >               *(fm(i-1,k-1,jc)*fm(i,k-1,jc)*(rhoipc(i,k-1,m)
     >               -rhoipc(i-1,k-1,m))
     >               +fm(i,k-1,jc)*fm(i+1,k-1,jc)*(rhoipc(i+1,k-1,m)
     >               -rhoipc(i,k-1,m))
     >               +fm(i-1,k,jc)*fm(i,k,jc)*(rhoipc(i,k,m)
     >               -rhoipc(i-1,k,m))
     >               +fm(i,k,jc)*fm(i+1,k,jc)*(rhoipc(i+1,k,m)
     >               -rhoipc(i,k,m)))
          e(i,k,2) = dyt4r(j)*c1e10
     >               *(fm(i,k-1,jm)*fm(i,k-1,jc)*(rhoipc(i,k-1,m)
     >               -rhoips(i,k-1,m))
     >               +fm(i,k-1,jc)*fm(i,k-1,jp)*(rhoipn(i,k-1,m)
     >               -rhoipc(i,k-1,m))
     >               +fm(i,k,jm)*fm(i,k,jc)*(rhoipc(i,k,m)
     >               -rhoips(i,k,m))
     >               +fm(i,k,jc)*fm(i,k,jp)*(rhoipn(i,k,m)
     >               -rhoipc(i,k,m)))
1790    continue
1800  continue

c
c     impose the boundary conditions at "i"=1 and "imt"
c
      do 2100 k=2,km
#ifdef cyclic
        e(1,k,1) = e(imtm1,k,1)
        e(1,k,2) = e(imtm1,k,2)
        e(1,k,3) = e(imtm1,k,3)
        e(imt,k,1) = e(2,k,1)
        e(imt,k,2) = e(2,k,2)
        e(imt,k,3) = e(2,k,3)
#else
        e(1,k,1) = c0
        e(1,k,2) = c0
        e(1,k,3) = c0
        e(imt,k,1) = c0
        e(imt,k,2) = c0
        e(imt,k,3) = c0
#endif
2100  continue

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

       if (j .eq. jsrow)  return

c
c     compute "fk3", using "slmxr" to limit slope of mixing in the
c     vertical to guard against numerical instabilities. 
c
c     slmxm = -c1/slmxr This is done in blkdta.f now WGL May 12/03
c   WGL Mar 5/03
#ifdef precalc_rossby
      rsbyrd = rossby(j)
#else
      rsbyrd = fbcws/(c2*omega*abs(sin(phit(j)))+eps)
      rsbyrd = max(rsbyrd,rsbymn)
      rsbyrd = min(rsbyrd,rsbymx)
#endif
      z2vmdr = c1/(c2*ztovmd)
      ztov2  = ztovmn+ztovmd

      do 2200 k=2,km
#ifdef isopycmixspatialvar
        do 2190 i=1,imt
          fxa = c0
          fxd = c0
          fxb = sign(1.,e(i,k,3))/(abs(e(i,k,3))+eps)
          slope = fxb*sqrt(e(i,k,1)**2+e(i,k,2)**2)
c         slope = fxb*sqrt(e(i,k,1)*e(i,k,1)+e(i,k,2)*e(i,k,2))
          if (slope .le. c0) then
c           rsbyrd = fbcws/(c2*omega*abs(sin(phit(j)))+eps)
c           rsbyrd = max(rsbyrd,rsbymn)
c           rsbyrd = min(rsbyrd,rsbymx)
            vertsc = -rsbyrd*slope
            ztover = min(zw(k-1)/(vertsc+eps),1.)
            if (ztover .le. ztovmn)  go to 2189
c           funcsn = (ztover-(ztovmn+ztovmd))/(c2*ztovmd)
c  WGL Mar 05/03
            funcsn = (ztover-ztov2)*z2vmdr
            fxd = p5*(sin(funcsn*pi)+c1)
c         endif
c         if (slope.le.c0 .and. slope.ge.(-c1/slmxr)) then
c           fxa = p5*(c1+tanh((slope+slopec)/dslope))
c         endif
c   WGL Mar 5/03
            if (slope.ge.slmxm) then
#ifdef new_iso_slope1
              fxa = p5 + p5*tanh(1000.0*slope+4.0)
#else
              fxa = p5*(c1+tanh((slope+slopec)/dslope))
#endif
            endif
          endif

2189      fxc = fxb*fxa*fxd*ahisop
#ifdef taperhrzvd
     >          *tapert(j)
#endif
          fk3(i,k,1) = -fxc*e(i,k,1)
          fk3(i,k,2) = -fxc*e(i,k,2)
          fk3(i,k,3) = fxb*fxb*(e(i,k,1)**2+e(i,k,2)**2)*fxa*fxd*ahisop
c         fk3(i,k,3) = fxb*fxb*(e(i,k,1)*e(i,k,1)+e(i,k,2)*e(i,k,2))*
c    &                 fxa*fxd*ahisop
#ifdef taperhrzvd
     >                *tapert(j)
#endif
2190    continue
#else
        do 2180 i=1,imt
          chkslp = -sqrt(e(i,k,1)**2+e(i,k,2)**2)*slmxr
c         chkslp = -sqrt(e(i,k,1)*e(i,k,1)+e(i,k,2)*e(i,k,2))*slmxr
c*dtxcel(k)
          if (e(i,k,3) .gt. chkslp)  e(i,k,3) = chkslp
2180    continue
        fxa = p5*(fzisop(k-1)+fzisop(k))
        do 2190 i=1,imt
          ahfctr = ahisop*fxa/(e(i,k,3)**2+eps)
c         ahfctr = ahisop*fxa/(e(i,k,3)*e(i,k,3)+eps)
c
#ifdef taperhrzvd
          ahfctr = ahfctr*tapert(j)
#endif
c
          fk3(i,k,1) = -e(i,k,3)*e(i,k,1)*ahfctr
          fk3(i,k,2) = -e(i,k,3)*e(i,k,2)*ahfctr
          fk3(i,k,3) = (e(i,k,1)**2+e(i,k,2)**2)*ahfctr
c         fk3(i,k,3) = (e(i,k,1)*e(i,k,1)+e(i,k,2)*e(i,k,2))*ahfctr
2190    continue
#endif
2200  continue

#endif

#include "fini.h"
      R_FINI_
      return
      end               


      subroutine isop1 (j, mtrace)

#ifdef isopycmix
#include "top.h"

c-------------------------------------------------------------------------
c     tracer fluxes due to isopycnal tracer mixing are computed. "isop1"
c     is called from "tracer".
c
c     reference:
c       Gent, P.R. and McWilliams, J.C. 1990 {Isopycnal Mixing in Ocean
c        Circulation Models,} J. Phys. Oceanogr. 20, 150.
c
c     written by: gokhan danabasoglu
c     date: june 6, 1993
c-------------------------------------------------------------------------
c
c
#include "param.h"
#include "chmix.h"
#include "cisop.h"
#include "ctask.h"
#include "grdvar.h"
#include "levind.h"
#include "slabs.h"
#include "temp.h"
      integer i, j, k, m, mtrace
      real    fxa, fxb
      R_START_
#include "start.h" /* This contains executable statements */

      m = mtrace

c
c     vertical tracer flux is computed and stored in temporary arrays.
c     "tempik(.,.,1)" is evaluated at the center of the eastern face
c     of the "t" grid box, whereas "tempik(.,.,2)" is computed at the
c     center of the northern face of "t" grid box. "tempik(.,.,1)" and
c     "tempik(.,.,2)" will be used in the computation of zonal and
c     meridional tracer fluxes, respectively.
c
c     the top and bottom levels will be considered later.
c
      do k=2,kmm1
        do i=1,imtm1
c         tempik(i,k,2) = p5*dzt2r(k)*(t(i,k-1,jp,nm,m)
          tempik(i,k,2) = dzt4r(k)*(t(i,k-1,jp,nm,m)
     >                    -t(i,k+1,jp,nm,m)+t(i,k-1,jc,nm,m)
     >                    -t(i,k+1,jc,nm,m))
        enddo
      enddo

c
c     now consider the top level, assuming that the surface tracer 
c     values are the same as the ones at "k"=1
c

      k = 1
        do i=1,imtm1
c       tempik(i,k,2) = p5*dzt2r(k)*(t(i,k,jp,nm,m)-t(i,k+1,jp,nm,m
        tempik(i,k,2) =    dzt4r(k)*(t(i,k,jp,nm,m)-t(i,k+1,jp,nm,m)
     >                  +t(i,k,jc,nm,m)-t(i,k+1,jc,nm,m))
        enddo

c
c     finally, consider the bottom level. the extrapolative estimator
c     is used to compute the tracer values at the ocean bottom.
c
        do i=1,imt
          tempik(i,km,2) = c0
        enddo

        do i=1,imtm1
#ifdef kmijp_opt
c  WGL Mar 6/03
        k = kmjp1(i,j)
#else
        k = min(kmt(i,j),kmt(i,j+1))
#endif
        if (k .ne. 0) then
c         fxe = dzw(k-1)+dzw(k)
c  fxe not used WGL apr 30/03
c         fxa = p5*(t(i,k-1,jp,nm,m)+t(i,k-1,jc,nm,m))
c         fxb = p5*(t(i,k,jp,nm,m)+t(i,k,jc,nm,m))
          fxa =    (t(i,k-1,jp,nm,m)+t(i,k-1,jc,nm,m))
          fxb =    (t(i,k,jp,nm,m)+t(i,k,jc,nm,m))

C   WGL : The following line is FPs fix.
c         tempik(i,k,2) = dzt2r(k)*(fxa-fxb)
          tempik(i,k,2) = dzt4r(k)*(fxa-fxb)
c

        endif
        enddo

c
c     start the computation of meridional tracer fluxes due to sloping
c     isopycnals. first calculate the effects of purely horizontal
c     diffusion, using the sum of the along isopycnal and background
c     horizontal diffusion coefficients as the total diffusion
c     coefficient. "es(.,.,m)" is evaluated at the center of the
c     northern face of the "t" grid box.
c
c      
      do k=1,km
        do i=1,imtm1
#ifdef isopycmixspatialvar
          fxb = (ah+ahisop*dciso2(i,k))
#else
          fxb = (ah+ahisop*fzisop(k))
#endif
#ifdef taperhrzvd
     >             *p5*(tapert(j+1)+tapert(j))
#endif
          e(i,k,2) = fxb*dyur(j)*(t(i,k,jp,nm,m)-t(i,k,jc,nm,m))
        enddo
      enddo

c
c     add in the effects of the along isopycnal diffusion computed
c     using "fk2" component of the tensor (see "isop0")
c

      do k=1,km
        do i=1,imtm1
          e(i,k,2) = e(i,k,2)+ahisop*fk2(i,k,3)*tempik(i,k,2)
#ifdef taperhrzvd
     >               *p5*(tapert(j+1)+tapert(j))
#endif
        enddo
      enddo
c
c     apply land/sea masks, setting mixing to zero if central point or
c     adjacent one is land
c
      do k=1,km
        do i=1,imtm1
          e(i,k,2) = fm(i,k,jp)*fm(i,k,jc)*e(i,k,2)
        enddo
      enddo

      if (j .eq. jsrow) then
        do k=1,km
          do i=1,imtm1
            es(i,k,m) = e(i,k,2)
          enddo
        enddo

#include "fini.h"
      R_FINI_
        return

      endif

      do 100 k=2,kmm1
        do 90 i=1,imtm1
c         tempik(i,k,1) = p5*dzt2r(k)*(t(i+1,k-1,jc,nm,m)
          tempik(i,k,1) =    dzt4r(k)*(t(i+1,k-1,jc,nm,m)
     >                    -t(i+1,k+1,jc,nm,m)+t(i,k-1,jc,nm,m)
     >                    -t(i,k+1,jc,nm,m))
  90    continue
 100  continue

c
c     now consider the top level, assuming that the surface tracer 
c     values are the same as the ones at "k"=1
c
      k = 1
      do 200 i=1,imtm1
c       tempik(i,k,1) = p5*dzt2r(k)*(t(i+1,k,jc,nm,m)
        tempik(i,k,1) =    dzt4r(k)*(t(i+1,k,jc,nm,m)
     >                  -t(i+1,k+1,jc,nm,m)+t(i,k,jc,nm,m)
     >                  -t(i,k+1,jc,nm,m))
 200  continue

c
c     finally, consider the bottom level. the extrapolative estimator
c     is used to compute the tracer values at the ocean bottom.
c
      do 290 i=1,imtm1
        tempik(i,km,1) = c0
 290  continue

      do 300 i=1,imtm1
#ifdef kmijp_opt
c  WGL Mar 6/03
        k = kmip1(i,j)
#else
        k = min(kmt(i,j),kmt(i+1,j))
#endif
        if (k .ne. 0) then
c         fxe = dzw(k-1)+dzw(k)
c  fxe not used WGL apr 30/03
c         fxa = p5*(t(i,k-1,jc,nm,m)+t(i+1,k-1,jc,nm,m))
c         fxb = p5*(t(i,k,jc,nm,m)+t(i+1,k,jc,nm,m))
          fxa =    (t(i,k-1,jc,nm,m)+t(i+1,k-1,jc,nm,m))
          fxb =    (t(i,k,jc,nm,m)+t(i+1,k,jc,nm,m))

C    WGL : Following line is FPs fix
c         tempik(i,k,1) = dzt2r(k)*(fxa-fxb)
          tempik(i,k,1) = dzt4r(k)*(fxa-fxb)
c
        endif
 300  continue

c
c     start the computation of horizontal tracer fluxes due to sloping
c     isopycnals. first calculate the effects of purely horizontal 
c     diffusion, using the sum of the along isopycnal and background
c     horizontal diffusion coefficients as the total diffusion
c     coefficient. "e(.,.,1)" and "e(.,.,2)" are evaluated at the 
c     centers of the eastern and northern faces of the "t" grid box,
c     respectively. also, "e(.,.,1)" represents zonal tracer flux and
c     "e(.,.,2)" is for meridional tracer flux.
c      
      do 400 k=1,km
        do 390 i=1,imtm1
#ifdef isopycmixspatialvar
          fxa = (ah+ahisop*dciso1(i,k))
          fxb = (ah+ahisop*dciso2(i,k))
#else
          fxa = (ah+ahisop*fzisop(k))
          fxb = (ah+ahisop*fzisop(k))
#endif
#ifdef taperhrzvd
          fxa = fxa*tapert(j)
          fxb = fxb*p5*(tapert(j+1)+tapert(j))
#endif
          e(i,k,1) = fxa*cstr(j)*dxur(i)*(t(i+1,k,jc,nm,m)
     >               -t(i,k,jc,nm,m))
 390    continue
 400  continue

c
c     add in the effects of the along isopycnal diffusion computed
c     using "fk1" and "fk2" components of the tensor (see "isop0")
c
      do 500 k=1,km
        do 490 i=1,imtm1
          e(i,k,1) = e(i,k,1)+ahisop*fk1(i,k,3)*tempik(i,k,1)
#ifdef taperhrzvd
     >               *tapert(j)
#endif
 490    continue
 500  continue

c
c     apply land/sea masks, setting mixing to zero if central point or
c     adjacent one is land
c
      do 600 k=1,km
        do 590 i=1,imtm1
          e(i,k,1) = fm(i+1,k,jc)*fm(i,k,jc)*e(i,k,1)
 590    continue
 600  continue

c
c     compute the vertical tracer flux, "e(.,.,3)", due to sloping  
c     isopycnals. "e(.,.,3)" is evaluated at the center of the top face 
c     of the "t" grid box and it represents diffusion arising from the 
c     sloping isopycnal surfaces, in particular, (zx) and (zy) components 
c     of the tensor (see "isop0"). note that (zz) component will be treated
c     implicitly.
c
c     the top and bottom levels will be considered later.
c
      do 900 k=2,km
        do 890 i=2,imtm1
          e(i,k,3) = fm(i,k-1,jc)*fm(i,k,jc)
     >               *(fk3(i,k,1)*cstr(j)*dxt4r(i)*(
     >           fm(i-1,k,jc)*(t(i,k,jc,nm,m)-t(i-1,k,jc,nm,m))
     >          +fm(i-1,k-1,jc)*(t(i,k-1,jc,nm,m)-t(i-1,k-1,jc,nm,m))
     >          +fm(i+1,k,jc)*(t(i+1,k,jc,nm,m)-t(i,k,jc,nm,m))
     >          +fm(i+1,k-1,jc)*(t(i+1,k-1,jc,nm,m)-t(i,k-1,jc,nm,m)))
     >               +fk3(i,k,2)*dyt4r(j)*(
     >           fm(i,k,jm)*(t(i,k,jc,nm,m)-t(i,k,jm,nm,m))
     >          +fm(i,k-1,jm)*(t(i,k-1,jc,nm,m)-t(i,k-1,jm,nm,m))
     >          +fm(i,k,jp)*(t(i,k,jp,nm,m)-t(i,k,jc,nm,m))
     >          +fm(i,k-1,jp)*(t(i,k-1,jp,nm,m)-t(i,k-1,jc,nm,m))))
 890    continue
 900  continue


c
c     now consider the top and bottom levels. at the ocean surface,
c     "e(.,.,3)" is set to zero to reflect the no tracer flux condition.
c     the same condition is also imposed at the ocean bottom.
c
      do 1000 i=2,imtm1
        e(i,1,3) = c0
        e(i,kmp1,3) = c0
1000  continue 

c
c     impose the boundary conditions at "i"=1 and "imt"
c
      do 1100 k=1,kmp1
#ifdef cyclic
        e(imt,k,1) = e(2,k,1)
        e(imt,k,2) = e(2,k,2)
        e(imt,k,3) = e(2,k,3)
        e(1,k,3) = e(imtm1,k,3)
#else
        e(imt,k,1) = c0
        e(imt,k,2) = c0
        e(imt,k,3) = c0
        e(1,k,3) = c0
#endif
1100  continue

#endif

#include "fini.h"
      R_FINI_
      return
      end


      subroutine isop2 (j)
#include "top.h"

#ifdef isopycmix

c----------------------------------------------------------------------
c     isopycnal mixing velocities are computed. "isop2" is called from
c     "step".
c
c     reference:
c       Gent, P.R. and McWilliams, J.C. 1990 {Isopycnal Mixing in Ocean
c        Circulation Models,} J. Phys. Oceanogr. 20, 150.
c
c     written by: gokhan danabasoglu
c     date: june 6, 1993
c----------------------------------------------------------------------
c
c
#include "param.h"
#include "cisop.h"
#include "ctask.h"
#include "ctmngr.h"
#include "grdvar.h"
#include "levind.h"
#include "slabs.h"
#include "scalar.h"
#include "switch.h"
c
c     include "tapert" if horizontal diffusity is spatially varying
c
#ifdef taperhrzvd
#include "chmix.h"
#endif
      integer i,j,k
      real    fxa

#ifdef gm_2d_thickness
c     WGL Oct 11/06  Option to handle 2D GM eddy thickness diffusion

      real    sum_depth,  sum_grd_rho, abs_grd_rho, gm_coeff
      real    fxa_gm
      integer kzint
#endif

      R_START_
#include "start.h" /* This contains executable statements */
c
c     in the first time step of a run, initialize all the variables to
c     zero for the first row of a task
c
      if (first .and. j.eq.jsrow) then

        do 20 k=1,km
          do 10 i=1,imt
            uisop(i,k) = c0
            visopn(i,k) = c0
            visops(i,k) = c0
            wisop(i,k) = c0
            wisopt(i,k) = c0
  10      continue
  20    continue

c       do 40 k=0,km
          do 30 i=1,imt
            wisop(i,0) = c0
            wisopt(i,0) = c0
  30      continue
c 40    continue

      endif

c
c     for all the rows but the first row of a task, shift slabwise row
c     of "visopn"
c
      if (j .ne. jsrow) then

        do 100 k=1,km
          do 90 i=1,imt
            visops(i,k) = visopn(i,k)
  90      continue
 100    continue

      endif

c
c     compute the meridional component of the isopycnal mixing velocity
c     at the center of the northern face of the "t" grid box.
c
c     the top and bottom levels will be considered later.
c

#ifdef gm_2d_thickness
c     WGL Oct 11/06  Option to handle 2D GM eddy thickness diffusion

      gm_coeff = gm_alpha * gm_L2 * grav / (ocn_ref_density * gm_N0)
     &                    * 1000.0

      do 184 i = 1, imt
         sum_depth   = 0.0
         sum_grd_rho = 0.0
         if (kmt(i,j) .le. klim_gm) then
            gm_2d(i) = gm_edmin
         else
            kzint     = min(kbot_gm,kmt(i,j))
            do 182 k = ktop_gm, kzint
               abs_grd_rho  = sqrt(e(i,k,1)**2 +  e(i,k,2)**2)
               sum_depth    = sum_depth   + dzt(k)
               sum_grd_rho  = sum_grd_rho + dzt(k) * abs_grd_rho
 182        continue
c    WGL Oct 13/06: c1em10 is a multiplication factor of 1E-10 to
c                   adjust back for the horizontal density gradient
            gm_2d(i) = c1em10 * gm_coeff * sum_grd_rho / sum_depth
            gm_2d(i) = max(gm_2d(i),gm_edmin)
            gm_2d(i) = min(gm_2d(i),gm_edmax)
         endif
 184  continue

      do 200 k=2,kmm1
c       fxa = -dzt2r(k)*athkdf
        fxa_gm = -dzt2r(k)
# ifdef taperhrzvd
     >        *p5*(tapert(j+1)+tapert(j))
# endif
        do 190 i=1,imt
c         visopn(i,k) = fxa*fm(i,k,jc)*fm(i,k,jp)*(fk2(i,k-1,3)
c    >                  -fk2(i,k+1,3))
          visopn(i,k) = fxa_gm*gm_2d(i)*fm(i,k,jc)*fm(i,k,jp)*
     >                  (fk2(i,k-1,3)-fk2(i,k+1,3))
 190    continue
 200  continue

c
c     consider the top and bottom levels. "fk2" is assumed to be zero
c     at the ocean top and bottom.
c
      k = 1
c     fxa = -dzt2r(k)*athkdf
      fxa_gm = -dzt2r(k)
# ifdef taperhrzvd
     >      *p5*(tapert(j+1)+tapert(j))
# endif
      do 300 i=1,imt
c       visopn(i,k) = -fxa*fm(i,k,jc)*fm(i,k,jp)
c    >                *(fk2(i,k,3)+fk2(i,k+1,3))
        visopn(i,k) = -fxa_gm*gm_2d(i)*fm(i,k,jc)*fm(i,k,jp)
     >                *(fk2(i,k,3)+fk2(i,k+1,3))
 300  continue


      do 390 i=1,imt
        visopn(i,km) = c0
 390  continue

      do 400 i=1,imt
# ifdef kmijp_opt
c  WGL Mar 6/03
        k = kmjp1(i,j)
# else
        k = min(kmt(i,j),kmt(i,j+1))
# endif
        if (k .ne. 0) then
c         visopn(i,k) = -dzt2r(k)*athkdf*fm(i,k,jc)*fm(i,k,jp)
          visopn(i,k) = -dzt2r(k)*gm_2d(i)*fm(i,k,jc)*fm(i,k,jp)
     >                  *(fk2(i,k,3)+fk2(i,k-1,3))
# ifdef taperhrzvd
     >                  *p5*(tapert(j+1)+tapert(j))
# endif
        endif
 400  continue

      if (j .eq. jsrow)  return

c
c     compute the zonal component of the isopycnal mixing velocity
c     at the center of the eastern face of the "t" grid box.
c
c     the top and bottom levels will be considered later.
c
      do 500 k=2,kmm1
c       fxa = -dzt2r(k)*athkdf
        fxa_gm = -dzt2r(k)
# ifdef taperhrzvd
     >        *tapert(j)
# endif

        do 490 i=1,imtm1
c         uisop(i,k) = fxa*fm(i,k,jc)*fm(i+1,k,jc)*(fk1(i,k-1,3)
c    >                 -fk1(i,k+1,3))
          uisop(i,k) = fxa_gm*gm_2d(i)*fm(i,k,jc)*fm(i+1,k,jc)*
     >                 (fk1(i,k-1,3)-fk1(i,k+1,3))
 490    continue
 500  continue

c
c     consider the top and bottom levels. "fk1" is assumed to be zero
c     at the ocean top and bottom.
c
      k = 1
c     fxa = -dzt2r(k)*athkdf
      fxa_gm = -dzt2r(k)
# ifdef taperhrzvd
     >      *tapert(j)
# endif
      do 600 i=1,imtm1
c       uisop(i,k) = -fxa*fm(i,k,jc)*fm(i+1,k,jc)
c    >               *(fk1(i,k,3)+fk1(i,k+1,3))
        uisop(i,k) = -fxa_gm*gm_2d(i)*fm(i,k,jc)*fm(i+1,k,jc)
     >               *(fk1(i,k,3)+fk1(i,k+1,3))

 600  continue

      do 690 i=1,imtm1
        uisop(i,km) = c0
 690  continue

      do 700 i=1,imtm1
# ifdef kmijp_opt
c  WGL Mar 6/03
        k = kmip1(i,j)
# else
        k = min(kmt(i,j),kmt(i+1,j))
# endif
        if (k .ne. 0) then
c         uisop(i,k) = -dzt2r(k)*athkdf*fm(i,k,jc)*fm(i+1,k,jc)
          uisop(i,k) = -dzt2r(k)*gm_2d(i)*fm(i,k,jc)*fm(i+1,k,jc)
     >                 *(fk1(i,k,3)+fk1(i,k-1,3))
# ifdef taperhrzvd
     >                 *tapert(j)
# endif
        endif
 700  continue

#else

      do 200 k=2,kmm1
        fxa = -dzt2r(k)*athkdf
#ifdef taperhrzvd
     >        *p5*(tapert(j+1)+tapert(j))
#endif
        do 190 i=1,imt
          visopn(i,k) = fxa*fm(i,k,jc)*fm(i,k,jp)*(fk2(i,k-1,3)
     >                  -fk2(i,k+1,3))
 190    continue
 200  continue

c
c     consider the top and bottom levels. "fk2" is assumed to be zero
c     at the ocean top and bottom.
c
      k = 1
      fxa = -dzt2r(k)*athkdf
#ifdef taperhrzvd
     >      *p5*(tapert(j+1)+tapert(j))
#endif
      do 300 i=1,imt
        visopn(i,k) = -fxa*fm(i,k,jc)*fm(i,k,jp)
     >                *(fk2(i,k,3)+fk2(i,k+1,3))
 300  continue

      do 390 i=1,imt
        visopn(i,km) = c0
 390  continue

      do 400 i=1,imt
#ifdef kmijp_opt
c  WGL Mar 6/03
        k = kmjp1(i,j)
#else
        k = min(kmt(i,j),kmt(i,j+1))
#endif 
        if (k .ne. 0) then
          visopn(i,k) = -dzt2r(k)*athkdf*fm(i,k,jc)*fm(i,k,jp)
     >                  *(fk2(i,k,3)+fk2(i,k-1,3))
#ifdef taperhrzvd
     >                  *p5*(tapert(j+1)+tapert(j))
#endif
        endif
 400  continue 

      if (j .eq. jsrow)  return 

c
c     compute the zonal component of the isopycnal mixing velocity
c     at the center of the eastern face of the "t" grid box.
c
c     the top and bottom levels will be considered later.
c
      do 500 k=2,kmm1
        fxa = -dzt2r(k)*athkdf
#ifdef taperhrzvd
     >        *tapert(j)
#endif

        do 490 i=1,imtm1
          uisop(i,k) = fxa*fm(i,k,jc)*fm(i+1,k,jc)*(fk1(i,k-1,3)
     >                 -fk1(i,k+1,3))
 490    continue
 500  continue

c
c     consider the top and bottom levels. "fk1" is assumed to be zero
c     at the ocean top and bottom.
c
      k = 1
      fxa = -dzt2r(k)*athkdf
#ifdef taperhrzvd
     >      *tapert(j)
#endif
      do 600 i=1,imtm1
        uisop(i,k) = -fxa*fm(i,k,jc)*fm(i+1,k,jc)
     >               *(fk1(i,k,3)+fk1(i,k+1,3))
 600  continue

      do 690 i=1,imtm1
        uisop(i,km) = c0
 690  continue

      do 700 i=1,imtm1
#ifdef kmijp_opt
c  WGL Mar 6/03
        k = kmip1(i,j)
#else
        k = min(kmt(i,j),kmt(i+1,j))
#endif
        if (k .ne. 0) then
          uisop(i,k) = -dzt2r(k)*athkdf*fm(i,k,jc)*fm(i+1,k,jc)
     >                 *(fk1(i,k,3)+fk1(i,k-1,3))
#ifdef taperhrzvd
     >                 *tapert(j)
#endif
        endif
 700  continue 

#endif

c
c     set the boundary conditions at "i"="imt"
c
      do 800 k=1,km
#ifdef cyclic
        uisop(imt,k) = uisop(2,k)
#else
        uisop(imt,k) = c0
#endif
 800  continue

c
c     compute the vertical component of the isopycnal mixing velocity
c     at the center of the top face of the "t" grid box, using the
c     continuity equation for the isopycnal mixing velocities
c
      do 900 i=1,imt
        wisop(i,0) = c0
 900  continue

      do 1000 k=1,kmm1
        do 990 i=2,imt
          wisop(i,k) = dzt(k)*cstr(j)*((uisop(i,k)-uisop(i-1,k))
     >                 *dxtr(i)+(visopn(i,k)*csu(j)
     >                 -visops(i,k)*csu(j-1))*dytr(j))
 990    continue
1000  continue

      do 1100 k=1,kmm1
        do 1090 i=2,imt
          wisop(i,k) = wisop(i,k)+wisop(i,k-1)
1090    continue
1100  continue

      do 1200 i=2,imt
        wisop(i,kmt(i,j)) = c0
1200  continue

c
c     set the boundary conditions at "i"=1
c
      do 1300 k=0,km
#ifdef cyclic
        wisop(1,k) = wisop(imtm1,k)
#else
        wisop(1,k) = c0
#endif
1300  continue

#endif

#include "fini.h"
      R_FINI_
      return
      end
 
c--------------------------------------------------------------------------
c    $Id: isopyc.F,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c--------------------------------------------------------------------------

