#include "CPP_I"
#include "CPP_I_ocean"

      subroutine hrzdiv (j)
#include "top.h"

      integer i, j, k
c--------------------------------------------------------------------------
c
c     advective coefficients at the faces of the "t" grid box and the
c     vertical velocities for the "t" grid points are computed
c
c     written by: gokhan danabasoglu
c     date: march 8, 1994
c
c     modified by: Julianna Chow
c     date: January, 1997
c
c--------------------------------------------------------------------------

#include "param.h"
#include "ctask.h"
#include "grdvar.h"
#include "levind.h"
#include "slabs.h"
#include "mpi_ocean.h"
      R_START_
#include "start.h" /* This contains executable statements */

      if ( j .eq. jsrow ) then
        do k=1,km
          do i=2,imt
            fvnt1(i,k) = (v(i,k,jc,nc)*dxu(i)+v(i-1,k,jc,nc)*dxu(i-1))
     >                  *csu(j  )*dxt2r(i)
            fvst(i,k) = fvnt1(i,k)
          enddo
        enddo

        do 175 k=1,km
#ifdef cyclic
          fvst(1,k) = fvst(imtm1,k)
          fvnt1(1,k) = fvnt1(imtm1,k)
#else
          fvst(1,k) = c0
          fvnt1(1,k) = c0
#endif
 175    continue
      endif

      if (j .eq. jmtm1) then
        do 178 k=0,km
          do 177 i=1,imt
            wsouth(i,k) = wnorth(i,k)
 177      continue
 178    continue
#include "fini.h"
      R_FINI_
        return
      endif

c
c-----------------------------------------------------------------------
c     for all the other rows, compute the advective coefficients at the
c     western and northern faces of the "t" grid box for row "jp"
c-----------------------------------------------------------------------
c
      do 200 k=1,km
        do 180 i=2,imt
          fuwt2(i,k) = (u(i-1,k,jp,nc)*dyu(j+1)+u(i-1,k,jc,nc)*dyu(j))
     >                 *dyt2r(j+1)
          fvnt2(i,k) = (v(i  ,k,jp,nc)*dxu(i)+v(i-1,k,jp,nc)*dxu(i-1))
     >                 *csu(j+1)*dxt2r(i)
 180    continue
#ifdef cyclic
          fuwt2(imt,k) = fuwt2(2,k)
          fvnt2(1,k) = fvnt2(imtm1,k)
#else
          fuwt2(imt,k) = c0
          fvnt2(1,k) = c0
#endif
 200  continue

c
c-----------------------------------------------------------------------
c     compute vertical velocity in "t" columns
c-----------------------------------------------------------------------
c
c     first, copy "wnorth" to "wsouth"
c
      if (j .ne. jsrow) then
        do 250 k=0,km
          do 240 i=1,imt
            wsouth(i,k) = wnorth(i,k)
 240      continue
 250    continue
      endif

c
c     re-initialize "wnorth"
c   
      do k=0,km
        do i=1,imt
          wnorth(i,k) = c0
        enddo
      enddo

c
c-----------------------------------------------------------------------
c     compute divergence of mass at each level for row "jp"
c-----------------------------------------------------------------------
c
      do 400 k=1,kmm1
        do 390 i=2,imtm1
          wnorth(i,k) = ((fuwt2(i+1,k)-fuwt2(i,k))*dxtr(i) +
     >                   (fvnt2(i  ,k)-fvnt1(i,k))*dytr(j+1)
     >                  )*cstr(j+1)*dzt(k)
 390    continue
 400  continue
c
c-----------------------------------------------------------------------
c     integrate downward from the surface
c-----------------------------------------------------------------------
c
      do 500 k=2,kmm1
        do 490 i=2,imtm1
          wnorth(i,k) = wnorth(i,k) + wnorth(i,k-1)
 490    continue
 500  continue

c
c-----------------------------------------------------------------------
c     set vertical velocity at the surface (rigid-lid) and the bottom
c     to zero
c-----------------------------------------------------------------------
c
      do 600 i=2,imtm1
        wnorth(i,0) = c0
        wnorth(i,kmt(i,j+1)) = c0
 600  continue

      do 650 k=0,km
#ifdef cyclic 
        wnorth(1,k) = wnorth(imtm1,k)
        wnorth(imt,k) = wnorth(2,k)
#else
        wnorth(1,k) = c0
        wnorth(imt,k) = c0
#endif
 650  continue
c
      if (j .eq. jsrow) then

        do 700 k=1,km
          do 690 i=1,imt
            fuwt1(i,k) = fuwt2(i,k)
            fvnt1(i,k) = fvnt2(i,k)
 690      continue
 700    continue
        do k=1,km
          do i=2,imtm1
            fvsu(i,k) = p25*((fvnt1(i,k)+fvst(i,k))*dxt(i)
     $                  +(fvnt1(i+1,k)+fvst(i+1,k))*dxt(i+1)
     &               )*dxur(i)
          enddo
        enddo
      else

        do k=1,km
          do i=1,imtm1
            fvn(i,k) = p25*((fvnt2(i,k)+fvnt1(i,k))*dxt(i)
     $                 +(fvnt2(i+1,k)+fvnt1(i+1,k))*dxt(i+1)
     &                 )*dxur(i)
          enddo
        enddo

        do 300 k=1,km
          do 270 i=2,imtm1
            fuw(i,k) = p25*((fuwt2(i,k)+fuwt2(i+1,k))*dyt(j+1) +
     $                      (fuwt1(i,k)+fuwt1(i+1,k))*dyt(j  ))*dyur(j)

 270      continue
#ifdef cyclic
            fuw(imt,k) = fuw(2,k)
#else
            fuw(imt,k) = c0
#endif
300     continue
      endif

#include "fini.h"
      R_FINI_
      return
      end

c--------------------------------------------------------------------------
c    $Id: hrzdiv.F,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c--------------------------------------------------------------------------
