c====================== include file "upwnd.h" =========================
c
c    variables for 3rd order vertical upwind scheme:
c
c     l = 1  ==>  w(i,k) < 0         l = 2 ==>  w(i,k) > 0
c    
c     talf(k,l)  = depth weighted coeff for t(i,k+1)
c     tbet(k,l)  =                          t(i,k  )
c     tgam(k,l)  =                          t(i,k-1)
c     tdel(k,l)  =                          t(i,k+2)
c
c     tplus  =  talf(k,1)*t(i,k+1) + tbet(k,1)*t(i,k) + tgam(k,1)*t(i,k-1)
c     tmnus  =  talf(k,2)*t(i,k+1) + tbet(k,2)*t(i,k) + tdel(k,2)*t(i,k+2)
c
c
c     l = 1  ==>  u(i,k) > 0  (+)    l = 2 ==>  u(i,k) < 0  (-)
c    
      common /wrkuw/
     &  talf(km,2)  , tbet(km,2)  , tgam(km,2)  , tdel(km,2)
     &, talfx(imt,2), tbetx(imt,2), tgamx(imt,2), tdelx(imt,2)
     &, talfy(jmt,2), tbety(jmt,2), tgamy(jmt,2), tdely(jmt,2)

      real
     &  talf  , tbet  , tgam  , tdel
     &, talfx, tbetx, tgamx, tdelx
     &, talfy, tbety, tgamy, tdely

*PDIR TASKLOCAL (/wrkuw2/)
      common /wrkuw2/
     &  tal(imt,km) ,   tde(imt,km),    wtot(imt,km)
     &, tplus(imt,km),  tmnus(imt,km)
     &, tplusx(imt,km), tmnusx(imt,km)
     &, fvtots(imt,km), fvtotn(imt,km), fvnup(imt,km),  fvstup(imt,km)
     &, tplusyn(imt,km,nt), tmnusyn(imt,km,nt)
     &, tplusys(imt,km,nt), tmnusys(imt,km,nt)
#ifdef openmp
!$OMP THREADPRIVATE (/wrkuw2/)
#endif

      real
     &  tal ,   tde,    wtot
     &, tplus,  tmnus
     &, tplusx, tmnusx
     &, fvtots, fvtotn, fvnup,  fvstup
     &, tplusyn, tmnusyn
     &, tplusys, tmnusys

c----------------------------------------------------------------------
c    $Id: upwnd.h,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c----------------------------------------------------------------------
