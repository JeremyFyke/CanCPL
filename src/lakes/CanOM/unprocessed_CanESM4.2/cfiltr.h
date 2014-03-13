c======================== include file "cfiltr.h" =======================

c     written by: gokhan danabasoglu  august 4, 1993
c
c     variables used in Fourier filtering
c
      common /cfiltr/ cosnpi(imt), cossav(lqmsum), denmsv(lhsum),
     >                icbase(imtp1), idbase(imtp1), ind(imtx8)
 
      real            cosnpi, cossav, denmsv
      integer         icbase, idbase, ind
 
      integer, parameter :: imtimt=imt*imt

*PDIR TASKLOCAL(/cfiltr2/)

      common /cfiltr2/ ftarr(imtimt)
      real             ftarr

#ifdef openmp
!$OMP THREADPRIVATE (/cfiltr2/)
#endif
c--------------------------------------------------------------------------
c    $Id: cfiltr.h,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c--------------------------------------------------------------------------
