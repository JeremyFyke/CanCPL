c====================== include file "temp.h" ==========================

c     zzi  = temporary storage for implicit vertical diffusion

*PDIR TASKLOCAL(/temps/)
  
      common /temps/ tempik(imt,km,2)
# if defined implicitvmix || defined isopycmix
     $,              zzi(imt,km,2)
# endif
#ifdef openmp
!$OMP THREADPRIVATE (/temps/)
# endif

      real           tempik
# if defined implicitvmix || defined isopycmix
     $,              zzi
#endif

c--------------------------------------------------------------------------
c    $Id: temp.h,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c--------------------------------------------------------------------------
