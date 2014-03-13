c==================== include file "nlread.h" ======================
c     Most name lists have been removed. These are left... 
c====================================================================

#ifdef readnthreads
!$OMP PARALLEL
      ntasks   = omp_get_num_threads ()
!$OMP END PARALLEL
      if (stdout > 0) write (stdout,1133) ntasks
 1133 format (' NTASKS = ',i3)
#else
      ntasks   =      8
#endif

#ifdef coupler_cgcm
      rests1   =     30.0
      rests2   =    180.0
#else
      rests1   =     30.0
      rests2   =    180.0
#endif

c--------------------------------------------------------------------
c    $Id: nlread.h,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c--------------------------------------------------------------------
