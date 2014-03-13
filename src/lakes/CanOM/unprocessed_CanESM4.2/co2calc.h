c====================== include file "co2calc.h" =======================

#if defined abiotic || defined biotic || defined bioticOCMIP2

c
c-----------------------------------------------------------------------
c     Define common blocks for carbon runs
c     used in "sflx.F" (sflx_stf_biotic subroutine and ta_iter_1)
c-----------------------------------------------------------------------
c
c
      real               k1,k2,kw,kb,ks,kf,k1p,k2p,k3p,ksi
      common /abconst/   k1,k2,kw,kb,ks,kf,k1p,k2p,k3p,ksi
      real               bt,st,ft,dic,alk
      common /abspecies/ bt,st,ft,dic,alk

#ifdef openmp
!$OMP THREADPRIVATE (/abconst/,/abspecies/)
#endif

#endif  /* abiotic OR biotic OR bioticOCMIP2 */
