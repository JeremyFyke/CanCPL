c==================== include file "biolfemap.h" ======================

#ifdef biotic
# ifdef bio_Fe_mask
c
c-----------------------------------------------------------------------
c     Define Lfe map (read from file)
c     used in "tracer.F", "carbonbdta.F", etc.
c-----------------------------------------------------------------------
c


      common /biolfemap/ blfe(imt,jmt,km)

      real               blfe

# endif  /* bio_Fe_mask */

#endif  /* biotic */




