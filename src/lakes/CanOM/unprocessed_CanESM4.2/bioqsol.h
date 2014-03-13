c==================== include file "bioqsol.h" ======================

#ifdef biotic

c
c-----------------------------------------------------------------------
c     Define insolation
c     used in "tracer.F", "carbonbdta.F", etc.
c-----------------------------------------------------------------------
c


      common /bioqsol/ Snoice(imt,jmt), dayl(jmt), decl
# ifdef bio_diel_dt
     $,                tod(imt,nstepsmax), dawn(jmt)
     $,                nstepsday, ntod
# endif


      real             Snoice, dayl, decl
# ifdef bio_diel_dt
     $,                tod, dawn
      integer          nstepsday, ntod
# endif

#endif  /* biotic */




