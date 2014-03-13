c==================== include file "carbon_bio_diag_3D.h" ======================

#ifdef biotic

c-----------------------------------------------------------------------
c     Define bio_diag_3D arrays
c     used in "tracer.F", "tracerp.F", "ccc_time_average.F"
c-----------------------------------------------------------------------
c
c12345678901234567890123456789012345678901234567890123456789012345678901

      common /biodiag3D/  
#ifdef bio_varChlN
     $                     bthbalz  (imt,km)
     $,                    bthchlnz (imt,km)
     $,                    rhochlz  (imt,km)
     $,                    balphathz(imt,km)
# endif
# ifdef bio_diag_limgrowth
     $,                    bnilz(imt,lev_eu)
     $,                    blilz(imt,lev_eu)
     $,                    bfelz(imt,lev_eu)
# endif
#ifdef bio_diag_photolight
     $,                    a_bk_t(imt,km)
     $,                    a_bas(imt,km)
     $,                    a_bimst(imt,km)
     $,                    a_bimsb(imt,km)
     $,                    a_sbimst(imt,km)
     $,                    a_sbimsb(imt,km)
# endif
# ifdef bio_diag_exportfluxes
     $,                    bcafz(imt,km)
     $,                    bponfz(imt,km)
# endif

      real
#ifdef bio_varChlN
     $                     bthbalz  
     $,                    bthchlnz 
     $,                    rhochlz  
     $,                    balphathz
# endif
# ifdef bio_diag_limgrowth
     $,                    bnilz
     $,                    blilz
     $,                    bfelz
# endif
#ifdef bio_diag_photolight
     $,                    a_bk_t
     $,                    a_bas
     $,                    a_bimst
     $,                    a_bimsb
     $,                    a_sbimst
     $,                    a_sbimsb
# endif
# ifdef bio_diag_exportfluxes
     $,                    bcafz
     $,                    bponfz
# endif

#  ifdef openmp
!$OMP THREADPRIVATE (/biodiag3D/)
#  endif

      common /biodiag3D_avg/  
#ifdef bio_varChlN
     >                     bthbalz_tavg(imt,km,jmt)
     >,                    bthchlnz_tavg(imt,km,jmt)
     >,                    rhochlz_tavg(imt,km,jmt)
     >,                    balphathz_tavg(imt,km,jmt)
#endif
#ifdef bio_diag_limgrowth
     >,                    bnilz_tavg(imt,lev_eu,jmt)
     >,                    blilz_tavg(imt,lev_eu,jmt)
     >,                    bfelz_tavg(imt,lev_eu,jmt)
#endif
#ifdef bio_diag_photolight
     >,                    bktdz_tavg(imt,km,jmt)
     >,                    basdz_tavg(imt,km,jmt)
     >,                    bimstdz_tavg(imt,km,jmt)
     >,                    bimsbdz_tavg(imt,km,jmt)
     >,                    simstdz_tavg(imt,km,jmt)
     >,                    simsbdz_tavg(imt,km,jmt)
#endif
# ifdef bio_diag_exportfluxes
     $,                    bcafz_tavg(imt,km,jmt) 
     $,                    bponfz_tavg(imt,km,jmt)
# endif

      real
#ifdef bio_varChlN
     >                     bthbalz_tavg
     >,                    bthchlnz_tavg
     >,                    rhochlz_tavg
     >,                    balphathz_tavg
#endif
#ifdef bio_diag_limgrowth
     >,                    bnilz_tavg
     >,                    blilz_tavg
     >,                    bfelz_tavg
#endif
#ifdef bio_diag_photolight
     >,                    bktdz_tavg
     >,                    basdz_tavg
     >,                    bimstdz_tavg
     >,                    bimsbdz_tavg
     >,                    simstdz_tavg
     >,                    simsbdz_tavg
#endif
# ifdef bio_diag_exportfluxes
     $,                    bcafz_tavg
     $,                    bponfz_tavg
# endif

#endif  /* biotic */
