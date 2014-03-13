c==================== include file "solarpenetr.h" ======================

c#ifdef solar_penetr

c
c-----------------------------------------------------------------------
c     Define insolation
c     used in "tracer.F", "carbonbdta.F", etc.
c-----------------------------------------------------------------------
c

c     a_par  = fraction of Qsol that is I_par        = 0.45
c     bk_w   = light attenuation coefficient (clear) = 0.04 [m-1]
c     bk_chl = Chl shading coefficient               = 0.03 [m-1(/mgChl/m^3)]

      common /solpenetr/ Snoice(imt,jmt), frice(imt,jmt), dayl(jmt)
     $,                  decl, bkt_pdav(imt,jmt), bkt_cdav(imt,jmt)
     $,                  Chl_clim(imt,jmt)
c# ifdef solar_penetr_noice2
     $,                  solicemskt(imt,jmt)
c# endif
# ifdef solar_penetr_diag_phys
     $,                  a_bk_t(imt,jmt)
     $,                  bkt_tavg(imt,jmt)
# endif
# ifdef solar_penetr_diel_phys
     $,                  tod(imt,nstepsmax), dawn(jmt)
     $,                  nstepsday, ntod
# endif
     $,                  a_par, bk_w, bk_chl, bk_w_cm, bk_chl_cm_g
     $,                  radtohr


      real               Snoice, frice, dayl
     $,                  decl, bkt_pdav, bkt_cdav
     $,                  Chl_clim
c# ifdef solar_penetr_noice2
     $,                  solicemskt
c# endif
# ifdef solar_penetr_diag_phys
     $,                  a_bk_t
     $,                  bkt_tavg
# endif
# ifdef solar_penetr_diel_phys
     $,                  tod, dawn
      integer            nstepsday, ntod
# endif
      real               a_par, bk_w, bk_chl, bk_w_cm, bk_chl_cm_g
     $,                  radtohr

c#endif  /* solar_penetr */




