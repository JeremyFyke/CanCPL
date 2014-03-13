c==================== include file "biosource.h" ======================

#ifdef biotic

c
c-----------------------------------------------------------------------
c     Define various parameters and common blocks for biotic carbon run
c     used in "tracer.F", "carbonbdta.F", etc.
c-----------------------------------------------------------------------
c
c
c-----------------------------------------------------------------------
c     parameters for several subroutines
c
c NB  Note that mol/m^3 is the same as micromol/cm^3, so model units 
c     are micromol/cm^3 without conversion factors from mol/m^3. Same is
c     true for eq/m^3 and microeq/cm^3.
c 
c NB  Make sure all CONSTANTS/PARAMETERS are converted to model units BEFORE 
c     using them in tracer.F !!!!!!!!
c
c     a_par  = fraction of Qsol that is I_par        = 0.45
c     bk_w   = light attenuation coefficient (clear) = 0.04 [m-1]
c     bk_c   = P+D shading coefficient               = 0.06 [m-1(/mmolN/m^3)]
c     balpha = initial slope of P-I curve            = 0.08  [ 1/day(/W/m^2) ]
c
#ifdef bio_varChlN
# ifdef bio_lightatt_chl1
c     bk_chl = Chl shading coefficient               = 0.03 [m-1(/mgChl/m^3)]
# endif
c     balchl = initial slope of Chl-spec P-I curve   = 5.0   [ gC/gChl/day(/W/m^2) ]
c     bth_m  = maximum Chl:C ratio                   = 0.08  [ gChl/gC ]
c     tau_chl= Chl relaxation time scale             = 2.0   [day]
#endif
c
#ifdef bio_Tfunc
c     aTfunc = E_a/R = slope of Arrhenius plot       = 4000.0  [K]
#endif
#ifdef bio_Tfunc_re
c     aTfunc_re = E_a/R = slope of Arrhenius plot    = 8000.0  [K]
#endif
c     bv_m   = maximum phytoplankton growth rate     = 3.0   [ 1/day ]
c     bk_n   = Nitro half-saturation constant        = 0.1   [ mmol N /m^3 ]
c     bm_pd  = Phyto mortality rate (to D)           = 0.05  [ 1/day ]
c     bm_pn  = Phyto respiration rate (to N)         = 0.0   [ 1/day ]
#ifdef bio_Paggr
c     b_agg  = P aggregation coefficient             = 0.1  [1/mmol/m^3/day]
#endif
c
c     br_m   = Zooplankton maximum grazing rate      = 2.0   [ 1/day ]
c     bk_p   = Zoo grazing half-saturation constant  = 0.4   [ mmol N /m^3 ]
c     bg_a   = Zoo assimilation efficiency           = 0.7
c     bm_zn  = Zoo losses (to N, linear)             = 0.2   [ 1/day ]
c     bm_zd  = Zoo losses (to D, linear)             = 0.05  [ 1/day ]
#ifdef bio_zoo_mort2
c     bm_zd2 = Zoo losses (to D, quadratic)          = 0.1   [ 1/day/molN/m^3]
#endif
c     
#ifndef bio_PON_sink_vel
c     bsigma = fraction of D that is DON (dissolved) = 0.5
c     pona   = power law constant for PON flux       = 0.9
#endif
c
#ifdef bio_PON_sink_vel
c     bw_s   = DE sinking speed                      = 10.0 [m/day]
#endif
c     br_e   = Detritus remineralization rate        = 0.12  [ 1/day ]
c     
#ifdef bio_N2fixpr
c     bn2conc_m = surface diazo conc. at max Temp    = 250   [trichomes/L]
c     bn2rate_m = max diazo growth rate              = 3.0   [pmolN/tr/hour]
#endif
c     br_ca  = molar CaCO3/POC "rain" ratio          = 0.0675
c     bd_ca  = exp depth scale for CaCo3 dissolution = 2700  [m]
c
c     bl_fe  = Iron (Fe) limiting growth factor      = map
c     br_cn  = Redfield r_C:N ratio                  = 6.6 
c
c-----------------------------------------------------------------------

      common /bioscom/ 
     $                 a_par, bk_w, bk_c, balpha
#ifdef bio_varChlN
# ifdef bio_lightatt_chl1
     $,                bk_chl 
# endif
     $,                balchl, bth_m, tau_chl
#endif
#ifdef bio_Tfunc
     $,                aTfunc
#endif
#ifdef bio_Tfunc_re
     $,                aTfunc_re
#endif
     $,                bv_m, bk_n, bm_pd,  bm_pn
#ifdef bio_Paggr
     $,                b_agg
#endif
     $,                br_m, bk_p, bg_a, bm_zn, bm_zd
#ifdef bio_zoo_mort2
     $,                bm_zd2
#endif
#ifndef bio_PON_sink_vel
     $,                bsigma, pona
#endif
#ifdef bio_PON_sink_vel
     $,                bw_s
#endif
     $,                br_e
#ifdef bio_N2fixpr
     $,                bn2conc_m, bn2rate_m
#endif
     $,                br_ca, bd_ca, bl_fe, br_cn

      real             a_par, bk_w, bk_c, balpha
#ifdef bio_varChlN
# ifdef bio_lightatt_chl1
     $,                bk_chl 
# endif
     $,                balchl, bth_m, tau_chl
#endif
#ifdef bio_Tfunc
     $,                aTfunc
#endif
#ifdef bio_Tfunc_re
     $,                aTfunc_re
#endif
     $,                bv_m, bk_n, bm_pd,  bm_pn
#ifdef bio_Paggr
     $,                b_agg
#endif
     $,                br_m, bk_p, bg_a, bm_zn, bm_zd
#ifdef bio_zoo_mort2
     $,                bm_zd2
#endif
#ifndef bio_PON_sink_vel
     $,                bsigma, pona
#endif
#ifdef bio_PON_sink_vel
     $,                bw_s
#endif
     $,                br_e
#ifdef bio_N2fixpr
     $,                bn2conc_m, bn2rate_m
#endif
     $,                br_ca, bd_ca, bl_fe, br_cn


c
c   ************************************************
c WGL march 03 2009  hack to test model256x192l40v1
c     with the  bn2coef.  Fix asap!!!!
c fixed March 10 2009 JRC

      common /bioscom2/ tPHmin, tZOmin
     $,                bk_w_cm, bk_c_cm_mol
#ifdef bio_varChlN
# ifdef bio_lightatt_chl1
     $,                bk_chl_cm_g
# endif
     $,                br_cnm, balchl_N, bth_m_N, bth_b, br_tau
#endif
     $,                bv_m_sec, bk_n_mol, bm_pd_sec, bm_pn_sec
#ifdef bio_Paggr
     $,                b_agg_mol_s
#endif
     $,                br_m_sec, bk_p_mol, bk_p2, bm_zn_sec, bm_zd_sec
#ifdef bio_zoo_mort2
     $,                bm_zd2_mol_s
#endif
#ifdef bio_PON_sink_vel
     $,                bw_s_cm
#endif
     $,                br_e_sec
#ifdef bio_N2fixpr
     $,                bn2fixc
# ifdef model192x96v5
     $,                bn2coef
# endif
# ifdef model192x96l33v1
     $,                bn2coef(3)
# endif
#if  defined model256x192l40v1
     $,                bn2coef(5)
# endif
#endif
     $,                bd_ca_cm
     $,                radtohr, hflux_factor
     $,                Chl_clim(imt,jmt)
     $,                solicemskt(imt,jmt)


      real             tPHmin, tZOmin
     $,                bk_w_cm, bk_c_cm_mol
#ifdef bio_varChlN
# ifdef bio_lightatt_chl1
     $,                bk_chl_cm_g
# endif
     $,                br_cnm, balchl_N, bth_m_N, bth_b, br_tau
#endif
     $,                bv_m_sec, bk_n_mol, bm_pd_sec, bm_pn_sec
#ifdef bio_Paggr
     $,                b_agg_mol_s
#endif
     $,                br_m_sec, bk_p_mol, bk_p2, bm_zn_sec, bm_zd_sec
#ifdef bio_zoo_mort2
     $,                bm_zd2_mol_s
#endif
#ifdef bio_PON_sink_vel
     $,                bw_s_cm
#endif
     $,                br_e_sec
#ifdef bio_N2fixpr
     $,                bn2fixc
# ifdef model192x96v5
     $,                bn2coef
# endif
# ifdef model192x96l33v1
     $,                bn2coef
# endif
#if  defined model256x192l40v1
     $,                bn2coef
# endif
#endif
     $,                bd_ca_cm
     $,                radtohr, hflux_factor
     $,                Chl_clim
     $,                solicemskt

#endif  /* biotic */
