c================= include file "carbon_bio_diag_2D.h" ===================

#ifdef abiotic

c 2-D fields saved
c
      common /surf_fields/ pco2surf(imt,jmt), 
     >                     dpco2(imt,jmt),
     >                     co2ex(imt,jmt), 
     >                     c14ex(imt,jmt),
     >                     co2ep(imt,jmt), 
     >                     c14ep(imt,jmt)
 
      real                 pco2surf,
     >                     dpco2,
     >                     co2ex, 
     >                     c14ex,
     >                     co2ep, 
     >                     c14ep
 

      common /carbon_tavg/ alk_tavg(imt,km,jmt),
     >                     dc14ocn_tavg(imt,km,jmt),
     >                     pco2surf_tavg(imt,jmt), 
     >                     dpco2_tavg(imt,jmt),
     >                     co2ex_tavg(imt,jmt), 
     >                     c14ex_tavg(imt,jmt),
     >                     co2ep_tavg(imt,jmt), 
     >                     c14ep_tavg(imt,jmt),
     >                     phold_tavg(imt,jmt)
 
      real                 alk_tavg,
     >                     dc14ocn_tavg,
     >                     pco2surf_tavg,
     >                     dpco2_tavg,
     >                     co2ex_tavg, 
     >                     c14ex_tavg,
     >                     co2ep_tavg, 
     >                     c14ep_tavg,
     >                     phold_tavg
 

# if defined run_hist || defined run_future
c add more fields here
# endif

#endif  /* abiotic */

#ifdef biotic

c 2-D fields saved
c
      common /surf_fields/ pco2surf(imt,jmt)  
     >,                    dpco2(imt,jmt)
     >,                    co2ex(imt,jmt) 
     >,                    co2ep(imt,jmt) 
     >,                    co2tf(imt,jmt) 
     >,                    alkep(imt,jmt)
     >,                    bniep(imt,jmt) 
     >,                    bphep(imt,jmt) 
     >,                    bzoep(imt,jmt) 
     >,                    bdeep(imt,jmt)  
#ifdef bio_varChlN
     >,                    bchep(imt,jmt)
#endif
     >,                    btotp(imt,jmt)
     >,                    bexpp(imt,jmt)
     >,                    bgrzz(imt,jmt)
     >,                    bspon(imt,jmt)
     >,                    bscac(imt,jmt)
     >,                    bexpc(imt,jmt)
     >,                    bjnit(imt,jmt)
     >,                    bjphy(imt,jmt)
     >,                    bjzoo(imt,jmt)
     >,                    bjdet(imt,jmt)
#ifdef  bio_varChlN                      
     >,                    bjchl(imt,jmt)
#endif                                   
     >,                    bjdic(imt,jmt)
     >,                    bjalk(imt,jmt)
     >,                    bjcac(imt,jmt)
     >,                    bjnp(imt,jmt)
     >,                    bjpd(imt,jmt)
     >,                    bjpn(imt,jmt)
#ifdef bio_Paggr
     >,                    bjpagg(imt,jmt)
#endif
     >,                    bjzn(imt,jmt)
     >,                    bjzd(imt,jmt)
#ifdef bio_zoo_mort2
     >,                    bjzd2(imt,jmt)
#endif
     >,                    bjdn(imt,jmt)
     >,                    bjpon(imt,jmt)
#ifdef bio_N2fix
     >,                    bn2fixs(imt,jmt)
#endif
#ifdef bio_N2fixpr
     >,                    bn2fixs(imt,jmt)
     >,                    bjn2f(imt,jmt)
#endif
#ifdef bio_varChlN
     >,                    bjnch(imt,jmt)
     >,                    bjrlx(imt,jmt)
#endif

#ifdef bio_diag_limgrowth
     >,                    bnil (imt,jmt)
     >,                    blil (imt,jmt)
     >,                    bfel (imt,jmt)
#endif
#ifdef bio_diag_photolight
     >,                    a_dayl(imt,jmt)
#endif
#ifdef bio_diag_efratio
     >,                    bfrat(imt,jmt)
     >,                    berat(imt,jmt)
#endif

      real                 pco2surf
     >,                    dpco2
     >,                    co2ex
     >,                    co2ep
     >,                    co2tf
     >,                    alkep
     >,                    bniep
     >,                    bphep
     >,                    bzoep
     >,                    bdeep
#ifdef bio_varChlN
     >,                    bchep
#endif
     >,                    btotp
     >,                    bexpp
     >,                    bgrzz
     >,                    bspon
     >,                    bscac
     >,                    bexpc
     >,                    bjnit
     >,                    bjphy
     >,                    bjzoo
     >,                    bjdet
#ifdef  bio_varChlN                      
     >,                    bjchl
#endif                                   
     >,                    bjdic
     >,                    bjalk
     >,                    bjcac
     >,                    bjnp
     >,                    bjpd
     >,                    bjpn
#ifdef bio_Paggr
     >,                    bjpagg
#endif
     >,                    bjzn
     >,                    bjzd
#ifdef bio_zoo_mort2
     >,                    bjzd2
#endif
     >,                    bjdn
     >,                    bjpon
#ifdef bio_N2fix
     >,                    bn2fixs
#endif
#ifdef bio_N2fixpr
     >,                    bn2fixs
     >,                    bjn2f
#endif
#ifdef bio_varChlN
     >,                    bjnch
     >,                    bjrlx
#endif

#ifdef bio_diag_limgrowth
     >,                    bnil
     >,                    blil
     >,                    bfel
#endif
#ifdef bio_diag_photolight
     >,                    a_dayl
#endif
#ifdef bio_diag_efratio
     >,                    bfrat
     >,                    berat
#endif


c Need to add here the time_avg variables for all of the above.
c
c
c   WGL Mar 10/10 5 put back in!
c   WGL Nov 2/09 5 virtual fluxes are no longer averaged and output

      common /carbon_tavg/ pco2surf_tavg(imt,jmt) 
     >,                    dpco2_tavg(imt,jmt)
     >,                    co2ex_tavg(imt,jmt) 
     >,                    co2ep_tavg(imt,jmt) 
     >,                    co2tf_tavg(imt,jmt) 
     >,                    alkep_tavg(imt,jmt)
     >,                    bniep_tavg(imt,jmt) 
     >,                    bphep_tavg(imt,jmt) 
     >,                    bzoep_tavg(imt,jmt) 
     >,                    bdeep_tavg(imt,jmt)  
#ifdef  bio_varChlN                           
     >,                    bchep_tavg(imt,jmt)
#endif                                        
     >,                    phold_tavg(imt,jmt)
     >,                    btotp_tavg(imt,jmt)
     >,                    bexpp_tavg(imt,jmt)
     >,                    bgrzz_tavg(imt,jmt)
     >,                    bspon_tavg(imt,jmt)
     >,                    bscac_tavg(imt,jmt)
     >,                    bexpc_tavg(imt,jmt)
     >,                    bjnit_tavg(imt,jmt)
     >,                    bjphy_tavg(imt,jmt)
     >,                    bjzoo_tavg(imt,jmt)
     >,                    bjdet_tavg(imt,jmt)
#ifdef  bio_varChlN                           
     >,                    bjchl_tavg(imt,jmt)
#endif                                        
     >,                    bjdic_tavg(imt,jmt)
     >,                    bjalk_tavg(imt,jmt)
     >,                    bjcac_tavg(imt,jmt)
     >,                    bjnp_tavg(imt,jmt)
     >,                    bjpd_tavg(imt,jmt)
     >,                    bjpn_tavg(imt,jmt)
#ifdef bio_Paggr
     >,                    bjpagg_tavg(imt,jmt)
#endif
     >,                    bjzn_tavg(imt,jmt)
     >,                    bjzd_tavg(imt,jmt)
#ifdef bio_zoo_mort2
     >,                    bjzd2_tavg(imt,jmt)
#endif
     >,                    bjdn_tavg(imt,jmt)
     >,                    bjpon_tavg(imt,jmt)
#ifdef bio_N2fix
     >,                    bn2fixs_tavg(imt,jmt)
#endif
#ifdef bio_N2fixpr
     >,                    bn2fixs_tavg(imt,jmt)
     >,                    bjn2f_tavg(imt,jmt)
#endif


#ifdef bio_varChlN
     >,                    bjnch_tavg(imt,jmt)
     >,                    bjrlx_tavg(imt,jmt)
#endif

#ifdef bio_diag_limgrowth
     >,                    bnil_tavg(imt,jmt)
     >,                    blil_tavg(imt,jmt)
     >,                    bfel_tavg(imt,jmt)
#endif
#ifdef bio_diag_photolight
     >,                    a_dayl_tavg(imt,jmt)
#endif
#ifdef bio_diag_efratio
     >,                    bfrat_tavg(imt,jmt)
     >,                    berat_tavg(imt,jmt)
#endif

      real                 pco2surf_tavg
     >,                    dpco2_tavg
     >,                    co2ex_tavg 
     >,                    co2ep_tavg 
     >,                    co2tf_tavg 
     >,                    alkep_tavg
     >,                    bniep_tavg 
     >,                    bphep_tavg 
     >,                    bzoep_tavg 
     >,                    bdeep_tavg  
#ifdef  bio_varChlN                  
     >,                    bchep_tavg
#endif                               
     >,                    phold_tavg
     >,                    btotp_tavg
     >,                    bexpp_tavg
     >,                    bgrzz_tavg
     >,                    bspon_tavg
     >,                    bscac_tavg
     >,                    bexpc_tavg
     >,                    bjnit_tavg
     >,                    bjphy_tavg
     >,                    bjzoo_tavg
     >,                    bjdet_tavg
#ifdef  bio_varChlN                  
     >,                    bjchl_tavg
#endif                               
     >,                    bjdic_tavg
     >,                    bjalk_tavg
     >,                    bjcac_tavg
     >,                    bjnp_tavg
     >,                    bjpd_tavg
     >,                    bjpn_tavg
#ifdef bio_Paggr
     >,                    bjpagg_tavg
#endif
     >,                    bjzn_tavg
     >,                    bjzd_tavg
#ifdef bio_zoo_mort2
     >,                    bjzd2_tavg
#endif
     >,                    bjdn_tavg
     >,                    bjpon_tavg
#ifdef bio_N2fix
     >,                    bn2fixs_tavg
#endif
#ifdef bio_N2fixpr
     >,                    bn2fixs_tavg
     >,                    bjn2f_tavg
#endif


#ifdef bio_varChlN
     >,                    bjnch_tavg
     >,                    bjrlx_tavg
#endif

#ifdef bio_diag_limgrowth
     >,                    bnil_tavg
     >,                    blil_tavg
     >,                    bfel_tavg
#endif
#ifdef bio_diag_photolight
     >,                    a_dayl_tavg
#endif
#ifdef bio_diag_efratio
     >,                    bfrat_tavg
     >,                    berat_tavg
#endif

                                
#endif  /* biotic */


#ifdef bioticOCMIP2

c 2-D fields saved
c
      common /surf_fields/ pco2surf(imt,jmt), 
     >                     dpco2(imt,jmt),
     >                     co2ex(imt,jmt), 
     >                     o2ex(imt,jmt), 
     >                     co2ep(imt,jmt), 
     >                     o2ep(imt,jmt), 
     >                     alkep(imt,jmt),
     >                     po4ep(imt,jmt),
     >                     dopep(imt,jmt)

      real                 pco2surf,
     >                     dpco2,
     >                     co2ex,
     >                     o2ex,
     >                     co2ep,
     >                     o2ep,
     >                     alkep,
     >                     po4ep,
     >                     dopep

c plus add also PnewPOP, PnewDOP, PnewDOPa, PnewDOPd, PnewDOPc later


c time_avg variables for all of the above 2-D fields.
c

      common /carbon_tavg/ pco2surf_tavg(imt,jmt), 
     >                     dpco2_tavg(imt,jmt),
     >                     co2ex_tavg(imt,jmt), 
     >                     o2ex_tavg(imt,jmt),
     >                     co2ep_tavg(imt,jmt), 
     >                     o2ep_tavg(imt,jmt),
     >                     alkep_tavg(imt,jmt),
     >                     po4ep_tavg(imt,jmt),
     >                     dopep_tavg(imt,jmt),
     >                     phold_tavg(imt,jmt)

      real                 pco2surf_tavg,
     >                     dpco2_tavg,
     >                     co2ex_tavg,
     >                     o2ex_tavg,
     >                     co2ep_tavg,
     >                     o2ep_tavg,
     >                     alkep_tavg,
     >                     po4ep_tavg,
     >                     dopep_tavg,
     >                     phold_tavg

c plus add also PnewPOP, PnewDOP, PnewDOPa, PnewDOPd, PnewDOPc tavg later

#endif  /* bioticOCMIP2 */


#ifdef cfc1112

c 2-D fields saved
c
      common /surf_fields/ cfc11ex(imt,jmt), 
     >                     cfc12ex(imt,jmt), 
     >                     cfc11ep(imt,jmt),
     >                     cfc12ep(imt,jmt)

      real                 cfc11ex,
     >                     cfc12ex,
     >                     cfc11ep,
     >                     cfc12ep

c plus add also PnewPOP, PnewDOP, PnewDOPa, PnewDOPd, PnewDOPc later


c time_avg variables for all of the above 2-D fields.
c

      common /cfc_tavg/    cfc11ex_tavg(imt,jmt), 
     >                     cfc12ex_tavg(imt,jmt),
     >                     cfc11ep_tavg(imt,jmt),
     >                     cfc12ep_tavg(imt,jmt)

      real                 cfc11ex_tavg,
     >                     cfc12ex_tavg,
     >                     cfc11ep_tavg,
     >                     cfc12ep_tavg

#endif  /* cfc1112 */


