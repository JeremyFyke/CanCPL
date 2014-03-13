c====================== include file "biotic.h" ========================

#ifdef biotic

c
c-----------------------------------------------------------------------
c     Define various parameters and common blocks for biotic carbon run
c     used in "carbonbdta.F and in sflx_stf_biotic subroutine (sflx.F)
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
c     p0       = standard atm pressure                 = 1.0      [atm]
c     dic_sref   = surface-mean reference dic         = 2.05205   [mol/m^3]
c     alk_sref   = surface-mean reference alkalinity  = 2.36775   [eq/m^3]
c     po4_sref   = surface-mean reference po4         = 0.5125e-3 [mol/m^3]
c     sio2_sref  = surface-mean reference sio2        = 7.6875e-3 [mol/m^3]
c
c     bni_sref   = surface-mean reference N           = 3.74e-3   [mol/m^3]
c     bph_sref   = surface-mean reference P           = 0.3e-3    [mol/m^3]
c     bzo_sref   = surface-mean reference Z           = 0.1e-3    [mol/m^3]
c     bde_sref   = surface-mean reference D           = 0.2e-3    [mol/m^3]
#ifdef bio_varChlN
c     0.3e-3*0.03*79.2
c
c     bch_sref   = surface-mean reference Chl         = 7.1e-4    [gChl/m^3]
#endif
c
c     permeg     = to change units from uatm to atm   = 1.e-6
c     xacc       = allowed error in convergence for calculating ph in co2calc
c                   = 1.e-10
c     permil     = to convert from mol/m^3 to mol/kg  = 1/ocn_ref_density
c                   =>        permil  = 1/1025 = 9.7560975609756E-04
c     phbound    = bound around old ph value for determining new value
c                  (gets its value from namelist eddy (ocn_param file)
c-----------------------------------------------------------------------

      common /biocom/  p0, dic_sref, alk_sref
     $,                po4_sref, sio2_sref
     $,                bni_sref,bph_sref,bzo_sref,bde_sref
#ifdef bio_varChlN
     $,                bch_sref
#endif
     $,                permeg, xacc, permil
     $,                phbound

      real             p0, dic_sref, alk_sref
     $,                po4_sref, sio2_sref
     $,                bni_sref,bph_sref,bzo_sref,bde_sref
#ifdef bio_varChlN
     $,                bch_sref
#endif
     $,                permeg, xacc, permil
     $,                phbound


      common /biocom2/ sal_sref, dic_s_sref, alk_s_sref
     $,                pt, sit
     $,                bni_s_sref, bph_s_sref, bzo_s_sref, bde_s_sref
#ifdef bio_varChlN
     $,                bch_s_sref
#endif
#ifdef bio_phlohi_fixed
     $,                phlo, phhi
#endif
#ifdef run_carbon_equil
     $,                fxpco2atm, xco2
#endif
     $,                sqroot660

      real             sal_sref, dic_s_sref, alk_s_sref
     $,                pt, sit
     $,                bni_s_sref, bph_s_sref, bzo_s_sref, bde_s_sref
#ifdef bio_varChlN
     $,                bch_s_sref
#endif
#ifdef bio_phlohi_fixed
     $,                phlo, phhi
#endif
#ifdef run_carbon_equil
     $,                fxpco2atm, xco2
#endif
     $,                sqroot660

#endif  /* biotic */




