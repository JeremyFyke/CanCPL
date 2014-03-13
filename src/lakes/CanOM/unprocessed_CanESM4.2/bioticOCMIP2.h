c====================== include file "bioticOCMIP2.h" ==================

#ifdef bioticOCMIP2

c
c-----------------------------------------------------------------------
c     Define various parameters and common blocks for biotic carbon run
c     used in "carbonbdta.F", carbon subroutines, etc.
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
c     dop_sref   = surface-mean reference dop         = 0.0205e-3 [mol/m^3]
c     o2_sref    = surface-mean reference o2          = 0.17425   [mol/m^3]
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
     $,                dop_sref,o2_sref
     $,                permeg, xacc, permil
     $,                phbound

      real             p0, dic_sref, alk_sref
     $,                po4_sref, sio2_sref
     $,                dop_sref,o2_sref
     $,                permeg, xacc, permil
     $,                phbound

#endif  /* bioticOCMIP2 */

