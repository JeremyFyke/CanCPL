c====================== include file "abiotic.h" =======================

#ifdef abiotic

c
c-----------------------------------------------------------------------
c     Define various parameters and common blocks for abiotic carbon run
c     used in "carbonbdta.F", carbon subroutines, etc.
c-----------------------------------------------------------------------
c
c
c-----------------------------------------------------------------------
c     parameters for several subroutines
c
c
c NB  Note that mol/m^3 is the same as micromol/cm^3, so model units 
c     are micromol/cm^3 without conversion factors from mol/m^3.
c
c     p0         = standard atm pressure              = 1.0       [atm]
c     dic_sref   = surface-mean reference dic         = 2.05205   [mol/m^3]
c     alk_sref   = surface-mean reference alkalinity  = 2.36775   [eq/m^3]
c     po4_sref   = surface-mean reference po4         = 0.5125e-3 [mol/m^3]
c     sio2_sref  = surface-mean reference sio2        = 7.6875e-3 [mol/m^3]
c     dic14_sref = surface-mean reference dic14       = 2.6e-12   [mol/m^3]
c     Lambda   = radioactive decay constant for dic14 = ln(2)/5730 yr^-1
c                   =>        Lambda(4)        = 3.83587310814e-12 [s^-1]
c     r14_std    = standard c14/c12 ratio             = 1.176e-12
c     permeg     = to change units from uatm to atm   = 1.e-6
c     xacc       = allowed error in convergence for calculating ph in co2calc
c                   = 1.e-10         
c     permil     = to convert from mol/m^3 to mol/kg  = 1/ocn_ref_density
c                   =>        permil  = 1/1025 = 9.7560975609756E-04
c     phbound    = bound around old ph value for determining new value
c                  (gets its value from namelist eddy (ocn_param file)
c-----------------------------------------------------------------------

      real Lambda(nt)

      common /abiocom/ p0, dic_sref, alk_sref
     $,                po4_sref, sio2_sref
# ifndef run_future
     $,                dic14_sref, Lambda
     $,                r14_std
# endif
     $,                permeg, xacc, permil
     $,                phbound

      real             p0, dic_sref, alk_sref
     $,                po4_sref, sio2_sref
# ifndef run_future
     $,                dic14_sref
     $,                r14_std
# endif
     $,                permeg, xacc, permil
     $,                phbound

#endif  /* abiotic */

