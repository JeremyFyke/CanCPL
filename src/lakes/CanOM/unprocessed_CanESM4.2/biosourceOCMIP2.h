c==================== include file "biosourceOCMIP2.h" =================

#ifdef bioticOCMIP2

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

c--PHOSPHORUS---
c     btau   = timescale for nudging PO4             = 30.0   [ days ]
c     bsigma = fraction of P converted to DOP        = 0.67  
c     bkappa = semi-labile DOP consumption rate      = 2.0    [ 1/year ]
c     bz_c   = compensation/production zone depth    = 50.0   [ m ]
c     ba_pop = power law exp. for POP flux reminer.  = 0.9
c
c--OXYGEN-------
c     br_o2p = Redfield r_O2:P ratio                 = 170.0
c     bo2_0  = critical oxygen level                 = 4.1    [ mmol O2 /m^3 ]
c
c--CaCO3--------
c     br_ca  = molar CaCO3/POC "rain" ratio          = 0.07
c     bd_ca  = exp depth scale for CaCo3 dissolution = 3500.0 [m]
c     br_cp  = Redfield r_C:P ratio                  = 117.0
c
c--DIC-and-ALK--
c     br_np  = Redfield r_N:P ratio                  = 16.0
c
c-----------------------------------------------------------------------

      common /bioscom/ btau, bsigma, bkappa
     $,                bz_c, ba_pop
     $,                br_o2p, bo2_0
     $,                br_ca, bd_ca, br_cp
     $,                br_np

      real             btau, bsigma, bkappa
     $,                bz_c, ba_pop
     $,                br_o2p, bo2_0
     $,                br_ca, bd_ca, br_cp
     $,                br_np

#endif  /* bioticOCMIP2 */




