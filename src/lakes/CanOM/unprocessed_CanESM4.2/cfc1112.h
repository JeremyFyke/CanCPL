c====================== include file "cfc1112.h" ==================

#ifdef cfc1112

c
c-----------------------------------------------------------------------
c     Define various parameters and common blocks for cfc1112 run
c     used in "carbonbdta.F", cfc1112 subroutines, etc.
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
c
c-----------------------------------------------------------------------

      common /cfccom/  p0
      real             p0

#endif  /* cfc1112 */

