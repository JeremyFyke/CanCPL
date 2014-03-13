c     ncon   = number of  passes through convective code in tracer
c
c     various scalar quantities:
c
c     dtts   = time step for density & tracers (in seconds)
c     dtuv   = time step for baroclinic velocity (in seconds)
c     dtsf   = time step for barotropic velocity (in seconds)
c     c2dtts = 2*dtts
c     c2dtuv = 2*dtuv
c     c2dtsf = 2*dtsf
c     area   = surface area of ocean (cm**2)
c     volume = volume of ocean (cm**3)
c     omega  = earth rotation rate (radians/sec)
c     radius = earth radius (cm)
c     grav   = earth gravitational acceleration (cm/sec**2)
c     cdbot  = bottom drag coefficient
c     ncon   = number of  passes through convective code in tracer
c
c     cpsw   = specific heat of seawater at 30 psu  (erg/g/C=cm2/s2/C)
c-------------------------------------------------------------------------

      common /scalar/ dtts,  dtuv, dtsf, c2dtts, c2dtuv, c2dtsf
     $,               area,  volume, omega, radius, grav, cdbot, cpsw
      real            dtts,  dtuv, dtsf, c2dtts, c2dtuv, c2dtsf
     $,               area,  volume, omega, radius, grav, cdbot, cpsw

      common /scalri/ ncon
      integer         ncon

c-------------------------------------------------------------------------
c     nondimensional constants
c-------------------------------------------------------------------------

      common /ndcon/ radian, pi, pic 
      real           radian, pi, pic

c-------------------------------------------------------------------------
c     common block with information necessary for sflx subroutines
c-------------------------------------------------------------------------
 

      real             tk0, rho_cp_o, ocn_ref_salinity, ocn_ref_density
 
      common /sflxvar/ tk0              ! Kelvin equivalent of 0 deg. Celsius
     1,                rho_cp_o         ! water density*heat capacity (J/m**3/K)
     1,                ocn_ref_salinity ! ocean reference salinity (ppt) 
     1,                ocn_ref_density  ! ocean reference density (kg/m^3)

c--------------------------------------------------------------------------
c    $Id: scalar.h,v 1.2 2009/06/30 21:32:28 acrngcm Exp $
c--------------------------------------------------------------------------
