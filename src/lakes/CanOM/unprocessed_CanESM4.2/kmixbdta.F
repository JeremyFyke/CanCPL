#include "CPP_I"
#include "CPP_I_ocean"

      block data kmixbdta


#ifdef kmix

# include "param.h"
# include "kmixcom.h"

c
c     data statements needed for "kmix" vertical mixing subroutines
c     in "kmixs.F"
c
c
c-----------------------------------------------------------------------
c     parameters for several subroutines
c-----------------------------------------------------------------------
c
c
      data epsilon                 /   0.1    /
      data vonk                    /   0.4    /
      data conc1                   /   5.0    /
      data conam,concm,conc2,zetam /   1.257  ,  8.380, 16.0, - 0.2 /
      data conas,concs,conc3,zetas / -28.86   , 98.96 , 16.0, - 1.0 /
c
c
c-----------------------------------------------------------------------
c     parameters for subroutine "bldepth"
c-----------------------------------------------------------------------
c
c
c     Ricr    = critical bulk Richardson Number            = 0.3
c     hbf     = fraction of bounadry layer depth to 
c               which absorbed solar radiation 
c               contributes to surface buoyancy forcing    = 1.0
c
      data Ricr      /  0.3  /
      data cekman    /  0.7  /
      data cmonob    /  1.0  /
c     data concv     /  1.8  /
c     WGL May 26/99 KZ (Mar 31/99 Notes) suggests that the value for concv 
c                   should be 1.6 to match the notes in KPP paper.
      data concv     /  1.6  /
      data hbf       /  1.0  /
c
c
c-----------------------------------------------------------------------
c     limits for lookup table of wm and ws in subroutine "kmixinit"
c     (zmin and zmax are in m3/s3, umin and umax are in m/s)
c-----------------------------------------------------------------------
c
c
      data zmin,zmax / -4.e-7 ,  0.0  /
      data umin,umax /  0.    ,   .04 /
c
c
c-----------------------------------------------------------------------
c     parameters for subroutine "ri_iwmix"
c     to compute vertical mixing coefficients below boundary layer:
c-----------------------------------------------------------------------
c
c
c-----------------------------------------------------------------------
c     Riinfty = local Richardson Number limit 
c               for shear instability     
c-----------------------------------------------------------------------
c
      data Riinfty   /  0.7   /
c
c-----------------------------------------------------------------------
c     Note:  Data statements for vvcric, vdcric, fkpm, fkph, vvclim,
c     ^^^^^  and vdclim, formerly in this file, have been moved to
c            blkdta.F   If a user plans to use kpp subroutines in a
c            another application, s/he must replace those definitions
c            here and include the file "cvmix.h" as well.
c-----------------------------------------------------------------------
c
c
c
c-----------------------------------------------------------------------
c     parameters for subroutine "ddmix"
c-----------------------------------------------------------------------
c
c
c-----------------------------------------------------------------------
c     to compute additional diffusivity due to double diffusion:
c     Rrho0   = limit for double diffusive density ratio
c     dsfmax  = maximum diffusivity in case of salt fingering (m2/s)
c-----------------------------------------------------------------------
c
      data Rrho0     /    1.9   /
      data dsfmax    /    0.001 /
c
c
c-----------------------------------------------------------------------
c     parameters for subroutine "blmix"
c-----------------------------------------------------------------------
c
c
c-----------------------------------------------------------------------
c     to compute mixing within boundary layer:
c
c     cstar   = proportionality coefficient
c               for nonlocal transport
c-----------------------------------------------------------------------
c
      data cstar     /   10.0   /

#endif
      end

c-----------------------------------------------------------------------
c     $Id: kmixbdta.F,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c-----------------------------------------------------------------------
