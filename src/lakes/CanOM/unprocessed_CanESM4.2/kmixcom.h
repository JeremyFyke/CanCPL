c====================== include file "kmixcom.h" =======================

#ifdef kmix
 
c
c
c-----------------------------------------------------------------------
c     Define various parameters and common blocks for kmix vertical-
c     mixing scheme; used in "kmixs.F" subroutines
c-----------------------------------------------------------------------
c
c
c-----------------------------------------------------------------------
c     parameters for several subroutines
c
c
c     epsl    = epsln in "pconst.h" (set in "kmixinit")    = 1.0e-20 
c     epsilon = nondimensional extent of the surface layer = 0.1
c     vonk    = von Karmans constant                       = 0.4
c     conc1,conam,concm,conc2,zetam,conas,concs,conc3,zetas
c             = scalar coefficients
c-----------------------------------------------------------------------

      common /kmixcom/ epsl,epsilon,vonk,
     $                 conc1,
     $                 conam,concm,conc2,zetam,
     $                 conas,concs,conc3,zetas

      real             epsl,epsilon,vonk,
     $                 conc1,
     $                 conam,concm,conc2,zetam,
     $                 conas,concs,conc3,zetas
c
c
c-----------------------------------------------------------------------
c     parameters for subroutine "bldepth"
c
c
c     to compute depth of boundary layer:
c
c     Ricr    = critical bulk Richardson Number            = 0.3
c     cekman  = coefficient for ekman depth                = 0.7 
c     cmonob  = coefficient for Monin-Obukhov depth        = 1.0
c     concv   = ratio of interior buoyancy frequency to 
c               buoyancy frequency at entrainment depth    = 1.8
c     hbf     = fraction of bounadry layer depth to 
c               which absorbed solar radiation 
c               contributes to surface buoyancy forcing    = 1.0
c     Vtc     = non-dimensional coefficient for velocity
c               scale of turbulant velocity shear
c               (=function of concv,concs,epsilon,vonk,Ricr)
c-----------------------------------------------------------------------
c
      common /kmixcbd/ Ricr,cekman,cmonob,concv,hbf,Vtc
      real             Ricr,cekman,cmonob,concv,hbf,Vtc
c
c
c-----------------------------------------------------------------------
c     parameters and common arrays for subroutines "kmixinit" 
c     and "wscale"
c
c
c     to compute turbulent velocity scales:
c
c     nni     = number of values for zehat in the look up table
c     nnj     = number of values for ustar in the look up table
c
c     wmt     = lookup table for wm, the turbulent velocity scale 
c               for momentum
c     wst     = lookup table for ws, the turbulent velocity scale 
c               for scalars
c     deltaz  = delta zehat in table
c     deltau  = delta ustar in table
#ifdef deltaz_recip
c     Oct 24/03 WGL option to pre-compute this reciprocal. 
c     Tested a few times, not to cmpletely verified, but probably 
c     works. These lines added and left to purposefully cause
c     compile-time error until fully checked out!
c     deltzr  = 1 / delta zehat in table
c     deltur  = 1 / delta ustar in table`
#endif
c     zmin    = minimum limit for zehat in table (m3/s3)
c     zmax    = maximum limit for zehat in table
c     umin    = minimum limit for ustar in table (m/s)
c     umax    = maximum limit for ustar in table
c-----------------------------------------------------------------------
c
      integer, parameter :: nni = 890, nnj = 480
c
      common /kmixcws/ wmt(0:nni+1,0:nnj+1),wst(0:nni+1,0:nnj+1),
     $                 deltaz,deltau,zmin,zmax,umin,umax
#ifdef deltaz_recip
     $,                deltzr,deltur
#endif
      real             wmt,wst
     $,                deltaz,deltau,zmin,zmax,umin,umax
#ifdef deltaz_recip
     $,                deltzr,deltur
#endif
c
c
c-----------------------------------------------------------------------
c     parameters for subroutine "ri_iwmix"
c
c
c     to compute vertical mixing coefficients below boundary layer:
c
c     Riinfty = local Richardson Number limit 
c               for shear instability                      = 0.7
c     (note: the vertical mixing coefficients are defined 
c     in (m2/s) units in "kmixinit". they are initialized 
c     in "kmixbdta" and read via namelist "eddy" in (cm2/s) 
c     units using their c-g-s names)
c     (m2/s)                                                 (cm2/s)
c     difm0   = viscosity max due to shear instability     = vvcric 
c     difs0   = diffusivity ..                             = vdcric
c     difmiw  = viscosity background due to internal waves = fkpm 
c     difsiw  = diffusivity ..                             = fkph
c     difmcon = viscosity due to convective instability    = vvclim
c     difscon = diffusivity ..                             = vdclim
c-----------------------------------------------------------------------

      common /kmixcri/ Riinfty,
     $                 difm0,difs0,difmiw,difsiw,difmcon,difscon
      real             Riinfty,
     $                 difm0,difs0,difmiw,difsiw,difmcon,difscon
c
c
c-----------------------------------------------------------------------
c     parameters for subroutine "ddmix"
c
c
c     to compute additional diffusivity due to double diffusion:
c
c     Rrho0   = limit for double diffusive density ratio
c     dsfmax  = maximum diffusivity in case of salt fingering (m2/s)
c-----------------------------------------------------------------------
c
      common /kmixcdd/ Rrho0,dsfmax
      real             Rrho0,dsfmax
c
c
c
c-----------------------------------------------------------------------
c     parameters for subroutine "blmix"
c
c
c     to compute mixing within boundary layer:
c
c     cstar   = proportionality coefficient for nonlocal transport
c     cg      = non-dimensional coefficient for counter-gradient term
c-----------------------------------------------------------------------
c
      common /kmixcbm/ cstar,cg
      real             cstar,cg

#endif
c-----------------------------------------------------------------------
c     $Id: kmixcom.h,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c-----------------------------------------------------------------------
