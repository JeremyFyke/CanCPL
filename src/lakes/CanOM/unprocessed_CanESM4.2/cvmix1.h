c====================== include file "cvmix.h" =========================

c     variables used for vertical diffusion
c
c     inputs: (set through namelist)
c
c     fkph   = vertical diffusion coefficient (cm**2/sec)
c     fkpm   = vertical viscosity coefficient (cm**2/sec)
c     bvdc   = background vertical diffusion constant
c     bvvc   = background vertical viscosity constant
#if defined constvmix && defined implicitvmix
c     vvclim = vertical viscosity coefficient limit
c     vdclim = vertical diffusion coefficient limit
#endif 
c
c     aidif  = coefficient for implicit time differencing for
c              vertical diffusion. aidif=1 gives the fully implicit
c              case. aidif=0 gives the fully explicit case
c              note: not used unless "implicitvmix" or "isopycmix"
c                    is enabled
c
#if defined constvmixvmxl || defined constvmixdmxl
c
c     vvcmxl(kmxvvcmxl) = enhanced vertical viscosity   in surface mixed
c                         layers (interfaces k=1 to kmxvvcmxl)
c     vdcmxl(kmxvdcmxl) = enhanced vertical diffusivity in surface mixed
c                         layers (interfaces k=1 to kmxvdcmxl)
#endif  /* constvmixvmxl OR constvmixdmxl */
c
#ifdef kmix
c
c     vvcric = maximum viscosity   due to shear instability    (cm**2/s)
c              (based on local richardson number)  
c     vdcric = maximum diffusivity due to shear instability    (cm**2/s)
c     vvclim = vertical viscosity coefficient limit
c     vdclim = vertical diffusion coefficient limit
c
#endif  /* kmix */
c
c     derived quantities:
c
c     vvc    = vertical viscosity coeff
c     vdc    = vertical diffusion coeff
c
c     arrays used for vertical diffusion in "k-profile" mixing scheme,
c     computed in "kmix.F" and "kmixs.F".
c     note, that in this scheme temperature diffusvity might be 
c     different from the diffusivity of all other tracers due to double
c     diffusion.
c
c     vdc(imt,km,1) = temperature vertical diffusivity coeff.  (cm**2/s)
c     vdc(imt,km,2) = salinity    vertical diffusivity coeff.  (cm**2/s)
c                   = diffusivity coeff. for all other tracers
c
c     hblt(imt,jmt) = boundary layer depth, on "t-grid"        (cm)
c
c     and optionally,
c
c     hmxl(imt,jmt) = mixed layer depth on "t-grid", where the 
c                     buoyancy difference from the surface 
c                     reaches a threshold, dbsfchmxl (set in 
c                     "kmix.F").                               (cm)

      common /cvmix1/ fkph, fkpm, bvdc, bvvc
     $,               aidif
#ifdef kmix
     $,               vvcric,vdcric,vvclim,vdclim
#endif

#if defined constvmix && defined implicitvmix
c KZ 1999/03/22
     $,               vvclim, vdclim
#endif

#ifdef constvmixvmxl
     $,               vvcmxl(kmxvvcmxl)
#endif     
#ifdef constvmixdmxl
     $,               vdcmxl(kmxvdcmxl)
#endif     

c     WGL June 2/06 begin     taken from LNB and put into LQ8
c     WGL Aug_19_2005_begin
c         LMGmod includes changes from Bill M's MCKmod (inserted into
c         LMDmod) to  deal with tidal mixing

cwjm12nov03begin tidal_mixing
#ifdef tidal_mixing
     $,               emix(imt,jmt)
c    $,               tidal(imc,jmt,km)
#endif
cwjm12nov03end tidal_mixing
c     WGL June 2/06 end       taken from LNB and put into LQ8

      real            fkph, fkpm, bvdc, bvvc
     $,               aidif
#ifdef kmix
     $,               vvcric,vdcric,vvclim,vdclim
#endif

#if defined constvmix && defined implicitvmix
     $,               vvclim, vdclim
#endif

#ifdef constvmixvmxl
     $,               vvcmxl
#endif     
#ifdef constvmixdmxl
     $,               vdcmxl
#endif     

c     WGL June 2/06 begin     taken from LNB and put into LQ8
c     WGL Aug_12_2005_begin
c         LMGmod includes changes from Bill M's MCKmod (inserted into
c         LMDmod) to  deal with tidal mixing

cwjm12nov03begin tidal_mixing
#ifdef tidal_mixing
     $,               emix
c    $,               tidal
#endif
cwjm12nov03end tidal_mixing

c     WGL Aug_12_2005_end
c     WGL June 2/06 end       taken from LNB and put into LQ8

c
c--------------------------------------------------------------------------
c    $Id: cvmix1.h,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c--------------------------------------------------------------------------
