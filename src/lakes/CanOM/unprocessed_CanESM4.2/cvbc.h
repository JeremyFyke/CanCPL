c====================== include file "cvbc.h" ==========================
c
c     vertical (slab) boundary condition variables :
c
c     smf = surface momentum flux
c          1 => zonal wind stress (dynes/cm**2)
c          2 => meridional wind stress (dynes/cm**2)
c     bmf = bottom momentum flux
c          1 => zonal bottom drag (dynes/cm**2)
c          2 => meridional bottom drag (dynes/cm**2)
c     stf = surface tracer flux
c          1 => surface heat flux (cal/cm**2/sec = cm*degC/sec = ly/sec)
c                             ( assuming rho*cp = 1 cal/degC/cm**3)
c          2 => surface water flux (ppt/cm**2/sec)
c     btf = bottom tracer flux (for consistency but normally zero!)
c          1 => bottom heat flux (cal/cm**2/sec = cm*degC/sec = ly/sec)
c                             ( assuming rho*cp = 1 cal/degC/cm**3)
c          2 => bottom water flux (ppt/cm**2/sec)
c
c     surface fluxes:
c     ===============
c
c     global 2-D surface flux arrays are, in general, dimensioned on 
c     both the "u-grid" and the "t-grid".  kinematic surface fluxes
c     (note: + = gain for ocean) are computed in "sflx.F":
c
c       smfu(2:imtm1,jmt,1) = u-velocity flux on u-grid (cm**2/s**2)
c       smfu(2:imtm1,jmt,2) = v-velocity flux on u-grid (cm**2/s**2)
c       smft(2:imtm1,jmt,1) = u-velocity flux on t-grid (cm**2/s**2)
c       smft(2:imtm1,jmt,2) = v-velocity flux on t-grid (cm**2/s**2)
c
c       stft(2:imtm1,jmt,1) = non-solar temperature flux (cm*degC/s)
c       stft(2:imtm1,jmt,2) = salinity flux       (cm*model units/s)
c       ..                    ..
c       stft(2:imtm1,jmt,nt)= other tracer flux   (cm*model units/s)
c
c       sswt(2:imtm1,jmt)   = solar sw temperature flux  (cm*degC/s)
c
c     note
c     ----
c     in this implementation only the following grids are used:
c
c             tracer   fluxes are computed on the "t-grid". 
c             momentum fluxes are computed on the "u-grid".
c-----------------------------------------------------------------------

*PDIR TASKLOCAL (/cvbc/)

      common /cvbc/ smf(imt,2), bmf(imt,2), stf(imt,nt), btf(imt,nt)
#ifdef openmp
!$OMP THREADPRIVATE (/cvbc/)
#endif
      real          smf, bmf, stf, btf


      common /sfluxu/ smfu(2:imtm1,jmt,2)
      real            smfu
      common /sfluxt/ smft(2:imtm1,jmt,2), stft(2:imtm1,jmt,nt)
     $,               sswt(2:imtm1,jmt)
#ifdef mod_river_salt_flux
     $,               maskrivf(2:imtm1,jmt),iriv(nriv),jriv(nriv)
      integer         maskrivf, iriv, jriv
#endif
      real            smft, stft, sswt
     
c--------------------------------------------------------------------------
c    $Id: cvbc.h,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c--------------------------------------------------------------------------
