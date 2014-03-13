c====================== include file "srfbcd.h" =======================
 
c----------------------------------------------------------------------
c
c     TRACERS
c     =======
c 
c     tsrf(imt,jmt,ntsrf) is defined on the "t-grid":
c
c     Fields for restoring   : ntsrf = nt
c     -------------------------------------------
c        restoring fields are provided for temperature (C),
c        salinity (msu), and possibly other tracers. the restoring 
c        time scales (rests1 and rests2, in days) are set in "blkdta.F"
c        and can be read via namelist "eddy" in "ocean.F". 
c
c        tsrf(imt,jmt, 1)   = temperature           (C)
c        tsrf(imt,jmt, 2)   = salinity              (msu) 
c                                      converted from (psu)
c        ..
c        tsrf(imt,jmt,ntsrf)= other tracers         (C)
c
c        if two additional tracers
c        are tco2 and c14:
c
c        tsrf(imt,jmt, 9)   = co2 exchange coefficient (nondim)
c        tsrf(imt,jmt,10)   = ice fraction for co2 flux (0-1)
c
c        otherwise:
c        ..
c        tsrf(imt,jmt,ntsrf)= additional tracer fluxes
c
c     MOMENTUM
c     ========
c                     
c     windstress is defined on the "u-grid" by:
c
c        wxsrf(imt,jmt) = zonal windstress        (dyn/cm2)
c                         converted from (N/m2)
c        wysrf(imt,jmt) = meridional windstress   (dyn/cm2)
c                         converted from (N/m2)
c
c----------------------------------------------------------------------

      common /srfbcd/ 
     >               tsrf (imt,jmt,ntsrf)
     >,              wxsrf(imt,jmt)
     >,              wysrf(imt,jmt)
     >,              rests1, rests2
      real           tsrf, wxsrf, wysrf, rests1, rests2

c--------------------------------------------------------------------------
c    $Id: srfbcd.h,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c--------------------------------------------------------------------------
