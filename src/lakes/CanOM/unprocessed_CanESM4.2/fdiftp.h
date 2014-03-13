c====================== include file "fdiftp.h" =========================


c
c     finite difference numerics for tracers at the pole
c
c     vertical advection of tracer
c
      real WTz
      WTz(i,k) = (fwb1(i,k) - fwb1(i,k-1))*dzt2r(k)
c
c     vertical diffusion of tracer
c
      real Tzz
      Tzz(i,k) = (vtf(i,k-1) - vtf(i,k))*dztr(k)
c
#ifdef isopycmix 
c
c     vertical advection due to isopycnal tracer transport
c
      real WTziso
      WTziso(i,k) = dzt2r(k)*(wisopt(i,k-1)-wisopt(i,k))
c
#endif
c--------------------------------------------------------------------------
c    $Id: fdiftp.h,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c--------------------------------------------------------------------------
