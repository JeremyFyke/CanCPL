c====================== include file "fdift.h" =========================
c
c     finite difference numerics for tracers
c
c
c     zonal advection of tracer
c
      real UTx
      UTx(i,k) = (aux1(i,k) - aux1(i+1,k))*dxtr(i)*cstr(j)
c
c     meridional advection of tracer
c
#ifdef upwind3
      real VTy
      VTy(i,k) = (fvstup(i,k) - fvnup(i,k))*csdyt2r(j)
#else
      real VTy
      VTy(i,k) = (fvst(i,k)*(t(i,k,jc,nc,m) + t(i,k,jm,nc,m))
     $           -fvn (i,k)*(t(i,k,jp,nc,m) + t(i,k,jc,nc,m))
     &           )*csdyt2r(j)
#endif
c
c     vertical advection of tracer
c
      real WTz
      WTz(i,k) = (fwb1(i,k) - fwb1(i,k-1))*dzt2r(k)
#ifndef isopycmix
# if defined consthmix && !defined hmixalreadyset
c
c     zonal diffusion (del**2) of tracer
c
      real Txx
      Txx(i,k) = bbt(j)*dxt4r(i)*
     $           (fm(i+1,k,jc)*aux2(i+1,k) - fm(i-1,k,jc)*aux2(i,k))
c
c     meridional diffusion (del**2) of tracer
c
      real Tyy
      Tyy(i,k) = cct(j)*fm(i,k,jp)*(t(i,k,jp,nm,m)-t(i,k,jc,nm,m))
     $         + ddt(j)*fm(i,k,jm)*(t(i,k,jm,nm,m)-t(i,k,jc,nm,m))
#  define hmixalreadyset
# endif
#endif
#ifdef isopycmix
c
c     zonal diffusion of tracer through E & W side walls
c     (xx & zx terms included ... yx is neglected)
c
      real Tisox
      Tisox(i,k) =  (e(i,k,1) - e(i-1,k,1))*dxtr(i)*cstr(j)
c
c     meridional diffusion of tracer through N & S side walls
c     (xy & zy terms included ... xy is neglected)
c
c
      real Tisoy
      Tisoy(i,k) =  (e(i,k,2)*csu(j) - es(i,k,m)*csu(j-1))
     >              *dytr(j)*cstr(j)
c
c
c     diffusion of tracer oriented thru top & bot along isopycnal slopes
c     (xz & yz terms included ... zz term done implicitly)
c
      real Tisoz
      Tisoz(i,k) = (e(i,k,3) - e(i,k+1,3))*dztr(k)
#ifdef upwind3
c     Combine UTxiso, VTyiso and WTziso into UTx, VTy and WTz
#else
c
c     compute the advection terms for isopycnal tracer mixing
c
c     zonal advection
c
      real UTxiso
      UTxiso(i,k) = cstr(j)*dxt2r(i)
     >              *(uisop(i,k)*(t(i+1,k,jc,nm,m)+t(i,k,jc,nm,m))
     >              -uisop(i-1,k)*(t(i,k,jc,nm,m)+t(i-1,k,jc,nm,m)))
c
c     meridional advection
c
c     VTyiso(i,k) = cstr(j)*dyt2r(j)
      real VTyiso
      VTyiso(i,k) = csdyt2r(j)
     >              *(visopn(i,k)*(t(i,k,jp,nm,m)+t(i,k,jc,nm,m))
     >              *csu(j)
     >              -visops(i,k)*(t(i,k,jc,nm,m)+t(i,k,jm,nm,m))   
     >              *csu(j-1))
c
c     vertical advection
c
      real WTziso
      WTziso(i,k) = dzt2r(k)*(wisopt(i,k-1)-wisopt(i,k))
c
#endif
# define hmixalreadyset
#endif
#ifndef hmixalreadyset
      real Txx
      Txx(i,k) = c0
      Tyy(i,k) = c0
#endif
c
c     vertical diffusion of tracer
c
      real Tzz
      Tzz(i,k) = (vtf(i,k-1) - vtf(i,k))*dztr(k)
#undef hmixalreadyset
c
c--------------------------------------------------------------------------
c    $Id: fdift.h,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c--------------------------------------------------------------------------
