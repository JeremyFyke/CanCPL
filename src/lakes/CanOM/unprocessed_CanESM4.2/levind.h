c====================== include file "levind.h" ========================
c
c     vertical level indicators which define model geometry & bottom
c     topography:

c     kmt = number of vertical boxes over "t" points
c     kmu = number of vertical boxes over "u,v" points

#ifdef kmijp_opt
c     WGL Mar 6/03
c     kmip1 = min(kmt(i,j),kmt(i+1,j))
c     kmjp1 = min(kmt(i,j),kmt(i,j+1))
#endif

      common /levind/ kmt(imt,jmt), kmu(imt,jmt)
# ifdef kmijp_opt
     1              , kmip1(imt,jmt), kmjp1(imt,jmt)
# endif
      integer         kmt,          kmu
# ifdef kmijp_opt
     1              , kmip1, kmjp1
# endif

#ifdef precalc_fm_gm
      common /fm_gm/ fm_arr(imt,km,jmt), gm_arr(imt,km,jmt)
      real           fm_arr            , gm_arr
#endif


c     zbot = bottom depth in meters
c     zhg  = depth at the bottom of each grid
c     z_g  = depth at the centre of each grid

      common /gridlo/ zbot(imc,jmc), zhg(km), zg(km)
      real            zbot,          zhg,     zg


c--------------------------------------------------------------------------
c    $Id: levind.h,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c--------------------------------------------------------------------------
