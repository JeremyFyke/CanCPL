c====================== include file "fdifm.h" =========================

c     WGL June 30/06 begin    taken from LQ8 and put into LQG
c     WGL June 2/06 begin     taken from LNB and put into LQ8
c     WGL Aug_08_2005_start
c         version from Bill M.'s MBBmod was used as a starting
c         point to replace the version from lmcmod and then changes
c         were made to allow for implicit none.
 
c
c     finite difference numerics for momentum
c
c
c     zonal advection of momentum
c
      real UUx
      UUx(i,k) = (aux1(i,k) - aux1(i+1,k))*dxur(i)*csur(j)
      real UVx
      UVx(i,k) = (aux2(i,k) - aux2(i+1,k))*dxur(i)*csur(j)
c
c     meridional advection of momentum
c
      real VUy
      VUy(i,k) = (fvsu(i,k)*(u(i,k,jc,nc) + u(i,k,jm,nc))
     $           -fvn (i,k)*(u(i,k,jp,nc) + u(i,k,jc,nc))
     &           )*csur(j)*dyu2r(j)
      real VVy
      VVy(i,k) = (fvsu(i,k)*(v(i,k,jc,nc) + v(i,k,jm,nc))
     $           -fvn (i,k)*(v(i,k,jp,nc) + v(i,k,jc,nc))
     &           )*csur(j)*dyu2r(j)
c
c     vertical advection of momentum
c
      real WUz
      WUz(i,k) = (fwb1(i,k) - fwb1(i,k-1))*dzt2r(k)
      real WVz
      WVz(i,k) = (fwb2(i,k) - fwb2(i,k-1))*dzt2r(k)
#ifndef nohilats
c
c     metric advective terms for high latitudes
c
      real UVtan
      UVtan(i,k) = u(i,k,jc,nc)*v(i,k,jc,nc)*tanra(j)
      real UUtan
      UUtan(i,k) = u(i,k,jc,nc)**2*tanra(j)
#endif
#if defined consthmix && !defined hmixalreadyset
# define hmixalreadyset
c
c     zonal mixing (del**2) of momentum
c
cwjm27aug03begin
      real Uxx
      Uxx(i,k) = dxu2r(i) * visc_coef(j,1) 
     >     * ( (viscosity_1(i+1,j,k)+viscosity_1(i,j,k)) * aux3(i+1,k)
     >       - (viscosity_1(i,j,k)+viscosity_1(i-1,j,k)) * aux3(i,k) )
      real Vxx
      Vxx(i,k) = dxu2r(i) * visc_coef(j,1) 
     >     * ( (viscosity_2(i+1,j,k)+viscosity_2(i,j,k)) * aux4(i+1,k)
     >       - (viscosity_2(i,j,k)+viscosity_2(i-1,j,k)) * aux4(i,k) )
cwjm27aug03end
c
c     meridional mixing (del**2) of momentum
c
c     WGL Aug_08_2005 When the following section for topostress is fixed
c         remember to define variables for implicit none.

cwjm27aug03begin
cwjm topostress disabled pending reformulation in terms of 
cwjm viscosity_1, etc. 
c#  ifdef topostress
cc
cc
c      Uyy(i,k) = ccu(j)*(u(i,k,jp,nm) - u(i,k,jc,nm) -
c     $           tsu(i,j+1)*gm(i,k,jp) + tsu(i,j)*gm(i,k,jc)) +
c     $           ddu(j)*(u(i,k,jm,nm) - u(i,k,jc,nm) -
c     $           tsu(i,j-1)*gm(i,k,jm) + tsu(i,j)*gm(i,k,jc))
c      Vyy(i,k) = ccu(j)*(v(i,k,jp,nm) - v(i,k,jc,nm) -
c     $           tsv(i,j+1)*gm(i,k,jp) + tsv(i,j)*gm(i,k,jc)) +
c     $           ddu(j)*(v(i,k,jm,nm) - v(i,k,jc,nm) -
c     $           tsv(i,j-1)*gm(i,k,jm) + tsv(i,j)*gm(i,k,jc))
cc
cc     metric term for mixing (del**2) of momentum
cc
c      Umet(i,k) = ggu(j)*(u(i,k,jc,nm) - tsu(i,j)*gm(i,k,jc)) -
c     $            hhu(j)*dxu2r(i)*(v(i+1,k,jc,nm) - v(i-1,k,jc,nm) -
c     $            tsv(i+1,j)*gm(i+1,k,jc) + tsv(i-1,j)*gm(i-1,k,jc))
c#    ifdef taperhrzvd
c     $            + aau(j)*u(i,k,jc,nm)
c     $            + eeu(j)*dxu2r(i)*(v(i+1,k,jc,nm)-v(i-1,k,jc,nm))
c#    endif
c      Vmet(i,k) = ggu(j)*(v(i,k,jc,nm) - tsv(i,j)*gm(i,k,jc)) +
c     $            hhu(j)*dxu2r(i)*(u(i+1,k,jc,nm) - u(i-1,k,jc,nm) -
c     $            tsu(i+1,j)*gm(i+1,k,jc) + tsu(i-1,j)*gm(i-1,k,jc))
c#    ifdef taperhrzvd
c     $            + aau(j)*v(i,k,jc,nm)
c     $            - eeu(j)*dxu2r(i)*(u(i+1,k,jc,nm)-u(i-1,k,jc,nm))
c#    endif
c#  else
cwjm27aug03end
c
cwjm27aug03begin
      real Uyy
      Uyy(i,k) =  visc_coef(j,2)
     >           * (viscosity_2(i,j+1,k)+viscosity_2(i,j,k))
     >           * (u(i,k,jp,nm) - u(i,k,jc,nm)) 
     >          + visc_coef(j,3)
     >           * (viscosity_2(i,j,k)+viscosity_2(i,j-1,k))
     >           * (u(i,k,jm,nm) - u(i,k,jc,nm))
      real Vyy
      Vyy(i,k) =  visc_coef(j,2)
     >           * (viscosity_1(i,j+1,k)+viscosity_1(i,j,k))
     >           * (v(i,k,jp,nm) - v(i,k,jc,nm))
     >          + visc_coef(j,3)
     >           * (viscosity_1(i,j,k)+viscosity_1(i,j-1,k))
     >           * (v(i,k,jm,nm) - v(i,k,jc,nm))
cwjm27aug03end
c
c     metric term for mixing (del**2) of momentum
c
cwjm27aug03begin
c
c
c     include additional terms in the momentum equations for spatially
c     varying horizontal eddy viscosity coefficients
c     (Wajsowicz, 1993, jcp, v105, 333-338). 
c
      real Umet
      Umet(i,k) =  visc_coef(j,4) * viscosity_2(i,j,k) * u(i,k,jc,nm) 
     >           - visc_coef(j,5) 
     >            * (viscosity_1(i,j,k) + viscosity_2(i,j,k))
     >            * dxu2r(i) * (v(i+1,k,jc,nm) - v(i-1,k,jc,nm))
     >           + visc_coef(j,6)
     >            * (viscosity_2(i,j+1,k) - viscosity_2(i,j-1,k))
     >            * u(i,k,jc,nm) 
     >           + visc_coef(j,7) 
     >            * (viscosity_2(i,j+1,k) - viscosity_2(i,j-1,k))
     >            * dxu2r(i) * (v(i+1,k,jc,nm) - v(i-1,k,jc,nm))
     >           - visc_coef(j,8) * dxu2r(i)
     >            * (viscosity_1(i+1,j,k) - viscosity_1(i-1,j,k))
     >            * v(i,k,jc,nm)
     >           - visc_coef(j,9) * dxu2r(i)
     >            * (viscosity_2(i+1,j,k) - viscosity_2(i-1,j,k)) 
     >            * dyu2r(j) * (v(i,k,jp,nm) - v(i,k,jm,nm))
      real Vmet
      Vmet(i,k) = (viscosity_2(i,j,k)-tng(j)*tng(j)*viscosity_1(i,j,k))
     >            * v(i,k,jc,nm) / (radius*radius)
     >           + visc_coef(j,5) 
     >            * (viscosity_1(i,j,k) + viscosity_2(i,j,k))
     >            * dxu2r(i) * (u(i+1,k,jc,nm) - u(i-1,k,jc,nm))
     >           + visc_coef(j,6) 
     >            * (viscosity_2(i,j+1,k) - viscosity_2(i,j-1,k))
     >            * v(i,k,jc,nm) 
     >           - visc_coef(j,7)
     >            * (viscosity_2(i,j+1,k) - viscosity_2(i,j-1,k))
     >            * dxu2r(i) * (u(i+1,k,jc,nm) - u(i-1,k,jc,nm))
     >           + visc_coef(j,8) * dxu2r(i)
     >            * (viscosity_2(i+1,j,k) - viscosity_2(i-1,j,k))
     >            * u(i,k,jc,nm)
     >           + visc_coef(j,9) * dxu2r(i)
     >            * (viscosity_2(i+1,j,k) - viscosity_2(i-1,j,k))
     >            * dyu2r(j) * (u(i,k,jp,nm) - u(i,k,jm,nm))
c#  endif
cwjm27aug03end
#endif
#ifndef hmixalreadyset
      real Uxx, Vxx, Uyy, Vyy, Umet, Vmet
      Uxx(i,k)  = c0
      Vxx(i,k)  = c0
      Uyy(i,k)  = c0
      Vyy(i,k)  = c0
      Umet(i,k) = c0
      Vmet(i,k) = C0
#endif
c
c     vertical mixing of momentum
c
      real Uzz
      Uzz(i,k) = (vmf(i,k-1,1) - vmf(i,k,1))*dztr(k)
      real Vzz
      Vzz(i,k) = (vmf(i,k-1,2) - vmf(i,k,2))*dztr(k)
c
c     coriolis term
c
      real fV 
      fV(i,k) = fcor(j)*v(i,k,jc,lcor)
      real fU
      fU(i,k) = fcor(j)*u(i,k,jc,lcor)
#undef hmixalreadyset

c     WGL Aug_08_2005_end
c     WGL June 2/06 end       taken from LNB and put into LQ8
c     WGL June 30/06 end      taken from LQ8 and put into LQG

c
c--------------------------------------------------------------------------
c    $Id: fdifm.h,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c--------------------------------------------------------------------------

