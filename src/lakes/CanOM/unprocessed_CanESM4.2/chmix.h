c====================== include file "chmix.h" =========================
c
c
c     horizontal mixing coefficients
c
c     am  = lateral eddy viscosity (cm**2/sec)
c     ah  = lateral eddy diffusivity (cm**2/sec)
c     aq  = lateral turbulent kinetic energy diffusivity (cm**2/sec)
c
c     common /chmix/ am, ah, asubh, asubm
c    $,              bbu(jmt), ccu(jmt), ddu(jmt), ggu(jmt), hhu(jmt)
c    $,              bbt(jmt), cct(jmt), ddt(jmt)
c
c
c     if the horizontal diffusion and viscosity coefficients are
c     spatially varying the metric terms need additional terms for
c     consistency. the tapering coefficients "taperu" and "tapert" are
c     used to modify "am", "ah", "ahisop", and "athkdf". they are defined
c     in "checks.F".
c
c#ifdef taperhrzvd
c    $,              aau(jmt), eeu(jmt)
c
c    $,              taperu(jmt), tapert(jmt)
c#endif
c
c     real           am, ah, asubh, asubm
c    $,              bbu, ccu, ddu, ggu, hhu
c    $,              bbt, cct, ddt
c#ifdef taperhrzvd
c    $,              aau, eeu
c
c    $,              taperu, tapert
c#endif
c 
c--------------------------------------------------------------------------
c    $Id: chmix.h,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c--------------------------------------------------------------------------

c     WGL June 30/06 begin    taken from LQ8 and put into LQG
c     WGL June 2/06 begin     taken from LNB and put into LQ8

c====================== include file "chmix.h" =========================

c
c     WGL Aug_08_2005_start
c         following section (wjm26aug03begin) replaces
c         the original chmix.h as of lmdmod. Note am_const
c         flag value determined by cpp flag anisomix.
c
cwjm26aug03begin
c
c     written by: gokhan danabasoglu
c     date: july 30, 1998 
c     modified by: bill merryfield 26aug03 (unused options tcvmix, biharmonic,
c                                           nlhmix taken out)
c
c     variables used in horizontal mixing:
c
c     for momentum equations: 
c
c     we use the following form for the viscous terms in the momentum 
c     equations (shown here in Cartesian coordinates for simplicity):
c
c        U_t = ... + ("viscosity_1" U_x)_x + ("viscosity_2" U_y)_y
c        V_t = ... + ("viscosity_2" V_x)_x + ("viscosity_1" V_y)_y,
c     
c     where "viscosity_1" and "viscosity_2" are ("imt","jmt","km")
c     arrays. Contrary to the conventional, single value of the eddy
c     viscosity coefficient used in the earlier versions of the model,
c     the model now allows the use of two, spatially varying, 3-d
c     viscosity coefficients. If "am_const" is set to ".false.", then
c     "viscosity_1/2" are computed in subroutine 
c     "create_horizontal_viscosity". For the form of the "viscosity_1/2"
c     functions and the discription of the additional variables listed
c     below, please refer to the subroutine "create_horizontal_viscosity". 
c     If "am_const" is ".true." (default), 
c     then the uniform value of the horizontal eddy viscosity is set 
c     through the namelist variable "am". After "viscosity_1/2" are
c     set either from a file or in the model, it is checked for
c     numerical viscous stability violations. If "taperhrzvd" is defined,
c     at latitudes higher than the latitude at which the viscous stability
c     criterion is violated, the eddy coefficients are tapered.
c
c     am = default, constant value of lateral eddy viscosity 
c          (cm**2/sec) if am_const.eq.true
c
c     for tracer equations:
c
c     ah  = lateral eddy diffusivity (cm**2/sec)
c
c     remark: "ah" is used when "consthmix" is defined.
c             it may also be used with "isopycmix" option. 
c
      integer, parameter :: n_visc_coef = 9

      logical am_const

      common /chmix/ am, am_const, asubm, ah, asubh 
     >,              viscosity_1(imt,jmt,km), viscosity_2(imt,jmt,km)
     >,              visc_const_1, visc_const_2, visc_const_3
     >,              visc_const_4, visc_const_5
     >,              visc_vel_scale_length
c
c     if "ah", "ahisop", and "athkdf" are tapered at high latitudes to
c     obey the diffusive stability criterion, define the tapering function
c
#ifdef taperhrzvd
     >,              tapert(jmt)
     >,              taper_c
#endif
c
c     define the diffusive and viscous factor arrays.
c
     >,              bbt(jmt), cct(jmt), ddt(jmt)
     >,              visc_coef(jmt,n_visc_coef)


c     WGL Aug_08_2005_start2  (Define for implicit none)

      real    am, asubm, ah, asubh
      real    viscosity_1,  viscosity_2,  visc_vel_scale_length
      real    visc_const_1, visc_const_2, visc_const_3, visc_const_4
      integer visc_const_5

#ifdef taperhrzvd
      real  tapert, taper_c
#endif

      real  bbt, cct, ddt, visc_coef

c     WGL Aug_08_2005_end2

cwjm26aug03end

c     WGL Aug_08_2005_end
c     WGL June 2/06 end       taken from LNB and put into LQ8
c     WGL June 30/06 end      taken from LQ8 and put into LQG
 
c--------------------------------------------------------------------------
c    $Id: chmix.h,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c--------------------------------------------------------------------------
