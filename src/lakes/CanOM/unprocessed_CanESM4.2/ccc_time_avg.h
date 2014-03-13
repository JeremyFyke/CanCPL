c====================== include file "ccc_time_avg.h" =======================


c
c     written by: gokhan danabasoglu
c     date: april 08, 1996
c     modified: May 11/98 WGL
c
c     variables used in time-averaging:
c
c     psi_time_avg  = time-averaged barotropic stream function
c     stf_time_avg  = time-averaged surface tracer fluxes
c                     (.,.,1): potential temperature
c                     (.,.,2): salinity
c                     (.,.,3): others
c     time_avg_norm = time average normalization (integration length)
c     tr_time_avg   = time-averaged tracers
c                     (.,.,1,.): potential temperature
c                     (.,.,2,.): salinity
c                     (.,.,3,.): others
c     u_time_avg    = time-averaged Eulerian-mean zonal velocity
c     v_time_avg    = time-averaged Eulerian-mean meridional velocity
#ifdef isopycmix
c     ui_time_avg   = time-averaged eddy-induced zonal velocity
c     vi_time_avg   = time-averaged eddy-induced meridional velocity
#endif
#ifdef gm_2d_thickness
c     WGL Oct 2006
c     gm2d_time_avg = time-averaged 2D eddy thickness diffusion coeficient
#endif
#ifdef diag_surf_press
c     May 15/00 WGL
c     sfc_prx_avg   = time-averaged diagnosed zonal surface pressure
c                     gradient
c     sfc_pry_avg   = time-averaged diagnosed meridional surface pressure
c                     gradient
#endif
c
c    nlfrz=4 for vmod up to vjmod
c    nlfrz=1 for vkmod on (WGL Oct 22/99)
c
#if defined freezecheck 
      integer, parameter :: nlfrz=1 
#endif

      common /time_mean/ psi_time_avg(imt,jmt), 
     >                   time_avg_norm,
     >                   tr_time_avg(imt,km,nt,jmt),
     >                   u_time_avg(imt,km,jmt),
     >                   v_time_avg(imt,km,jmt) 
     >                 , hblt_time_max(imt,jmt) 
#if defined  rhs_avg
     >                 , rhs_time_avg(imt,km,jmt,nrhs,nt)
#endif
#ifdef coupler_cgcm
     >                 , tr_time2_avg(imt,km,nt,jmt)
     >                 , u_time2_avg(imt,km,jmt)
     >                 , v_time2_avg(imt,km,jmt) 
     >                 , sst2_time2_avg(imt,jmt) 
     >                 , hblt_time2_max(imt,jmt) 
# ifdef biotic
     >                 , co2ex_time2_avg(imt,jmt)
# endif
#endif

#if defined freezecheck
     &                  ,tadjst(imt,jmt,nlfrz), tadtim(jmt)
# ifdef coupler_cgcm
     &                  ,tadjst2(imt,jmt,nlfrz), tadtim2(jmt)
# endif
#endif
#ifdef isopycmix
     >                 , ui_time_avg(imt,km,jmt) 
     >                 , vi_time_avg(imt,km,jmt) 
#endif
#ifdef gm_2d_thickness
     >                 , gm2d_time_avg(imt,jmt)
#endif
#ifdef diag_surf_press
     >                 , sfc_prx_avg(imt,jmt)
     >                 , sfc_pry_avg(imt,jmt)
#endif

      real               psi_time_avg, 
     >                   time_avg_norm,
     >                   tr_time_avg,
     >                   u_time_avg,
     >                   v_time_avg 
     >                 , hblt_time_max 
#ifdef coupler_cgcm
     >                 , tr_time2_avg
     >                 , u_time2_avg
     >                 , v_time2_avg 
     >                 , sst2_time2_avg 
     >                 , hblt_time2_max 
# ifdef biotic
     >                 , co2ex_time2_avg
# endif
#endif
#if defined freezecheck
     &                  ,tadjst, tadtim
# ifdef coupler_cgcm
     &                  ,tadjst2, tadtim2
# endif
#endif
#ifdef isopycmix
     >                 , ui_time_avg 
     >                 , vi_time_avg 
#endif
#ifdef gm_2d_thickness
     >                 , gm2d_time_avg
#endif
#ifdef diag_surf_press
     >                 , sfc_prx_avg
     >                 , sfc_pry_avg
#endif
 
#if defined  rhs_avg
     >                 , rhs_time_avg
#endif 

c----------------------------------------------------------------------------
c    $Id: ccc_time_avg.h,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c----------------------------------------------------------------------------
