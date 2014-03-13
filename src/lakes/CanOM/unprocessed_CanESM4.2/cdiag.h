c====================== include file "cdiag.h" =========================

 
c
c     variables used for computing diagnostics:
c
c     for precision purposes, ektot, dtabs are summed over i for each
c     k & j. tvar, engint, & buoy are summed over i & j for each k.
c     the total integrals are then summed over k and stored into the
c     zeroth element (k=0)
c
c     energetics are done over the entire ocean domain:
c
c     ektot    = total kinetic energy per unit volume
c     dtabs    = rate of change of tracer per unit volume
c     engint   = internal mode energy integral components per
c                unit volume
c     engext   = external mode energy integral components per
c                unit volume
c     buoy     = buoyancy per unit volume
c
c     term balances are instantaneous breakdowns of all terms in the
c     momentum & tracer equations. They are averaged over ocean volumes
c     defined by horizontal and vertical regional masks (see ocean.F):
c
c
c     termbt   = term balance components for time rate of change of
c                tracers per unit volume. the total time rate of change
c                is broken down into components as follows:
c                (1) = total time rate of change for the tracer
c                (2) = change due to zonal advection
c                (3) = change due to meridional advection
c                (4) = change due to vertical advection
c                (5) = change due to zonal diffusion
c                (6) = change due to meridional diffusion
c                (7) = change due to vertical diffusion
c                (8) = change due to source term
c                (9) = change due to isopycnal diffusion
c
#ifdef isopycmix
c     contribution of eddy-induced tracer advection due to the Gent &
c     McWilliams (1990) parameterization
c
c                (10) = change due to zonal eddy-induced advection
c                (11) = change due to meridional eddy-induced advection
c                (12) = change due to vertical eddy-induced advection
#endif
c
c     tconv    = time rate of change due to convection per unit volume
c     tvar     = rate of change of tracer variance per unit volume
c     atwv     = average tracer within volume
c     asst     = average sea surface tracer for regional surface areas
c     stflx    = surface tracer flux per unit volume
c
c     termbm   = term balance components for time rate of change of
c                momentum per unit volume. the total time rate of change
c                is broken down into components as follows:
c                (1) = total time rate of change for the momentum
c                (2) = change due to the pressure gradient
c                (3) = change due to zonal advection
c                (4) = change due to meridional advection
c                (5) = change due to vertical advection
c                (6) = change due to zonal diffusion
c                (7) = change due to meridional diffusion
c                (8) = change due to vertical diffusion
c                (9) = change due to metric terms
c                (10) = change due to coriolis terms
c                (11) = change due to source terms
c                (12) = change due to surface pressure gradient
c                (13) = change due to metric advection
c     smflx    = surface momentum flux per unit volume
c     avwv     = average velocity within volume
c
c     zuneng   = vertical average of zonal forcing on row j
c     zuseng   = vertical average of zonal forcing on row j-1
c     zvneng   = vertical average of meridional forcing on row j
c     zvseng   = vertical average of meridional forcing on row j-1
c
c
      common /cdiag/ ektot(0:km,jmt), dtabs(0:km,nt,jmt)
     $,              engint(0:km,8), engext(8), tconv(nt)
     $,              atwv(nt,0:numreg), asst(nt,0:nhreg), avwv(3,numreg)
c
#ifdef isopycmix
c     increase the dimension of "termbt"
c
     $,              termbt(0:km,12,nt,0:numreg)
#else
     $,              termbt(0:km,8,nt,0:numreg)
#endif
c
     $,              termbm(0:km,13,2,numreg)
     $,              tvar(0:km,nt,0:numreg), smflx(2,0:nhreg)
     $,              stflx(nt,0:nhreg), buoy(0:km) 
     $,              zuneng(imt,8,jmt), zvneng(imt,8,jmt)
     $,              plicin, plicex

      real           ektot, dtabs
     $,              engint, engext, tconv
     $,              atwv, asst, avwv
     $,              termbt
     $,              termbm
     $,              tvar, smflx
     $,              stflx, buoy 
     $,              zuneng, zvneng
     $,              plicin, plicex

c
      common /cdiagj/                                       
     $               engintj(0:km,8,jmt), engextj(8,jmt), tconvj(nt,jmt)
     $,              atwvj(nt,0:numreg,jmt), asstj(nt,0:nhreg,jmt)
     &,              avwvj(3,numreg,jmt)
c
#ifdef isopycmix
c     increase the dimension of "termbt"
c
     $,              termbtj(0:km,12,nt,0:numreg,jmt)
#else
     $,              termbtj(0:km,8,nt,0:numreg,jmt)
#endif
c
     $,              termbmj(0:km,13,2,numreg,jmt)
     $,              tvarj(0:km,nt,0:numreg,jmt), smflxj(2,0:nhreg,jmt)
     $,              stflxj(nt,0:nhreg,jmt), buoyj(0:km,jmt)
     $,              sumbkj(nhreg,km,nt,jmt), sumbfj(nhreg,nt,jmt) 

      real
     $               engintj, engextj, tconvj
     $,              atwvj, asstj
     $,              avwvj
     $,              termbtj
     $,              termbmj
     $,              tvarj, smflxj
     $,              stflxj, buoyj
     $,              sumbkj, sumbfj 
c
c--------------------------------------------------------------------------
c    $Id: cdiag.h,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c--------------------------------------------------------------------------
