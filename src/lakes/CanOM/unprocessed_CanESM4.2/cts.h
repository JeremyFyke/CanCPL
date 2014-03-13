c====================== include file "cts.h" ===========================
c
c     the option "topostress" provides a subgridscale parameterization
c     for the interaction of eddies and topography
c
c     reference:
c       Holloway, G., 1992: representing topographic stress for large
c     scale ocean models, J. Phys. Oceanogr., 22, 1033-1046.
c
c     topographic stress may be applied either by relaxing toward
c     an equilibrium streamfunction given by tsp=-f*tsls*tsls*tsh
c     or by application of equivalent velocities through viscosity.
c
c     tsh  = model streamfunction depth
c     tsls = tslsp + (tslse-tslsp)*(0.5 + 0.5*cos(2.0*latitude))
c     the topographic stress length scale tsls has a value of tslse at
c     the equator and smoothly changes to tslep at the poles.
c
c     variables used in applying topographic stress
c
c     tslse1 = length scale (cm) at equator (applied by viscosity)
c     tslsp1 = length scale (cm) at pole (applied by viscosity)
c     tslse2 = length scale (cm) at equator (applied by streamfunction)
c     tslsp2 = length scale (cm) at pole (applied by streamfunction)
c     restts = time scale for restoring to "tsp"
c     tsp    = topographic stress streamfunction
c     tspjm1 = row of unfiltered tsp saved for filtering the next row
c     ntsf   = number of times to filter tsp
c     tsu    = topographic stress depth independent zonal velocity
c     tsv    = topographic stress depth independent meridional velocity
c
      common /cts/ tslse1, tslsp1, tslse2, tslsp2, restts
     $,            tsp(imt,jmt),  tsu(imt,jmt), tsv(imt,jmt), ntsf
      real         tslse1, tslsp1, tslse2, tslsp2, restts
     $,            tsp,  tsu, tsv, ntsf
