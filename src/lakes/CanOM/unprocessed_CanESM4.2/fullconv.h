c===================== include file "fullconv.h" =======================
c
c KZ 1999/03/22
c Taken and modified from convect.F from MOM 2.0.
c-----------------------------------------------------------------------
c     The following convection scheme is an alternative to the
c     standard scheme. In contrast to the standard scheme,
c     it totally removes all gravitational instability in the
c     water column. It does that in one pass, so the parameter
c     ncon becomes irrelevant if this option is selected.
c     The scheme is equivalent to those used by Rahmstorf 
c     (jgr 96,6951-6963) and by Marotzke (jpo 21,903-907).
c     It is discussed in a note to Ocean Modelling (101). It uses
c     as much cpu time as 1-3 passes of the standard scheme, 
c     depending on the amount of static instability found in the
c     model, and is much faster than using "implicitvmix".
c
c     Written by Stefan Rahmstorf while at Institut fuer Meereskunde,
c     Kiel, Germany.            Comments welcome:
c                         rahmstorf@pik-potsdam.de
c
c     inputs:
c
c     kmt    = number of ocean "t" boxes in the vertical
c     istart = starting longitude index
c     iend   = ending longitude index
c
c     ta    = temperature and salinity before convection
c
c     outputs:
c
c     ta    = tracers after convection
c
c     definition of internal variables:
c
c     kcon = maximum number of levels at this location
c     lcon = counts levels down
c     lcona = upper layer of a convective part of water column
c     lconb = lower layer of a convective part of water column
c     rhoup = density referenced to same level
c     rholo = density referenced to level below
c                (note that densities are not absolute!)
c     dztsum = sum of layer thicknesses
c     trasum = sum of layer tracer values
c     tramix = mixed tracer value after convection
c     lctot = total of number of levels involved in convection
c     lcven = number of levels ventilated (convection to surface)
c     note: lctot can in rare cases count some levels twice, if they
c           get involved in two originally separate, but then
c           overlapping convection areas in the water column! It
c           is a control parameter; the sensible parameter to plot
c           is lcven. Lcven is 0 on land, 1 on ocean points with no
c           convection, and anything up to km on convecting points. 
c
c     author: Stefan Rahmstorf rahmstorf@pik-potsdam.de
c-----------------------------------------------------------------------
c
      real     trasum(nt), rhoup(imt,km), rholo(imt,km)
      integer  lctot(imt)
      real     temp(imt,km)  ! temporary array for temperature (C)

      integer  kcon, l, l1, lcon, lcona, lconalast
     $,        lconb, lconblast, lmix, n

      real     dztsum, slo, so, sup, tlo, to, tramix, tup, ttt


c
c12345678901234567890123456789012345678901234567890123456789012345678901
