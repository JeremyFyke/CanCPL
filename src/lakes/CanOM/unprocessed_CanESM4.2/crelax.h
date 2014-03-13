c====================== include file "crelax.h" ========================


c
c     variables used in relaxation. see "relax.F" & "hyper.F"
c
c     inputs:  ( set in namelist)

c     mxscan  = max number of allowable scans
c     crit    = criterian used to stop relaxation
c
c     output:  (from relax or hyper)
c
c     mscan   = actual number of scans taken
c
      common /crelax/  mxscan, mscan, crit
      integer          mxscan, mscan
      real             crit
c
c--------------------------------------------------------------------------
c    $Id: crelax.h,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c--------------------------------------------------------------------------
