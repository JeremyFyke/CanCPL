c====================== include file "pfil.h" ==========================


c
c     define latitudinal domain for filtering
c
c     filter t to yield equiv dx at lat rjft0 from lat rjfrst to rjft1
c       and lat rjft2 to yt(jmtm1)
c     filter u to yield equiv dx at lat rjfu0 from lat rjfrst to rjfu1
c       and lat rjfu2 to yt(jmtm2)
c
c     lsegf  = max number of longitudinal strips for filtering
c     jmtfil = max number of latitudes to be filtered
c     numflt = specifies the number of filter applications to use
c              for the tracers when using the finite impulse
c              response filter
c     numflu = specifies the number of filter applications to use
c              for velocities and vorticity when using the finite
c              impulse response filter
c
c
c
      integer, parameter :: lsegf=9, jmtfil=83
c
      common /cfilr/ rjfrst, rjft0, rjft1, rjft2, rjfu0, rjfu1, rjfu2
      real           rjfrst, rjft0, rjft1, rjft2, rjfu0, rjfu1, rjfu2

      common /cfil/   jfrst,  jft0,  jft1,  jft2,  jfu0,  jfu1,  jfu2
     $,               jskpt, jskpu, njtbft, njtbfu

      integer         jfrst,  jft0,  jft1,  jft2,  jfu0,  jfu1,  jfu2
     $,               jskpt, jskpu, njtbft, njtbfu

c--------------------------------------------------------------------------
c    $Id: pfil.h,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c--------------------------------------------------------------------------
