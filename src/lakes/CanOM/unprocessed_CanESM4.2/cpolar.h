c====================== include file "cpolar.h" =========================


c
c     polar transform coefficients used to transform velocities near
c     poles before filtering
c
      common /cpolar/ spsin(imt), spcos(imt)
      real            spsin     , spcos
c
c--------------------------------------------------------------------------
c    $Id: cpolar.h,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c--------------------------------------------------------------------------
