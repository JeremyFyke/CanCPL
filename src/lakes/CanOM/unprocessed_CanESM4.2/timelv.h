c====================== include file "timelv.h" ========================


c
c     time level pointers (indices) for the memory slab window
c
c     nm = time level pointer (index) corresponding to "tau-1"
c     nc = time level pointer (index) corresponding to "tau"
c     np = time level pointer (index) corresponding to "tau+1"
c
c
      common /ctlevp/ nm, nc, np
      integer         nm, nc, np
c
c--------------------------------------------------------------------------
c    $Id: timelv.h,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c--------------------------------------------------------------------------
