c====================== include file "index.h" =========================


c
c    various starting & ending indices for controlling where quantities
c    are calculated:
c
c    isz   = starting longitudinal index for stream function calculation
c    iez   = ending longitudinal index for stream function calculation
c    ist   = starting longitudinal index for tracer calculations
c    iet   = ending longitudinal index for tracer calculations
c    isu   = starting longitudinal index for velocity calculations
c    ieu   = ending longitudinal index for velocity calculations
c
c    alonis= longiude of arbitrary point within island.
c    alatis= latitude of arbitrary point within island.
c            coordinate "alonis", "alatis" must point to a land "t"
c            grid box within the island.
c    nippts= number of island perimeter points
c    iperm = "i" coordinate for the island perimeter point
c    jperm = "j" coordinate for the island perimeter point
c    iofs  = offset for indexing into the island perimeter coordinates
c
c    istf  = starting index for filtering "t" grid points
c    ietf  = ending index for filtering "t" grid points
c    isuf  = starting index for filtering "u,v" grid points
c    ieuf  = ending index for filtering "u,v" grid points
c    iszf  = starting index for filtering "vorticity" grid points
c    iezf  = ending index for filtering "vorticity" grid points
c
      integer         ist, iet, isu, ieu
      common /index0/ ist(jmt,lseg), iet(jmt,lseg)
     $,               isu(jmt,lseg), ieu(jmt,lseg)
      common /index1/ isz(jmt,lseg), iez(jmt,lseg)
      integer         isz, iez
# ifdef islands
      common /index2/ alonis(nisle), alatis(nisle), nippts(nisle)
     $,               iofs(nisle), iperm(maxipp), jperm(maxipp)
      real            alonis, alatis
      integer         iofs, iperm, jperm, nippts
# endif
#ifdef fourfil 
c
c    bring in filter parameters
c
#include "pfil.h"
      common /index4/ istf(jmtfil,lsegf,km), ietf(jmtfil,lsegf,km)
     $,               isuf(jmtfil,lsegf,km), ieuf(jmtfil,lsegf,km)
     $,               iszf(jmtfil,lsegf),    iezf(jmtfil,lsegf)
      integer         istf, ietf, isuf, ieuf, iszf, iezf
#endif
c
c--------------------------------------------------------------------------
c    $Id: index.h,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c--------------------------------------------------------------------------
