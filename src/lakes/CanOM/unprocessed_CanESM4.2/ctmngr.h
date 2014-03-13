c====================== include file "ctmngr.h" ========================

c     time manager variables corresponding to current model time step

c     itt     = current time step number
c     years   = model integration years corresponding to "itt"

c     Time counters for OGCM3.1/CGCM3.1 and later
c
c     osyr   - ocean surface year      (floating point variable with integer values) 
c     osdy   - ocean surface day       (floating point variable with integer values)
c     ossc   - ocean surface seconds   (floating point variable with integer values)
c
c     obyr   - ocean bottom year       (floating point variable with integer values)
c     obdy   - ocean bottom day        (floating point variable with integer values)
c     obsc   - ocean bottom seconds    (floating point variable with integer values)
 
      common/ctmngr3/ itt, years, osyr, osdy, ossc, obyr,  obdy, obsc
      integer         itt       
      real                 years, osyr, osdy, ossc, obyr,  obdy, obsc

c     The following are for surface timestamps:

      common/ctmngr3/            eyear, emon, eday, ehour, emin, esec
      real                       eyear, emon, eday, ehour, emin, esec

c--------------------------------------------------------------------------
c    $Id: ctmngr.h,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c--------------------------------------------------------------------------
