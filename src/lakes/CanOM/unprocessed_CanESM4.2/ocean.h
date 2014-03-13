c     series of include files for ocean_3d.F and ocn_driver.F
c
      external blkdta
c
#ifdef kmix
      external kmixbdta
#endif
c
#if defined abiotic || defined biotic || defined bioticOCMIP2 || defined cfc1112
      external carbonbdta
#endif
c
#include "param.h"
#include "accel.h"
#include "cccma.h"
#include "cdiag.h"
#include "chmix.h"
#ifdef isopycmix
# include "cisop.h"
#endif
#include "coord.h"
#ifdef fourfil 
# include "cpolar.h"
#endif
#include "cprnts.h"
#include "cregin.h"
#include "crelax.h"
#include "ctask.h"
#include "ctmngr.h"
#include "cvbc.h"
#include "cvmix.h"
#include "emode.h"
#include "grdvar.h"
#include "index.h"
#include "iounit.h"
#include "levind.h"
#ifdef readchunk
# include "rdchunk.h"
#endif
#include "scalar.h"
      real buffer(imt,km,nvar)
#include "timelv.h"
#include "switch.h"
#include "temp.h"
#ifdef upwind3
# include "upwnd.h"
#endif
#include "versno.h"
#ifdef fourfil
# include "cfiltr.h"
#endif
#ifdef kmix
# include "kmixcom.h"
#endif
#ifdef convectout
# ifdef constvmix
#  include "nconh.h"
# endif
#endif
#include "srfbcd.h"
#include "ccc_time_avg.h"
#ifdef topostress
# include "cts.h"
#endif

      integer  kmz(imt,jmt)
      real     engin(8)

