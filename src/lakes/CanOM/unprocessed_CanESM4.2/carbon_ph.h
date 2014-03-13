#include "CPP_I"
#include "CPP_I_ocean"

c=================== include file "carbon_ph.h" =======================

c
c array for keeping values of pH from previous timestep
c

#if defined abiotic || defined biotic || defined bioticOCMIP2
      common /phref/  phold(imt,jmt)
# ifdef bio_phlohi_diag
     $,               phdg(imt,jmt,2)
     $,               phitt_offset
# endif

      real            phold
# ifdef bio_phlohi_diag
     $,               phdg
     $,               phitt_offset
# endif

#endif

