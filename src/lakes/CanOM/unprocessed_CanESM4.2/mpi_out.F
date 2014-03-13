#include "CPP_I"
#include "CPP_I_ocean"

            subroutine mpi_out(nsteps)

C Subroutine to send to coupler current surface conditions

#ifdef coupler_sa
#include "top.h"
      include 'mpif.h'
# include "coupling.h"
# include "taginfo.h"

# include "param.h"
# include "ctmngr.h"
# include "grdvar.h"
# include "ccc_time_avg.h"
# ifdef freezecheck
#  include "scalar.h"
#  include "thick.h"
# endif

      integer nsteps
      real ccc2tm(imt,jmt)

      integer msg(8)
      integer nsteps

      R_START_
#include "start.h"  /* This contains executable statements */

c
c       ----------------------------------------- Temperature
c

        do 2006 j = 1,jmt
          do 2005 i = 1,imt
            ccc2tm(i,j) = tr_time2_avg(i,1,1,j)
     >                   / nsteps + 273.16

2005      continue
# ifdef cyclic
          ccc2tm(1,j)   = ccc2tm(imtm1,j)
          ccc2tm(imt,j) = ccc2tm(2,j)
# endif
2006    continue

        call mpi_cccprn(ccc2tm,itt,4HTEMP,1,1,o_ogt)



c
c       ----------------------------------------- Salinity
c

        do 2016 j = 1,jmt
          do 2015 i = 1,imt
            ccc2tm(i,j) = tr_time2_avg(i,1,2,j)
     >                   / nsteps + 0.035
2015      continue
# ifdef cyclic
          ccc2tm(1,j)   = ccc2tm(imtm1,j)
          ccc2tm(imt,j) = ccc2tm(2,j)
# endif
2016    continue

        call mpi_cccprn(ccc2tm,itt,4HSALT,1,1,o_slt)


c
c       ----------------------------------------- U velocity
c
        do 2021 j=1,jmt
          do 2020 i=1,imt
            ccc2tm(i,j)  = 0.01*u_time2_avg(i,1,j)/nsteps
2020      continue

# ifdef cyclic
          ccc2tm(1,j)    = ccc2tm(imtm1,j)
          ccc2tm(imt,j)  = ccc2tm(2,j)
# endif

2021    continue

        call mpi_cccprn(ccc2tm,itt,4H   U,1,1,o_uoc)

c
c       ----------------------------------------- V velocity
c
        do 2031 j=1,jmt
          do 2030 i=1,imt
            ccc2tm(i,j)  = 0.01*v_time2_avg(i,1,j)/nsteps
2030      continue

# ifdef cyclic
          ccc2tm(1,j)    = ccc2tm(imtm1,j)
          ccc2tm(imt,j)  = ccc2tm(2,j)
# endif

2031    continue

        call mpi_cccprn(ccc2tm,itt,4H   V,1,1,o_voc)




# ifdef freezecheck
c
c       ----------------------------------------- OBEI
c

        do 2046 j = 1,jmt
          do 2045 i = 1,imt
           ccc2tm(i,j) = 0.0

           do 2047 nl = 1,nlfrz
            ccc2tm(i,j) = ccc2tm(i,j) +
     >      (rho_cp_o*dzt(1)*tadjst2(i,j,nl) / (tadtim2(3)*c100) )
2047       continue
2045      continue
#  ifdef cyclic
          ccc2tm(1,j)   = ccc2tm(imtm1,j)
          ccc2tm(imt,j) = ccc2tm(2,j)
#  endif
2046    continue

        call mpi_cccprn(ccc2tm,itt,4HOBEI,1,1,o_obei)

# endif


# ifdef biotic
c
c       ------------------------ FCO2 ocean air-sea flux [ molC/m2/s ]
c


c add code here for FCOO CO2 flux when mpi but ocean_only run.

# endif


#endif

#include "fini.h"
      R_FINI_
      return
      end


c--------------------------------------------------------------------------
c    $Id: mpi_out.F,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c--------------------------------------------------------------------------

            
            
