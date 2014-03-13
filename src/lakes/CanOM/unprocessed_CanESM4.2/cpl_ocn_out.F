#include "CPP_I"
#include "CPP_I_ocean"

#ifdef coupler_cgcm

      SUBROUTINE cpl_ocn_out(nsteps,ogt,slt,uoc,voc,sst2,hblm,obei
# ifdef biotic
     &          ,fcoo
# endif
     &           ,betao)

! Subroutine to send out surface condition to the driver
      
# include "param.h"
# include "ctmngr.h"
# include "grdvar.h"
# include "ccc_time_avg.h"
# ifdef freezecheck
#  include "scalar.h"
# endif

      INTEGER, INTENT(in) :: nsteps      
      REAL, DIMENSION(imc,jmc), INTENT(out) :: ogt,slt,uoc,voc,sst2,hblm
     &                                        ,obei
#ifdef biotic
     &                                        ,fcoo
#endif
     &                                        ,betao
      
c
c       ----------------------------------------- Temperature
c

        do 2006 j = 1,jmc
          do 2005 i = 1,imc
            ogt(i,j) = tr_time2_avg(i,1,1,j)
     &                   / nsteps + 273.16*betao(i,j)

2005      continue
# ifdef cyclic
          ogt(1,j)   = ogt(imc,j)
# endif
2006    continue



c
c       ----------------------------------------- Salinity
c

        do 2016 j = 1,jmc
          do 2015 i = 1,imc
            slt(i,j) = tr_time2_avg(i,1,2,j)
     &                   / nsteps + 0.035*betao(i,j)
2015      continue
# ifdef cyclic
          slt(1,j)   = slt(imc,j)
# endif
2016    continue


c
c       ----------------------------------------- U velocity
c

C
C    WGL Dec 15/10 send level 4, instead of level 1 ocean 
C    velocities to the ice model

        do 2021 j=1,jmc
          do 2020 i=1,imc
            uoc(i,j)  = 0.01*u_time2_avg(i,4,j)/nsteps
2020      continue

# ifdef cyclic
          uoc(1,j)    = uoc(imc,j)
# endif

2021    continue

c
c       ----------------------------------------- V velocity
c
        do 2031 j=1,jmc
          do 2030 i=1,imc
            voc(i,j)  = 0.01*v_time2_avg(i,4,j)/nsteps
2030      continue

# ifdef cyclic
          voc(1,j)    = voc(imc,j)
# endif

2031    continue


c
c       ----------------------------------------- SST**2
c
        do 2051 j=1,jmc
          do 2050 i=1,imc
            sst2(i,j)  = sst2_time2_avg(i,j)/nsteps*betao(i,j)
2050      continue

# ifdef cyclic
          sst2(1,j)    = sst2(imc,j)
# endif

2051    continue


c
c       ----------------------------------------- max BL depth
c
        do 2053 j=1,jmc
          do 2052 i=1,imc
            hblm(i,j)  = hblt_time2_max(i,j)*0.01
 2052    continue

# ifdef cyclic
          hblm(1,j)    = hblm(imc,j)
# endif

 2053  continue



# ifdef freezecheck
c
c       ----------------------------------------- OBEI
c

        do 2046 j = 1,jmc
          do 2045 i = 1,imc
           obei(i,j) = 0.0

           do 2047 nl = 1,nlfrz
            obei(i,j) = obei(i,j) + 
     &      (rho_cp_o*dzt(1)*tadjst2(i,j,nl) / (tadtim2(3)*c100) )
2047       continue
2045      continue
#  ifdef cyclic
          obei(1,j)   = obei(imc,j)
#  endif
2046    continue

# else
        do 2046 j = 1,jmc
          do 2045 i = 1,imc
               obei(i,j) = 0.0
2045      continue
2046    continue
# endif


# ifdef biotic
c
c       ------------------------ FCO2 ocean air-sea flux [ molC/m2/s ]
c
c Sign flipped so that positive FCO2 means a CO2 source for Atmosphere
c
        do 2041 j=1,jmc
          do 2040 i=1,imc
             fcoo(i,j)  = -co2ex_time2_avg(i,j)/nsteps
2040      continue

#  ifdef cyclic
          fcoo(1,j)    = fcoo(imc,j)
#  endif

2041    continue

# endif

      END SUBROUTINE cpl_ocn_out 

#endif

