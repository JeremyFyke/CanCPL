#include "CPP_I"
#include "CPP_I_ocean"

#ifdef coupler_cgcm
# ifdef river_spread

      SUBROUTINE BUILD_RIVER_SPREAD_ARRAY(BETA,NSPREAD,
     +                                 RIVER_SPREAD_ARRAY,SPREAD_FRACT)

C 
C Originally based on stand-alone code build_river_spread_array.f
C
C
C     PROGRAM SPREAD    GC,                   OUTPUT,                   )       C2
C     -----------------------------------------------                           C2
C                                                                               C2
C     Nov 11/06 - W.G.LEE        
C                                                                               C2
CSPREAD  - Determines the spreading array for coastal grids             2  1    C1
C                                                                               C3
CAUTHOR  - W.G.LEE
C                                                                               C3
CPURPOSE -                                                                      C3
C                                                                               C3
CINPUT FILES...                                                                 C3
C                                                                               C3
C      BETA = beta file of ocean points (ogcm=1 land/lakes=0                    C3
C                                                                               C3
COUTPUT FILES...                                                                C3
C                                                                               C3
C      OUTPUT = ASCII file showing where coastal river data is diffused.        C3
C
C---------------------------------------------------------------------------
C
      IMPLICIT NONE

      INTEGER   LON,LAT
      PARAMETER (LON=_LON_)
      PARAMETER (LAT=_LAT_)
C
      REAL BETA(LON*LAT),SPREAD_FRACT(LON*LAT)
      INTEGER RIVER_SPREAD_ARRAY(LON*LAT,2)
C
      INTEGER NSPREAD
C
      integer i,   j,   j1,    ij,    n,      ilath
      integer imc, jmc, imcm1, jmcm1, imcjmc, nff
      integer ijloc(9), ijmix(9),     na,     nsum
 
      real    sl(1000), wl(1000), cl(1000), radl(1000), wossl(1000)
      real    wln(8),   gsum,     fract,    wlsum
      
      integer jdif(9)
      data    jdif/1,1,0,-1,-1,-1,0,1,0/

C---------------------------------------------------------------------
C

      NSPREAD = 0

      imc    = LON
      jmc    = LAT
      imcm1  = imc - 1
      jmcm1  = jmc - 1
      imcjmc = imc * jmc
      ilath  = jmc / 2
      CALL GAUSSG (ILATH,SL,WL,CL,RADL,WOSSL)
      CALL TRIGL  (ILATH,SL,WL,CL,RADL,WOSSL)

C     write(11,6100) imc, jmc

      wlsum = 0.0
      do j1 = 1,jmc
         j = jmc - j1 + 1 
         wlsum = wlsum + wl(j)
      end do
 
c
c     Relative locations for neighbours surrounding point ijloc(9)
c
c           ijloc(8) ijloc(1) ijloc(2)
c           ijloc(7) ijloc(9) ijloc(3)
c           ijloc(6) ijloc(5) ijloc(4)
c

      do 290 j = 2,jmcm1
         do 280 i = 1,imcm1
            ijloc(9) = (j-1) * imc + i
            if (beta(ijloc(9)).eq.0.0) goto 280
            ijloc(1) = ijloc(9) + imc
            ijloc(2) = ijloc(1) + 1
            ijloc(3) = ijloc(9) + 1
            ijloc(4) = ijloc(3) - imc
            ijloc(5) = ijloc(9) - imc
            ijloc(6) = ijloc(5) - 1
            ijloc(7) = ijloc(9) - 1
            ijloc(8) = ijloc(7) + imc
            if (i .eq. 1) then
               ijloc(6) = ijloc(6) + imcm1
               ijloc(7) = ijloc(7) + imcm1
               ijloc(8) = ijloc(8) + imcm1
            endif
            if (i .eq. imcm1) then
               ijloc(2) = ijloc(2) - imcm1
               ijloc(3) = ijloc(3) - imcm1
               ijloc(4) = ijloc(4) - imcm1
            endif


c     Sum all gaussian weights of ocean points surrounding
c     the coastal outflow point
            nsum  = 0
            gsum  = 0.0 
             
            do 240 n = 1,8               
               if (beta(ijloc(n)).eq.1.0) then
                  nsum        = nsum + 1
                  wln(nsum)   = wl(j+jdif(n))
                  gsum        = gsum + wln(nsum)
                  ijmix(nsum) = ijloc(n)
               endif
  240       continue 
            if (nsum.eq.0) goto 280
            if (nsum.eq.8) goto 280
C           write(11,6100) ijloc(9), ijloc(9), 0.5
            NSPREAD=NSPREAD+1
            RIVER_SPREAD_ARRAY(NSPREAD,1)=ijloc(9)
            RIVER_SPREAD_ARRAY(NSPREAD,2)=ijloc(9)
            SPREAD_FRACT(NSPREAD)=0.5
 
            do 250 n = 1,nsum
               fract = 0.5 * wl(j) / gsum 
C              write(11,6100) ijloc(9), ijmix(n), fract
               NSPREAD=NSPREAD+1
               RIVER_SPREAD_ARRAY(NSPREAD,1)=ijloc(9)
               RIVER_SPREAD_ARRAY(NSPREAD,2)=ijmix(n)
               SPREAD_FRACT(NSPREAD)=fract

  250       continue
  280    continue
  290 continue

C 6100 format(2i6,2f20.16)

      RETURN
      END

      SUBROUTINE RIVER_SPREAD(FOUT,NSPREAD,RIVER_SPREAD_ARRAY,
     +                        SPREAD_FRACT,ROUT)
C
C---------------------------------------------------------------------------
C
C     Modified version based on stand-alone rspread.f code:
C
c     rspread : Program to spread out in 2D the FOUT river flow
c               based on a coastal river outflow partitioning file.
c     WGL Dec 13/06


      implicit none

      INTEGER   LON,LAT
      PARAMETER (LON=_LON_)
      PARAMETER (LAT=_LAT_)

      INTEGER RIVER_SPREAD_ARRAY(LON*LAT,2)
      REAL SPREAD_FRACT(LON*LAT)
C
      INTEGER NSPREAD
C
      REAL  FOUT(LON*LAT),  ROUT(LON*LAT)
C
      integer j, i1, i2
 
C---------------------------------------------------------------------

c     Initialize river outputs

      do j=1,lon*lat
         ROUT(j) = 0.0
      enddo 

c     Partition out the coastal river outflows and re-sum at each
c     target point.

      do j=1,NSPREAD  
C 100 read(3,6100,end=1000) nin, nout, fract
C  nin   = RIVER_SPREAD_ARRAY(:,1) 
C  nout  = RIVER_SPREAD_ARRAY(:,2)
C  fract = RIVER_SPREAD_ARRAY(:,3)

C     dout(nout) = dout(nout) + fract*din(nin)
      ROUT(RIVER_SPREAD_ARRAY(j,2)) = ROUT(RIVER_SPREAD_ARRAY(j,2)) +
     +         SPREAD_FRACT(j)*FOUT(RIVER_SPREAD_ARRAY(j,1))

      enddo

c     Partition mask has no cyclic BC handling, so this is done here.

      do j=1,LAT
         i2 = j * LON
         i1 = i2 - LON + 1
         ROUT(i2) = ROUT(i1) 
      enddo

      RETURN
      END
# endif
#endif

