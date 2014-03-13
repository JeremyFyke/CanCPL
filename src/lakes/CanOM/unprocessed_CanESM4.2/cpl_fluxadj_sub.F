#include "CPP_I"
#include "CPP_I_ocean"

#ifdef coupler_cgcm

      SUBROUTINE FLUXADJ_SUB(CSTEP, CDAY, CSEC, MONTH, GC, OGT, SLT,
     +    SIC, ROFO,
     +    OBEI, OBEG, OBWG, OBEA_O, OBWA_O,
     +    OFSG,   PMSL, SWMX,  XCO2,   SICN,
     +    QSOL_O, P_O,  XKW_O, XCO2_O, SICN_O,
     +    YGWO, YGWS, YSWO, YSWS, YSWI, YDEP,
# ifdef river_spread
     +    NSPREAD,RIVER_SPREAD_ARRAY,SPREAD_FRACT,
# endif
     +    LATO, LATH, LONO, LONH, DELO, BETAO, DEPTH,
     +    IFLUX, OCNMOD, RIVMOD, 
     +    M_CLIM_ICE, M_CLIM_TEMP_O, M_CLIM_SALT_O,
     +    M_HCORR, M_MCORR, M_HCORR2, M_MCORR2, M_CLIM_TIME, SIC12)

C
C----------------------------------------------------------------------
C

# include "cpl_iounit.h"

      INTEGER LON
      INTEGER LAT 
      INTEGER OLON
      INTEGER OLAT
      PARAMETER(LON=_LON_,LAT=_LAT_,OLON=_OLON_,OLAT=_OLAT_)


      REAL    OBEG (LON,LAT)           !
      REAL    OBWG (LON,LAT)           !
      REAL    OBEI (LON,LAT)           !  Input array for OBEI 
      REAL    OBEA_O (OLON,OLAT)       !
      REAL    OBWA_O (OLON,OLAT)       !
      REAL    OBET (OLON,OLAT)         !

      REAL OFSG(LON,LAT), PMSL(LON,LAT), SWMX(LON,LAT)
      REAL XCO2(LON,LAT), SICN(LON,LAT)
c
      REAL QSOL_O(OLON,OLAT), P_O(OLON,OLAT), XKW_O(OLON,OLAT)
      REAL XCO2_O(OLON,OLAT), SICN_O(OLON,OLAT)
c
      REAL, PARAMETER ::   XKWconv = 0.33/(3600.*100.)
      REAL, PARAMETER ::   XCO2conv = 28.97/44.011  

      REAL    LONO  (OLON,OLAT)        !  Ocean grid longitudes (centre)
      REAL    LONH  (OLON,OLAT)        !  Ocean grid longitudes (edge)
      REAL    LATO  (OLON,OLAT)        !  Ocean grid latitudes (centre)
      REAL    LATH  (OLON,OLAT)        !  Ocean grid latitude (edge)
      REAL    DELO  (OLON,OLAT)        !  Ocean grid areas
      REAL    BETAO (OLON,OLAT)        !  Ocean grid beta (1=ocean 0=land)
      REAL    BETAA (LON,LAT)          !  Atmosphere grid beta (1=ocean, 0=land)

      REAL    M_CLIM_ICE   (LON,LAT,0:13)   !  Monthly Climatological sea ice amount on atmosphere grid
      REAL    M_CLIM_TEMP_O(OLON,OLAT,0:13) !  Monthly Climatological temperature on ocean grid
      REAL    M_CLIM_SALT_O(OLON,OLAT,0:13) !  Monthly Climatological salinity on ocean grid
      REAL    M_HCORR(OLON,OLAT,0:13)       !  Monthly Heat corrections on ocean grid
      REAL    M_MCORR(OLON,OLAT,0:13)       !  Monthly Moisture corrections on ocean grid
      REAL    M_CLIM_TIME(3,0:13)           !  cyear, cday and csec for the monthly climatological fields

      REAL    M_HCORR2(OLON,OLAT,0:13)      !  Monthly Heat corrections on ocean grid; will stay constant each month
      REAL    M_MCORR2(OLON,OLAT,0:13)      !  Monthly Moisture corrections on ocean grid; will stay constant each month


      REAL    SIC12(LON,LAT)                !  =1 if Climatological SIC has a grid point always ice-covered

      REAL    CLIM_TEMP_O(OLON,OLAT)   !  Climatological temperature on ocean grid
      REAL    CLIM_SALT_O(OLON,OLAT)   !  Climatological salinity on ocean grid
      REAL    CLIM_TEMP  (LON,LAT)     !  Climatological temperature on atmosphere grid


      REAL    OGT        (LON,LAT)     !  Surface ocean Temperature on atmosphere grid
      REAL    GC         (LON,LAT)     !  Ground cover (-1=land,0=ocean,1=ice)
      REAL    SIC        (LON,LAT)     !  Sea ice amount (Kg/m^2)
      REAL    ROFO       (LON,LAT)     !  Runoff overland
      REAL    CLIM_ICE   (LON,LAT)     !  Climatological sea ice amount on atmosphere grid (Kg/m^2)     

      REAL    SIC_O      (OLON,OLAT)   !  SIC on the ocean grid 
      REAL    CLIM_ICE_O (OLON,OLAT)   !  Climatological sea ice amount on ocean grid (Kg/m^2)
      REAL    HCORR      (OLON,OLAT)   !  Heat flux correction computed in adaptation 
      REAL    HCORR_A    (LON,LAT)     !
      REAL    MCORR      (OLON,OLAT)   !  Moisture flux correction computed in adaptation 
      REAL    HCORR_NEW  (OLON,OLAT)   !  newly computed Heat flux correction during adaptation
      REAL    MCORR_NEW  (OLON,OLAT)   !  newly computer Moisture flux correction during adaptation

      REAL    HCORR2     (OLON,OLAT)   !  Heat flux correction set constant from mid-month to mid-month
      REAL    MCORR2     (OLON,OLAT)   !  Moisture flux correction set constant from mid-month to mid-month

      INTEGER M1 
      INTEGER MMD(12)
      DATA MMD/16,46,75,106,136,167,197,228,259,289,320,350/

      REAL    GTA        (OLON,OLAT)   !  Averaged OGT on the ocean grid from IA2 
      REAL    SLT        (OLON,OLAT)   !

      REAL    SLOPE     (LON,LAT)      !
      REAL    WIDTH     (LON,LAT)      !
      REAL    LENGTH    (LON,LAT)      !
      REAL    DIRECTION (LON,LAT)      !
      REAL    GW_DELAY  (LON,LAT)      !


      REAL    LAT1      (LON,LAT)      !
      REAL    LAT2      (LON,LAT)      !
      REAL    LAT3      (LON,LAT)      !
      REAL    LAT4      (LON,LAT)      !
      REAL    LAT5      (LON,LAT)      !
      REAL    LAT6      (LON,LAT)      !
      REAL    LAT7      (LON,LAT)      !
      REAL    LON1      (LON,LAT)      !
      REAL    LON2      (LON,LAT)      !
      REAL    LON3      (LON,LAT)      !
      REAL    LON4      (LON,LAT)      !
      REAL    LON5      (LON,LAT)      !
      REAL    LON6      (LON,LAT)      !
      REAL    LON7      (LON,LAT)      !


      REAL    YGWO       (LON,LAT)     !  Yesterday's ground water outflow (from IA file/coupler)
      REAL    YGWS       (LON,LAT)     !  Yesterday's ground water store   (from IA file/coupler)
      REAL    YSWO       (LON,LAT)     !  Yesterday's surface water outflow (from IA file/coupler)
      REAL    YSWS       (LON,LAT)     !  Yesterday's surface water store   (from IA file/coupler)
      REAL    YSWI       (LON,LAT)     !  Yesterday's surface water inflow  (from IA file/coupler)
      REAL    YDEP       (LON,LAT)     !  Yesterday's depth (from IA file/coupler)

# ifdef river_spread
C     * Variables for river spreading code

      INTEGER NSPREAD
      INTEGER RIVER_SPREAD_ARRAY(LON*LAT,2)
      REAL SPREAD_FRACT(LON*LAT)
      REAL ROUT(LON,LAT)         
# endif

      REAL    FOUT       (LON,LAT)     !
      REAL    FLND       (LON,LAT)     !
      REAL    VEL        (LON,LAT)     !

      REAL    IFLING     (LON,LAT)
      REAL    JFLING     (LON,LAT)

      REAL    ICE_CONST                !  (Density of ice)/2 = 454.5 Kg/m^3 (needs explaining)
      DATA    ICE_CONST/ 454.5/

      REAL    LF                       !  Latent heat of fusion (J/Kg)
      DATA    LF       /3.33e5/

      REAL    CP                       !  Heat capacity of water at constant pressure (J/Kg/K)
      DATA    CP       / 3990./       

      REAL    DEPTH                    !  Depth of the upper ocean layer (m)

      REAL    RHO_REF                  !  Reference density of salt water (kg/m^3)
      DATA    RHO_REF  / 1025./

      REAL    RHO_O                    !  Density of fresh water (kg/m^3)
      DATA    RHO_O    / 1000./

      REAL    S_REF                    !  Reference salinity for BWG conversion (global average ocean
      DATA    S_REF    / 0.03463/

      REAL    TAU_T                    !  Relaxation time for temperature (days)
      DATA    TAU_T    /   60./

      REAL    TAU_S                    !  Relaxation time for salinity (days)
      DATA    TAU_S    /  180./        !    salinity = 36.63)

      REAL    TAU_ICE                  !  Relaxation time scale for ice (variable)
      REAL    AVG_OCN_OBEA             !  Average scalar flux value at the northernmost latitude
      REAL    AVG_OCN_OBWA
      

      INTEGER I, J, K

      REAL CDAY              ! Compressed time day
      REAL CSEC              ! Compressed time second

      REAL MONTH             ! Extended time month  (1, 2, 3 ...  12)

      REAL TMP_TIME(3)       ! Temporary time array (cyear,cday,csec)

      INTEGER CSTEP          ! Number of coupling step done in the run
                
      INTEGER OCNMOD         ! Ocean type switch
C                               (0=specified T, 1=slabocean, 2=NCOM)
      INTEGER RIVMOD         ! Runoff switch
C                               (0=specified runoff, 1=river routing scheme, 2=flinging scheme)
      INTEGER IFLUX          ! Flux switch
C                               (0=adaptation, 1=flux correction, 2=no flux correction)

 
      LOGICAL ADAPTATION, CORRECTION, SLABOCEAN
      
      INTEGER MAXX
      DATA MAXX/_MAXX_/

      INTEGER IBUF
      INTEGER IDAT

      COMMON/ICOM/IBUF(8),IDAT(_MAXX_)

      INTEGER :: nc4to8

      IMPLICIT none
C---------------------------------------------------------------------


      IF (IFLUX .EQ. 0) THEN
         ! Set the adaptation switch to .true.
         ADAPTATION = .TRUE.   
      ELSE
         ADAPTATION = .FALSE.
      END IF

      IF (IFLUX .EQ. 1) THEN
         ! Set the flux correction switch to .true.
         CORRECTION = .TRUE.   
      ELSE
         CORRECTION = .FALSE.
      END IF


      IF (OCNMOD .EQ. 1) THEN
         ! Set the slabocean switch to .true.
         SLABOCEAN = .TRUE.   
      ELSE
         SLABOCEAN = .FALSE.
      END IF

      IF (RIVMOD .EQ. 1) THEN
C     * River Routing Scheme


C     * GET THE TARGETTING PARAMETERS USED TO MOVE LAND MOISTURE TO OCEANS

      CALL GETRPARM(NF8,SLOPE,WIDTH,LENGTH,DIRECTION,GW_DELAY,
     1                 LAT1,LAT2,LAT3,LAT4,LAT5,LAT6,LAT7,
     2                 LON1,LON2,LON3,LON4,LON5,LON6,LON7)



C     * River Routing Scheme

      CALL RIVER_ROUTING(OBWG,ROFO,SLOPE,WIDTH,LENGTH,DIRECTION,
     1  GW_DELAY,LAT1,LON1,LAT2,LON2,LAT3,LON3,
     2  LAT4,LON4,LAT5,LON5,LAT6,LON6,LAT7,LON7,
     3  GC,FOUT,FLND,VEL,YGWS,YSWS,YSWO,YSWI,YDEP,YGWO)
   

C     Enforce cyclic conditions on river_routing variables

      DO J = 1, LAT
        FOUT(LON,J) = FOUT(1,J)
        FLND(LON,J) = FLND(1,J)
        VEL(LON,J)  = VEL(1,J)
        YGWO(LON,J) = YGWO(1,J)
        YGWS(LON,J) = YGWS(1,J)
        YSWO(LON,J) = YSWO(1,J)
        YSWS(LON,J) = YSWS(1,J)
        YSWI(LON,J) = YSWI(1,J)
        YDEP(LON,J) = YDEP(1,J)
      END DO

C     * Add to the moisture flux on its way to the ocean the water coming
C     * from the land scheme, as defined in variable fout.

      ELSE
C     * Flinging Scheme

       CALL GETFLING(NF8,IFLING,JFLING)

       CALL FLUXMOV(OBWG,IFLING,JFLING,FOUT)

       DO J = 1, LAT
        FOUT(LON,J) = FOUT(1,J)
       END DO

      ENDIF

# ifdef river_spread
      CALL RIVER_SPREAD(FOUT,NSPREAD,RIVER_SPREAD_ARRAY,SPREAD_FRACT,
     +                  ROUT)

      DO J = 1, LAT
       DO I = 1, LON
           OBWG(I,J) = OBWG(I,J) + ROUT(I,J)
        END DO
      END DO
# else
      DO J = 1, LAT
       DO I = 1, LON
           OBWG(I,J) = OBWG(I,J) + FOUT(I,J)
        END DO 
      END DO
# endif

C    * Save to the cm files the heat flux on the oceanic grid before the
C    * removal of OBEI


      CALL A2OGRID(OBEG,LONO,LATO,DELO,BETAO,0.,0.,0,OBET)

      IF (CSEC.EQ.0.) THEN
       CALL SETLAB(ibuf, nc4to8("GRID"),CSTEP, nc4to8("OBET")
     &                 ,0,OLON,OLAT,0,1)
       CALL PUTFLD2(NF9,OBET,IBUF,MAXX)
      ENDIF



C     * Remove OBEI from OBEG (below freezing correction calculated in OGCM)
C
      DO J = 1, LAT
        DO I = 1, LON
         OBEG(I,J) = OBEG(I,J) - OBEI(I,J)
        END DO
      END DO


C     * CONVERT OBEG/OBWG TO OCEAN GRID

      CALL A2OGRID(OBEG,LONO,LATO,DELO,BETAO,0.,0.,0,OBEA_O)
      CALL A2OGRID(OBWG,LONO,LATO,DELO,BETAO,0.,0.,0,OBWA_O)

c#if !defined biotic && defined solar_penetr
#if !defined biotic 
      CALL A2OGRID(OFSG,LONO,LATO,DELO,BETAO,0.,0.,0,QSOL_O)
      CALL A2OGRID(SICN,LONO,LATO,DELO,BETAO,0.,1.,0,SICN_O)
#endif

#if defined biotic || defined coupler_ctem
c convert from A to O grid
c
      CALL A2OGRID(OFSG,LONO,LATO,DELO,BETAO,0.,0.,0,QSOL_O)
      CALL A2OGRID(PMSL,LONO,LATO,DELO,BETAO,0.,0.,0,P_O)
      CALL A2OGRID(SWMX,LONO,LATO,DELO,BETAO,0.,0.,0,XKW_O)
      CALL A2OGRID(XCO2,LONO,LATO,DELO,BETAO,0.,0.,0,XCO2_O)
      CALL A2OGRID(SICN,LONO,LATO,DELO,BETAO,0.,1.,0,SICN_O)

c deal with unit/var conversions      

c P = PMSL / 1013.25
c
      DO J = 1, OLAT
         DO I = 1, OLON
            P_O(I,J) =  P_O(I,J) / 1013.25
         END DO
      END DO

c XKW = a * SWMX^2, where a = 0.33/(3600*100) = 9.166666667e-7 = XKWconv
c
      DO J = 1, OLAT
         DO I = 1, OLON
            XKW_O(I,J) =  XKWconv * XKW_O(I,J) * XKW_O(I,J)
         END DO
      END DO

c XCO2 = XCO2 * 28.97 / 44.011 = XCO2 * 0.658244529776 = XCO2 * XCO2conv
c
      DO J = 1, OLAT
         DO I = 1, OLON
            XCO2_O(I,J) =  XCO2conv * XCO2_O(I,J)
         END DO
      END DO

#endif

C       * Convert Sea-Ice Mass to ocean grid
        CALL A2OGRID(SIC,LONO,LATO,DELO,BETAO,0.,0.,0,SIC_O)


C       * Convert Ground Temperature to ocean grid
        CALL A2OGRID(OGT,LONO,LATO,DELO,BETAO,0.,0.,0,GTA)


C       * Interpolate climatological ice for the current time
C       * and convert to ocean grid

        TMP_TIME(1)=1.0  !since climatological datasets are set to year=1
        TMP_TIME(2)=CDAY
        TMP_TIME(3)=CSEC

        CALL CTMINTR(M_CLIM_ICE,M_CLIM_TIME,14,CLIM_ICE,TMP_TIME,1,
     +               LON*LAT,1) 

        CALL A2OGRID(CLIM_ICE,LONO,LATO,DELO,BETAO,0.,0.,0,CLIM_ICE_O)
    



C       * Interpolate climatological temperature and salinity to current time
        
        CALL CTMINTR(M_CLIM_TEMP_O,M_CLIM_TIME,14,CLIM_TEMP_O,
     +               TMP_TIME,1,OLON*OLAT,1) 

        CALL CTMINTR(M_CLIM_SALT_O,M_CLIM_TIME,14,CLIM_SALT_O,
     +               TMP_TIME,1,OLON*OLAT,1) 



        ! Flux adjustment: Interpolate the corrections to current day

        TMP_TIME(1)=1.0  !since climatological datasets are set to year=1
        TMP_TIME(2)=CDAY
        TMP_TIME(3)=CSEC

        CALL CTMINTR(M_HCORR,M_CLIM_TIME,14,HCORR,TMP_TIME,1,
     +               OLON*OLAT,1) 

        CALL CTMINTR(M_MCORR,M_CLIM_TIME,14,MCORR,TMP_TIME,1,
     +               OLON*OLAT,1) 


        ! 2nd Flux adjustment: constant value from mid-month to mid-month

        M1 = 0
        DO K = 1,12
          IF (CDAY.GE.MMD(K)) M1 = K
        END DO

        IF (M1.EQ.0)  M1 = 12  ! Jan 1 to Jan 15 period is the mid-month centered on mid-December

        DO J = 1, OLAT
          DO I = 1, OLON
            HCORR2(I,J)=M_HCORR2(I,J,M1)
            MCORR2(I,J)=M_MCORR2(I,J,M1) 
          ENDDO
        ENDDO



C     * INITIALIZE FLUX CORRECTIONS BEFORE THEY ARE CALCULATED DURING ADAPTATION

         DO J = 1, OLAT
          DO I = 1, OLON
            HCORR_NEW(I,J)=0.0
            MCORR_NEW(I,J)=0.0
          ENDDO
         ENDDO


            

C     * MAIN PART OF THE FLUX CORRECTION APPLICATION/COMPUTATION

      IF (ADAPTATION) THEN
         ! Calculate the required flux correction to relax the temperature
         ! and salinity back to climatological values over specified 
         ! relaxation time scales.

    
         IF (SLABOCEAN) THEN
           ! During slabocean adaptation, depth of slab ocean is fixed at 50m, which
           ! may be different from the top layer depth for the ogcm configuration at
           ! that resolution found in the data description portion of the cs file.

           DEPTH = 50.0
         END IF


         DO J = 1, OLAT
           DO I = 1, OLON

             IF (BETAO(I,J) .GT. 0.5) THEN
               ! Include an ice climatology with a variable relaxation 
               ! time scale (97/02/06). If ice too thin, use 10 days

                IF (SIC_O(I,J) .GT. 0.1*CLIM_ICE_O(I,J)) THEN
                  TAU_ICE = 1./(86400.*10.) 
     1                      *EXP(-CLIM_ICE_O(I,J)/ICE_CONST)
                ELSE
                  TAU_ICE = 1./(86400.*10.)
                END IF


                HCORR_NEW(I,J) = RHO_REF*CP*DEPTH/(TAU_T*86400.)
     1                       *(CLIM_TEMP_O(I,J)-GTA(I,J))
     2                       + TAU_ICE*LF*(SIC_O(I,J)-CLIM_ICE_O(I,J))
     3                       + HCORR(I,J) + HCORR2(I,J)
 
               ! Only add HCORR2 if it is not an ice-covered point for slabocean runs
                IF ((SIC_O(I,J).GE.45.).AND.(SLABOCEAN)) THEN 
                  HCORR_NEW(I,J) = HCORR_NEW(I,J) - HCORR2(I,J)
                END IF
 

               ! If ice-covered year-round, do not allow for negative correction
C               IF ((SIC12(I,J).EQ.1.).AND.(HCORR_NEW(I,J).LT.0.)) THEN
C                 HCORR_NEW(I,J)=0.0
C               END IF

                !  If it is an ice covered grid point and HCORR is negative,
                !  set corrections to zero

                IF ((SIC_O(I,J).GE.45.).AND.(HCORR_NEW(I,J).LT.0.)) THEN
                   HCORR_NEW(I,J)=0.0
                END IF

               IF (SLABOCEAN) THEN
                MCORR_NEW(I,J) = 0.0
               ELSE
                MCORR_NEW(I,J) = -(RHO_O*DEPTH)/(S_REF*TAU_S*86400.)
     1                       * (CLIM_SALT_O(I,J)-SLT(I,J))
     2                       - TAU_ICE*(SIC_O(I,J)-CLIM_ICE_O(I,J))
     3                       + MCORR(I,J) + MCORR2(I,J)
               ENDIF
             ELSE
                HCORR_NEW(I,J)=0.
                MCORR_NEW(I,J)=0.
             END IF  ! BETAO

           END DO     ! I
         END DO     ! J

      ELSE
        DO J = 1, OLAT
         DO I = 1, OLON
C When not in adaptation mode, flux corrections to use are the ones from disk.
           HCORR_NEW(I,J)=HCORR(I,J) + HCORR2(I,J)
           MCORR_NEW(I,J)=MCORR(I,J) + MCORR2(I,J)
         END DO     ! I
        END DO     ! J


      ENDIF  ! ADAPTATION

C     * ADD ADJUSTMENT TO FLUXES FROM ATMOSPHERE
C     * IN ADAPTATION MODE: CORRECTIONS HAVE BEEN CALCULATED
C     * A FEW LINES AGO.
C     * IN FLUX CORRECTED MODE: CORRECTIONS HAVE BEEN READ FROM DISK
C
      IF (ADAPTATION) THEN
        DO J = 1, OLAT
          DO I = 1, OLON-1

C  If it is an ice covered grid point and HCORR is negative,
C  set corrections to zero

            IF ((SIC_O(I,J).GE.45.).AND.(HCORR_NEW(I,J).LT.0.)) THEN
             OBEA_O(I,J) = OBEA_O(I,J)
             OBWA_O(I,j) = OBWA_O(I,J) + MCORR_NEW(I,J)
            ELSE
             OBEA_O(I,J) = OBEA_O(I,J) + HCORR_NEW(I,J)
             OBWA_O(I,j) = OBWA_O(I,J) + MCORR_NEW(I,J)
            ENDIF

          END DO
        END DO
      ENDIF


      IF (CORRECTION) THEN
        DO J = 1, OLAT
          DO I = 1, OLON-1

C  If it is an ice covered grid point and HCORR is negative,
C  set corrections to zero

            IF ((SIC_O(I,J).GE.45.).AND.(HCORR_NEW(I,J).LT.0.)) THEN
             OBEA_O(I,J) = OBEA_O(I,J)
             OBWA_O(I,j) = OBWA_O(I,J) + MCORR_NEW(I,J)
            ELSE
             OBEA_O(I,J) = OBEA_O(I,J) + HCORR_NEW(I,J)
             OBWA_O(I,j) = OBWA_O(I,J) + MCORR_NEW(I,J)
            ENDIF

          END DO
        END DO
      ENDIF


C     * WRAPAROUND  
C
      DO J = 1, OLAT
         OBEA_O(OLON,J) = OBEA_O(1,J)
         OBWA_O(OLON,J) = OBWA_O(1,J)
      END DO   ! J



C     * COMPUTE THE AVERAGE FLUX ALONG THE NORTHERNMOST LATITUDE LINE
C     * AND SET ALL FLUXES ALONG THAT LINE TO THE AVERAGE (FOR NCOM ONLY)

      AVG_OCN_OBEA = 0.
      AVG_OCN_OBWA = 0.
         
      DO I = 1, OLON-1
        ! Use only the OLON-1 values for the average
        AVG_OCN_OBEA = AVG_OCN_OBEA + OBEA_O(I,OLAT)/FLOAT(OLON-1)
        AVG_OCN_OBWA = AVG_OCN_OBWA + OBWA_O(I,OLAT)/FLOAT(OLON-1)
      END DO 
 
      DO I = 1, OLON
        ! Include the wraparound value at OCN(OLON,OLAT)
        OBEA_O(I,OLAT) = AVG_OCN_OBEA
        OBWA_O(I,OLAT) = AVG_OCN_OBWA
      END DO 
 

      IF (ADAPTATION) THEN
         ! store the HCORR and MCORR fields in the OUTCM file

         CALL SETLAB(ibuf, nc4to8("GRID"),CSTEP, nc4to8("HCOR")
     &                   ,0,OLON,OLAT,0,1)
         CALL PUTFLD2(NF9,HCORR_NEW,IBUF,MAXX)

         CALL SETLAB(ibuf, nc4to8("GRID"),CSTEP, nc4to8("MCOR")
     &                   ,0,OLON,OLAT,0,1)
         CALL PUTFLD2(NF9,MCORR_NEW,IBUF,MAXX)


      END IF     ! ADAPTATION


C     * SAVE RIVER ROUTING FOUT, FLND AND VEL TO THE OUTCM FILE

       IF (CSEC.EQ.0.) THEN
        CALL SETLAB(ibuf, nc4to8("GRID"),CSTEP, nc4to8("FOUT")
     &                 ,0,LON,LAT,0,1)
        CALL PUTFLD2(NF9,FOUT,IBUF,MAXX)
#ifdef river_spread
        CALL SETLAB(ibuf, nc4to8("GRID"),CSTEP, nc4to8("ROUT")
     &                 ,0,LON,LAT,0,1)
        CALL PUTFLD2(NF9,ROUT,IBUF,MAXX)
#endif
        CALL SETLAB(ibuf, nc4to8("GRID"),CSTEP, nc4to8("FLND")
     &                 ,0,LON,LAT,0,1)
        CALL PUTFLD2(NF9,FLND,IBUF,MAXX)

        CALL SETLAB(ibuf, nc4to8("GRID"),CSTEP, nc4to8(" VEL")
     &                 ,0,LON,LAT,0,1)
        CALL PUTFLD2(NF9,VEL ,IBUF,MAXX)
       ENDIF

      RETURN
      END
#endif

