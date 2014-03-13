c====================== include file "cpl_iounit.h" =========================

C     * Open unit  1 for file OLDCS file
C     *      unit  2 for file NEWCS created by writecs
C     *      unit  3 for file CLIM for climatology adaptation fields
C     *      unit  4 for file RES
C     *      unit  7 for flux correction input or output (fluxadj or adapt) interpolated daily
C     *      unit  8 for moisture flux targetting to ocean 
C     *      unit  9 for OUTCM file (to create model_cm)
C     *      unit 15 for flux correction input or output not to be interpolated daily

      integer, parameter :: NF1=1,  NF2=2,  NF3=3, NF4=4,  NF5=5
     +                  , NF6=16,  NF7=7,  NF8=8,  NF9=9
#if defined biotic && defined bio_Fe_mask
     +                  , NF10=10
#endif
c#if !defined biotic && defined solar_penetr 
     +                  , NF17=17  ! SeaWiFS observed climatological chlorophyll
c#endif

#ifdef coupler_ctem
     +                  , NF11=11  ! CTEM's AN FILE CONTAINING SOME TIME-INVARIANT QUANTITIES
     +                  , NF12=12  ! CTEM's INITIALIZATION FILE WITH SPUN UP POOLS.
     +                  , NF13=13  ! FILE THAT CONTAINS LAND COVER + MAY BE OTHER VARIABLES
     +                  , NF14=14  ! GCM's AN FILE FROM WHICH CTEM NEEDS SOME TIME-INVARIANT QUANTITIES
#endif     
     +                  , NF15=15  
# if defined biotic || defined coupler_ctem
     +                  , NF30=30  ! CO2 Emissions
     +                  , NF31=31  ! CH4 Emissions
     +                  , NF32=32  ! N2O Emissions
     +                  , NF33=33  ! CFC11 Emissions
     +                  , NF34=34  ! CFC12 Emissions
# endif
     +                  , NF35=35  ! CO2 GHG Scenario
     +                  , NF36=36  ! CH4 GHG Scenario
     +                  , NF37=37  ! N2O GHG Scenario
     +                  , NF38=38  ! CFC11 GHG Scenario
     +                  , NF39=39  ! CFC12 GHG Scenario
     +                  , NF40=40  ! Aerosols loading patterns
     +                  , NF21=41  ! SPECIFIED OCEAN, 1. GT
     +                  , NF22=42  ! SPECIFIED OCEAN, 2. SIC
     +                  , NF23=43  ! SPECIFIED OCEAN, 3. SICN


c =====================================================================

