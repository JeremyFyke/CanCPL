cpp0 ---- Flags for selecting mpi and openmp for the ocean model.
cpp2 ==== Model-only section that defines model operation mode
cpp2 *** users should not change this section ***
cpp2 ---- Set the "using_mpi" flag if the coupler or ocean requires mpi.
cpp2 ---- Check to see if any of the options are set to run in
cpp2 ---- coupled mode. If so, set the coupler_mode flag
cpp4 ==== CGCM/OGCM/AGCM grid resolution co-ordination
cpp4 - this section not to be modified by the general user
cpp4 ---------------------------------------------------
cpp4 begin --- define appropriate dimensions depending
cpp4 on model resolution defined in CPP_I.
cpp3 ==== Flags for diagnosing OGCM/CGCM
cpp3 - not a standard tool -> Check with WGL
cpp3 - WGL Feb 25/09 -> This section can probably
cpp3 - go back to be hidden in the OGCm/CGCM source.
cpp3---------------------------------------------------
cpp3 begin --- ocean/coupler debug output flags
cpp3 ---- The fortran line defined here is inserted in any location
cpp3 ---- where the word "HERE" is inserted in the ocean code.
cpp3 ---- This option is used for debugging to output subprogram name
cpp3 ---- and line number (to stdout) as they are encounted.
cpp3 ---- Selects message/no_message at beginning and end of subroutines.
cpp3---------------------------------------------------
cpp3 begin --- optional output (of all mpi nodes)
cpp3 end --- optional output (of all mpi nodes)
cpp3---------------------------------------------------
cpp3 end --- ocean/coupler debug output flags
cpp3---------------------------------------------------
cpp5 ==== OGCM-specific flags
cpp5 - allowable options selected in section 1 will
cpp5 select/deselect these OGCM/CGCM source flags.
cpp5 - This section was not meant to be modified by general users
cpp5
cpp5---------------------------------------------------
cpp5 begin --- ocean model standard flags
cpp5 end --- ocean model standard flags
cpp5---------------------------------------------------
cpp5---------------------------------------------------
cpp5 begin --- ocean optimization test flags
cpp5 end --- ocean optimization test flags
cpp5---------------------------------------------------
cpp2---------------------------------------------------
cpp2 begin --- Define flags, if required.
cpp6 end --- CMOC ocean flags
cpp2---------------------------------------------------
      SUBROUTINE GETFORCING(NF,LENGTH,LON,LAT,LABEL,M_FIELD,M_TIME)
C ==================================================================
C * READ CLIMATOLOGICAL FORCING VALUES
C
C AUG 06/2003 -- D.ROBITAILLE
C
C ==================================================================
      INTEGER LON,LAT
      INTEGER LENGTH
      INTEGER LONMAX,LATMAX ! Largest 2D array size allowed
      PARAMETER (LONMAX=771,LATMAX=386)
      INTEGER NF ! Unit of the input file
      INTEGER LABEL ! Name of the forcing field
C These forcing fields are extended by one time unit before and after in
C preparation for a possible future interpolation in ctmintr
      REAL M_FIELD(LON,LAT,0:LENGTH+1) ! Forcing fields
      REAL M_TIME(3,0:LENGTH+1) ! cyear, cday and csec for the
                                           ! monthly/daily climatological fields
      REAL CYEAR ! Compressed time year (... -2, -1, 0, 1, 2 ....)
      REAL CDAY ! Compressed time day (1, 2, 3 ... 364, 365)
      REAL CSEC ! Compressed time second (0, 1, 2 ... 86398, 86399)
      REAL YEAR ! Extended time year (... -2, -1, 0, 1, 2 ....)
      REAL MONTH ! Extended time month (1, 2, 3 ... 12)
      REAL DAY ! Extended time day (1, 2, 3 ... 28/30/31 depending on month )
      REAL HOUR ! Extended time hour (0, 1, 2 ... 23)
      REAL MINUTE ! Extended time minute (0, 1, 2 ... 59)
      REAL SECOND ! Extended time second (0, 1, 2 ... 59)
      REAL SEC1,SEC2 ! Temporary time variables
      REAL WK(LONMAX*LATMAX) ! Temporary workspace
      INTEGER I,J,M
      INTEGER MAXX
      DATA MAXX/49344/
      INTEGER IBUF, IDAT
      COMMON/ICOM/ IBUF(8),IDAT(49344)
      LOGICAL OK
      INTEGER :: nc4to8
      IMPLICIT none
C * ======================================================
C * MAKE SURE WE ONLY HAVE DAILY AND MONTHLY FORCING FILES
C * ======================================================
      IF ((LENGTH.NE.12).AND.(LENGTH.NE.365)) THEN
          WRITE(6,*) "LENGTH VALUE MUST BE 12 OR 365"
          CALL XIT('GETFCNG',-1)
      END IF
C * ===========================================================
C * MAKE SURE THE CURRENT GRID DOES NOT EXCEED THE MAXIMUM SIZE
C * ===========================================================
      IF ((LON.GT.LONMAX).OR.(LAT.GT.LATMAX)) CALL XIT('GETFCNG',-2)
C * ============================================
C * READ FIELDS
C * ============================================
      DO M=1,LENGTH
c WGL Feb 5/09 don't know why the T63l40 version from agg differs
c in the getfld line below from the one ised for source.rev73
c CALL GETFLD2(NF,WK,-1,-1,nc4to8(LABEL),-1,IBUF,MAXX,OK)
       CALL GETFLD2(NF,WK,-1,-1,LABEL,-1,IBUF,MAXX,OK)
       IF (.NOT. OK) CALL XIT('GETFCNG',-3)
       IF (IBUF(5) .NE. LON) CALL XIT('GETFCNG',-4)
       IF (IBUF(6) .NE. LAT) CALL XIT('GETFCNG',-5)
       DO J = 1, LAT
        DO I = 1, LON
          M_FIELD(I,J,M) = WK((J-1)*LON+I)
        END DO
       END DO
      END DO
      DO J = 1, LAT
       DO I = 1, LON
         M_FIELD(I,J,0) = M_FIELD(I,J,LENGTH)
         M_FIELD(I,J,LENGTH+1) = M_FIELD(I,J,1)
       END DO
      END DO
      IF (LENGTH.EQ.12) THEN
C * ============================================
C * FIND TIME OF THE MID-MONTHS FOR THE
C * MONTHLY FORCING FIELD
C *
C * THEY WILL BE ARBITRARY DEFINED WITH YEAR=1
C * ============================================
      DO M=1,12
C * Beginning of the month
       YEAR=1.0
       MONTH=FLOAT(M)
       DAY=1.0
       HOUR=0.0
       MINUTE=0.0
       SECOND=0.0
       CALL ETM2CTM(YEAR,MONTH,DAY,HOUR,MINUTE,SECOND,CYEAR,CDAY,CSEC)
       CALL CTM2SEC(CYEAR,CDAY,CSEC,SEC1)
C * End of the month
       YEAR=1.0
       MONTH=FLOAT(M+1)
       DAY=1.0
       HOUR=0.0
       MINUTE=0.0
       SECOND=0.0
       CALL ETM2CTM(YEAR,MONTH,DAY,HOUR,MINUTE,SECOND,CYEAR,CDAY,CSEC)
       CALL CTM2SEC(CYEAR,CDAY,CSEC,SEC2)
C * Find time of the mid-month
       CALL SEC2CTM(SEC1+((SEC2-SEC1)/2),CYEAR,CDAY,CSEC)
       M_TIME(1,M)=CYEAR
       M_TIME(2,M)=CDAY
       M_TIME(3,M)=CSEC
      END DO
C * Define extra month before (dec)
       M_TIME(1,0)=M_TIME(1,12)-1.0
       M_TIME(2,0)=M_TIME(2,12)
       M_TIME(3,0)=M_TIME(3,12)
C * Define extra month after (jan)
       M_TIME(1,13)=M_TIME(1,1)+1.0
       M_TIME(2,13)=M_TIME(2,1)
       M_TIME(3,13)=M_TIME(3,1)
      END IF
      IF (LENGTH.EQ.365) THEN
C * ============================================
C * FIND TIME OF THE MID-DAY FOR THE
C * DAILY FORCING FIELD
C *
C * THEY WILL BE ARBITRARY DEFINED WITH YEAR=1
C * ============================================
      DO M=1,365
C * Beginning of the day
       CYEAR=1.0
       CDAY=FLOAT(M)
       CSEC=0.0
       CALL TIMECK(CYEAR,CDAY,CSEC,0)
       CALL CTM2SEC(CYEAR,CDAY,CSEC,SEC1)
C * End of the day
       CYEAR=1.0
       CDAY=FLOAT(M+1)
       CSEC=0.0
       CALL TIMECK(CYEAR,CDAY,CSEC,0)
       CALL CTM2SEC(CYEAR,CDAY,CSEC,SEC2)
C * Find time of the mid-days
       CALL SEC2CTM(SEC1+((SEC2-SEC1)/2),CYEAR,CDAY,CSEC)
       M_TIME(1,M)=CYEAR
       M_TIME(2,M)=CDAY
       M_TIME(3,M)=CSEC
      END DO
C * Define extra day before (dec 31)
       M_TIME(1,0)=M_TIME(1,365)-1.0
       M_TIME(2,0)=M_TIME(2,365)
       M_TIME(3,0)=M_TIME(3,365)
C * Define extra month after (jan 1)
       M_TIME(1,366)=M_TIME(1,1)+1.0
       M_TIME(2,366)=M_TIME(2,1)
       M_TIME(3,366)=M_TIME(3,1)
      END IF
      RETURN
      END
