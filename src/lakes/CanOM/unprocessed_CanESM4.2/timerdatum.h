!-*- f90 -*-
#ifdef USE_TIMERS
#  define TMR_START(x)   call tmrStart(x)
#  define TMR_END(x)     call tmrEnd(x)
#  define TMR_PRINT(lun) call tmrPrint(lun)
#else
#  define TMR_START(x)
#  define TMR_END(x)  
#  define TMR_PRINT(lun)
#endif
      type TimerDatum
         sequence
         integer       count
         real          start
         real          accW
         character(40) name
      end type TimerDatum
      
      integer, parameter :: iOCEAN = 1, iALLGATHER = 2
      integer, parameter :: iORD2 = 3, iBCAST = 4, iBNDXCHG = 5
      integer, parameter :: iJOIN = 6, iOWRT=7, iCG=8, iPSTEP = 9
      integer, parameter :: iTIME_AVE = 10 
      integer, parameter :: iVORT = 11, iTIMAV_NOMLT = 12
#ifdef biotic
      integer, parameter :: iSFLX_BIO = 13, iHOLEFILL = 14
#endif
#ifdef USE_TIMERS_jrow
# ifdef biotic
      integer, parameter :: iCLINIC = 15,  iTRACER = 16
      integer, parameter :: iTRACERP = 17, iTIMAV_SLAB = 18
# else
      integer, parameter :: iCLINIC = 13,  iTRACER = 14
      integer, parameter :: iTRACERP = 15, iTIMAV_SLAB = 16
# endif

#endif


      integer, parameter :: nTIMERS  = 12
#ifdef biotic
     $                                 +2
#endif       
#ifdef USE_TIMERS_jrow
     $                                 +4
#endif


      type (TimerDatum) :: tmrA(nTIMERS)

      character(40)     :: tmrNames(nTimers)

      common /TIMER/ tmrA, tmrNames

