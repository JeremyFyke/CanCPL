c==================== include file "bioPO4map.h" ======================

#ifdef bioticOCMIP2

c
c-----------------------------------------------------------------------
c     Define PO4map array
c     used in "tracer.F", "carbonbdta.F", etc.
c-----------------------------------------------------------------------
c

      common /biopo4map/ po4map(imt,jmt,km)
      real               po4map

#endif  /* bioticOCMIP2 */




