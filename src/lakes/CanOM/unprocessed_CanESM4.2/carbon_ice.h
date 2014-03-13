#include "CPP_I"
#include "CPP_I_ocean"

c=================== include file "carbon_ice.h" ======================

c
c array for keeping values of frice = 1 - FICE for use in tracer*.F
c

#ifdef biotic 
      common /iceref/  frice(imt,jmt)
      real             frice
#endif
