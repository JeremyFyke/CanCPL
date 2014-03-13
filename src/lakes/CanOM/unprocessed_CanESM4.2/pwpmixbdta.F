#include "CPP_I"
#include "CPP_I_ocean"

      block data pwpmixbdta


#ifdef pwpmix

# include "param.h"
# include "pwpmixcom.h"

c
c     data statements needed for "pwpmix" vertical mixing subroutine
c     in "pwpmix.F"
c
c     Ricr    = critical bulk Richardson Number            = 0.65
c
      data Ricr      / 0.65 /

#endif
      end

