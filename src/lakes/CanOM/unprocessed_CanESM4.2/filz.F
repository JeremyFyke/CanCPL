#include "CPP_I"
#include "CPP_I_ocean"

      subroutine filz (j)
#include "top.h"

      integer j
#ifdef fourfil 
c
c=======================================================================
c
c     filter vorticity at high latitudes
c
c=======================================================================
c
#include "param.h"
#include "cdiag.h"
#include "emode.h"
#include "grdvar.h"
#include "index.h"
#include "levind.h"
#include "scalar.h"
#include "slabs.h"
#include "switch.h"
#include "temp.h"

      integer i, ie, ii, im, is, jj, l, m, n

c=======================================================================

      R_START_
#include "start.h" /* This contains executable statements */
#  ifdef fourfil
        if ((j .le. jfu1 .or. j .ge. jfu2) .and. j .ge. jfrst) then

c---------------------------------------------------------------------
c         fourier filter ztd at high latitudes
c---------------------------------------------------------------------

          if (j .eq. jfu2) go to 101
c
            jj = j - jfrst + 1
            if (j .ge. jfu2) jj = jj - jskpu + 1
c
            do 100 l=1,lsegf
              is=iszf(jj,l)
              if(is.eq.0) go to 100
              ie=iezf(jj,l)
              do 80 ii=is,ie
                i=mod(ii-2,imtm2)+2
                tempik(ii+1-is,1,1)=ztd(i,j)
80            continue
              im=ie-is+1
#    ifdef cyclic
              if(im.ne.imtm2) then
                 m=1
                 n=nint(im*cst(j)*csur(jfu0))
              else
                 m=3
                 n=nint(im*cst(j)*csur(jfu0)*p5)
              endif
#    else
              m=1
              n=nint(im*cst(j)*csur(jfu0))
#    endif
c
              call filtr(tempik(1,1,1),im,m,n,0)
c
              do 90 ii=is,ie
                i=mod(ii-2,imtm2)+2
                ztd(i,j)=tempik(ii+1-is,1,1)
90            continue
100         continue
101       continue
        endif
#  endif

#endif
#include "fini.h"
      R_FINI_
      return
      end
c--------------------------------------------------------------------------
c    $Id: filz.F,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c--------------------------------------------------------------------------
