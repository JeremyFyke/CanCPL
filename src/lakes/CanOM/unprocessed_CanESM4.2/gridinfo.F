#include "CPP_I"
#include "CPP_I_ocean"

      subroutine grdinf
#include "top.h"

#include "param.h"
#include "cccma.h"
#include "accel.h"
#include "index.h"
#include "iounit.h"
#include "levind.h"
#include "scalar.h"
      integer i,j,k

      R_START_
#include "start.h" /* This contains executable statements */

      call getfld2(icccri,radius,4HGRID,-1,4HRADO,-1,ibuf,maxx,ok)
      radius = radius * 100.0
      call getfld2(icccri,zg,    4HGRID,-1,4H   Z,-1,ibuf,maxx,ok)
      call getfld2(icccri,zhg,   4HGRID,-1,4H  ZH,-1,ibuf,maxx,ok)
      call getfld2(icccri,zbot,  4HGRID,-1,4HZBOT,-1,ibuf,maxx,ok)
      call reg1st (icccri, .true., .false., .false., .false., .true.)
      call getfld2(icccri,alonis,4HGRID,-1,4HALON,-1,ibuf,maxx,ok)
      call getfld2(icccri,alatis,4HGRID,-1,4HALAT,-1,ibuf,maxx,ok)

      do 20 j = 1,jmt
         do 10 i = 1,imt
               kmt(i,j) = 0
   10    continue
   20 continue

      do 50 k = 1,km
         do 40 j = 1,jmt
            do 30 i = 1,imc
               if (zbot(i,j).ge.zhg(k)) kmt(i,j) = k
   30       continue
            kmt(imt,j) = kmt(2,j)
   40    continue
   50 continue

#include "fini.h"
      R_FINI_
      return
      end
