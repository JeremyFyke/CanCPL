#include "CPP_I"
#include "CPP_I_ocean"

c
c=======================================================================
c
      subroutine cccprn(datain,ib2,ib3,ib4,ib8)
#include "top.h"
c
c     note ocean.data.out is packed!
c
#     include "param.h"
#     include "coord.h"
#     include "cccma.h"
#     include "iounit.h"
c
      real datain(imt,jmt),datout(imc,jmc)
      integer ib2,ib3,ib4,ib8, i, j
      R_START_
#include "start.h" /* This contains executable statements */
c
      ibuf(1) = 4HGRID
      ibuf(2) = ib2
      ibuf(3) = ib3
      ibuf(4) = ib4
      ibuf(5) = imc
      ibuf(6) = jmc
      ibuf(7) = 0
      ibuf(8) = ib8
c
      do 130 i = 1,imc
         do 120 j = 1,jmc
            datout(i,j) = datain(i,j)
  120    continue
  130 continue
c
      call putfld2(iunccco,datout,ibuf,maxx)
c
#include "fini.h"
      R_FINI_
      return
      end

#include "CPP_I"
#include "CPP_I_ocean"

c
c=======================================================================
c
      subroutine cc3prn(data3d,ib2,ib3,ib8)
#include "top.h"
c
#     include "param.h"
#     include "coord.h"
c
      real data3d(imt,jmt,km), datain(imt,jmt)
      integer ib2,ib3,ib4,ib8, i, j, k
c
c      * * * * * *    ib4 is in decimeters!
c
      R_START_
#include "start.h" /* This contains executable statements */
      do 130 k = 1,km
         ib4 = nint(zt(k) / 10.0+0.1)
         do 120 j = 1,jmt
            do 110 i = 1,imt
               datain(i,j) = data3d(i,j,k)
  110       continue
  120    continue
c
         call cccprn(datain,ib2,ib3,ib4,ib8)
c
  130 continue
c
#include "fini.h"
      R_FINI_
      return
      end

c    WGL July 19/07 Insert for rhs_
c    WGL Feb 14/07 Insert Shan Chen's code (from CAIMOD) here, but
c                  re-organize ifdef for proper selection
c

# if defined rhs_avg
c--------------------- add for rh file------------------------

#include "CPP_I"
#include "CPP_I_ocean"

c
c=======================================================================
c
      subroutine cc3prh(data3d,ib2,ib3,ib8)
c
#     include "param.h"
#     include "coord.h"
c
      dimension data3d(imt,jmt,km), datain(imt,jmt)
c
c      * * * * * *    ib4 is in decimeters!
c
      do 130 k = 1,km
         ib4 = nint(zt(k) / 10.0+0.1)
         do 120 j = 1,jmt
            do 110 i = 1,imt
               datain(i,j) = data3d(i,j,k)
  110       continue
  120    continue
c
         call cccprh(datain,ib2,ib3,ib4,ib8)
c
  130 continue
c
      return
      end

#include "CPP_I"
#include "CPP_I_ocean"

c=======================================================================
c
      subroutine cccprh(datain,ib2,ib3,ib4,ib8)
c
c     note ocean.data.out is packed!
c
#     include "param.h"
#     include "coord.h"
#     include "cccma.h"
#     include "iounit.h"
c
      dimension datain(imt,jmt),datout(imc,jmc)
c
      ibuf(1) = 4HGRID
      ibuf(2) = ib2
      ibuf(3) = ib3
      ibuf(4) = ib4
      ibuf(5) = imc
      ibuf(6) = jmc
      ibuf(7) = 0
      ibuf(8) = ib8
c
      do 130 i = 1,imc
         do 120 j = 1,jmc
            datout(i,j) = datain(i,j)
  120    continue
  130 continue
c
      call putfld2(icccrh,datout,ibuf,maxx)
c
      return
      end

#endif

c     WGL July 19/07 End Insert for rhs_


#include "CPP_I"
#include "CPP_I_ocean"

c
c=======================================================================
c
      subroutine cc3prn_eu(data3d,ib2,ib3,ib8)
c
#     include "param.h"
#     include "coord.h"
c
      dimension data3d(imt,jmt,lev_eu), datain(imt,jmt)
c
c      * * * * * *    ib4 is in decimeters!
c
      do 130 k = 1,lev_eu
         ib4 = nint(zt(k) / 10.0+0.1)
         do 120 j = 1,jmt
            do 110 i = 1,imt
               datain(i,j) = data3d(i,j,k)
 110                  continue
 120                      continue
c
         call cccprn(datain,ib2,ib3,ib4,ib8)
c
 130      continue
c
      return
      end


#include "CPP_I"
#include "CPP_I_ocean"

#if defined freezecheck 
c
c=======================================================================
c
      subroutine cc3pr2(data3d,ib2,ib3,nl,ib8)
#include "top.h"
c
#     include "param.h"
#     include "coord.h"
#     include "ccc_time_avg.h"
c
      integer ib2,ib3,nl,ib8,k,ib4,i,j
      real data3d(imt,jmt,km), datain(imt,jmt)
c
c      * * * * * *    ib4 is in decimeters!
c
      R_START_
#include "start.h" /* This contains executable statements */
      do 130 k = 1,nl
         ib4 = nint(zt(k) / 10.0+0.1)
         do 120 j = 1,jmt
            do 110 i = 1,imt
               datain(i,j) = data3d(i,j,k)
  110       continue
  120    continue
c
         call cccprn(datain,ib2,ib3,ib4,ib8)
c
  130 continue
c
#include "fini.h"
      R_FINI_
      return
      end
#endif
