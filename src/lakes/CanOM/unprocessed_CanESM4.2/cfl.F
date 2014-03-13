#include "CPP_I"
#include "CPP_I_ocean"

      subroutine cfl (j)
#include "top.h"
      integer j

#ifdef testcfl
#include "param.h"
#include "accel.h"
#include "ccfl.h"
#include "coord.h"
#include "ctmngr.h"
#include "docnam.h"
#include "grdvar.h"
#include "scalar.h"
#include "slabs.h"
#include "switch.h"

      R_START_
#include "start.h" /* This contains executable statements */
c
      cl = cflcrt * p5
      do 100 k=1,km
        dtmax = max(dtuv, dtts*dtxcel(k))
        f1    = dtmax*dyur(j)
        f2    = dtmax*dzwr(k)
        do 90 i=2,imtm1
          cflu = abs(dtmax*dxur(i)*u(i,k,jc,nc))
          cflv = abs(f1*v(i,k,jc,nc))
          cflw = abs(f2*w(i,k))
          if (cflu .ge. cl .or. cflv .ge. cl .or. cflw .ge. cl) then
            if (stdout > 0) write (stdout,'(/,a33,i4,a1,i3,a1,i3,a1,/)')
     $       ' ==> cfl exceeded at coordinate (i,j,k) = (',i
     $,      ',',j,',',k,')'
            umax  = p5*dxu(i)/dtmax
            pcflu = abs(100.0*u(i,k,jc,nc)/umax)
            vmax  = p5*dyu(j)/dtmax
            pcflv = abs(100.0*v(i,k,jc,nc)/vmax)
            wmax  = p5*dzw(k)/dtmax
            pcflw = abs(100.0*w(i,k)/wmax)
            if (stdout > 0) then
              write (stdout,'(a15,f8.2,a21,g15.8,a1)')
     $         ' u reached ', pcflu,' % of the CFL limit (',umax,')'
              write (stdout,'(a15,f8.2,a21,g15.8,a1)')
     $         ' v reached ', pcflv,' % of the CFL limit (',vmax,')'
              write (stdout,'(a15,f8.2,a21,g15.8,a1)')
     $         ' w reached ', pcflw,' % of the CFL limit (',wmax,')'
            endif
            is = max(1,i-3)
            ie = min(imt,i+3)
            ks = max(1,k-3)
            ke = min(km,k+3)
            scl = c0
            fx  = 1.0e-2
            if (stdout > 0) write (stdout,9100)'u velocity', itt
     $,      j, yt(j), xt(is), xt(ie), fx*zt(ks), fx*zt(ke), scl
            call matrix (u(1,1,jc,nc), imt, is, ie, ks, ke, scl)
c
            if (stdout > 0) write (stdout,9100) 'v velocity', itt
     $,      j, yt(j), xt(is), xt(ie), fx*zt(ks), fx*zt(ke), scl
            call matrix (v(1,1,jc,nc), imt, is, ie, ks, ke, scl)
c
            if (stdout > 0) write (stdout,9100)  'w velocity', itt
     $,      j, yt(j), xt(is), xt(ie), fx*zt(ks), fx*zt(ke), scl
            call matrix (w, imt, is, ie, ks, ke, scl)
c
            do 80 m=1,nt
              if (stdout > 0) write (stdout,9100) trname(m), itt
     $,        j, yt(j), xt(is), xt(ie), fx*zt(ks), fx*zt(ke), scl
              call matrix (t(1,1,jc,nc,m), imt, is, ie, ks, ke, scl)
80          continue
            stop 'CFL'
          endif
90      continue
100   continue
9100  format(1x,a12,1x,'ts=',i10,1x,',j=',i3,', lat=',f6.2
     $,', lon:',f6.2,' ==> ',f6.2,', depth(m):',f6.1,' ==> ',f6.1
     $,', scaling=',1pg10.3)
#endif
#include "fini.h"
      R_FINI_
      return
      end

c--------------------------------------------------------------------------
c    $Id: cfl.F,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c--------------------------------------------------------------------------
