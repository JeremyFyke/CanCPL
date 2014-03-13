#include "CPP_I"
#include "CPP_I_ocean"

c===============================================================================
c
c                     SX-4 version of congr5
c
c===============================================================================
      subroutine congr5
#include "top.h"

c=======================================================================
c
c     congr5 solves for the time derivitive of the mass transport
c     stream function using a preconditioned conjugate gradient
c     algorithm with 5 point numerics.
c
c     note: abrupt topographic changes may lead to non convergence. In
c     practice this may only be a problem for coarse resolution
c     model with non smooth topography.
c
c     this algorithm is described in gfdl tech report by j. derber, 1987
c     (see also: gill, p.e., w. murray & m.h. wright, 1981,
c      practical optimizations. academic press)
c
c=======================================================================

#include "param.h"
#include "crelax.h"
#include "ctmngr.h"
#include "emode.h"
#include "grdvar.h"
#include "index.h"
#include "iounit.h"
#include "levind.h"
#include "scalar.h"
#include "switch.h"
#include "temp.h"

C     SX-4 parallelization global symbols.

      real G_fxa, oapr, beta, resmax, apr2, apr4, asor
      real crtp, fxa, fxb, fxc, fxd, resis, xresmax
      real apole, bpole, cpole
      integer i, j, l, isle, n

      common/G_SX4/ G_fxa, oapr, beta, resmax, crtp, apr2, apr4, asor

c
c=======================================================================
c     begin introductory section to prepare for the relaxation
c=======================================================================

c-----------------------------------------------------------------------
c     initiate readin of solution of 2 timesteps before
c     for the purpose of computing an initial guess for the present
c     solution. (input unit alternates on time steps between 4 & 5)
c-----------------------------------------------------------------------

c     change all 'ptd' to 'dum' within the iteration loop
c     print out island streamfunction values and number of scans
      R_START_
#include "start.h" /* This contains executable statements */

*pdir serial
      ldb = 2 - mod(itt,2)
      ld  = 1 + mod(itt,2)
*pdir end serial

c     WGL April 2006 correction made
      if (first .or. mixts .or. mod(itt,nmix) .eq. 2) then
c     if (first) then

c-----------------------------------------------------------------------
c       initialize the work area on the first entry. also during
c       a mixing time step and the following time step
c-----------------------------------------------------------------------

*pdir pardo for
*pdir private(i,j)
        do 100 j=1,jmt
          do 90 i=1,imt
            cfn(i,j) = c0
            cfs(i,j) = c0
            cfe(i,j) = c0
            cfw(i,j) = c0
            cpf(i,j) = c0
            dum(i,j) = c0
#ifdef islands
            cof(i,j) = c1
#endif
90        continue
100     continue

c-----------------------------------------------------------------------
c       generate arrays of coefficients for relaxation
c-----------------------------------------------------------------------

c       compute coefficients for the five point del square operator
c       coefficients are zero in land & on perimeter of land masses

*pdir pardo for
*pdir private(j,l,fxa,fxb,fxc,i)
        do 300 j=3,jmtm1
          do 290 l=1,lseg
            if (isz(j,l) .ne. 0) then
              fxa=c2*cstr(j)*cstr(j)
              fxb=c2*csu(j  )*cstr(j)*dytr(j)*dyur(j  )
              fxc=c2*csu(j-1)*cstr(j)*dytr(j)*dyur(j-1)
              do 260 i=isz(j,l),iez(j,l)
                cfn(i,j)=fxb/(h(i-1,j)+h(i,j))
                cfs(i,j)=fxc/(h(i-1,j-1)+h(i,j-1))
                cfe(i,j)=fxa*dxur(i)*dxtr(i)/(h(i,j)+h(i,j-1))
                cfw(i,j)=fxa*dxur(i-1)*dxtr(i)/(h(i-1,j)+h(i-1,j-1))
                cpf(i,j)=c1/(cfn(i,j)+cfs(i,j)+cfe(i,j)+cfw(i,j))
260           continue

c             augment coefficients for implicit coriolis treatment
c     WGL Oct 29/03  Semi-implicit treatment of coriolis commented out
c                    as this option is only needed if delta x > 5 degrees
c             if (acor .ne. c0) then
c               fx = -c2dtsf*acor*cstr(j)*dytr(j)*omega
c               do 270 i=isz(j,l),iez(j,l)
c                 cfn(i,j) = cfn(i,j)+(hr(i,j  )-hr(i-1,j  ))*sine(j  )
c    $                          *fx*dxtr(i)
c                 cfs(i,j) = cfs(i,j)-(hr(i,j-1)-hr(i-1,j-1))*sine(j-1)
c    $                          *fx*dxtr(i)
c                 cfe(i,j) = cfe(i,j)-(hr(i  ,j)*sine(j)-hr(i  ,j-1)
c    $                          *sine(j-1))*fx*dxtr(i)
c                 cfw(i,j) = cfw(i,j)+(hr(i-1,j)*sine(j)-hr(i-1,j-1)
c    $                          *sine(j-1))*fx*dxtr(i)
c270            continue
c             endif
c
c             normalize coefficients
c
              do 280 i=isz(j,l),iez(j,l)
                cfn(i,j) = cfn(i,j)*cpf(i,j)
                cfs(i,j) = cfs(i,j)*cpf(i,j)
                cfe(i,j) = cfe(i,j)*cpf(i,j)
                cfw(i,j) = cfw(i,j)*cpf(i,j)
280           continue
            endif
290       continue
300     continue
#ifdef islands

c       modify coefficients to include island perimeter points

*pdir pardo for
*pdir private(isle,n,i,j,fxa,fxb,fxc,fxd)
#ifdef clinic_bering
        do 400 isle=2,nisle
#else
        do 400 isle=1,nisle
#endif
          cofis(isle) = c0
*vdir nodep
          do 390 n=1,nippts(isle)
            i = iperm(iofs(isle)+n)
            j = jperm(iofs(isle)+n)
            fxa = c2*cstr(j)*cstr(j)
            fxb = c2*csu(j  )*dyur(j  )*dytr(j)*cstr(j)
            fxc = c2*csu(j-1)*dyur(j-1)*dytr(j)*cstr(j)
c     WGL Oct 29/03  Semi-implicit treatment of coriolis commented out
c                    as this option is only needed if delta x > 5 degrees
c           fxd = -c2dtsf*acor*cstr(j)*dytr(j)*omega
            fxd = 0.0
            if(hr(i-1,j  ) .ne. c0 .or. hr(i  ,j  ) .ne. c0)
     $        cfn(i,j) = fxb/(h(i-1,j)+h(i,j))
            if(hr(i-1,j-1) .ne. c0 .or. hr(i  ,j-1) .ne. c0)
     $        cfs(i,j) = fxc/(h(i-1,j-1)+h(i,j-1))
            if(hr(i  ,j  ) .ne. c0 .or. hr(i  ,j-1) .ne. c0)
     $        cfe(i,j) = fxa*dxtr(i)*dxur(i)/(h(i,j)+h(i,j-1))
            if(hr(i-1,j  ) .ne. c0 .or. hr(i-1,j-1) .ne. c0)
     $        cfw(i,j) = fxa*dxtr(i)*dxur(i-1)/(h(i-1,j)+h(i-1,j-1))
c
            cpf(i,j) = c1/(cfn(i,j)+cfs(i,j)+cfe(i,j)+cfw(i,j))
c
            if(hr(i-1,j  ) .ne. c0 .or. hr(i  ,j  ) .ne. c0)
     $        cfn(i,j) = cfn(i,j)
     $        +fxd*dxtr(i)*(hr(i,j)-hr(i-1,j))*sine(j)
            if(hr(i-1,j-1) .ne. c0 .or. hr(i  ,j-1) .ne. c0)
     $        cfs(i,j) = cfs(i,j)
     $        -fxd*dxtr(i)*(hr(i,j-1)-hr(i-1,j-1))*sine(j-1)
            if(hr(i  ,j  ) .ne. c0 .or. hr(i  ,j-1) .ne. c0)
     $        cfe(i,j) = cfe(i,j)
     $        -fxd*dxtr(i)*(hr(i,j)*sine(j)-hr(i,j-1)*sine(j-1))
            if(hr(i-1,j  ) .ne. c0 .or. hr(i-1,j-1) .ne. c0)
     $        cfw(i,j) = cfw(i,j)
     $        +fxd*dxtr(i)*(hr(i-1,j)*sine(j)-hr(i-1,j-1)*sine(j-1))
            cfn(i,j) = cfn(i,j)*cpf(i,j)
            cfs(i,j) = cfs(i,j)*cpf(i,j)
            cfe(i,j) = cfe(i,j)*cpf(i,j)
            cfw(i,j) = cfw(i,j)*cpf(i,j)
            cof(i,j) = cst(j)*dxt(i)*dyt(j)/cpf(i,j)
            cofis(isle) = cofis(isle)+cof(i,j)
390       continue
          cofis(isle) = c1/cofis(isle)
400     continue

*pdir serial
#ifdef clinic_bering
        do 700 isle=2,nisle
#else
        do 700 isle=1,nisle
#endif
*vdir nodep
          do 690 n=1,nippts(isle)
            i = iperm(iofs(isle)+n)
            j = jperm(iofs(isle)+n)
            cof(i,j) = cof(i,j)*cofis(isle)
690       continue
700     continue
# ifdef cyclic

        do 800 j=1,jmt
          cof(1,j)   = c0
          cof(imt,j) = c0
800     continue
# endif
#endif
*pdir end serial
      endif

c-----------------------------------------------------------------------
c     normalize vorticity "ztd"
c-----------------------------------------------------------------------

*pdir parcase
      do 900 j=1,jmt
        do 890 i=1,imt
          ztd(i,j) = ztd(i,j)*cpf(i,j)
890     continue
900   continue

c-----------------------------------------------------------------------
c     Remove oget calls from original Mom 1.1 code
c-----------------------------------------------------------------------

c-----------------------------------------------------------------------
c     estimate a first guess by extrapolating the two
c     previous solutions forward in time.
c-----------------------------------------------------------------------

*pdir case
      fxa=c1
      if (mixts .or. mxpas2) fxa=p5
      G_fxa = fxa
      crtp = crit*fxa
      do 1000 j=1,jmt
        do 990 i=1,imt
          dum(i,j) = fxa*(c2*ptd(i,j,ld)-ptd(i,j,ldb))
990     continue
1000  continue
#ifdef cyclic
c
c     set cyclic bc
c
      do 1110 j=2,jmtm1
        dum(1,j)   = dum(imtm1,j)
        dum(imt,j) = dum(2,j)
1110  continue
#endif
*pdir case

c-----------------------------------------------------------------------
c     compute convergence criterion & find initial residuals
c-----------------------------------------------------------------------

      do 1200 j=1,jmt
        do 1190 i=1,imt
          res(i,j) = c0
1190    continue
1200  continue
*pdir end case
c
*pdir pardo for
*pdir private(j,i)
      do 1300 j=2,jmtm1
        do 1290 i=2,imtm1
c
          res(i,j) = cfn(i,j)*dum(i,j+1) +
     $               cfs(i,j)*dum(i,j-1) +
     $               cfe(i,j)*dum(i+1,j) +
     $               cfw(i,j)*dum(i-1,j) -
     $               dum(i,j) - ztd(i,j)
#ifdef islands
          res(i,j) = res(i,j)*cof(i,j)
#endif
1290    continue
1300  continue
*pdir serial
      fxa = G_fxa
      crtp = crit*fxa
#ifdef islands

c     find initial island residual using a line integral.
c      update res(i,j) on perimeter & interior of island

#ifdef clinic_bering
      do 1400 isle=2,nisle
#else
      do 1400 isle=1,nisle
#endif
        resis = c0
        do 1360 n=1,nippts(isle)
          i = iperm(iofs(isle)+n)
          j = jperm(iofs(isle)+n)
          resis = resis + res(i,j)
1360    continue
        do 1370 n=1,nippts(isle)
          i = iperm(iofs(isle)+n)
          j = jperm(iofs(isle)+n)
          res(i,j) = resis
1370    continue
1400  continue
#endif
#ifdef cyclic
c
c     set cyclic bc
c
      do 1500 j=2,jmtm1
        res(1,j)   = res(imtm1,j)
        res(imt,j) = res(2,j)
1500  continue
#endif
c
#ifdef northpole
      do 1650 i=2,imtm1
        res(i,jmt) = c0
 1650 continue
# ifdef cyclic
      res(  1,jmt) = res(imtm1,jmt)
      res(imt,jmt) = res(    2,jmt)
# endif
#endif
c
c
c     initialize beta & gdir
c
      beta = c0
      do 1700 j=1,jmt
        do 1690 i=1,imt
          gdir(i,j) = c0
1690    continue
1700  continue
c
c-----------------------------------------------------------------------
c     begin iteration loop using conjugate gradient technique
c-----------------------------------------------------------------------
c
      mscan=0
*pdir end serial
1701  continue
*pdir serial
      mscan = mscan + 1
      resmax = c0
*pdir end serial
c
c-----------------------------------------------------------------------
c     compute field of residuals
c-----------------------------------------------------------------------
c
*pdir pardo for
*pdir private(j,i)
      do 1800 j=2,jmtm1
        do 1790 i=2,imtm1
          gdir(i,j) = cfn(i,j)*res(i,j+1) +
     $                cfs(i,j)*res(i,j-1) +
     $                cfe(i,j)*res(i+1,j) +
     $                cfw(i,j)*res(i-1,j) -
     $                res(i,j)
#ifdef islands
          gdir(i,j) = gdir(i,j)*cof(i,j)
#endif
1790    continue
1800  continue
*pdir serial
#ifdef islands
c
c     find island residuals using a line integral.
c     update gdir on perimeter & interior of island
c
#ifdef clinic_bering
      do 1900 isle=2,nisle
#else
      do 1900 isle=1,nisle
#endif
        resis = c0
        do 1860 n=1,nippts(isle)
          i = iperm(iofs(isle)+n)
          j = jperm(iofs(isle)+n)
          resis = resis + gdir(i,j)
1860    continue
        do 1870 n=1,nippts(isle)
          i = iperm(iofs(isle)+n)
          j = jperm(iofs(isle)+n)
          gdir(i,j) = resis
1870    continue
1900  continue
#endif
*pdir end serial
c
*pdir pardo for
*pdir private(j,i)
      do 2100 j=2,jmtm1
#ifdef cyclic
c
c     set cyclic condition
c
        gdir(1,j)   = gdir(imtm1,j)
        gdir(imt,j) = gdir(2,j)
#endif
        asum(j) = c0
        do 2090 i=2,imtm1
          asum(j) = asum(j) + gdir(i,j)*res(i,j)
2090    continue
2100  continue
c
*pdir serial
      apr4 = c0
      do 2200 j=2,jmtm1
        apr4 = apr4 + asum(j)
2200  continue
c
      if (mscan .gt. 1) then
        if (oapr .ne. c0) then
          beta = apr4/oapr
        else
          beta = c0
        endif
      endif
*pdir end serial
c
c-----------------------------------------------------------------------
c     calculate new values for hdir and fdir
c-----------------------------------------------------------------------
c

#ifdef new_hdir_fdir
*pdir pardo for
*pdir private(j,i)
      do 2300 j=2,jmtm1
        asum(j) = c0
        hdir(1,j)   = res(1,j)  + beta*hdir(1,j)
        fdir(1,j)   = gdir(1,j) + beta*fdir(1,j)
        do 2290 i=2,imtm1
          hdir(i,j)   = res(i,j)  + beta*hdir(i,j)
          fdir(i,j)   = gdir(i,j) + beta*fdir(i,j)
          asum(j)     = asum(j)   + fdir(i,j)*fdir(i,j)
2290    continue
        hdir(imt,j)   = res(imt,j)  + beta*hdir(imt,j)
        fdir(imt,j)   = gdir(imt,j) + beta*fdir(imt,j)
2300  continue
#else
*pdir pardo for
*pdir private(j,i)
      do 2300 j=2,jmtm1
        do 2290 i=1,imt
          hdir(i,j)   = res(i,j)  + beta*hdir(i,j)
          fdir(i,j)   = gdir(i,j) + beta*fdir(i,j)
2290    continue
2300  continue
c
*pdir pardo for
*pdir private(j,i)
      do 2400 j=2,jmtm1
        asum(j) = c0
        do 2390 i=2,imtm1
          asum(j) = asum(j) + fdir(i,j)*fdir(i,j)
2390    continue
2400  continue
#endif

c
*pdir serial
      oapr = apr4
      apr2 = c0
      do 2500 j=2,jmtm1
        apr2 = apr2 + asum(j)
2500  continue
c
c-----------------------------------------------------------------------
c     calculate stepsize (asor) & make a correction to ptd res
c-----------------------------------------------------------------------
c
      if (apr2 .ne. c0) then
        asor = - apr4/apr2
      else
        asor = c0
      endif
*pdir end serial
c
*pdir pardo for
*pdir private(j,i)
      do 2600 j=2,jmtm1
        do 2590 i=1,imt
          dum(i,j) = dum(i,j) + asor*hdir(i,j)
          res(i,j) = res(i,j) + asor*fdir(i,j)
2590    continue
#ifdef cyclic
c
c     set cyclic condition
c
        res(1,j)   = res(imtm1,j)
        res(imt,j) = res(2,j)
#endif
2600  continue
c
c-----------------------------------------------------------------------
c     find the maximum absolute residual to determine convergence
c-----------------------------------------------------------------------
c
      Xresmax = c0
cpdir pardo for
cpdir private(j,i,xresmax)
*pdir serial
      do 2800 j=3,jscan
        do 2790 i=2,imtm1
#ifdef prnt_resmax
          ares = abs(res(i,j))
          if (ares.gt.Xresmax) then
             iresmx  = i
             jresmx  = j
             Xresmax = ares
          endif
#else
          Xresmax = max(abs(res(i,j)), Xresmax)
#endif
2790    continue
2800  continue
cpdir critical
      resmax = max(resmax,Xresmax)
*pdir end serial
cpdir end critical
*pdir barrier
c
c-----------------------------------------------------------------------
c      take another iteration unless the max residual < crtp or
c      the number of scans reaches mxscan
c-----------------------------------------------------------------------
c
      if (resmax .ge. crtp .and. mscan .lt. mxscan) go to 1701

#ifdef prnt_resmax
      Xresmxp = Xresmax * 1.0e-12
      if (stdout > 0) write(stdout,2811) iresmx,jresmx,Xresmxp
 2811 format(' At (',i3,',',i2,') we find the maximum residual of '
     &       e12.6,' Sverdrups')
#endif
c
c=======================================================================
c     end of the iteration loop
c=======================================================================
*pdir serial
c
c
#ifdef northpole
c
c---------------------------------------------------------
c  new ptd at north pole (normalize coefficients by cpf)
c---------------------------------------------------------
c
      apole = c0
      bpole = c0
      cpole = c0
 
      do 2950 i=2,imtm1
#ifdef new_abc_pole
        apole = apole+dxt2hr(i)
        bpole = bpole+dxt2hr(i)*dum(i,jmtm1)
        cpole = cpole-dxuyup(i)*zu(i,jmtm1)
#else
        apole = apole+c2*dxt(i)/(h(i,jmtm1)+h(i-1,jmtm1))
        bpole = bpole+c2*dxt(i)*dum(i,jmtm1)/(h(i,jmtm1)+h(i-1,jmtm1))
        cpole = cpole-dxu(i)*dyu(jmtm1)*zu(i,jmtm1)
#endif
 2950 continue
 
      do 2975 i=2,imtm1
        dum(i,jmt) = (bpole+cpole)/apole
 2975 continue
 
# ifdef cyclic
      dum(  1,jmt) = dum(imtm1,jmt)
      dum(imt,jmt) = dum(    2,jmt)
# endif
c
#endif
c
c
c-----------------------------------------------------------------------
c     update the stream function based upon the relaxation solution
c-----------------------------------------------------------------------
c
      if (.not. mxpas2) then
        do 3100 j=1,jmt
          do 3090 i=1,imt
            res(i,j)  = p(i,j,2) + dum(i,j)
            p(i,j,2)  = p(i,j,1)
            p(i,j,1)  = res(i,j)
3090      continue
3100    continue
      else
        do 3200 j=1,jmt
          do 3190 i=1,imt
            p(i,j,1) = p(i,j,2) + dum(i,j)
3190      continue
3200    continue
      endif
c
c-----------------------------------------------------------------------
c
      if (.not.mixts) then
        do 13 j=1,jmt
          do 13 i=1,imt
            ptd(i,j,ldb) = dum(i,j)
13      continue
      endif
 
c-----------------------------------------------------------------------
c     save ptd to compute 1st guess for relaxation next timestep
c     (..note.. on 1st pass of euler backward timestep, bypass this
c            save, since it will be done on the 2nd pass)
c     (..note.. on a mixing timestep, alter ptd to be consistent with
c            normal, leap-frog stepping)
c-----------------------------------------------------------------------
 
      if (.not.(mixts .and. eb)) then
c
      if (mxpas2. or. mixts) then
        do 3300 j=1,jmt
          do 3290 i=1,imt
            ptd(i,j,ldb) = c2*dum(i,j)
3290      continue
3300    continue
      endif
 
c-----------------------------------------------------------------------
c      Remove call oput from original Mom 1.1 code
c-----------------------------------------------------------------------
 
      end if
*pdir end serial
#include "fini.h"
      R_FINI_
      return
      end
 
c--------------------------------------------------------------------------
c    $Id: congr5mpp.F,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c    Revision 1.3  1996/05/16  02:05:47  njn01
c--------------------------------------------------------------------------
