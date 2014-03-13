#include "CPP_I"
#include "CPP_I_ocean"

      subroutine upwset
#include "top.h"
 
c----------------------------------------------------------------------
c  Purpose:  Set up upwinding coefficients
c  -------
c
c  Author:   Julianna Chow
c  -------
c
c----------------------------------------------------------------------
c
#include "param.h"
#include "grdvar.h"
#include "upwnd.h"
      real dzc(0:kmp1), dxc(imtp1), dyc(jmtp1)
     &,         sumk(km,2), sumj(jmt,2), sumi(imt,2)
      integer k, i, j, j_reach

      R_START_
#include "start.h"  /* This contains executable statements */
c
c-----------------------------------------------------------------------
c     coefficients for the z-direction
c-----------------------------------------------------------------------
c
      do 61 k=1,km
        dzc(k)    = dzt(k)
        talf(k,1) = c0
        talf(k,2) = c0
        tbet(k,1) = c0
        tbet(k,2) = c0
        tgam(k,1) = c0
        tgam(k,2) = c0
        tdel(k,1) = c0
        tdel(k,2) = c0
61    continue
        dzc(0)    = dzc(1)
        dzc(kmp1) = dzc(km)
c
      do 60 k=1,km-1
        talf(k,1) =  dzc(k)*(c2*dzc(k)+dzc(k-1))/
     &             ((dzc(k)+dzc(k+1))*(dzc(k+1)+dzc(k-1)+c2*dzc(k)))
        tbet(k,1) =  dzc(k+1)*(c2*dzc(k)+dzc(k-1))/
     &             ((dzc(k)+dzc(k+1))*(dzc(k)+dzc(k-1)          ))
        tgam(k,1) = -(dzc(k)*dzc(k+1))/
     &             ((dzc(k)+dzc(k-1))*(dzc(k+1)+dzc(k-1)+c2*dzc(k)))
c
        talf(k,2) =  dzc(k)*(c2*dzc(k+1)+dzc(k+2))/
     &             ((dzc(k)+dzc(k+1))*(dzc(k+1)+dzc(k+2)            ))
        tbet(k,2) =  dzc(k+1)*(c2*dzc(k+1)+dzc(k+2))/
     &             ((dzc(k)+dzc(k+1))*(dzc(k)+dzc(k+2)+c2*dzc(k+1)))
        tdel(k,2) =-(dzc(k)*dzc(k+1))/
     &             ((dzc(k+1)+dzc(k+2))*(dzc(k)+dzc(k+2)+c2*dzc(k+1)))
60    continue
      tbet( 1,1) = tbet( 1,1) + tgam( 1,1)
      tgam( 1,1) = c0
 
      if (km .gt. 1) then
        talf(km-1,2) = talf(km-1,2) + tdel(km-1,2)
        tdel(km-1,2) = c0   
      endif 
c
        
      if (stdout > 0) then
        write (stdout,*) ' '
        write (stdout,*) ' print some upwinding coefficients:'
        write (stdout,*) ' '
        write (stdout,*) ' alf(1),bet(1),gam(1),sum(1),alf(2),',
     &    'bet(2),del(2),sum(2)'
      endif

      do 62 k=1,km
        sumk(k,1) = talf(k,1)+tbet(k,1)+tgam(k,1)
        sumk(k,2) = talf(k,2)+tbet(k,2)+tdel(k,2)
        if (stdout > 0)
     &    write (stdout,63) k,talf(k,1),tbet(k,1),tgam(k,1),sumk(k,1)
     &,                     talf(k,2),tbet(k,2),tdel(k,2),sumk(k,2)
62    continue
c
c-----------------------------------------------------------------------
c     coefficients for the x-direction
c-----------------------------------------------------------------------
c
      do i=1,imt
         dxc(i) = dxt(i)
         talfx(i,1) = c0
         tbetx(i,1) = c0
         tgamx(i,1) = c0
         tdelx(i,1) = c0
         talfx(i,2) = c0
         tbetx(i,2) = c0
         tgamx(i,2) = c0
         tdelx(i,2) = c0
      enddo
         dxc(imtp1) = dxc(imt) 

      do i=2,imtm1
         talfx(i,1) = dxc(i)*(c2*dxc(i)+dxc(i-1))/
     &               ((dxc(i)+dxc(i+1))*(dxc(i+1)+dxc(i-1)+c2*dxc(i)))
         tbetx(i,1) = dxc(i+1)*(c2*dxc(i)+dxc(i-1))/
     &               ((dxc(i)+dxc(i-1))*(dxc(i+1)+dxc(i)))
         tgamx(i,1) = -(dxc(i)*dxc(i+1))/
     &               ((dxc(i)+dxc(i-1))*(dxc(i+1)+dxc(i-1)+c2*dxc(i)))
         sumi(i,1) = talfx(i,1)+tbetx(i,1)+tgamx(i,1)
      enddo
c
      do i=1,imtm1
         talfx(i,2) = dxc(i)*(c2*dxc(i+1)+dxc(i+2))/
     &               ((dxc(i)+dxc(i+1))*(dxc(i+1)+dxc(i+2)))
         tbetx(i,2) = dxc(i+1)*(c2*dxc(i+1)+dxc(i+2))/
     &               ((dxc(i)+dxc(i+1))*(dxc(i)+c2*dxc(i+1)+dxc(i+2)))
         tdelx(i,2) = -(dxc(i)*dxc(i+1))/
     &               ((dxc(i+2)+dxc(i+1))*(dxc(i)+c2*dxc(i+1)+dxc(i+2)))
         sumi(i,2) = talfx(i,2)+tbetx(i,2)+tdelx(i,2)
      enddo
      
      i=2
      if (stdout > 0) then
        write (stdout,*) ' '
        write (stdout,*) ' alfx(1),betx(1),gamx(1),sum(1)',
     &  ',alfx(2),betx(2),delx(2),sum(2) '
        write (stdout,64) i,talfx(i,1),tbetx(i,1),tgamx(i,1),sumi(i,1)
     &,                     talfx(i,2),tbetx(i,2),tdelx(i,2),sumi(i,2)
        write (stdout,*) ' '
      endif
c
c-----------------------------------------------------------------------
c     coefficients for the y-direction
c-----------------------------------------------------------------------
c
      do j=1,jmt
         dyc(j) = dyt(j)
         talfy(j,1) = c0
         tbety(j,1) = c0
         tgamy(j,1) = c0
         tdely(j,1) = c0
         talfy(j,2) = c0
         tbety(j,2) = c0
         tgamy(j,2) = c0
         tdely(j,2) = c0
      enddo
      dyc(jmtp1) = dyc(jmt) 

c
      if (stdout > 0) then
        write (stdout,*) ' '
        write (stdout,*) ' alfy(1),bety(1),gamy(1),sum(1)',
     &  ',alfy(2),bety(2),dely(2),sum(2)'
      endif
      do j=2,jmtm1
         talfy(j,1) = dyc(j)*(c2*dyc(j)+dyc(j-1))/
     &               ((dyc(j)+dyc(j+1))*(dyc(j+1)+dyc(j-1)+c2*dyc(j)))
         tbety(j,1) = dyc(j+1)*(c2*dyc(j)+dyc(j-1))/
     &               ((dyc(j)+dyc(j+1))*(dyc(j)+dyc(j-1)))
         tgamy(j,1) = -(dyc(j)*dyc(j+1))/
     &               ((dyc(j)+dyc(j-1))*(dyc(j+1)+dyc(j-1)+c2*dyc(j)))
         talfy(j,2) = dyc(j)*(c2*dyc(j+1)+dyc(j+2))/
     &               ((dyc(j)+dyc(j+1))*(dyc(j+1)+dyc(j+2)))
         tbety(j,2) = dyc(j+1)*(c2*dyc(j+1)+dyc(j+2))/
     &               ((dyc(j)+dyc(j+1))*(dyc(j)+c2*dyc(j+1)+dyc(j+2)))
         tdely(j,2) = -(dyc(j)*dyc(j+1))/
     &               ((dyc(j+2)+dyc(j+1))*(dyc(j)+c2*dyc(j+1)+dyc(j+2)))
      enddo
         talfy(1,1) = talfy(2,1)
         tbety(1,1) = tbety(2,1) 
         tgamy(1,1) = tgamy(2,1)
c
         talfy(1,2)   = talfy(2,2)
         tbety(1,2)   = tbety(2,2)
         tdely(1,2)   = tdely(2,2)
c
c-----------------------------------------------------------------------
c      Print information to stdout
c-----------------------------------------------------------------------
c
      j_reach = jmt
      if (jmt .gt. 50) then
          j_reach = 20
      endif
 
 
      do j=1, j_reach
        sumj(j,1) = talfy(j,1)+tbety(j,1)+tgamy(j,1)
        sumj(j,2) = talfy(j,2)+tbety(j,2)+tdely(j,2)
        if (stdout > 0) 
     &    write (stdout,65) j,talfy(j,1),tbety(j,1),tgamy(j,1),sumj(j,1)
     &,                       talfy(j,2),tbety(j,2),tdely(j,2),sumj(j,2)
      enddo


      if (jmt .gt. 50) then
        if (stdout > 0) write (stdout,*) ' '
        do j=jmt-j_reach, jmt
          sumj(j,1) = talfy(j,1)+tbety(j,1)+tgamy(j,1)
          sumj(j,2) = talfy(j,2)+tbety(j,2)+tdely(j,2)
          if (stdout > 0) 
     &    write (stdout,65) j,talfy(j,1),tbety(j,1),tgamy(j,1),sumj(j,1)
     &,                       talfy(j,2),tbety(j,2),tdely(j,2),sumj(j,2)
        enddo
      endif
 
      if (stdout > 0) write (stdout,*) ' '
 
#include "fini.h"
      R_FINI_
      return
63    format(2x,'k=',i2,2x,8f12.5)
64    format(2x,'i=',i2,2x,8f12.5)
65    format(2x,'j=',i3,2x,8f12.5)
      end
 
c----------------------------------------------------------------------
c  $Id: upwset.F,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c----------------------------------------------------------------------
