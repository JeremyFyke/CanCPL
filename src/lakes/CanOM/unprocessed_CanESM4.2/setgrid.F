#include "CPP_I"
#include "CPP_I_ocean"
      subroutine cmesh (dx, apb, amb, wid, n, ndir)
#include "top.h"

c=======================================================================
c
c                   c-o-s-i-n-e   m-e-s-h
c
c     calculate variable width spacings "dx" in domain of width "wid"
c     which is imbedded between fine & coarse resolution domains on
c     either side. the variation of "dx" between fine & coarse
c     resolutions follows a cosine.
c
c     inputs:
c
c     apb=a+b = coarse resolution
c     amb=a-b = fine resolution
c     wid = width between coarse & fine resolution
c     ndir = (1,-1) = spacing (inc,dec) with increasing index
c
c     outputs:
c
c     dx = variable width spacings
c     n  = number of variable spaces calculated to span wid
c        = 2 * wid / ( coarse + fine resoultion)
c
c=======================================================================

#include "param.h"
#include "scalar.h"

      integer n, ndir
      real apb, amb, wid
      real dx(1000)
      real a, b, c, frac, rn
      integer i, ii

      R_START_
#include "start.h"  /* This contains executable statements */
      a     = p5*(apb+amb)
      b     = p5*(apb-amb)
      c     = (wid/a) + 0.001
      n     = c
      rn    = c1/float(n)

      do 100 ii=1,n
        if (ndir .eq. 1)  then
          i = n+1-ii
        elseif (ndir .eq. -1) then
          i = ii
        else
          if (stdout > 0) then
            write (stdout, 9009) ndir
            write (stderr, 9009) ndir
          endif
          stop ' cmesh1'
        endif
        dx(i) = a + b*cos(pi*rn*(ii-p5))
100   continue
      if (stdout > 0) write (stdout,9000) apb, amb, wid, c

      frac = c-int(c)
      if (frac .gt. 0.01*a) then
        if (stdout > 0) then
          write (stdout, 9010)
          write (stderr, 9010)
        endif
        stop ' cmesh  '
      endif
#include "fini.h"
      R_FINI_
      return
9000  format (/1x,'max res=',e11.4,'  min res=',e11.4,'  width=',e11.4,
     $'  number of grid boxes=',e14.7)
9009  format (/' error => "ndir" =',i8,' but should be 1 or -1 '/)
9010  format (/' error => non integral number of boxes in "wid"'/)
      end
      subroutine grids
#include "top.h"

c=======================================================================
c
c     calculate all grid related items
c
c=======================================================================

#include "param.h"
#ifndef implicitvmix
# include "accel.h"
#endif
#include "coord.h"
#include "grdvar.h"
#include "scalar.h"
      integer i, j, k
      real sumdy

      R_START_
#include "start.h"  /* This contains executable statements */
c-----------------------------------------------------------------------
c     set width & height of grid boxes (in degrees)
c-----------------------------------------------------------------------

      call mesh (dxt, dyt)

c-----------------------------------------------------------------------
c     set latitudes & longitudes of "t" & "u,v" grid points (in degrees)
c-----------------------------------------------------------------------

      xt(1) = stlon + p5*dxt(1)
      xu(1) = stlon + dxt(1)
      do 100 i=2,imt
        xt(i) = xt(i-1) +  p5*(dxt(i) + dxt(i-1))
        xu(i) = xu(i-1) +  dxt(i)
100   continue

      yt(1) = stlat + p5*dyt(1)
      yu(1) = stlat + dyt(1)
      do 200 j=2,jmt
        yt(j) = yt(j-1) +  p5*(dyt(j) + dyt(j-1))
        yu(j) = yu(j-1) +  dyt(j)
200   continue

c     convert to centimeters

      do 300 j=1,jmt
        dyt(j) = dyt(j)*radius/radian
300   continue

      do 400 i=1,imt
        dxt(i) = dxt(i)*radius/radian
400   continue

#ifdef cyclic
c     set cyclic conditions on dxt

      dxt(1)=dxt(imtm1)
      dxt(imt)=dxt(2)
#endif

c-----------------------------------------------------------------------
c     compute auxiliary arrays based upon the spacing specified above
c-----------------------------------------------------------------------

      do 500 k=1,km
        c2dzt(k) = c2*dzt(k)
        dzt2r(k) = c1/c2dzt(k)
        dzt4r(k) = p5*dzt2r(k)
        dzt4rc(k)= dzt4r(k)*1.0e10
500   continue

      dzw(0) = p5*dzt(1)
      zw(1)  = dzt(1)
      do 600 k=2,km
        dzw(k-1) = p5*(dzt(k-1)+dzt(k))
        zw(k)    = zw(k-1)+dzt(k)
600   continue

      dzw(km)   = p5*dzt(km)
      dzwr(km)  = c1/dzw(km)
      dzw2r(km) = p5/dzw(km)
      zt(1)     = dzw(0)

      do 700 k=1,km
        dzwr(k-1)  = c1/dzw(k-1)
        dzw2r(k-1) = p5/dzw(k-1)
        zt(k+1)  = zt(k) + dzw(k)
700   continue

      do 800 k=1,km
#if defined implicitvmix || defined isopycmix
        dztur(k) = c1/(dzw(k-1)*dzt(k))
        dztlr(k) = c1/(dzw(k)*dzt(k))
#endif
        dztr(k)  = c1/dzt(k)
800   continue

      phi(1)   = yu(1)/radian
      phit(1)  = phi(1) - p5*dyt(1)/radius
      sumdy    = phi(1)
      dyu(jmt) = dyt(jmt)

      do 900 j=1,jmt
        if (j .ne. jmt) dyu(j) = p5*(dyt(j)+dyt(j+1))
        dytr(j)  = c1/dyt(j)
        dyt2r(j) = p5/dyt(j)
        dyt4r(j) = p25/dyt(j)
        dyur(j)  = c1/dyu(j)
        dyu2r(j) = p5/dyu(j)
        dyu4r(j) = p25/dyu(j)
        if (j .ne. jmt) sumdy = sumdy + dyt(j+1)/radius
        if (j .ne. jmt) phi(j+1) = sumdy
        if (j .ne. 1) phit(j) = p5*(phi(j-1)+phi(j))
        cst(j)  = cos(phit(j))
        csu(j)  = cos(phi (j))
        sine(j) = sin(phi(j))
        cstr(j) = c1/cst(j)
        csur(j) = c1/csu(j)
        tng(j)  = sine(j)/csu(j)
#ifndef nohilats
        tanra(j)= tng(j)/radius
#endif
900   continue

      do j=1,jmt
        csdyt(j) = cst(j)*dyt(j)
        csdytr(j) = 1./csdyt(j)
        csdyt2r(j) = p5*csdytr(j) 
        csdyu(j) = csu(j)*dyu(j)
        csdyur(j) = 1./csdyu(j)
      enddo

      dxu(imt)=dxt(imt)
#ifdef cyclic
      dxu(imt)=p5*(dxt(2)+dxt(3))
#endif

      do 1000 i=1,imt
        if (i .ne. imt) dxu(i) = p5*(dxt(i)+dxt(i+1))
        dxtr(i)  = c1/dxt(i)
        dxt2r(i) = p5/dxt(i)
        dxt4r(i) = p25/dxt(i)
        dxur(i)  = c1/dxu(i)
        dxu2r(i) = p5/dxu(i)
        dxu4r(i) = p25/dxu(i)
1000  continue

#ifndef implicitvmix
c     for convection code, compute values needed to include effects
c     of tracer timestep acceleration on effective layer thicknesses
c
      do 1100 k=1,km
c        dztxcl(k) = dzt(k)/dtxcel(k)

c KZ at this point dtxcel is not yet defined
c it gets values in parami, called after oinit1
c
         dztxcl(k) = dzt(k)/ 1.0
1100  continue

# ifndef fullconvect
c KZ 1999/03/22
      do 1200 k=1,kmm1
        dzwxcl(k) = c1/(dztxcl(k)+dztxcl(k+1))
1200  continue
      dzwxcl(km) = c0

# endif  /* NOT fullconvect */
#endif   /* NOT implicitvmix */

c-----------------------------------------------------------------------
c     print grid related arrays
c-----------------------------------------------------------------------

      if (stdout > 0) then
        write (stdout,9101)
        write (stdout,9001) dzt
        write (stdout,9102)
        write (stdout,9001) dzw
        write (stdout,9103)
        write (stdout,9001) zw
        write (stdout,9104)
        write (stdout,9001) zt
        write (stdout,9105)
        write (stdout,9001) yt
        write (stdout,9106)
        write (stdout,9001) yu
        write (stdout,9107)
        write (stdout,9001) (xt(i),i=1,10)
        write (stdout,9001) (xt(i),i=imt-9,imt)
        write (stdout,9108)
        write (stdout,9001) (xu(i),i=1,10)
        write (stdout,9001) (xu(i),i=imt-9,imt)
      endif

#include "fini.h"
      R_FINI_
      return

9001  format (1x,10g13.5)
9101  format (/,' "t" grid box thickness (cm): "dzt(k) k=1..km"')
9102  format (/,' "w" grid box thickness (cm): ',
     $        '"dzw(k) k=0..km"')
9103  format (/,' depth to "t" box bottom (cm): "zw(k) k=1..km"')
9104  format (/,' depth to "t" & "u,v" grid points (cm): "zt(k) ',
     $        'k=1..kmp1"')
9105  format (/,' latitude of t,s points (deg): "yt(j) j=1,jmt"')
9106  format (/,' latitude of u,v points (deg): "yu(j) j=1,jmt"')
9107  format (/,' longitude of t,s points (deg): "xt(i) i=1,imt"')
9108  format (/,' longitude of u,v points (deg): "xu(i) i=1,imt"')

      end
 
      integer function indp(c, ca, ia)

c=======================================================================
c
c     indp = index of nearest data point
c
c     inputs:
c
c     c      = arbitrary data point...same units as ca
c     ca     = array of data points  (must be monotonically increasing)
c     ia     = dimension of ca
c
c     output:
c
c     indp =  index of nearest data point to "c"
c             if "c" is outside the domain of "ca" then indp is set to
c             1 or ia depending on  whether c(1) or c(ia) is closest
c
c             note: if "ca" is dimensioned ca(0:ia) in the calling
c                   program, then the returned index should be reduced
c                   by one to account for the zero base.
c
c     example:
c
c     let model depths be defined by the following:
c     parameter (km=5)
c     dimension z(km)
c     data z /5.0, 10.0, 50.0, 100.0, 250.0/
c
c     k1 = indp (12.5, z, km)
c     k2 = indp (0.0, z, km)
c
c     k1 would be set to 2, & k2 would be set to 1 so that
c     z(k1) would be the nearest data point to 12.5 and z(k2) would
c     be the nearest data point to 0.0
c
c=======================================================================

      real ca(ia)

      if (c .lt. ca(1) .or. c .gt. ca(ia)) then
        if (c .lt. ca(1))  indp = 1
        if (c .gt. ca(ia)) indp = ia
#include "fini.h"
      R_FINI_
        return
      else
        do 10 i=2,ia
          if (c .le. ca(i)) then
            indp = i
            if (ca(i)-c .gt. c-ca(i-1)) indp = i-1
            go to 11
          endif
10      continue
11      continue
      endif
#include "fini.h"
      R_FINI_
      return
      end
      subroutine mesh (dx, dy)
#include "top.h"

c=======================================================================
c
c     construct grid spacing "dx" & "dy" by building up "nxres"
c     and "nyres" sub domains
c
c     inputs:     see "coord.h"
c
c     outputs:
c
c     dx = array of longitudinal widths of "t" boxes
c     dy = array of latitudinal heights of "t" boxes
c     see "coord.h" for others
c
c=======================================================================

#include "param.h"
#include "iounit.h"
#include "coord.h"
      real dx(imt), dy(jmt)
      integer i, j, l, m, n
      real sum, xe, xs

      R_START_
#include "start.h"  /* This contains executable statements */
c-----------------------------------------------------------------------
c     construct longitudinal domains
c-----------------------------------------------------------------------

      m  = 1
      xs = stlon
      do 30 l=1,nxres
        if (stdout > 0) write (stdout,'(/,1x,a22,i2)')
     &                  'longitude section # ', l
        call cmesh (dx(m), xmax(l), xmin(l), xwid(l), n, idir(l))
        sum = c0
        do 20 i=m,m+n-1
          sum = sum + dx(i)
20      continue
        xe = xs + sum
        if (stdout > 0) then
          write (stdout,'(/,1x,a21,g14.7,a3,g14.7)')
     $           'longitudinal domain: ', xs, '==>', xe
          write (stdout,'(/,1x,a5)')  ' dxt='
          write (stdout,'(1x,10g12.6)') (dx(m+i-1),i=1,10)
        endif
        xs = xe
        m = m + n
30    continue

c-----------------------------------------------------------------------
c     construct latitudinal domains
c-----------------------------------------------------------------------

#if  defined model192x96v5 || defined model192x96l29_3x3v2 || defined model192x96l33v1

c     Setup 'dy' grid for 192x96 ocean model

         dy(48) =  1.8558971
         dy(47) =  1.8558971
         dy(46) =  1.8558988
         dy(45) =  1.8558988
         dy(44) =  1.8559029
         dy(43) =  1.8559029
         dy(42) =  1.8559088
         dy(41) =  1.8559088
         dy(40) =  1.8559171
         dy(39) =  1.8559171
         dy(38) =  1.8559282
         dy(37) =  1.8559282
         dy(36) =  1.8559423
         dy(35) =  1.8559423
         dy(34) =  1.8559600
         dy(33) =  1.8559600
         dy(32) =  1.8559822
         dy(31) =  1.8559822
         dy(30) =  1.8560102
         dy(29) =  1.8560102
         dy(28) =  1.8560455
         dy(27) =  1.8560455
         dy(26) =  1.8560900
         dy(25) =  1.8560900
         dy(24) =  1.8561472
         dy(23) =  1.8561472
         dy(22) =  1.8562220
         dy(21) =  1.8562220
         dy(20) =  1.8563219
         dy(19) =  1.8563219
         dy(18) =  1.8564589
         dy(17) =  1.8564589
         dy(16) =  1.8566537
         dy(15) =  1.8566537
         dy(14) =  1.8569426
         dy(13) =  1.8569426
         dy(12) =  1.8573981
         dy(11) =  1.8573981
         dy(10) =  1.8581780
         dy( 9) =  1.8581780
         dy( 8) =  1.8596864
         dy( 7) =  1.8596864
         dy( 6) =  1.8632406
         dy( 5) =  1.8632406
         dy( 4) =  1.8757045
         dy( 3) =  1.8757045
         dy( 2) =  2.2755630
         dy( 1) =  2.2755630
 
      do 50 j  = 1,48
         dy(j+48) = dy(49-j)
  50  continue

      dy(96) = dy(96) + dy(96)

#endif

#if  defined model256x192l29  || defined model256x192l33v1  || defined model256x192l40v1 || defined model256x192l45v1

c     Setup 'dy' grid for 256x192 ocean model


      dy( 1) = 1.140747690084239707d0
      dy( 2) = 1.140747690084239707d0
      dy( 3) = 1.140747690084239707d0
      dy( 4) =  .940240837188885847d0
      dy( 5) =  .940240837188885847d0
      dy( 6) =  .940240837188885847d0
      dy( 7) =  .934003384881388343d0
      dy( 8) =  .934003384881388343d0
      dy( 9) =  .934003384881388343d0
      dy(10) =  .932224406496573010d0
      dy(11) =  .932224406496573010d0
      dy(12) =  .932224406496573010d0
      dy(13) =  .931469947848119317d0
      dy(14) =  .931469947848119317d0
      dy(15) =  .931469947848119317d0
      dy(16) =  .931079594919789089d0
      dy(17) =  .931079594919789089d0
      dy(18) =  .931079594919789089d0
      dy(19) =  .930851444413391960d0
      dy(20) =  .930851444413391960d0
      dy(21) =  .930851444413391960d0
      dy(22) =  .930706563613223126d0
      dy(23) =  .930706563613223126d0
      dy(24) =  .930706563613223126d0
      dy(25) =  .930608848136946221d0
      dy(26) =  .930608848136946221d0
      dy(27) =  .930608848136946221d0
      dy(28) =  .930539858667527198d0
      dy(29) =  .930539858667527198d0
      dy(30) =  .930539858667527198d0
      dy(31) =  .930489371502422613d0
      dy(32) =  .930489371502422613d0
      dy(33) =  .930489371502422613d0
      dy(34) =  .930451344770932054d0
      dy(35) =  .930451344770932054d0
      dy(36) =  .930451344770932054d0
      dy(37) =  .930422020962799023d0
      dy(38) =  .930422020962799023d0
      dy(39) =  .930422020962799023d0
      dy(40) =  .930398963495541409d0
      dy(41) =  .930398963495541409d0
      dy(42) =  .930398963495541409d0
      dy(43) =  .930380536311477102d0
      dy(44) =  .930380536311477102d0
      dy(45) =  .930380536311477102d0
      dy(46) =  .930365608003716260d0
      dy(47) =  .930365608003716260d0
      dy(48) =  .930365608003716260d0
      dy(49) =  .930353376180664271d0
      dy(50) =  .930353376180664271d0
      dy(51) =  .930353376180664271d0
      dy(52) =  .930343259290230207d0
      dy(53) =  .930343259290230207d0
      dy(54) =  .930343259290230207d0
      dy(55) =  .930334827836356681d0
      dy(56) =  .930334827836356681d0
      dy(57) =  .930334827836356681d0
      dy(58) =  .930327759411179955d0
      dy(59) =  .930327759411179955d0
      dy(60) =  .930327759411179955d0
      dy(61) =  .930321808569869346d0
      dy(62) =  .930321808569869346d0
      dy(63) =  .930321808569869346d0
      dy(64) =  .930316786214659630d0
      dy(65) =  .930316786214659630d0
      dy(66) =  .930316786214659630d0
      dy(67) =  .930312545206745001d0
      dy(68) =  .930312545206745001d0
      dy(69) =  .930312545206745001d0
      dy(70) =  .930308970168204241d0
      dy(71) =  .930308970168204241d0
      dy(72) =  .930308970168204241d0
      dy(73) =  .930305970140917537d0
      dy(74) =  .930305970140917537d0
      dy(75) =  .930305970140917537d0
      dy(76) =  .930303473241137824d0
      dy(77) =  .930303473241137824d0
      dy(78) =  .930303473241137824d0
      dy(79) =  .930301422731053207d0
      dy(80) =  .930301422731053207d0
      dy(81) =  .930301422731053207d0
      dy(82) =  .930299774114574318d0
      dy(83) =  .930299774114574318d0
      dy(84) =  .930299774114574318d0
      dy(85) =  .930298492988360537d0
      dy(86) =  .930298492988360537d0
      dy(87) =  .930298492988360537d0
      dy(88) =  .930297553461674198d0
      dy(89) =  .930297553461674198d0
      dy(90) =  .930297553461674198d0
      dy(91) =  .930296937016231063d0
      dy(92) =  .930296937016231063d0
      dy(93) =  .930296937016231063d0
      dy(94) =  .930296631717291156d0
      dy(95) =  .930296631717291156d0
      dy(96) =  .930296631717291156d0

      do 50 j  = 1,96
         dy(j+96) = dy(97-j)
  50  continue
                                                                                                                                                       
      dy(192) = dy(192) + dy(192)
                                                                                                                                                       
#endif

#include "fini.h"
      R_FINI_
      return
      end
c--------------------------------------------------------------------------
c    $Id: setgrid.F,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c--------------------------------------------------------------------------
