#include "CPP_I"
#include "CPP_I_ocean"

      subroutine eqstat
#include "top.h"

c      program eqstat
c
c     due to the simple UNIX linker, only one main program may
c     be in the directory at one time. To run this program, wipe out
c     the subroutine call & uncomment the program eqstat line. all other
c     main programs must be either removed from the directory or
c     commented out also!
c     note: this is no problem if "makefiles" are used for compiling
c           & linking.
c
c=======================================================================
c     calculate coefficients for "MOM" density computations
c
c       This program calculates the 9 coefficients of a third order
c     polynomial approximation to the equation of state for sea water.
c       The program yields coefficients that will compute density as a
c     function of temperature, and salinity, at predetermined depths,
c     as used in the subroutine "state" of the GFDL ocean model.
c     More specifically, the densities calculated from the ploynomial
c     formula are in the form of sigma anomalies.  The method is
c     taken from that described by Bryan & Cox (1972).
c       By default, the program uses the equation of state set by the
c     Joint Panel on Oceanographic Tables & Standards (UNESCO, 1981)
c     an described by Gill (1982).  An option exists to use the older
c     Knudsen-Ekman equation of state, as described by Fofonoff (1962),
c     if the user prefers.
c       Subroutine "lsqsl2" performs the iterative least-squares
c     polynomial fitting for the overdetermined system.  The algorithm
c     is outlined by Hanson and Lawson (1969), and the code looks as if
c     it has not be touched since that time.
c
c     references:
c        Bryan, K. & M. Cox, An approximate equation of state
c          for numerical models of ocean circulation, J. Phys.
c          Oceanogr., 2, 510-514, 1972.
c        Fofonoff, N., The Sea: Vol 1, (ed. M. Hill). Interscience,
c          New York, 1962, pp 3-30.
c        Gill, A., Atmosphere-Ocean Dynamics: International Geophysical
c          Series No. 30. Academic Press, London, 1982, pp 599-600.
c        Hanson, R., & C. Lawson, Extensions and applications of the
c          Householder algorithm for solving linear least squares
c          problems. Math. Comput., 23, 787-812, 1969.
c        UNESCO, 10th report of the joint panel on oceanographic tables
c          and standards. UNESCO Tech. Papers in Marine Sci. No. 36,
c          Paris, 1981.
c
c    ifdef options:
c     This code assumes use of potential temperature and the Unesco
c     equation of state. The options for the Knudsen EOS and insitu
c     temps were removed as they never are options that get used.
c
c    inputs:
c      The user needs only to specify the number of model levels "km"
c    and the model layer thicknesses [cm] "dzt(1..km)".
c    This information can be entered below via the same "dzt" data
c    statement contained in the "thick.h" file used in the compilation
c    of the GFDL ocean model.  The parameter "km" and constants "c0",
c    "c1", "c2", and "p5", can be set by including the "param.h" file
c     from the model as well.
c
c-----------------------------------------------------------------------
c
#include "param.h"
c
      real dzt(km)
c
      integer, parameter :: kx = 5, kxx = 2*kx, kk = kx*kxx 
      integer, parameter :: ksdim = kk+72 , krdim = kk+36 
c
      real a(kk,9), sigma(kk), sigman(kk), c(kk,9), x(9),
     $          sb(ksdim), r(krdim)
      real tmin(km), smin(km), tmax(km), smax(km),
     $          z(km), dd(km), ss(km), ab(13,km), ts(45,4),
     $          ta(kxx), sa(kxx), tp(kk), sp(kk), th(kk)

      integer i, j, k, nk, ka, ndim, nrow, ncol, in
      integer itmax, it, ieq, irank, nhdim, nn, nx
      integer n, ii, is, ie 

      real difz, dif, fkx, fi, t1, s1, tot, th1, fkk, d, s, t
      real densit, theta, tot1, tanom, sanom, eps, enorm, h
c
c-----------------------------------------------------------------------
c     annual mean temperature and annual mean salinity, obtained from 
c     Levitus (1982), will be used as reference temperature and salinity.
c     this replaces the use of range averages. because Levitus (1982)
c     provides potential temperature, a separate code is utilized to
c     compute the insitu temperature as a function of pressure, salinity,
c     and potential temperature. also, the annual mean values are available
c     down to 5500m. consequently, the values at 5500m are used for deeper 
c     levels. 
c
c     to  = annual mean insitu temperature (in degrees C) at 45 levels 
c           listed in zo (0m to 8000m)
c     toi = interpolated annual mean insitu temperature at model levels.
c           
c     so  = annual mean salinity (in parts per thousand) at 45 levels 
c           listed in zo (0m to 8000m)
c     soi = interpolated annual mean salinity at model levels.
c           
c     zo  = depth values at which to and so are given (in meters)
c-----------------------------------------------------------------------
c
      real to(45),so(45),toi(km),soi(km),zo(45)
c
      data to / 18.1000000,17.0084413,15.0054757,13.2613666,11.8665087,
     $          10.7812032, 9.9155939, 8.5034322, 7.3301131, 6.4363780,
     $           5.7123025, 5.1079683, 4.6136011, 4.1992364, 3.8650795,
     $           3.5911229, 3.3573049, 3.1434747, 2.9598478, 2.5964732, 
     $           2.3241066, 2.1484852, 1.9728637, 1.8489711, 1.7250785, 
     $           1.6329922, 1.5409060, 1.4705851, 1.4002643, 1.3416162, 
     $           1.2829681, 1.3087960, 1.3346238, 1.4299939, 1.5253639, 
     $           10*1.5253639 / 
      data so / 34.630, 34.900, 35.020, 35.030, 34.990, 34.930, 
     $          34.870, 34.760, 34.680, 34.630, 34.610, 34.600,
     $          34.600, 34.610, 34.630, 34.650, 34.670, 34.680,
     $          34.700, 34.720, 34.740, 34.745, 34.750, 34.745,
     $          34.740, 34.740, 34.740, 34.735, 34.730, 34.730,
     $          34.730, 34.730, 34.730, 34.725, 34.720, 10*34.720 /
      data zo /    0.0,   50.0,  100.0,  150.0,  200.0,  250.0,
     $           300.0,  400.0,  500.0,  600.0,  700.0,  800.0,
     $           900.0, 1000.0, 1100.0, 1200.0, 1300.0, 1400.0,
     $          1500.0, 1750.0, 2000.0, 2250.0, 2500.0, 2750.0,
     $          3000.0, 3250.0, 3500.0, 3750.0, 4000.0, 4250.0,
     $          4500.0, 4750.0, 5000.0, 5250.0, 5500.0, 5750.0,
     $          6000.0, 6250.0, 6500.0, 6750.0, 7000.0, 7250.0,
     $          7500.0, 7750.0, 8000.0 /
c
c
c
      double precision mpercm
      data  mpercm / 1.0d-2 /
c
#include "thick.h"
c
c
c  enter bounds for polynomial fit: at 33 levels from sfc to 8000 m.
c           ts(k,1)=lower bnd of t at z=(k-1)*250 meters
c           ts(k,2)=upper bnd of t          ""
c           ts(k,3)=lower bnd of s          ""
c           ts(k,4)=upper bnd of s          ""
c  The user should review the appropriateness of the "ts" values set
c  below, and modify them if the intended modelling application could
c  be expected to yield temperature and salinity values outside of the
c  "ts" ranges set by default.
c
c
c     the original MOM polynomial fit bounds were deleted. the new
c     bounds are defined at 45 levels. the lower bounds of insitu
c     temperature are the same as the original MOM. however, 
c     the upper bounds of insitu temperature for the polynomial fit are 
c     changed. In particular, the range is expanded for depth < 1500 
c     and contracted for deeper levels. also, the salinity range is 
c     expanded. for levels deeper than 5500m, the values at 5500m are 
c     used.
c
c     modification (03/24/93): to stay within the limits of the
c     polynomial expansion in MOM, the temperature range is expanded
c     by 2C (1C lower and 1C upper) for 1000m < depth < 4500m. also,
c     the salinity range is expanded by 0.8ppm (0.4ppm lower and 
c     0.4ppm upper) for 200m < depth < 600m. 
c
c     WGL Nov 1/99
c     Lower bounds for temperatures lowered to -2.0 degrees
c     for all temperatures.
c 
c     WGL Feb 14/01
c     Lower bound for salinity changed to allow for 26psu at surface.
c
c     data (ts(k,1),k=1,45) / 32*-2.0, 13*0.0 /
      data (ts(k,1),k=1,45) / 45*-2.0 /
      data (ts(k,2),k=1,45) / 38.2000000, 36.0168826, 32.0109514,
     $                        28.5227332, 25.7330174, 23.5624064, 
     $                        21.8311878, 19.0068644, 16.6602262, 
     $                        14.8727560, 13.4246050, 12.2159366,
     $                        11.2272022, 10.3984728,  9.7301590,
     $                         9.1822458,  8.7146098,  8.2869494, 
     $                         7.9196956,  7.1929464,  6.6482132, 
     $                         6.2969704,  5.9457274,  5.6979422, 
     $                         5.4501570,  5.2659844,  5.0818120,
     $                         4.9411702,  4.8005286,  4.6832324,  
     $                         4.5659362,  3.6175920,  2.6692476, 
     $                         2.8599878,  3.0507278, 10*3.0507278 / 
      data (ts(k,3),k=1,45) / 26.50, 28.54, 30.58, 31.62, 32.26,
     $                        33.30, 33.36, 33.48, 33.60, 33.64, 
     $                        34.08, 34.12, 34.16, 34.20, 34.28, 
     $                        34.36, 34.42, 34.46, 2*34.50, 
     $                        15*34.60, 10*34.60 /
      data (ts(k,4),k=1,45) / 40.76, 40.26, 39.46, 38.44, 37.72,
     $                        36.56, 36.38, 36.04, 35.76, 35.62, 
     $                        35.14, 35.08, 35.04, 35.02, 34.98,
     $                        34.94, 34.92, 34.90, 34.90, 34.94, 
     $                        34.88, 34.89, 34.90, 34.89, 34.88, 
     $                        34.88, 34.88, 34.87, 34.86, 34.86, 
     $                        34.86, 34.86, 34.86, 34.85, 34.84, 
     $                        10*34.84 / 
c
      R_START_
#include "start.h" /* This contains executable statements */
      do 5 k=1,45
        ts(k,3) = ts(k,3)-0.65
        ts(k,4) = ts(k,4)+0.65
   5  continue
c
c
c     z       = model levels (midpoint of model layers)
c     tmin, tmax, smin, smax = minimum and maximum in situ temperature
c               and salinity values which define the ranges to be used
c               when computing the polynomials at each model level
c     dd, ds  = increment between temperature and salinity values at
c               each model level to be used in constructing array of
c               temperature, salinity and density for curve fitting
c     ta, sa  = in situ temperature and salinity values available for
c               constructing array of data for curve fitting at each
c               model level
c     tp, sp  = in situ temperature and salinity values constructed from
c               all combinations of ta & sa
c     th      = potential temperature values associated with "tp" at a
c               given level and salinity
c     t1, s1, tot1, th1 = level mean insitu temp., salinity, density,
c               and potential temp. used in polynomial fitting
c     tot     = density (in sigma units) calculate from t1 and s1 at a
c               given model level
c     sigma   = insitu densities (in sigma units) calculated from "tp"
c               and "sp" values
c     sigman  = insitu density anomalies at a given level (formed by
c               subracting "tot" from sigma)
c     tanom, sanom = temperature and salinity anomalies used in loading
c               array "a" for use in lsqsl2 curve fitting
c     x       = the 9 polynomial coefficients
c     r, sb   = used only in lsqsl2
c
c=======================================================================
c
c
c     calculate depths of levels from dzt (converting dzt from cm
c     to meters) - the maximum allowable depth is 8000 meters
c
      z(1)= p5 * dzt(1) * mpercm
      do 100 k=2,km
        z(k) = z(k-1) + p5 * (dzt(k)+dzt(k-1)) * mpercm
100   continue
c
c     set the temperature and salinity ranges to be used for each
c     model level when performing the polynomial fitting
c
      do 200 k=1,km
c
c     because "ifix" truncates down its argument to an integer, the 
c     following statements are commented out and replaced by linear
c     interpolation to improve accuracy 
c
c
        do 180 i=1,45
          if (z(k) .le. zo(i)) then
            nk = i-1
            difz = z(k)-zo(nk)
            go to 190 
          endif
 180    continue
 190    continue
        dif = zo(nk+1)-zo(nk) 
        tmin(k) = (ts(nk,1)*(dif-difz)+ts(nk+1,1)*difz)/dif
        tmax(k) = (ts(nk,2)*(dif-difz)+ts(nk+1,2)*difz)/dif
        smin(k) = (ts(nk,3)*(dif-difz)+ts(nk+1,3)*difz)/dif
        smax(k) = (ts(nk,4)*(dif-difz)+ts(nk+1,4)*difz)/dif   
        toi(k) = (to(nk)*(dif-difz)+to(nk+1)*difz)/dif
        soi(k) = (so(nk)*(dif-difz)+so(nk+1)*difz)/dif
c
200   continue
c
c  write out model depths and ranges of temperatures & salinities over
c  which the polynomial approximations are computed.
c
      if (stdout > 0) then
        write (stdout,9060)
        write (stdout,9061)(z(i),tmin(i),tmax(i),smin(i),smax(i),i=1,km)
        write (stdout,9062)
      endif
c
c  set temperature and salinity increments to be used in creating
c  curve fitting array at each level (twice as many temperature values
c  than salinity values)
c
      fkx = kx
      do 300 k=1,km
        dd(k) = (tmax(k)-tmin(k)) / (c2*fkx-c1)
        ss(k) = (smax(k)-smin(k)) / (fkx-c1)
300   continue
c
c  loop over all model levels
c
      do 400 k=1,km
c
        do 340 i=1,kxx
          fi = i
          ta(i) = tmin(k) + (fi-c1)*dd(k)
          sa(i) = smin(k) + (fi-c1)*ss(k)
340     continue
c
c  load the "kxx" combinations of the 2*"kx" insitu temp. and "kx"
c  salinity values into "tp" and "sp"
c
        do 360 i=1,kxx
          do 350 j=1,kx
            ka = kx*i + j - kx
            tp(ka) = ta(i)
            sp(ka) = sa(j)
350       continue
360     continue
c
        t1  = c0
        s1  = c0
        tot = c0
        th1 = c0
        fkk = kk
c
c  calculate insitu density "sigma" for each t,s combintion at
c  this depth "d"
c
        do 370 ka=1,kk
          d = z(k)
          s = sp(ka)
          t = tp(ka)

c  "unesco" returns density (kg per m**3) from insitu temperature,
c  salinity, & depth (pressure) using the UNESCO equation of state

          call unesco(t,s,d,densit)

c-----------------------------------------------------
c     + 2.5d-2 was removed from Mom 1.1 sigma definition
c-----------------------------------------------------

          sigma(ka) = densit - 1.0d3

c  "potem" returns potential temp. from from insitu temperature,
c  salinity, & depth (pressure)

          call potem(t,s,d,theta)

          th(ka) = theta
          t1 = t1 + tp(ka)
          s1 = s1 + sp(ka)
          tot = tot + sigma(ka)
          th1 = th1 + th(ka)
370     continue
c
c  form layer averages "t1", "s1", "th1", and "tot1", and compute
c  reference density "tot" from "t1" and "s1" at this depth "d"
c
c
c     instead of range (or layer) averages of potential temperature and
c     salinity, annual mean values are used. 
c
        t1 = toi(k)
        s1 = soi(k)
        th1 = th1/fkk
        tot1 = tot/fkk
c
c       using toi, soi, and level depth (pressure), the reference 
c       potential temperature is computed
c
        call potem (t1,s1,d,theta)
        th1 = theta

c  "unesco" returns density from insitu temp., salinity, & depth
c  (pressure) using the UNESCO equation of state

        call unesco (t1, s1, d, densit)

c---------------------------------------------------
c     + 2.5d-2 was removed from Mom 1.1 tot definition
c---------------------------------------------------
c
        tot = densit - 1.0d3 
c
c
#ifndef insitu
c
c define insitu if using insitu temperatures (removes this line)
c
        t1 = th1
c
#endif
c
c  begin loading "ab" array with level averages
c
        ab(1,k) = z(k)
        ab(2,k) = tot
        ab(3,k) = t1
        ab(4,k) = s1
c
        do 380 ka=1,kk
#ifndef insitu
c
c define insitu (removes this line) if using insitu temperatures
c
          tp(ka) = th(ka)
#endif
c
c  create anomalies for temperature, salinity & density and
c  load work array "a" with the anomalies and their products
c
          tanom = tp(ka) - t1
          sanom = sp(ka) - s1
          sigman(ka) = sigma(ka) - tot
          a(ka,1) = tanom
          a(ka,2) = sanom
          a(ka,3) = tanom * tanom
          a(ka,4) = tanom * sanom
          a(ka,5) = sanom * sanom
          a(ka,6) = a(ka,3) * tanom
          a(ka,7) = a(ka,5) * tanom
          a(ka,8) = a(ka,3) * sanom
          a(ka,9) = a(ka,5) * sanom
380     continue
c
c     set the arguments used in call to "lsqsl2"
c     ndim = first dimension of array a
c     nrow =number of rows of array a
c     ncol = number of columns of array a
c     in = option number of lsqsl2
c     itmax = number of iterations
c
        ndim = 50
        nrow = kk
        ncol = 9
        in = 1
        itmax = 4
c
        it = 0
        ieq = 2
        irank = 0
        eps = 1.0e-7
        nhdim = 9
c
c   LSQL2 is  a Jet Propulsion Laboratory subroutine that
c   computes the least squares fit in an iterative manner for
c   overdetermined systems.
c
        call lsqsl2 (ndim, a, nrow, ncol, sigman, x, irank, in, itmax,
     $               it, ieq, enorm, eps, nhdim, h, c, r, sb)
c
        do 390 i=1,ncol
          ab(i+4,k) = x(i)
390     continue
c
400   continue
c
      nn = ncol + 4
      if (stdout > 0) then
        write (stdout, 9091)
        write (stdout, 9092) ((ab(i,j),i=1,nn),j=1,km)
        write (stdout, 9093)
      endif
c
c     write data statements to unit 50 ==> "dncoef.h"
c
      open (50,file='dncoef.h')
c
      write(50,9501)
c
      do 500 k=1,km
        ab(2,k) = 1.e-3 * ab(2,k)
        ab(4,k) = 1.e-3 * ab(4,k) - 0.035
        ab(5,k) = 1.e-3 * ab(5,k)
        ab(7,k) = 1.e-3 * ab(7,k)
        ab(10,k) = 1.e-3 * ab(10,k)
        ab( 9,k) = 1.e+3 * ab( 9,k)
        ab(11,k) = 1.e+3 * ab(11,k)
        ab(13,k) = 1.e+6 * ab(13,k)
500   continue
c
c   write out "to", "so", and "sigo" data statements
c
      do 800 k=1,km
        ab(2,k) = ab(2,k) * 1.e3
800   continue

      do 600 nx=2,4
        if (nx .eq. 2) write(50,9504)
        if (nx .eq. 2) write(50,9505)
        if (nx .eq. 3) write(50,9502)
        if (nx .eq. 4) write(50,9503)
        n = 0
        do 590 ii=1,99
          is = n+1
          ie = n+5
          if (ie .lt. km) then
            write(50,9510) (ab(nx,i),i=is,ie)
            n = ie
          else
            ie = km
            n = ie-is+1
            if (n .eq. 1) write(50,9511) (ab(nx,i),i=is,ie)
            if (n .eq. 2) write(50,9512) (ab(nx,i),i=is,ie)
            if (n .eq. 3) write(50,9513) (ab(nx,i),i=is,ie)
            if (n .eq. 4) write(50,9514) (ab(nx,i),i=is,ie)
            if (n .eq. 5) write(50,9515) (ab(nx,i),i=is,ie)
            goto 595 
          endif
590     continue
595     if (nx .eq. 2) write(50,9506)
600   continue
c
      do 700 k=1,km
        write(50,9521) k
        write(50,9522) (ab(i,k),i=5,8)
        write(50,9522) (ab(i,k),i=9,12)
        write(50,9523) ab(13,k)
700   continue
c
      write (50,9531)
      write (50,9532) (i, z(i),tmin(i),tmax(i),smin(i),smax(i),i=1,km)
      write (50,9533)
      write (50,9534) (ab(2,k),k=1,km)
      write (50,9535)
      close (50)
c
c =====================================================================
c
      stop
c
 9060 format(///6x,'level   tmin      tmax      smin      smax',/)
 9061 format(5x,f5.0,4f10.3)
 9062 format(///)
 9091 format(//,
     $' calculating coefficients for "MOM" density computations',/,
     $'   z    sig0    t    s       x1          x2         ',
     $'x3          x4          x5          x6          x7          x8',
     $'          x9',/)
 9092 format(//,f5.0,f8.4,f5.1,f6.2,9e12.5)
 9093 format(//,
     $' === a new "dncoef.h" has been created by this program === ')
c
 9501 format('c====================== include file "dncoef.h"',
     $  ' ==========================',/,'c',/,'c',/,
     $  'c     reference densities, normalized temperatures, ',
     $  'salinities, and',
     $  ' coefficients',/,'c     generated by program "eqstat" ',
     $  'which fits 3rd order polynomials',/,'c     to the equation ',
     $  'of state for each model level.',/,'c')
c
 9502 format(6x,'data to /',67x,i9)
 9503 format(6x,'data so /',67x,i9)
 9504 format('#ifdef kmix')
 9505 format(6x,'data sigo /')
 9506 format('#endif')
 9510 format(5x,'$',8x,5(f10.7,','))
 9511 format(5x,'$',8x,f10.7,'/',/'c')
 9512 format(5x,'$',8x,f10.7,',',f10.7,'/',/'c')
 9513 format(5x,'$',8x,2(f10.7,','),f10.7,'/',/'c')
 9514 format(5x,'$',8x,3(f10.7,','),f10.7,'/',/'c')
 9515 format(5x,'$',8x,4(f10.7,','),f10.7,'/',/'c')
 9521 format(6x,'data (c(',i2,',n),n=1,9)/')
 9522 format(5x,'$',9x,4(e13.7,','))
 9523 format(5x,'$',9x,e13.7,'/',/,'c')
 9531 format('c  the above coefficients were calculated using program ',
     $       '"eqstat"',
     $       /,'c  (employing the UNESCO equation of state)',
     $       /,'c  and are valid for the following depths and',
     $       ' T and S ranges',/,'c',t7,'k',t14,'depth',t27,'tmin',t37,
     $       'tmax',t52,'smin',t62,'smax')
 9532 format('c',t5,i3,t12,f7.2,'e2',t25,f7.3,t35,f7.3,t50,f7.4,
     $       t60,f7.4)
 9533 format('c',/,'c  the 3rd order polynomial will return density ',
     $       'departures [gm/cm**3] as',/,'c  a function of',
#ifdef insitu
     $       ' insitu ',
#else
     $       ' potential ',
#endif
     $       'temperature [deg C] & salinity [model units]',/,'c',
     $       '  (the below reference densities are the same as the ',
     $       'ones given in sigo',/,'c  data statement above)',/,'c',
     $       /,'c       k level reference densities (in sigma units):')
 9534 format('c  ',8f8.4)
 9535 format('c')
c
      end
      
      subroutine lsqsl2 (ndim,a,d,w,b,x,irank,in,itmax,it,ieq,enorm,eps1
     1,nhdim,h,aa,r,s)
#include "top.h"
#include "pconst.h"
c
c     this routine is a modification of lsqsol. march,1968. r. hanson.
c     linear least squares solution
c
c     this routine finds x such that the euclidean length of
c     (*) ax-b is a minimum.
c
c     here a has k rows and n columns, while b is a column vector with
c     k components.
c
c     an orthogonal matrix q is found so that qa is zero below
c     the main diagonal.
c     suppose that rank (a)=r
c     an orthogonal matrix s is found such that
c     qas=t is an r x n upper triangular matrix whose last n-r columns
c     are zero.
c     the system tz=c (c the first r components of qb) is then
c     solved. with w=sz, the solution may be expressed
c     as x = w + sy, where w is the solution of (*) of minimum euclid-
c     ean length and y is any solution to (qas)y=ty=0.
c
c     iterative improvements are calculated using residuals and
c     the above procedures with b replaced by b-ax, where x is an
c     approximate solution.
c
      double precision sj,dp,up,bp,aj
      logical erm
      integer d,w
      integer ndim, irank, in, itmax, it, ieq, nhdim
      real    enorm, eps1, eps2, am, a1, sp, top1
      real    top, top2, enm1, a2
      integer K, N, isw, l, m, j1, j2, j3, j4, j5
      integer j6, j7, j8, j9, lm, j, i, n2, n7, n1
      integer ip, km, n8, ipm1, ii, n3, ipp1, n4, irp1
      integer irm1, n6, ns, k1

c
c     in=1 for first entry.
c                   a is decomposed and saved. ax-b is solved.
c     in = 2 for subsequent entries with a new vector b.
c     in=3 to restore a from the previous entry.
c     in=4 to continue the iterative improvement for this system.
c     in = 5 to calculate solutions to ax=0, then store in the array h.
c     in  =  6   do not store a  in aa.  obtain  t = qas, where t is
c     min(k,n) x min(k,n) and upper triangular. now return.do not obtain
c     a solution.
c     no scaling or column interchanges are performed.
c     in  =  7   same as with  in = 6  except that soln. of min. length
c                is placed into x. no iterative refinement.  now return.
c     column interchanges are performed. no scaling is performed.
c     in  = 8    set addresses. now return.
c
c     options for computing  a matrix product   y*h  or  h*y are
c     available with the use of the entry points  myh and mhy.
c     use of these options in these entry points allow a great saving in
c     storage required.
c
c
      real a(ndim,ndim),b(1),aa(d,w),s(1), x(1),h(nhdim,nhdim),r(1)

      R_START_
#include "start.h" /* This contains executable statements */

c     d = depth of matrix.
c     w = width of matrix.
      k=d
      n=w
      erm=.true.
c
c     if it=0 on entry, the possible error message will be suppressed.
c
      if (it.eq.0) erm=.false.
c
c     ieq = 2      if column scaling by least max. column length is
c     to be performed.
c
c     ieq = 1       if scaling of all components is to be done with
c     the scalar max(abs(aij))/k*n.
c
c     ieq = 3 if column scaling as with in =2 will be retained in
c     rank deficient cases.
c
c     the array s must contain at least max(k,n) + 4n + 4min(k,n) cells
c        the   array r must contain k+4n s.p. cells.
c
      data eps2/1.d-16/
c     the last card controls desired relative accuracy.
c     eps1  controls  (eps) rank.
c
      isw=1
      l=min0(k,n)
      m=max0(k,n)
      j1=m
      j2=n+j1
      j3=j2+n
      j4=j3+l
      j5=j4+l
      j6=j5+l
      j7=j6+l
      j8=j7+n
      j9=j8+n
      lm=l
      if (irank.ge.1.and.irank.le.l) lm=irank
      if (in.eq.6) lm=l
      if (in.eq.8) return
c
c     return after setting addresses when in=8.
c
      go to (10,360,810,390,830,10,10), in
c
c     equilibrate columns of a (1)-(2).
c
c     (1)
c
   10 continue
c
c     save data when in = 1.
c
      if (in.gt.5) go to 30
      do 20 j=1,n
      do 20 i=1,k
   20 aa(i,j)=a(i,j)
   30 continue
      if (ieq.eq.1) go to 60
      do 50 j=1,n
      am=0.e0
      do 40 i=1,k
   40 am= max(am,abs(a(i,j)))
c
c      s(m+n+1)-s(m+2n) contains scaling for output variables.
c
      n2=j2+j
      if (in.eq.6) am=1.d0
      s(n2)=1.d0/am
      do 50 i=1,k
   50 a(i,j)=a(i,j)*s(n2)
      go to 100
   60 am=0.d0
      do 70 j=1,n
      do 70 i=1,k
   70 am= max(am,abs(a(i,j)))
      am=am/float(k*n)
      if (in.eq.6) am=1.d0
      do 80 j=1,n
      n2=j2+j
   80 s(n2)=1.d0/am
      do 90 j=1,n
      n2=j2+j
      do 90 i=1,k
   90 a(i,j)=a(i,j)*s(n2)
c     compute column lengths with d.p. sums finally rounded to s.p.
c
c     (2)
c
  100 do 110 j=1,n
      n7=j7+j
      n2=j2+j
  110 s(n7)=s(n2)
c
c      s(m+1)-s(m+ n) contains variable permutations.
c
c     set permutation to identity.
c
      do 120 j=1,n
      n1=j1+j
  120 s(n1)=j
c
c     begin elimination on the matrix a with orthogonal matrices .
c
c     ip=pivot row
c
      do 250 ip=1,lm
c
c
      dp=0.d0
      km=ip
      do 140 j=ip,n
      sj=0.d0
      do 130 i=ip,k
      sj=sj+a(i,j)**2
  130 continue
      if (dp.gt.sj) go to 140
      dp=sj
      km=j
      if (in.eq.6) go to 160
  140 continue
c
c     maximize (sigma)**2 by column interchange.
c
c      supress column interchanges when in=6.
c
c
c     exchange columns if necessary.
c
      if (km.eq.ip) go to 160
      do 150 i=1,k
      a1=a(i,ip)
      a(i,ip)=a(i,km)
  150 a(i,km)=a1
c
c     record permutation and exchange squares of column lengths.
c
      n1=j1+km
      a1=s(n1)
      n2=j1+ip
      s(n1)=s(n2)
      s(n2)=a1
      n7=j7+km
      n8=j7+ip
      a1=s(n7)
      s(n7)=s(n8)
      s(n8)=a1
  160 if (ip.eq.1) go to 180
      a1=0.d0
      ipm1=ip-1
      do 170 i=1,ipm1
      a1=a1+a(i,ip)**2
  170 continue
      if (a1.gt.0.d0) go to 190
  180 if (dp.gt.0.d0) go to 200
c
c     test for rank deficiency.
c
  190 if (dsqrt(dp/a1).gt.eps1) go to 200
      if (in.eq.6) go to 200
      ii=ip-1
      if (erm .and. stdout > 0) write (stdout,1140) irank,eps1,ii,ii
      irank=ip-1
      erm=.false.
      go to 260
c
c     (eps1) rank is deficient.
c
  200 sp=dsqrt(dp)
c
c     begin front elimination on column ip.
c
c     sp=sqroot(sigma**2).
c
      bp=1.d0/(dp+sp*abs(a(ip,ip)))
c
c     store beta in s(3n+1)-s(3n+l).
c
      if (ip.eq.k) bp=0.d0
      n3=k+2*n+ip
      r(n3)=bp
      up=dsign(dble(sp)+abs(a(ip,ip)),dble(a(ip,ip)))
      if (ip.ge.k) go to 250
      ipp1=ip+1
      if (ip.ge.n) go to 240
      do 230 j=ipp1,n
      sj=0.d0
      do 210 i=ipp1,k
  210 sj=sj+a(i,j)*a(i,ip)
      sj=sj+up*a(ip,j)
      sj=bp*sj
c
c     sj=yj now
c
      do 220 i=ipp1,k
  220 a(i,j)=a(i,j)-a(i,ip)*sj
  230 a(ip,j)=a(ip,j)-sj*up
  240 a(ip,ip)=-sign(sp,a(ip,ip))
c
      n4=k+3*n+ip
      r(n4)=up
  250 continue
      irank=lm
  260 irp1=irank+1
      irm1=irank-1
      if (irank.eq.0.or.irank.eq.n) go to 360
      if (ieq.eq.3) go to 290
c
c     begin back processing for rank deficiency case
c      if irank is less than n.
c
      do 280 j=1,n
      n2=j2+j
      n7=j7+j
      l=min0(j,irank)
c
c     unscale columns for rank deficient matrices when ieq.ne.3.
c
      do 270 i=1,l
  270 a(i,j)=a(i,j)/s(n7)
      s(n7)=1.d0
  280 s(n2)=1.d0
  290 ip=irank
  300 sj=0.d0
      do 310 j=irp1,n
      sj=sj+a(ip,j)**2
  310 continue
      sj=sj+a(ip,ip)**2
      aj=dsqrt(sj)
      up=dsign(aj+abs(a(ip,ip)),dble(a(ip,ip)))
c
c     ip th element of u vector calculated.
c
      bp=1.d0/(sj+abs(a(ip,ip))*aj)
c
c     bp = 2/length of u squared.
c
      ipm1=ip-1
      if (ipm1.le.0) go to 340
      do 330 i=1,ipm1
      dp=a(i,ip)*up
      do 320 j=irp1,n
      dp=dp+a(i,j)*a(ip,j)
  320 continue
      dp=dp/(sj+abs(a(ip,ip))*aj)
c
c     calc. (aj,u), where aj=jth row of a
c
      a(i,ip)=a(i,ip)-up*dp
c
c     modify array a.
c
      do 330 j=irp1,n
  330 a(i,j)=a(i,j)-a(ip,j)*dp
  340 a(ip,ip)=-dsign(aj,dble(a(ip,ip)))
c
c     calc. modified pivot.
c
c
c     save beta and ip th element of u vector in r array.
c
      n6=k+ip
      n7=k+n+ip
      r(n6)=bp
      r(n7)=up
c
c     test for end of back processing.
c
      if (ip-1) 360,360,350
  350 ip=ip-1
      go to 300
  360 if (in.eq.6) return
      do 370 j=1,k
  370 r(j)=b(j)
      it=0
c
c     set initial x vector to zero.
c
      do 380 j=1,n
  380 x(j)=0.d0
      if (irank.eq.0) go to 690
c
c     apply q to rt. hand side.
c
  390 do 430 ip=1,irank
      n4=k+3*n+ip
      sj=r(n4)*r(ip)
      ipp1=ip+1
      if (ipp1.gt.k) go to 410
      do 400 i=ipp1,k
  400 sj=sj+a(i,ip)*r(i)
  410 n3=k+2*n+ip
      bp=r(n3)
      if (ipp1.gt.k) go to 430
      do 420 i=ipp1,k
  420 r(i)=r(i)-bp*a(i,ip)*sj
  430 r(ip)=r(ip)-bp*r(n4)*sj
      do 440 j=1,irank
  440 s(j)=r(j)
      enorm=0.d0
      if (irp1.gt.k) go to 510
      do 450 j=irp1,k
  450 enorm=enorm+r(j)**2
      enorm=sqrt(enorm)
      go to 510
  460 do 480 j=1,n
      sj=0.d0
      n1=j1+j
      ip=s(n1)
      do 470 i=1,k
  470 sj=sj+r(i)*aa(i,ip)
c
c     apply at to rt. hand side.
c     apply scaling.
c
      n7=j2+ip
      n1=k+n+j
  480 r(n1)=sj*s(n7)
      n1=k+n
      s(1)=r(n1+1)/a(1,1)
      if (n.eq.1) go to 510
      do 500 j=2,n
      n1=j-1
      sj=0.d0
      do 490 i=1,n1
  490 sj=sj+a(i,j)*s(i)
      n2=k+j+n
  500 s(j)=(r(n2)-sj)/a(j,j)
c
c     entry to continue iterating.  solves tz = c = 1st irank
c     components of qb .
c
  510 s(irank)=s(irank)/a(irank,irank)
      if (irm1.eq.0) go to 540
      do 530 j=1,irm1
      n1=irank-j
      n2=n1+1
      sj=0.
      do 520 i=n2,irank
  520 sj=sj+a(n1,i)*s(i)
  530 s(n1)=(s(n1)-sj)/a(n1,n1)
c
c     z calculated.  compute x = sz.
c
  540 if (irank.eq.n) go to 590
      do 550 j=irp1,n
  550 s(j)=0.d0
      do 580 i=1,irank
      n7=k+n+i
      sj=r(n7)*s(i)
      do 560 j=irp1,n
      sj=sj+a(i,j)*s(j)
  560 continue
      n6=k+i
      do 570 j=irp1,n
  570 s(j)=s(j)-a(i,j)*r(n6)*sj
  580 s(i)=s(i)-r(n6)*r(n7)*sj
c
c     increment for x of minimal length calculated.
c
  590 do 600 i=1,n
  600 x(i)=x(i)+s(i)
      if (in.eq.7) go to 750
c
c     calc. sup norm of increment and residuals
c
      top1=0.d0
      do 610 j=1,n
      n2=j7+j
  610 top1= max(top1,abs(s(j))*s(n2))
      do 630 i=1,k
      sj=0.d0
      do 620 j=1,n
      n1=j1+j
      ip=s(n1)
      n7=j2+ip
  620 sj=sj+aa(i,ip)*x(j)*s(n7)
  630 r(i)=b(i)-sj
      if (itmax.le.0) go to 750
c
c     calc. sup norm of x.
c
      top=0.d0
      do 640 j=1,n
      n2=j7+j
  640 top= max(top,abs(x(j))*s(n2))
c
c     compare relative change in x with tolerance eps .
c
      if (top1-top*eps2) 690,650,650
  650 if (it-itmax) 660,680,680
  660 it=it+1
      if (it.eq.1) go to 670
      if (top1.gt..25*top2) go to 690
  670 top2=top1
      go to (390,460), isw
  680 it=0
  690 sj=0.d0
      do 700 j=1,k
      sj=sj+r(j)**2
  700 continue
      enorm=dsqrt(sj)
      if (irank.eq.n.and.isw.eq.1) go to 710
      go to 730
  710 enm1=enorm
c
c     save x array.
c
      do 720 j=1,n
      n1=k+j
  720 r(n1)=x(j)
      isw=2
      it=0
      go to 460
c
c     choose best solution
c
  730 if (irank.lt.n) go to 750
      if (enorm.le.enm1) go to 750
      do 740 j=1,n
      n1=k+j
  740 x(j)=r(n1)
      enorm=enm1
c
c     norm of ax - b located in the cell enorm .
c
c
c     rearrange variables.
c
  750 do 760 j=1,n
      n1=j1+j
  760 s(j)=s(n1)
      do 790 j=1,n
      do 770 i=j,n
      ip=s(i)
      if (j.eq.ip) go to 780
  770 continue
  780 s(i)=s(j)
      s(j)=j
      sj=x(j)
      x(j)=x(i)
  790 x(i)=sj
c
c     scale variables.
c
      do 800 j=1,n
      n2=j2+j
  800 x(j)=x(j)*s(n2)
#include "fini.h"
      R_FINI_
      return
c
c     restore a.
c
  810 do 820 j=1,n
      n2=j2+j
      do 820 i=1,k
  820 a(i,j)=aa(i,j)
#include "fini.h"
      R_FINI_
      return
c
c     generate solutions to the homogeneous equation ax = 0.
c
  830 if (irank.eq.n) return
      ns=n-irank
      do 840 i=1,n
      do 840 j=1,ns
  840 h(i,j)=0.d0
      do 850 j=1,ns
      n2=irank+j
  850 h(n2,j)=1.d0
      if (irank.eq.0) return
      do 870 j=1,irank
      do 870 i=1,ns
      n7=k+n+j
      sj=r(n7)*h(j,i)
      do 860 k1=irp1,n
  860 sj=sj+h(k1,i)*a(j,k1)
      n6=k+j
      bp=r(n6)
      dp=bp*r(n7)*sj
      a1=dp
      a2=dp-a1
      h(j,i)=h(j,i)-(a1+2.*a2)
      do 870 k1=irp1,n
      dp=bp*a(j,k1)*sj
      a1=dp
      a2=dp-a1
  870 h(k1,i)=h(k1,i)-(a1+2.*a2)
c
c     rearrange rows of solution matrix.
c
      do 880 j=1,n
      n1=j1+j
  880 s(j)=s(n1)
      do 910 j=1,n
      do 890 i=j,n
      ip=s(i)
      if (j.eq.ip) go to 900
  890 continue
  900 s(i)=s(j)
      s(j)=j
      do 910 k1=1,ns
      a1=h(j,k1)
      h(j,k1)=h(i,k1)
  910 h(i,k1)=a1
#include "fini.h"
      R_FINI_
      return
c
 1140 format (/'warning. irank has been set to',i4,'  but(',1pe10.3,
     1 ') rank is',i4,'.  irank is now taken as ',i4)
      end

      subroutine potem (t, s, p, theta)
#include "top.h"
c
c=======================================================================
c     this subroutine calculates potential temperature as a function
c     of in-situ temperature, salinity, and pressure.
c
c     input [units]:
c       in-situ temperature (t): [degrees centigrade]
c       salinity (s): [per mil]
c       pressure (p): [decibars, approx. as meters of depth]
c     output [units]:
c       potential temperature (theta): [degrees centigrade]
c
c     references:
c        based on Fofonoff and Froese (1958) as shown in ...
c        Fofonoff, N., The Sea: Vol 1, (ed. M. Hill). Interscience,
c          New York, 1962, page 17, table iv.
c
c=======================================================================
c
      real t, s, p, theta, b1, b2, t2, t3, b3, b4, b5
      real b6, s2, p2, b7, b8, b9, b10, b11, potmp

      R_START_
#include "start.h" /* This contains executable statements */
      b1    = -1.60d-5*p
      b2    = 1.014d-5*p*t
      t2    = t*t
      t3    = t2*t
      b3    = -1.27d-7*p*t2
      b4    = 2.7d-9*p*t3
      b5    = 1.322d-6*p*s
      b6    = -2.62d-8*p*s*t
      s2    = s*s
      p2    = p*p
      b7    = 4.1d-9*p*s2
      b8    = 9.14d-9*p2
      b9    = -2.77d-10*p2*t
      b10   = 9.5d-13*p2*t2
      b11   = -1.557d-13*p2*p
      potmp = b1+b2+b3+b4+b5+b6+b7+b8+b9+b10+b11
      theta = t-potmp
c
#include "fini.h"
      R_FINI_
      return
      end

      subroutine unesco (t, s, pin, rho)
#include "top.h"
#include "pconst.h"
c
c=======================================================================
c     this subroutine calculates the density of seawater using the
c     standard equation of state recommended by unesco(1981).
c
c     input [units]:
c       in-situ temperature (t): [degrees centigrade]
c       salinity (s): [practical salinity units]
c       pressure (pin): [decibars, approx. as meters of depth]
c     output [units]:
c       density(rho): kilograms per cubic meter
c
c     references:
c        Gill, A., Atmosphere-Ocean Dynamics: International Geophysical
c         Series No. 30. Academic Press, London, 1982, pp 599-600.
c        UNESCO, 10th report of the joint panel on oceanographic tables
c          and standards. UNESCO Tech. Papers in Marine Sci. No. 36,
c          Paris, 1981.
c
c-----------------------------------------------------------------------
c
      real t, s, pin, rho, p, rw, rsto, xkw, xksto, xkstp


      R_START_
#include "start.h" /* This contains executable statements */
c
c=======================================================================
c
c  convert from depth [m] (decibars) to bars
      p = pin * 1.0d-1
c
      rw =     9.99842594d2 + 6.793952d-2*t - 9.095290d-3*t**2
     $        + 1.001685d-4*t**3 - 1.120083d-6*t**4 + 6.536332d-9*t**5
c
      rsto =   rw + (8.24493d-1 - 4.0899d-3*t + 7.6438d-5*t**2
     $        - 8.2467d-7*t**3 + 5.3875d-9*t**4) * s
     $       + (-5.72466d-3 + 1.0227d-4*t - 1.6546d-6*t**2) * s**c1p5
     $       + 4.8314d-4 * s**2
c
      xkw =     1.965221d4 + 1.484206d2*t - 2.327105d0*t**2 +
     $         1.360477d-2*t**3 - 5.155288d-5*t**4
c
      xksto =   xkw + (5.46746d1 - 6.03459d-1*t + 1.09987d-2*t**2
     $        - 6.1670d-5*t**3) * s
     $       + (7.944d-2 + 1.6483d-2*t - 5.3009d-4*t**2) * s**c1p5
c
      xkstp =   xksto + (3.239908d0 + 1.43713d-3*t + 1.16092d-4*t**2
     $        - 5.77905d-7*t**3) * p
     $       + (2.2838d-3 - 1.0981d-5*t - 1.6078d-6*t**2) * p * s
     $       + 1.91075d-4 * p * s**c1p5
     $       + (8.50935d-5 - 6.12293d-6*t + 5.2787d-8*t**2) * p**2
     $       + (-9.9348d-7 + 2.0816d-8*t + 9.1697d-10*t**2) * p**2 * s
c
      rho =    rsto / (1.0d0 - p/xkstp)
c
#include "fini.h"
      R_FINI_
      return
      end
c--------------------------------------------------------------------------
c    $Id: denscoef.F,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c--------------------------------------------------------------------------
