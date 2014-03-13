#include "CPP_I"
#include "CPP_I_ocean"

#ifdef biotic

# ifdef bio_diel_dt
      REAL FUNCTION ein_polyproxy(x)
C
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
C
C       Taken from Abramowitz and Stegun (1965)
C       ( AS65 ) E1(x) poly proxy
C
C modified to get  Ein(x) = E1(x) + ln(x) + c_MC
C
C            where c_MC is the Euler-Mascharoni constant
C
C                  c_MC = 0.57721566 (to AS65 precission)
C
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC

      implicit none

      real         x  ,x2 ,x3 ,x4 ,x5
      real     a0, a1 ,a2 ,a3 ,a4 ,a5
      real         b1 ,b2 ,b3 ,b4

c negative of the Eulaer-M<ascharoni constant (to AS65 precision)
c
      a0 = -0.57721566

      if(x.le.1.0) then

ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c CASE1: x<=1.0
c
c Since the proxy is given as E1(x)+ln(x) = a0 + a1*x + a2*x2 + ... + a5*x5
c
c and a0 = -0.57721566 = -c_MC (to AS65 precission), then Ein(x) proxy is
c
c        Ein(x) = a1*x + a2*x2 + a3*x3 + a4*x4 + a5*x5
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

         a1 =  0.99999193
         a2 = -0.24991055
         a3 =  0.05519968
         a4 = -0.00976004
         a5 =  0.00107857

         x2 = x*x
         x3 = x*x2
         x4 = x*x3
         x5 = x*x4

         ein_polyproxy = a1*x + a2*x2 + a3*x3 + a4*x4 + a5*x5

      elseif (x.le.20.0) then 

ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c CASE2: 1.0 < x <= 20.0
c
c Since the proxy is given as (x*exp(x)) * E1(x) = poly(x)
c
c then Ein(x) proxy is
c
c        Ein(x) = poly(x) / (x*exp(x)) + ln(x) - a0
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc


         a1 = 8.5733287401
         a2 =18.0590169730
         a3 = 8.6347608925
         a4 =  .2677737343
                     
         b1 = 9.5733223454
         b2 =25.6329561486
         b3 =21.0996530827
         b4 = 3.9584969228

         x2 = x*x
         x3 = x*x2
         x4 = x*x3

         ein_polyproxy = ( ( (x4+a1*x3+a2*x2+a3*x+a4) /
     $                     (x4+b1*x3+b2*x2+b3*x+b4)   )
     $                                                  / ( x*exp(x) ) )
     $                   + log(x) - a0

      else

ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
c CASE3: 20.0 < x <= Inf
c
c For x > 20 Ein(x) --> ln(x) - a0, with a relaitve error <=1.e-10
c
c then Ein(x) proxy is
c
c        Ein(x) = ln(x) - a0
c
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

         ein_polyproxy = log(x) - a0

c-----------
      endif
c-----------

      RETURN
      END
# endif  /* bio_diel_dt */

# ifndef bio_diel_dt
      REAL FUNCTION platt_polyproxy(x)
C
C       Taken from Platt et al.(1990;1993)
c

      real x  ,x2 ,x3 ,x4 ,x5
      real a1 ,a2 ,a3 ,a4 ,a5



         a1 =  6.1035e-1
         a2 = -8.9251e-2
         a3 =  8.1477e-3
         a4 = -3.7427e-4
         a5 =  6.6103e-6

         x2 = x*x
         x3 = x*x2
         x4 = x*x3
         x5 = x*x4

         platt_polyproxy = a1*x + a2*x2 + a3*x3 + a4*x4 + a5*x5

      RETURN
      END
# endif  /* NObio_diel_dt */

#endif  /* biotic */

