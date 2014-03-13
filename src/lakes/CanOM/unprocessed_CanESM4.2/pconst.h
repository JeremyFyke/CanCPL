c====================== include file "pconst.h" =========================

c     rules for parameter constants

c     use prefix of "c" for whole real numbers (ie: c57 for 57.0)
c     use "m" after prefix to designate negative values (minus sign)
c       (ie: cm7 for -7.0)
c     use prefix of "p" for non repeating fractions (ie: p5 for 0.5)
c     use prefix of "r" for reciprocals (ie: r3 for 1/3.0)
c     combine use of prefix above and "e" for scientific notation, with
c       (ie: c5e4 for 5.0e4, c1em10 for 1.0e-10)

      real, parameter :: c0=0.0, c1=1.0, c2=2.0, c4=4.0, c5=5.0, c8=8.0
      real, parameter :: c16=16.0, c360=360.0
      real, parameter :: p25=0.25, p5=0.5, p75=0.75
      real, parameter :: epsln=1.0e-20

      real, parameter :: c1em10 = 1.0e-10
      real, parameter :: c24=24.0, c60=60.0, c1440=1440.0
      real, parameter :: r24=c1/c24, r60=c1/c60, r1440=c1/c1440
      real, parameter :: secday=c1/(c60*c1440)

      real, parameter :: c1p5   = 1.5,    c3     = 3.,    c10   = 10.     
      real, parameter :: c35    = 35.,    c100   = 100.,  c1000 = 1000.  
      real, parameter :: c10000 = 10000.  
      real, parameter :: r3     = c1/c3   , r10    = c1/c10 
      real, parameter :: r100  = r10/c10
      real, parameter :: r1000  = c1/c1000, r10000 = r10*r1000
      real, parameter :: p25r1e4= p25*r10000

c     stdin, stdout, and stderr set the Fortran units for
c     standard input, standard output, and standard error messages
c     (used in read and write statements)

      integer, parameter :: stdin = 5,  stderr = 6
      integer            :: stdout
      common /luncmn/ stdout
     
      ! stdout is 6 on node 0
      ! stdout is -1 on all other nodes
      ! unless there is output on all nodes.
c--------------------------------------------------------------------------
c    $Id: pconst.h,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c--------------------------------------------------------------------------
