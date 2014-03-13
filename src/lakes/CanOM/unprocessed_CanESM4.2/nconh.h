c======================= include file "nconh.h" ========================


c
c     written by: gokhan danabasoglu
c     date: february 8, 1993
c
c     nconxy = horizontal counter array which keeps the number of times
c              "vdc" and "vvc" is set to the limit value. the vertical
c              columns are divided into 4 regions and the adjustments 
c              occuring in each region are recorded separately considering
c              every computational cell.
c               
c               region     level
c              --------   -------
c                  1       1 -  5
c                  2       6 - 10
c                  3      11 - 15
c                  4      16 - km
c             
c
      common /nconh/ nconxy(imt,jmt,km)

#ifdef fullconvect
c KZ 1999/06/16
c adding lcven if fullconvect is on
     &,              lcven(imt,jmt)
#endif
      integer  nconxy
#ifdef fullconvect
     &,              lcven
#endif
c
c--------------------------------------------------------------------------
c    $Id: nconh.h,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c--------------------------------------------------------------------------
