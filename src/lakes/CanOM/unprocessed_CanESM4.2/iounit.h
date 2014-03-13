c====================== include file "iounit.h" ========================
c    WGL July 19/07 to get the functionality of the rhs_ 
c    energy balance diagnostics, the whole code for iounit.h was replaced
c    with the one from LSFMOD

c
c     i/o units & related variables
c
c     ndiskb   = disk pointer (index) used for tau-1 variables
c              = (1,2,3) based on itt
c     ndisk    = disk pointer (index) used for tau   variables
c              = (1,2,3) based on itt
c     ndiska   = disk pointer (index) used for tau+1 variables
c              = (1,2,3) based on itt
c
c     iorest   = unit for history file (restarts)
c     iotavg   = unit for tracer averages
c     iormsk   = unit for regional masks (horizontal & vertical)
c
c     iunmsflx = units 61-62 reserved for surface momentum forcing data
c              
c     iuntsflx = units 65-79 reserved for surface tracer   forcing data
c
c     iunccco  = unit 81 for CCCma gz output files
c     icccri = cccma restart input file
c     icccro = cccma restart output file
c     icccrh = cccma rh file (if rhs_avg option chosen)
c              
#ifdef constvmix3d
c     ifkp3d   = unit for fkph3d 3D vertical diffusivity
#endif
            
      common /iounit/ ndiskb,  ndisk,  ndiska
     $,               iorest,  iotavg, iormsk
     $,               iunmsflx(2),     iuntsflx(15)
     $,               iunccco, icccri, icccro, icccrh
#ifdef constvmix3d
     $,               ifkp3d
#endif
      integer         ndiskb,  ndisk,  ndiska
     $,               iorest,  iotavg, iormsk
     $,               iunmsflx,        iuntsflx
     $,               iunccco, icccri, icccro, icccrh
#ifdef constvmix3d
     $,               ifkp3d
#endif

c--------------------------------------------------------------------------
c    $Id: iounit.h,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c--------------------------------------------------------------------------

