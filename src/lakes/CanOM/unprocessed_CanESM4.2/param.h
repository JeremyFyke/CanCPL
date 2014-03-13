c====================== include file "param.h" =========================

c     main parameter file which sets ocean characteristics:
c
c     imt    = number of grid points in longitudinal direction
c     jmt    = number of grid points in latitudinal direction
c     km     = number of grid points in the vertical direction
c     kmf    = number of grid points in the vertical direction
c              for flux forcing.
c     kmr    = number of grid points in the vertical direction
c              for relaxation forcing.
c     nt     = number of tracers
c     lseg   = maximum number of longitudinal stream function segments
c     nisle  = number of islands
c     nslabs = number of j rows (slabs) in the memory slab window
c     ntau   = number of time levels in the memory slab window
c     numjpt = number of pointers for internal mode velocities
c     istart = starting longitude for calculations
c     iend   = ending longitude for calculations
c     maxipp = max number of island perimeter points
c     nvar   = number of prognostic variables
c     ntlev  = number of time levels on disk
c     nxres  = number of sub domains of either constant or smoothly
c              varying grid box width (see "coord.h")
c     nyres  = number of sub domains of either constant or smoothly
c              varying grid box height (see "coord.h")
c     nhreg = number of regions in the horizontal used for averaging
c             tracers.
c nhreg_max = maximum dimension of the three arrays (volbk, volbt, and
c             areab) used in marginal-seas computations.  nhreg_max
c             is used as a device to ensure that the ocean code works
c             with and without identified marginal-sea regions.
c     nvreg = number of regions in the vertical used for term balance
c             calculations. note "nvreg" is not used for tracer averages
c     numreg= total number of regions ( = product of nhreg & nvreg)
c             used for term balance calculations
c     ktchk  = number of vertical levels at which the minimum potential
c              temperature check (-2C <) is performed in "state.F". the
c              check starts with the top (first) vertical level. only
c              the uppermost levels should be checked because the lower
c              levels have lower minimum limits and because the lower
c              level potential tempeartures are never below -2C. also,
c              "ktchk" =< "km".
 
#ifdef isopycmix
c     nrpl   = number of reference pressure levels used in isopycnal
c              tracer mixing
#endif

c
c    WGL Feb 08/07 Insert Shan Chen's code (from CAIMOD) here, but
c                  re-organize ifdef for proper selection
c

#if defined  rhs_gz || defined rhs_avg
c      nrhs = number of right-hand side terms

# ifdef isopycmix
      integer, parameter :: nrhs=12
# else
      integer, parameter ::  nrhs=8
# endif

#endif

c    WGL Feb 08/07 End Insert of CAIMOD code


c WGL 29/03 KZs abiotic/bioticOCMIP2/biotic options added

#ifdef model192x96v5
      integer, parameter :: imt=194, jmt=96,  km=29, lseg=10, nisle=9
     &                     ,imc=193, jmc=96,  imtjmt=imt*jmt 
     &                     ,maxx=2*imtjmt,    jmcm1=jmc-1
     &                     ,lev_eu=2
#endif
#ifdef model192x96l29_3x3v2
      integer, parameter :: imt=194, jmt=96,  km=29, lseg=10, nisle=9
     &                     ,imc=193, jmc=96,  imtjmt=imt*jmt
     &                     ,maxx=2*imtjmt,    jmcm1=jmc-1
     &                     ,lev_eu=2
#endif
#ifdef model192x96l33v1
      integer, parameter :: imt=194, jmt=96,  km=33, lseg=10, nisle=9
     &                     ,imc=193, jmc=96,  imtjmt=imt*jmt
     &                     ,maxx=2*imtjmt,    jmcm1=jmc-1
     &                     ,lev_eu=6
#endif
#ifdef model256x192l29
      integer, parameter :: imt=258, jmt=192, km=29, lseg=10, nisle=10
     &                     ,imc=257, jmc=192, imtjmt=imt*jmt
     &                     ,maxx=2*imtjmt,    jmcm1=jmc-1
     &                     ,lev_eu=2
#endif
#ifdef model256x192l33v1
      integer, parameter :: imt=258, jmt=192, km=33, lseg=10, nisle=10
     &                     ,imc=257, jmc=192, imtjmt=imt*jmt
     &                     ,maxx=2*imtjmt,    jmcm1=jmc-1
     &                     ,lev_eu=6
#endif
#ifdef model256x192l40v1
      integer, parameter :: imt=258, jmt=192, km=40, lseg=10, nisle=10
     &                     ,imc=257, jmc=192, imtjmt=imt*jmt
     &                     ,maxx=2*imtjmt,    jmcm1=jmc-1
     &                     ,lev_eu=10
c      lev_eu=10  has 10 levels in the first 106.4m
#endif
#ifdef model256x192l45v1
      integer, parameter :: imt=258, jmt=192, km=45, lseg=10, nisle=10
     &                     ,imc=257, jmc=192, imtjmt=imt*jmt
     &                     ,maxx=2*imtjmt,    jmcm1=jmc-1
     &                     ,lev_eu=14
c      lev_eu=14  has 14 levels in the first 104.6m
#endif

     & ,nt=2
# ifdef abiotic
#  ifdef run_future
     &               +1
#  else
     &               +2
#  endif
# endif
# ifdef cfc1112
     &               +2
# endif
# ifdef bioticOCMIP2
     &               +5
# endif

# ifdef biotic
     &               +6
#  ifdef bio_varChlN
     &               +1
#  endif
#  ifdef bio_diel_dt
     $,          nstepsmax=1440
#  endif
# endif

c#ifdef solar_penetr   
# if !defined biotic 
# ifdef solar_penetr_diel_phys  
     $,          nstepsmax=1440  
# endif  
#endif  

     $,          ntau=2, nxres=1, nyres=1, maxipp=2000 
     $,          ktchk=km
#ifdef isopycmix
# ifdef model192x96v5
     $,          nrpl=6
# endif
# ifdef model192x96l29_3x3v2
     $,          nrpl=6
# endif
# ifdef model256x192l29
     $,          nrpl=6
# endif
# ifdef model192x96l33v1
     $,          nrpl=6
# endif
# ifdef model256x192l33v1
     $,          nrpl=6
# endif
# ifdef model256x192l40v1
     $,          nrpl=6
# endif
# ifdef model256x192l45v1
     $,          nrpl=6
# endif

#endif

#ifdef upwind3
     $,          nslabs=4, numjpt=3
#else
     $,          nslabs=3, numjpt=2
#endif

     $,          nhreg = 9, nvreg = 1, numreg = nhreg*nvreg
     $,          nvar=nt+2, ntlev=3

#ifdef cyclic
     $,          imu=imt
#else
     $,          imu=imt-1
#endif
      integer, parameter :: imtp1=imt+1, imtm1=imt-1, imtm2=imt-2
     $,                     imum1=imu-1, imum2=imu-2, jmtp1=jmt+1
     $,                     jmtm1=jmt-1, jmtm2=jmt-2
     $,                     istart=2, iend=imtm1
#ifdef northpole
     $,          jscan=jmtm1
#else
     $,          jscan=jmtm2
#endif
     $,          kmp1=km+1, kmp2=km+2, kmm1=km-1
     $,          imtkm=imt*km, nwds=imt*jmt
     $,          nslab=imt*nvar*km, ntmin2=nt+1/nt

      integer, parameter :: kmf=1,kmr=1

c     add parameter constants

#ifdef fourfil
      integer, parameter :: imtx8=imt*8, imtd2=imt/2
     $,                    lqmsum=imtd2*(imt-imtd2)
     $,                    lhsum=imt*imtp1/2
#endif


c----------------------------------------------------------------------
c     ntsrf    = number of tracer surface forcing data types,
c
c     WGL May 30/03 From KZs code, some were removed
c                   when shifting from OGCM3.0 to OGCM3.1 so need
c                   to revisit this later.

c     ndimwsrf  = time dimension of windstress forcing data,
c                 (5=harmonics; 12=monthly; 1 or 365 = daily data)
c                 in
c                 tsrf (imt,jmt,ntsrf),
c                 wxsrf(imt,jmt),
c                 wysrf(imt,jmt), see "srfbcd.h"
c
c KZ 2002/02/05 Adding carbon related forcing arrays and parameters
c
c     ntsrfC    = number of carbon-related surface forcing data types
c
c  <end WGL include May 30/03
c----------------------------------------------------------------------
#if ( !defined abiotic && !defined biotic && !defined bioticOCMIP2 && !defined cfc1112)
      integer, parameter  :: ntsrf=nt
#endif /* NOT abiotic AND NOT biotic AND NOT bioticOCMIP2 AND NOT cfc1112 */

#ifdef abiotic
# ifdef run_carbon_equil
      integer, parameter  :: ntsrf  = 2
      integer, parameter  :: ntsrfC = 3
# endif
# ifdef run_hist
      integer, parameter  :: ntsrf  = 2
      integer, parameter  :: ntsrfC = 3
c
c check here how to define the arrays for ndimtsrf_pco2, etc.!!)
c
c      parameter  (ntsrf= 2+5)
      integer, parameter  :: ndimtsrf_pco2=471
      integer, parameter  :: ndimtsrf_dc14=237
# endif
# ifdef run_future
      integer, parameter  :: ntsrf  = 2
      integer, parameter  :: ntsrfC = 3
c
c check here how to define the arrays for ndimtsrf_pco2)
c
c      parameter  (ntsrf= 2+4)
      integer, parameter  :: ndimtsrf_pco2=471
# endif
#endif
 
#ifdef biotic
# ifdef run_carbon_equil
      integer, parameter :: ntsrf  = 2
      integer, parameter :: ntsrfC = 4
# endif
#endif
 
#ifdef bioticOCMIP2
# ifdef run_carbon_equil
      integer, parameter :: ntsrf  = 2
      integer, parameter :: ntsrfC = 4
# endif
#endif
 
#ifdef cfc1112
      integer, parameter :: ntsrf  = 2
      integer, parameter :: ntsrfC = 3
#endif


c     kmxvvcmxl= number of model interfaces at the surface, where the
c                viscosity gets enhanced (if < vvclim) in order to 
c                simulate a "mixed layer" (=dimension of array "vvcmxl",
c                which gets set in "blkdta.F", see "cvmix.h")
c     kmxvdcmxl= number of model interfaces at the surface, where the
c                diffusivity gets enhanced (if < vdclim) in order to 
c                simulate a "mixed layer" (=dimension of array "vdcmxl",
c                which gets set in "blkdta.F", see "cvmix.h")
#ifdef constvmixvmxl
      integer, parameter :: kmxvvcmxl=3   ! =3 for km=45 : ipper 50.0 m
#endif
c
#ifdef constvmixdmxl
      integer, parameter :: kmxvdcmxl=3
#endif
 
      integer, parameter :: nhreg_max = 99

#include "pconst.h"


c
c nriv = number of river outflows
c kriv = # of depth levels (corresponding to upper 200 meters) in which to 
c          redistribute surface freshwater flux in river outflow locations 
c          (Note: valid only as long as minimum depth = 200 m in these locations)
c io2a = number of OGCM cells per AGCM cell in longitude
c jo2a = number of OGCM cells per AGCM cell in latitude
c
#ifdef mod_river_salt_flux
      integer, parameter :: nriv = 15
#  ifdef model192x96v5
      integer, parameter :: kriv=4
      integer, parameter :: io2a=2
      integer, parameter :: jo2a=2
#  endif
#  ifdef model192x96l29_3x3v2
      integer, parameter :: kriv=4
      integer, parameter :: io2a=3
      integer, parameter :: jo2a=3
#  endif
#  ifdef model192x96l33v1
      integer, parameter :: kriv=8
      integer, parameter :: io2a=2
      integer, parameter :: jo2a=2
#  endif
#ifdef model256x192l29
      integer, parameter :: kriv=4
      integer, parameter :: io2a=2
      integer, parameter :: jo2a=3
#  endif
#  ifdef model256x192l33v1
      integer, parameter :: kriv=8
      integer, parameter :: io2a=2
      integer, parameter :: jo2a=3
#  endif
#  ifdef model256x192l40v1
      integer, parameter :: kriv=16
      integer, parameter :: io2a=2
      integer, parameter :: jo2a=3
#  endif
#  ifdef model256x192l45v1
      integer, parameter :: kriv=21
      integer, parameter :: io2a=2
      integer, parameter :: jo2a=3
#  endif

#endif

#ifdef gm_2d_thickness

c     WGL Oct 11/06 option for defining 2D Gent-McWilliams thickness

c     WGL Nov 6/09 Testing gm_edmax = 2.0e7 in model CIC
c     WGL Nov 6/09 Testing gm_edmax = 3.0e7 in model CID
c     WGL Dec 18/09 use    gm_edmax = 2.0e7 in model cin

      real, parameter :: gm_alpha = 0.30
      real, parameter :: gm_N0    = 0.004
      real, parameter :: gm_L2    = 2.5e13
c     Change gm_edmin=3.0e6  from CPJ  WGL Dec 09, 2011 
c     real, parameter :: gm_edmin = 1.0e6
      real, parameter :: gm_edmin = 3.0e6

c     real, parameter :: gm_edmax = 1.0e7
      real, parameter :: gm_edmax = 2.0e7
c     real, parameter :: gm_edmax = 3.0e7

      real, parameter :: ztop_gm  =  10000.0
      real, parameter :: zbot_gm  = 200000.0
      real, parameter :: zlim_gm  =  20000.0

#endif

c--------------------------------------------------------------------------
c    $Id: param.h,v 1.2 2009/05/26 21:15:50 acrngcm Exp $
c--------------------------------------------------------------------------
