#include "CPP_I"
#include "CPP_I_ocean"

      block data blkdta

#include "param.h"
#include "accel.h"

#ifdef testcfl
# include "ccfl.h"
#endif
 
#include "chmix.h"
 
#ifdef isopycmix
c     May 16/03 cisop.h split so that only the cisop1.h part is included here.
# include "cisop1.h"
#endif
 
#include "coord.h"
#include "cprnts.h"
#include "crelax.h" 
#include "ctmngr.h"
c     May 16/03 cvmix.h split so that only cvmix1.h is included here.
#include "cvmix1.h"

c  WGL March 12/03 Moved from tracerp.F, tracer.F, state.F
      common /cstate/ to(km), so(km), c(km,9)
c     kmix vertical mixing scheme requires reference sigma profile
#ifdef kmix
     $,               sigo(km)
#endif

#ifdef model192x96l29_3x3v2
# include "dncoef.192x96v5.h"
#endif

#ifdef model192x96v5
# include "dncoef.192x96v5.h"
#endif

#ifdef model192x96l33v1
# include "dncoef.192x96l33v1.h"
#endif

#ifdef model256x192l29
c      WGL Feb 11/04 unfortunate original naming of "dncoef.192x96v5.h"
c                    as this is also suitable for 256x192l29!
c                    A copy of "dncoef.192x96v5.h" was renamed as:
c                    "dncoef.256x192l29.h"
# include "dncoef.256x192l29.h"
#endif

#ifdef model256x192l33v1
# include "dncoef.256x192l33v1.h"
#endif

#ifdef model256x192l40v1
# include "dncoef.256x192l40v1.h"
#endif

#ifdef model256x192l45v1
# include "dncoef.256x192l45v1.h"
#endif

#include "grdvar.h"
#include "iounit.h"
 
#ifdef fourfil
# include "pfil.h"
#endif
 
#ifdef readchunk
# include "rdchunk.h"
#endif
 
#include "scalar.h"
#include "srfbcd.h"
#include "switch.h"
#include "versno.h"

#if defined ewmix2 || defined ewmix3
c   WGL April 9/02 add in Mediterranean <-> Atlantic  single grid mix
# include "horizmix.h"
#endif

#ifdef topostress
# include "cts.h"
#endif

c----------------------------------------------------------------------
c     specify NCAR CSM version info
c----------------------------------------------------------------------

      data model
     $    /'NCAR CSM (NCOM) 1.3 Jun97 : CCCMA OGCM3 LI4 May 1/02'/
 
c----------------------------------------------------------------------
c     initialize all quantities that define the grid. see "coord.h"
c     set specifications for "nxres" distinct longitudinal domains (deg)
c----------------------------------------------------------------------

#if defined model192x96l29_3x3v2
      data stlon, stlat / -0.9375,  -90.00000000 /
      data xmax /1.875/
      data xmin /1.875/
      data xwid /363.75/
#endif

#ifdef model192x96v5
      data stlon, stlat / -0.9375,  -90.00000000 /
      data xmax /1.875/
      data xmin /1.875/
      data xwid /363.75/
#endif

#ifdef model192x96l33v1
      data stlon, stlat / -0.9375,  -90.00000000 /
      data xmax /1.875/
      data xmin /1.875/
      data xwid /363.75/
#endif

#if defined model256x192l29 || defined model256x192l33v1 || defined model256x192l40v1 || defined model256x192l45v1
      data stlon, stlat / -1.40625,  -90.00000000 /
      data xmax /1.40625/
      data xmin /1.40625/
      data xwid /362.8125/
#endif
 
      data idir /1/
c
c-----------------------------------------------------------
c     specifications for box thickness (cm) in the vertical
c     are given inthe file "thick.h"
c-----------------------------------------------------------

#include "thick.h"
 
c--------------------------------------------------------------------
c     Specify default values for some time-manager variables which 
c     control the frequency of writing restart files and diagnostics 
c     (see switch.h and tmngr.F)
c--------------------------------------------------------------------
c
      data   init           /.false./
     1,      first          /.true. /
 
c---------------------------------------------------------------
c     initialize some solver parameters
c---------------------------------------------------------------

      data mxscan /100/
      data crit   /1.0e+8/
c     WGL Oct 29/03  Semi-implicit treatment of coriolis commented out
c                    as this option is only needed if delta x > 5 degrees
c     data acor   /0.0/

c---------------------------------------------------------------
c     initialize some vertical mixing coefficients. see "cvmix.h"
c---------------------------------------------------------------

      data  bvdc, bvvc / 0.00134, 0.0134/
 
c--------------------------------------------------------------------
c     if using kmix, set default fkph and fkpm values in "kmixbdta.F" 
c     otherwise, set them here:
c--------------------------------------------------------------------

#ifndef kmix
cwjm      data fkph, fkpm /  0.3, 20.0/
#endif

c------------------------------------------------------------------------
c          to simulate surface mixed layer, vertical mixing coefficients
c          near the surface can be enhanced.  the array dimensions for
c          vvcmxl(1:kmxvvcmxl) and vdc(1:kmxvdcmxl) are set in "param.h"
c          see "cvmix.h"
c------------------------------------------------------------------------
#ifdef constvmixvmxl
# if defined model192x96l29_3x3v2
      data vvcmxl /   200.,  100. /
# elif defined model192x96v5
      data vvcmxl /   200.,  100. /
# elif defined model192x96l33v1
      data vvcmxl /   200.,  100. /
# elif defined model256x192l29
      data vvcmxl /   200.,  100. /
# elif defined model256x192l33v1
      data vvcmxl /   200.,  100. /
# elif defined model256x192l40v1
      data vvcmxl /   200.,  100. /
# elif defined model256x192l45v1
      data vvcmxl /   200.,  100. /
# endif
#endif

#ifdef constvmixdmxl
# if defined model192x96l29_3x3v2
      data vdcmxl /   200.,  100. /
# elif defined model192x96v5
      data vdcmxl /   200.,  100. /
# elif defined model192x96l33v1
      data vdcmxl /   200.,  100. /
# elif defined model256x192l29
      data vdcmxl /   200.,  100. /
# elif defined model256x192l33v1
      data vdcmxl /   200.,  100. /
# elif defined model256x192l40v1
      data vdcmxl /   200.,  100. /
# elif defined model256x192l45v1
      data vdcmxl /   200.,  100. /
# endif
#endif

#ifdef kmix

c-----------------------------------------------------------------------
c   NOTE:
c   *  This section was formerly found in kmixbdta.F.  
c   *  fkpm, etc, are defined elsewhere in this file when
c      other ifdef options are defined
c   *  The vertical mixing coefficients are defined 
c      in (m2/s) units in "kmixinit". they are initialized 
c      in "kmixbdta" and read via namelist "eddy" in (cm2/s)
c      units using their c-g-s names)
c      (m2/s)                                                 (cm2/s)
c      difm0   = viscosity max due to shear instability     = vvcric 
c      difs0   = diffusivity ..                             = vdcric
c      difmiw  = viscosity background due to internal waves = fkpm 
c      difsiw  = diffusivity ..                             = fkph
c      difmcon = viscosity due to convective instability    = vvclim
c      difscon = diffusivity ..                             = vdclim
c-----------------------------------------------------------------------

      data vvcric    /   50.0  /
      data vdcric    /   50.0  /
      data vvclim    / 1000.0  /
      data vdclim    / 1000.0  /

# if defined model192x96l29_3x3v2
      data fkpm      /   20.0  /
      data fkph      /    0.3  /
# elif defined model192x96v5
      data fkpm      /   20.0  /
      data fkph      /    0.3  /
# elif defined model192x96l33v1
      data fkpm      /   20.0  /
      data fkph      /    0.3  /
# elif defined model256x192l29
      data fkpm      /   20.0  /
      data fkph      /    0.3  /
# elif defined model256x192l33v1
      data fkpm      /    1.0  /
      data fkph      /    0.1  /
# elif defined model256x192l40v1
      data fkpm      /    1.0  /
      data fkph      /    0.1  /
# elif defined model256x192l45v1
      data fkpm      /    1.0  /
      data fkph      /    0.1  /
# endif

#endif      /* kmix */

c     WGL June 30/06 begin    taken from LQ8 and put into LQG
c     WGL June 2/06 begin     taken from LNB and put into LQ8
c     WGL Aug_08_2005_begin
c         initialization taken from Bill M.'s mbbmod version,
c         but a change was made to insert a flag (aniso_mixing)
c         to make the choice of 'am' to be variable or constant.

cwjm26aug03begin
c-----------------------------------------------------------------
c     initialize some horizontal mixing coefficients. see "chmix.h"
c     and "create_horizontal_viscosity.F"
c-----------------------------------------------------------------

c     WGL June 2/06 change am=1.0e8 from LNB's am=1.5e8

c     WGL Aug_08_2005_begin_2
#ifdef aniso_mixing
      data am_const  / .false. /
#else
      data am_const  / .true.  /
#endif
c     WGL Aug_08_2005_end_2

      data visc_const_1  /  1.0e7 /              ! in cm^2/s (background visc.)
      data visc_const_2  /   24.5 /              ! unitless
      data visc_const_3  /    0.2 /              ! unitless
      data visc_const_4  / 1.0e-8 /              ! in 1/cm
      data visc_const_5  /      3 /              ! unitless (INTEGER)

      data visc_vel_scale_length  / 1500.0e2 /   ! in cm

#ifdef taperhrzvd
      data taper_c /0.06/
#endif
cwjm26aug03end

c     WGL Aug_08_2005_end
c     WGL June 2/06 end       taken from LNB and put into LQ8
c     WGL June 30/06 end      taken from LQ8 and put into LQG
   
c-----------------------------------------------------------------
c     initialize some horizontal mixing coefficients. see "chmix.h"
c-----------------------------------------------------------------

      data am, ah /1.0e8, 0./

c------------------------------------------------
c     set bottom drag coefficient. see "scalar.h"
c------------------------------------------------

      data cdbot /0.0013/

#ifdef testcfl
c
c------------------------------------------------------------------
c     factor by which the CFL criteria must be exceeded in order to
c     stop the integration.
c------------------------------------------------------------------
c
      data cflcrt /1.5/
#endif
c
c------------------------------------------------------------------
c     default to fully implicit vertical mixing. zero gives explicit
c------------------------------------------------------------------
c
#if defined implicitvmix || defined isopycmix
      data aidif /1.0/
#else
      data aidif /0.0/
#endif
 
#ifdef readchunk

c------------------------------------------------------------------
c     Specify the j indices which determine the chunk-size of each   
c     task, in order to improve load-balancing.  
c------------------------------------------------------------------

# if defined model192x96v5 || defined model192x96l29_3x3v2 || defined  model192x96l33v1

      data jstart2/  1, 49/

      data jstart4/  1, 25, 50, 75/

      data jstart8/  1, 13, 25, 37, 49, 62, 75, 87 /

      data jstart12/1,9,17,25,33,41,49,57,65,73,81,89/

      data jstart16/ 1,7,13,19,25,31,37,43,49,55,61,67,73,79,85,91/

      data jstart24/  1,  5,  9, 13, 17, 21, 25, 29, 33, 37, 41, 45,
     >               49, 53, 57, 61, 65, 69, 73, 77, 81, 85, 89, 92/

      data jstart32/  1, 4, 7,10,13,16,19,22,25,28,31,34,37,40,43,
     $               46,49,52,55,58,61,64,67,70,73,76,79,82,85,88,
     $                                                      91,94/

# endif

# if defined model256x192l29 || defined model256x192l33v1 || defined model256x192l40v1 || defined model256x192l45v1

      data jstart2/   1,  97/

      data jstart4/   1,  49,  97, 145/

      data jstart8/   1,  25,  49,  73,  97, 121, 145, 169/

      data jstart12/  1,  17,  33,  49,  65,  81,  97, 113, 
     &              129, 145, 161, 177/

      data jstart16/  1,  13,  25,  37,  49,  61,  73,  85,
     &               97, 109, 121, 133, 145, 157, 169, 181/ 

      data jstart24/  1,   9,  17,  25,  33,  41,  49,  57, 
     &               65,  73,  81,  89,  97, 105, 113, 121,
     &              129, 137, 145, 153, 161, 169, 177, 185/

c     data jstart32/  1,   7,  13,  19,  25,  31,  37,  43,
c    $               49,  55,  61,  67,  73,  79,  85,  91,
c    $               97, 103, 109, 115, 121, 127, 133, 139,
c    $              145, 151, 157, 163, 169, 175, 181, 187/

c     data jstart32/  1,   8,  14,  20,  26,  32,  38,  44,
c    $               50,  56,  62,  68,  74,  80,  86,  92,
c    $               98, 104, 110, 116, 122, 128, 134, 140,
c    $              146, 152, 158, 164, 170, 176, 182, 188/

c     data jstart32/  1,   8,  15,  21,  27,  33,  39,  45,
c    $               51,  57,  63,  69,  75,  81,  87,  93,
c    $               99, 105, 111, 117, 123, 129, 135, 141,
c    $              147, 153, 159, 165, 171, 177, 183, 188/

      data jstart32/  1,   8,  15,  22,  28,  34,  40,  46,
     $               52,  58,  64,  70,  76,  82,  88,  94,
     $              100, 106, 112, 118, 124, 130, 136, 142,
     $              148, 154, 160, 166, 172, 178, 183, 188/

c     data jstart32/  1,   8,  15,  22,  29,  34,  41,  47,
c    $               53,  59,  65,  71,  77,  83,  89,  95,
c    $              101, 107, 113, 119, 125, 131, 137, 143,
c    $              149, 155, 161, 167, 173, 178, 183, 188/

# endif

#endif

c------------------------------------------------------------------
c     set type of time mixing. see "switch.h"
c     Note: eb_after_coupling is used only with flux-coupler
c------------------------------------------------------------------

      data eb /.true./

c------------------------------------------------------------------
c     set number of time steps between time mixing. see "switch.h"
c------------------------------------------------------------------

      data nmix /17/

c------------------------------------------------------------------
c     set number of convective passes in "tracer.F". see "scalar.h"
c------------------------------------------------------------------

      data ncon /1/

c------------------------------------------------------------------
c     default starting & ending coordinates for matrix prints during
c     diagnostic time steps (lats & lons in degrees, depths in cm)
c     see "cprnts.h"
c------------------------------------------------------------------

      data prlat /                       10*100.0/
      data prslon /180.0, 180.0, 180.0, 180.0, 6*0.0/
      data prelon /250.0, 250.0, 250.0, 250.0, 6*0.0/
      data prsdpt /nlatpr*0.0/
      data predpt /nlatpr*6000.e2/
      data slatxy, elatxy, slonxy, elonxy /-90.0, 90.0, 0.4, 359.6/

c--------------------------------------------------------------------
c     default i/o units. see "iounit.h"
c--------------------------------------------------------------------

c     WGL July 19/07 insert code for RHS diagnostic output

c     WGL Feb 8/07  icccrh is used for rhs_avg option only
c                   Bill and SHan used 42, but WGL will start with 81
c                   which is identical to the gz output file

      data iorest /21/
c     data icccri /32/, icccro /22/, icccrh /42/
      data icccri /32/, icccro /22/, icccrh /81/
      data iormsk /55/

c     end  insert code for RHS diagnostic output

c------------------------------------------------------------------
c     input unit numbers for momentum forcing data, taux and tauy
c------------------------------------------------------------------

      data iunmsflx /61,62/

c------------------------------------------------------------------
c     input unit numbers 65 to 79 are reserved for tracer forcing data.
c     depending on the surface flux ifdef option, they may not all be
c     used.
c------------------------------------------------------------------

      data iuntsflx /71,72,73,74,75,76,77,78,79,  65,66,67,68,69,70/

c------------------------------------------------------------------
c     unit for cccma-style output (gz files)
c------------------------------------------------------------------

      data iunccco /81/

#ifdef constvmix3d
c     WGL June 22/00 add in 3D vertical eddy diffusivity option
c         ### Note address slab array as: fkph3d(i,k,j) ###

      data ifkp3d /82/
#endif


c--------------------------------------------------
c     initialize physical constants. see "scalar.h"
c--------------------------------------------------

      data grav /980.616/
      data cpsw /3.996e7/

c------------------------------------------------------------------
c     set latitudes used in filtering of tracer and velocity fields
c     see "pfil.h"
c------------------------------------------------------------------
 
#ifdef fourfil
      data rjfrst /-74.22/
      data rjft0, rjft1, rjft2 /-68.5, -72.2, 72.2/
      data rjfu0, rjfu1, rjfu2 /-70.5, -74.2, 74.2/
#endif
 
c---------------------------------------------------------------------
c     "dtxcel" specifies the depth-dependent dtts timestep multipliers
c      see "accel.h"
c---------------------------------------------------------------------
 
c      data dtxcel /km*1.0/
 
#if defined constvmix && defined implicitvmix
      data vvclim, vdclim / 1.0e6, 1.0e6/
#endif
 
#ifdef isopycmix

c---------------------------------------------------------------------
c     initialize constants for isopycnal oriented mixing of tracers
c     see "cisop.h"
c---------------------------------------------------------------------

c     WGL May 12/03 Note slmxm = -1/slmxr (added for optimization)

      data slmxr  / 100.0/
      data slmxm  /-0.01/
      data ahisop / 2.0e7/

c---------------------------------------------------------------------
c     isopycnal thickness diffusion coefficient is defined
c---------------------------------------------------------------------

      data athkdf / 2.0e7/

c---------------------------------------------------------------------
c     reference pressure level intervals are defined (see "cisop.h").
c     "dptlim" must have "nrpl+1" elements (see "param.h"). also,
c     "dptlim" are in cm.
c---------------------------------------------------------------------

# if defined model192x96v5 || defined model192x96l29_3x3v2
      data dptlim /    0.0e2,  900.0e2, 1800.0e2, 2700.0e2, 3600.0e2,
     >              4500.0e2, 5435.0e2/
# endif

# ifdef model192x96l33v1
      data dptlim /    0.0e2,  900.0e2, 1800.0e2, 2700.0e2, 3600.0e2,
     >              4500.0e2, 5435.0e2/
# endif

# if defined model256x192l29  || defined model256x192l33v1 || defined model256x192l40v1 || defined model256x192l45v1
      data dptlim /    0.0e2,  900.0e2, 1800.0e2, 2700.0e2, 3600.0e2,
     >              4500.0e2, 5435.0e2/
# endif

c---------------------------------------------------------------------
c     REMARK: the first and the last elements of "dptlim" must be the 
c             depth at the top (0cm) and the maximum bottom depth,
c             respectively. Also, the elements of "dptlim" must be in
c             increasing order.
c---------------------------------------------------------------------

# ifdef isopycmixspatialvar

      data dslope,slopec /0.001,0.004/

# endif
#endif
 
c-----------------------------------------------------------------
c     Set some of the constants used in the sflx subroutines
c-----------------------------------------------------------------
c
c     WGL May 26/99 
c     Change ocn_ref_salinity to 34.63 from 34.7
c     Change rho_cp_o to 4089750. from 4100000.0
 
      data tk0               /273.16  / ! melting point of sea-ice (K)
     1,    ocn_ref_salinity  / 34.63  / ! ocean reference salinity (ppt)  
     1,    rho_cp_o          /4089750./ ! water density*heat capacity (J/m**3/K)
     1,    ocn_ref_density   /1025.0  / ! ocean reference density (kg/m^3)
 
#ifdef ewmix2
# ifdef model192x96l33v1
      data  nmedmx  /  8/
      data  iatlmx  /189/
      data  jatlmx  / 68/
      data  imedmx  /  3/
      data  jmedmx  / 69/
# endif
# if defined model192x96v5 || defined model192x96l29_3x3v2
      data  nmedmx  /  4/
      data  iatlmx  /189/
      data  jatlmx  / 68/
      data  imedmx  /  3/
      data  jmedmx  / 69/
# endif
#endif

#ifdef ewmix3
c     WGL Oct 28/05 as in MERMOD, move mixing location
c                   from 190 from 189

# ifdef model192x96l33v1
      data  nmedmx  /  8/
      data  iatlmx  /190/
      data  jatlmx  / 68/
      data  imedmx  /  3/
      data  jmedmx  / 69/
# endif
# if defined model192x96v5 || defined model192x96l29_3x3v2
      data  nmedmx  /  4/
      data  iatlmx  /190/
      data  jatlmx  / 68/
      data  imedmx  /  3/
      data  jmedmx  / 69/
# endif
#endif

#ifdef topostress

c     set parameters for calculating topographic stress
c
c     set length scale tslse1 to zero to turn off application
c     of topographic stress through viscosity
c     ntsf = number of filter passes for tsu and tsv

      data tslse1 /15.0e5/
      data tslsp1 /3.0e5/
      data ntsf /1/

c     set the time scale restts to zero to turn off application
c     of topographic stress through streamfunction relaxation.
c     note: if restts is greater than zero AND tslse1 is not
c     zero, topographic stress is applied through viscosity and
c     streamfunction will be relaxed toward zero, no matter how
c     tslse2 or tslsp2 are set

      data tslse2 /30.0e5/
      data tslsp2 /3.0e5/
      data restts /0.0/
#endif
 
      end

c--------------------------------------------------------------------------
c     $Id: blkdta.F,v 1.2 2009/06/30 21:32:28 acrngcm Exp $
c--------------------------------------------------------------------------
