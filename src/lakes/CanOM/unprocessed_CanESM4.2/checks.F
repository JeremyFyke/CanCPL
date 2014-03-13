#include "CPP_I"
#include "CPP_I_ocean"
      subroutine checks
#include "top.h"

      logical errorc, test
#include "param.h"
#include "accel.h"
#include "chmix.h"
#ifdef isopycmix
# include "cisop.h"
#endif
#include "coord.h"
#include "cvbc.h"   
#include "cvmix.h"
#include "cregin.h" 
#include "ctask.h"
#include "grdvar.h"
#include "levind.h"
#include "scalar.h"
#include "switch.h"
 
      real    dymin, dxmin, dzmin, xlmax, fzimax
      integer i,j, k, num
      real    chkfac, dtxl, dxdymn, chk, dysq, dxsq
      real    clix, h1, h2, hx
      integer not_supported, num_not, num_all, not_used

      character*80 undef_opt(200) 
      data         undef_opt/200*' '/
      R_START_
#include "start.h" /* This contains executable statements */
c
c-----------------------------------------------------------------------
c     do consistency checks before allowing NCOM to continue
c-----------------------------------------------------------------------
c
      errorc = .false.
      if (stdout > 0) write (stdout,9000) ' Consistency check messages:'
c

#ifndef upwind3  
         if (stdout > 0) write (stdout,9000)
     $  '==> Error:  upwind3 must be selected.                        '
        errorc = .true.
#endif 

#ifdef isopycmix
      if (aidif .lt. p5) then
         if (stdout > 0) write (stdout,9000)
     $  '==> Error:  isopycmix must use aidif >= 0.5                  '
     $, '            (must be fully implicit)                         '
        errorc = .true.
      endif
c
# if !defined kmix &&  !defined constvmix
        if (stdout > 0) write (stdout,9000)
     $  '==> Error: either  "kmix" or "constvmix"                     '
     $, '           option must be turned on with isopycmix.          '
        errorc = .true.
# endif

# if !defined consthmix 
        if (stdout > 0) write (stdout,9000)
     $  '==> Error: since isopycmix only affects tracer diffusion,    '
     $, '    "consthmix" must be     '
     $, '    turned on with for use in mixing momentum in clinic      '
     $, '    (only "consthmix" has been checked out)                  '
        errorc = .true.
# endif
# if defined consthmix
        if (stdout > 0) write (stdout,9000)
     $  '==> Note: consthmix will only affect mixing of momentum      '
     $, '    since isopycmix was specified for tracer diffusion       '
# endif
#endif

c#ifdef topostress
c# ifndef consthmix
c        if (stdout > 0) write (stdout,9000)
c     $  '==> Warning: application of topographic stress through       '
c     $, '             viscosity has only been implemented for the     '
c     $, '             consthmix option.                               '
c# endif
c#endif

c     WGL June 30/06 begin    taken from LQ8 and put into LQG
c     WGL June 2/06 begin     taken from LNB and put into LQ8

c     WGL Aug_08_2005_begin
c         Some checks taken from WM's MBBmod and then
c         modified to deal with i/o units:

#ifdef topostress
cwjm27aug03begin
        if (stdout > 0) write (stdout,9000)
     $  '==> Warning: application of topographic stress               '
     $, '             disabled pending reformulation in terms of      '
     $, '             spatially dependent and possibly anisotropic    '
     $, '             viscous coefficients viscosity_1 and            '
     $, '             viscosity_2, rather than aau, bbu, etc.         '
        errorc = .true.

cwjm27aug03end
#endif

cwjm27aug03begin
#ifndef consthmix
        if (.not. am_const) then
          if (stdout > 0)  write (stdout,9000)
     $    '==>Error: NCOM momentum equations and the source code are  '
     $,   '   compatable only with the "consthmix" option if the      '
     $,   '   horizontal eddy viscosity coefficients are spatially    '
     $,   '   varying. The source code must be modified for other     '
     $,   '   horizontal momentum mixing options.                     '
          errorc = .true.
        endif
#endif
cwjm27aug03end

c     WGL Aug_08_2005_end
c     WGL June 2/06 end       taken from LNB and put into LQ8
c     WGL June 30/06 end      taken from LQ8 and put into LQG

#if !defined constvmix && !defined kmix &&!defined isopycmix
        if (stdout > 0) write (stdout,9000)
     $  '==> Error: either "constvmix", "kmix",                       '
     $, '           or "isopycmix" option must be turned on.          '
        errorc = .true.
#endif

#if !defined isopycmix  && !defined consthmix
        if (stdout > 0) write (stdout,9000)
     $  '==> Error: either "consthmix"         '
     $, '           or "isopycmix" option must be turned on.          '
        errorc = .true.
#endif
#if defined consthmix
        if (am .gt. 1.e11 .or. ah .gt. 1.e11) then
          if (stdout > 0) write (stdout,9000)
     $  '==> Error: "am" and/or "ah" are too big for the              '
     $, '             "consthmix"  mixing option                      '
          errorc = .true.
        endif
#endif

c     WGL June 30/06 begin    taken from LQ8 and put into LQG
c     WGL June 2/06 begin     taken from LNB and put into LQ8
c     WGL Aug_08_2005_start

cwjm27aug03begin
c  modified to allow for .not. am_const
c
#if defined consthmix
        if ( am_const ) then
          if ( am .gt. 1.e11 ) then
            if (stdout > 0) write (stdout,9000)
     $    '==> Error: "am" is too big for the "consthmix" mixing      '
     $,   '           option                                          '
            errorc = .true.
          endif
        endif

        if ( ah .gt. 1.e11 ) then
          if (stdout > 0) write (stdout,9000)
     $      '==> Error: "ah" is too big for the "consthmix" mixing    '
     $,     '           option                                        '
          errorc = .true.
        endif
#endif
cwjm27aug03end

c     WGL Aug_08_2005_end
c     WGL June 2/06 end       taken from LNB and put into LQ8
c     WGL June 30/06 end      taken from LQ8 and put into LQG
#if defined isopycmixspatialvar && !defined isopycmix
        if (stdout > 0) write (stdout,9000)
     >  '==> Error: "isopycmix" must be defined to use the          '
     >, '           "isopycmixspatialvar" option                    '
        errorc = .true.
#endif

      if ((dtuv .ne. dtsf) .or. (dtuv .ne. dtts)) then
        if (stdout > 0) write (stdout,9000)
     $  '==> Warning: use of unequal time steps implies the transient '
     $, '             response is unimportant and multiple equilibria '
     $, '             do not exist.                                   '
      endif

#if defined coupler_sa && !defined coupler_cgcm
        write (stdout,9000)
     >  '==> Error: "coupler_cgcm" must be defined to use the         '
     >, '           "coupler_sa" option                               '
        errorc = .true.
#endif


#if defined coupler_cgcm && defined jclpnt_call
        write (stdout,9000)
     >  '==> Error: "jclpnt_call" must be turned off to use           '
     >, '           the "coupler" option                              '
        errorc = .true.
#endif

cif defined solar_penetr && defined biotic
c        write (stdout,9000)
c     >  '==> Error: "solar_penetr" and "biotic" options cannot be     '
c     >, '           turned on simultaneously                          '
c        errorc = .true.
c#endif
c#if defined solar_penetr_noice && defined biotic
c        write (stdout,9000)
c     >  '==> Error: "solar_penetr_noice" zeros qsol_o there there is  '
c     >, '           ice (gc=1); with carbon, need q_sol for biota calc'
c     >, '           -> use solar_penetr_noice2 instead'
c        errorc = .true.
c#endif
c#if defined solar_penetr_noice && defined solar_penetr_noice2
c        write (stdout,9000)
c     >  '==> Error: solar_penetr_noice and solar_penetr_noice2  '
c     >, '           are mutually exclusive; choose'
c     >, '             solar_penetr_noice2 for CanESM1.5+ and CanCM'
c     >, '             neither for CanESM1'
c     >, '             solar_penetr_noice to reproduce pre-merger CanCM '
c        errorc = .true.
c#endif
c#if defined solar_penetr_noice || defined solar_penetr_noice2
c# if !defined solar_penetr
c        write (stdout,9000)
c     >  '==> Error: need solar_penetr turned on if using   '
c     >, '           solar_penetr_noice or solar_penetr_noice2'
c        errorc = .true.
c# endif
c#endif
        
c-----------------------------------------------------------------------
c     check for mixing coefficients larger than stability permits
c-----------------------------------------------------------------------
c
      dymin  = dyt(2)
      dxmin  = dxt(2)
      dzmin  = dzt(1)
      xlmax  = dtxcel(1)
c
c     compute the maximum value of "fzisop"
c
#ifdef isopycmix
      fzimax = fzisop(1)
#endif
c
      do 100 j=2,jmtm1
        dymin  = min(dymin,dyt(j))
100   continue
      do 200 i=2,imtm1
        dxmin  = min(dxmin,dxt(i))
200   continue
      do 300 k=2,km
        xlmax  = max(xlmax,dtxcel(k))
        dzmin  = min(dzmin,dzt(k))
c
#ifdef isopycmix
        fzimax = max(fzimax,fzisop(k))
#endif
c
300   continue
c
      if (xlmax .gt. c1) then
        if (stdout > 0) write (stdout,9000)
     $  '==> Warning: use of accelerated time steps implies the       '
     $, '             transient response is unimportant and multiple  '
     $, '             equilibria do not exist. stability tests will   '
     $, '             use "dtts" multiplied by the maximum "dtxcel"   '
      endif

c
c     WGL June 30/06 begin    taken from LQ8 and put into LQG
c     WGL June 2/06 begin     taken from LNB and put into LQ8
c     WGL Aug_08_2005_start
cwjm27aug03begin
c-----------------------------------------------------------------------
c     check lateral diffusion criteria
cwjm  lateral diffusion stability check moved to var_hmix.F
c-----------------------------------------------------------------------
cwjm27aug03end
c     WGL Aug_08_2005_end
c     WGL June 2/06 end       taken from LNB and put into LQ8
c     WGL June 30/06 end      taken from LQ8 and put into LQG

c-----------------------------------------------------------------------
c     check vertical mixing options
c-----------------------------------------------------------------------
 
# ifdef constvmix3d
c     WGL June 22/00 add in 3D vertical eddy diffusivity option
      if (stdout > 0) write(stdout,352)
 352  format(' Option constvmix3d has been selected so fkph checks',/,
     &       ' are not to be trusted')
# endif

#ifdef constvmix
      do 360 k=1,km
        if ((dtts*dtxcel(k)*fkph)/dzt(k)**2 .ge. p25) then
          if (stdout > 0) write (stdout,9000)
     $  '==> Warning: vertical diffusive criteria exceeded for "fkph".'
     $, '             use a smaller "dtts", "dtxcel", and/or "fkph"   '
         if (stdout > 0) write (stdout,'(a48,i3)') ' at level =',k
        endif
360   continue
      if ((dtuv*fkpm)/dzmin**2 .ge. p25) then
        if (stdout > 0) write (stdout,9000)
     $  '==> Warning: vertical diffusive criteria exceeded for "fkpm".'
     $, '           use a smaller "dtuv" and/or "fkpm"                '
      endif
#endif
c#ifdef implicitvmix
c     write (stdout,9000)
c    $  '==> Warning: "implicitvmix" turns convective adjustment off. '
c    $, '              It will be handled by the vertical mixing      '
c#else
c     write (stdout,9000)
c    $  '==> Warning: convective adjustment is enabled. Verify that   '
c    $, '             "ncon" is set appropriately                     '
c#endif

c     WGL June 30/06 begin    taken from LQ8 and put into LQG
c     WGL June 2/06 begin     taken from LNB and put into LQ8
c     WGL Aug_12_2005_begin
c         LMGmod includes changes from Bill M's MCKmod (inserted into
c         LMDmod) to  deal with tidal mixing

cwjm13nov03begin tidal_mixing
#if defined tidal_mixing && !defined implicitvmix
      write (stdout,9000)
     & '==> Error: Use of tidal_mixing requires     '
     &,'           option "implicitvmix"                              '
        errorc = .true.
# endif
cwjm13nov03end   tidal_mixing

c     WGL Aug_12_2005_end
c     WGL June 2/06 end       taken from LNB and put into LQ8
c     WGL June 30/06 end      taken from LQ8 and put into LQG

c
c    Oct 28/99 WGL : Code from KZs kb8 inserted here:
c
#ifdef implicitvmix
# ifdef fullconvect
      if (stdout > 0) write (stdout,9000)
     & '==> Error: the full convective scheme is incompatible with    '
     &,'           option "implicitvmix"                              '
        errorc = .true.
# endif
#else
# ifdef fullconvect
      if (stdout > 0) write (stdout,9000)
     & '==> Warning: the full convective scheme is enabled.           '
     &,'             it will ignore "ncon" and remove all instability '
# else
      if (stdout > 0) write (stdout,9000)
     & '==> Warning: the standard convective scheme is enabled. Verify'
     &,'              that "ncon" is set to what is wanted:           '
      if (stdout > 0) write (stdout,'(a48,i3)') 
     &                '"ncon" is currently set to ',ncon
# endif
#endif
c
c
#ifdef kmix
      if (dzt(1).lt.200.) then
        if (stdout > 0) write (stdout,9000)
     $  '==> Warning: when using very fine vertical resolution,       '
     $, '            the surface reference values of velocity and     '
     $, '            buoyancy in subroutine "bldepth" in "kmixs.F"    '
     $, '            should be computed as the average over the       '
     $, '            upper 1/10th thickness of the boundary layer     '
     $, '            instead of just using the surface values.        '
      endif
#endif
c
c-----------------------------------------------------------------------
c     check for rough topography
c-----------------------------------------------------------------------
c
      if (cdbot .eq. c0) then
        test = .false.
        do 400 j=2,jmtm1
          do 390 i=2,imtm1
            if (kmt(i,j) .ne. 0 .and. kmt(i,j) .ne. km) test = .true.
390       continue
400     continue
        if (test) then
          if (stdout > 0) write (stdout,9000)
     $  '==> Warning: rough topography may induce checkerboarding     '
     $, '             especially in shelf regions. use of             '
     $, '             "cdbot" > 0.0 may help to supress it.           '
        endif
      endif
c
c-----------------------------------------------------------------------
c     check range of implicit factors
c-----------------------------------------------------------------------
c
#if defined implicitvmix || defined isopycmix
      if (aidif .lt. c0 .or. aidif .gt. c1) then
        if (stdout > 0) write (stdout,9000)
     $  '==> Error: "aidif" must be between 0.0 & 1.0                 '
          errorc = .true.
      endif
#else
      if (aidif .gt. c0) then
        if (stdout > 0) write (stdout,9000)
     $  '==> Warning: "aidif" was set > 0.0  but "implicivmix" is not '
     $, '              defined, so vertical mixing  will be  explicit '
     $, '                                      '
      endif
#endif
c
c     WGL Oct 29/03  Semi-implicit treatment of coriolis commented out
c                    as this option is only needed if delta x > 5 degrees
c     if (acor .gt. c0) then
c       write (stdout,9000)
c    $  '==> Warning: "acor" was set > 0.0  implying that the         '
c    $, '              coriolis term will be handled implicitly       '
c     endif
c     if (acor .lt. c0 .or. acor .gt. c1) then
c       write (stdout,9000)
c    $  '==> Error: "acor" must be between 0.0 & 1.0                  '
c         errorc = .true.
c     endif
c
c-----------------------------------------------------------------------
c     check for resolved inertial oscillation
c-----------------------------------------------------------------------
c
c     if (acor .eq. c0) then
c       fmax = abs(fcor(2))
c       do 410 j=3,jmtm2
c         fmax = max(fmax,abs(fcor(j)))
c410    continue
c       if (dtuv .gt. p25*(c2*pi)/fmax) then
c         write (stdout,9000)
c    $  '==> Warning: the inertial oscillation is not resolved.       '
c    $, '             reduce "dtuv" or use "acor" > 0.0               '
c       endif
c     endif
#ifdef consthmix
c
c-----------------------------------------------------------------------
c     search for topographic instabilities (based  on the  work of
c     Peter Killworth  ...  eqn 11 from ocean modeling nov 1987)
c-----------------------------------------------------------------------
c
      num   = 50
      do 500 j=2,jmtm1
        dysq = dyt(j)**2
        do 490 i=2,imtm1
          if (kmt(i+1,j-1) .ne. 0 .and. kmt(i+1,j) .ne. 0) then
            dxsq = (dxt(i)*cst(j))**2
            clix = am*dtuv/dxsq
            h1   = zw(kmt(i+1,j-1))
            h2   = zw(kmt(i+1,j))
            hx   = (8.0*h1*h2/(h1+h2)**2 + dxsq/dysq)/(4.0 + dxsq/dysq)
            if (clix .ge. hx .and. num .ge. 0) then
              num = num - 1
    1         if (stdout > 0) write (stdout,'(1x,a56,a31,i4,a1,i4,a1)')
     $        '==>   Warning: Killworth topographic roughness condition'
     $,       ' exceeded at location (i,j) = (',i+1,',',j,')'
              if (num .eq. 0) then
                if (stdout > 0) write (stdout,9000)
     $         '==> Warning: msgs terminated after 50 cases were found '
              endif
            endif
          endif
490     continue
500   continue
#endif


#ifdef clinic_bering
# ifdef model256x192l29
      if (stdout > 0) write (stdout,9000)
     $  '==> Error: Optn clinic_bering not valid for model256x192l29',/
      errorc = .true.
# endif
# ifdef model256x192l33v1
      if (stdout > 0) write (stdout,9000)
     $  '==> Error:  clinic_bering not valid for model256x192l33v1  ',/
      errorc = .true.
# endif
# ifdef model256x192l40v1
      if (stdout > 0) write (stdout,9000)
     $  '==> Error:  clinic_bering not valid for model256x192l40v1  ',/
      errorc = .true.
# endif
# ifdef model256x192l45v1
      if (stdout > 0) write (stdout,9000)
     $  '==> Error:  clinic_bering not valid for model256x192l45v1  ',/
      errorc = .true.
# endif

#endif

c
c-----------------------------------------------------------------
c       Test for readchunk incompatibilities
c-----------------------------------------------------------------
c
#ifdef readchunk

# if !defined model192x96v5 && !defined model192x96l29_3x3v2 && !defined model192x96l33v1 && !defined model256x192l29 && !defined model256x192l33v1 && !defined model256x192l40v1 && !defined model256x192l45v1

        if (stdout > 0) write (stdout,9000)
     $  '==> Error: A non-supported model resolution was selected.  ',/
        errorc = .true.

# else

      if ( .NOT.  (
     1             ntasks .eq. 1  
     1      .or.   ntasks .eq. 2
     1      .or.   ntasks .eq. 4  
     1      .or.   ntasks .eq. 8  
     1      .or.   ntasks .eq. 12
     1      .or.   ntasks .eq. 16 
     1      .or.   ntasks .eq. 24
     1      .or.   ntasks .eq. 32
     1                              )) then
        if (stdout > 0) write (stdout,9000)
     $  '==> Error: Presently, the "readchunk" option is valid only   '
     $, '           for ntasks = 1,2,4,8,12,16R,24 or 32.             '
     $, '           (See rdchunk.h )                                  '
        errorc = .true.
      endif 
  
# endif

#endif  /* readchunk */
 
c-----------------------------------------------------------------
c       Test for options which are presently not supported by
c       the NCOM developers.
c-----------------------------------------------------------------
 
      not_supported = 0
 
#ifdef constvmixdmxl  
      not_supported = not_supported + 1
      undef_opt (not_supported) = 'constvmixdmxl'
#endif
 
#ifdef constvmixvmxl  
      not_supported = not_supported + 1
      undef_opt (not_supported) = 'constvmixvmxl'
#endif
 
#ifdef nohilats
      not_supported = not_supported + 1
      undef_opt (not_supported) = 'nohilats'
#endif
 
c
c-----------------------------------------------------------------
c       Report those options, selected by the user,  which are 
c       presently not supported by the NCOM developers.                                                                 
c-----------------------------------------------------------------
c
      if (not_supported .gt. 0 .and. stdout > 0) then
 
         write(stdout,'(/,3x, a90)')
     &               'WARNING: The following '
     1              // 'options are not presently supported in '
     1                    // 'NCOM: '
         write(stdout,*) ' '
         do num_not = 1, not_supported
           write(stdout,'(10x,20a,30a)')   
     &                     ' unsupported option: '
     1,                    undef_opt(num_not)
         enddo
       endif
 
      if (not_supported .gt. 0) then
         do num_all = 1, 200
           undef_opt(num_all) = ' '
         enddo             
      endif ! (not_supported .gt. 0) 
c
c-------------------------------------------------------------------
c       Test for options which have been removed from the NCOM code.
c-------------------------------------------------------------------
 
      not_used = 0
 
#ifdef kmixnokpp
      not_used = not_used + 1
      undef_opt (not_used) = 'kmixnokpp'
      errorc = .true.
#endif

#ifdef wrteofmonth
      not_used = not_used + 1
      undef_opt (not_used) = 'wrteofmonth'
      errorc = .true.
#endif
 
c
c-----------------------------------------------------------------
c       Report those options, selected by the user,  which do not
c       presently exist in NCOM.
c-----------------------------------------------------------------
c
      if (not_used .gt. 0 .and. stdout > 0) then
         write(stdout,'(/,3x,a100)')
     &                    'ERROR: The following options '
     1                    // '(and associated code) have been '
     1                    // 'removed from NCOM:'
         write(stdout,*) ' '
         do num_not = 1, not_used 
           write(stdout,'(10x,20a,30a)') ' deleted option: '
     1,                        undef_opt(num_not)
         enddo             
      endif ! (not_used .gt. 0) 
 
c-----------------------------------------------------------------
c       End of consistency checks.
c-----------------------------------------------------------------

      if (stdout > 0) write (stdout,9000) 
     &               ' End of consistency check messages: '
      if (errorc) stop '=>checks'

      call flush (stdout)

c
c
#include "fini.h"
      R_FINI_
      return

9000  format (/,(1x,a80))
      end
c--------------------------------------------------------------------------
c    $Id: checks.F,v 1.2 2009/06/30 21:32:28 acrngcm Exp $
c--------------------------------------------------------------------------
