#include "CPP_I"
#include "CPP_I_ocean"

      subroutine oinit1
#include "top.h"

c     This subroutine has the first part of ocean model initialization
c     that is done before the parameter and restart files are read in.
c
c     In addition, the NCAR copyright notice is here from
c     what was originally called ocean.F by their group.

c=======================================================================
c
c                   CCCMA  Ocean Model (OGCM 3.1)
c                   ==============================
c
c             A primitive-equation ocean model upgraded by the
c
c                   Coupled Model Working Group
c                   Canadian Centre for Climate Modelling and Analysis
c                   Meteorological Service of Canada
c                   c/o  University of Victoria, P.O. Box 1700, STN CSC,
c                   Victoria, B.C., CANADA  V8W 2Y2.
c
c       This model is based upon, but differs substantially from the
c                                     ~~~~~~~~~~~~~~~~~~~~~
c
c                   NCAR CSM Ocean Model (NCOM 1.3)
c                   ===============================
c
c             A primitive-equation ocean model upgraded by the
c
c                   NCAR Oceanography Section
c                   National Center for Atmospheric Research *
c                   PO Box 3000, Boulder, CO 80307
c
c       This model is based upon, but differs substantially from the
c                                     ~~~~~~~~~~~~~~~~~~~~~
c
c                   GFDL Modular Ocean Model (MOM 1.1)
c                   ==================================
c
c                        which was implemented by
c
c                   R.C. Pacanowski   K. Dixon    A. Rosati
c                   Geophysical Fluid Dynamics Laboratory /NOAA
c                   Princeton, NJ. 08542
c
c                         based on the work of
c
c         Kirk Bryan: A numerical method for the study of the  of the
c         circulation world ocean: 1969, J. Computat. Phys 4 347-376
c
c                                 and
c
c         the invaluable work of Mike Cox & Bert Semtner on earlier
c                       fortran implementations.
c
c
c
c        The NCAR CSM Ocean Model (NCOM) is an ocean modeling research 
c        tool at NCAR. Others may freely use it, subject to the 
c        conditions below.  Please refer to the NCAR Technical Note
c         _The_NCAR_CSM_Ocean_Model_ (NCAR/TN-423+STR) for 
c        documentation of the model.
c
c        Future updated documentation will be available via the
c        official CSM home page (http://www.cgd.ucar.edu/csm/index.html)
c
c
c        Substantial changes to MOM 1.1 have been made in the
c        NCOM, and present MOM 1.1 users should be alert to such
c        changes and familiarize themselves with the many differences.
c        The user should pay particular attention
c        to the added model features and to the list of preprocessor
c        options: many of the MOM 1.1 options have been removed (see
c        checks.F), and several new options have been added.
c        Many of these differences have been noted where they occur in 
c        the code, but it was impractical to mark all such differences.
c
c
c       * The National Center for Atmospheric Research is sponsored by
c         the National Science Foundation.
c
c
c
c            NCAR CSM Ocean Model, Version 1.3
c            All upgrades from the GFDL MOM 1.1 code
c            are subject to Copyright (C) 1996, 1997
c            University Corporation for Atmospheric Research
c            All Rights Reserved
c
c             +------------------------------------------+
c             | DISTRIBUTION TERMS AND CONDITIONS NOTICE |
c             +------------------------------------------+
c
c (c) Copyright 1997 University Corporation for Atmospheric Research/
c National Center for Atmospheric Research/
c Climate and Global Dynamics Division
c
c This software, the NCAR CSM Ocean Model (NCOM), version 1.3 , was
c upgraded by the Oceanography Section of the Climate and 
c Global Dynamics Division (CGD) of the National Center for Atmospheric
c Research (NCAR), which is operated by the University Corporation for
c Atmospheric Research (UCAR) and sponsored by the National Science
c Foundation (NSF).
c
c Access and use of this software shall impose the following obligations
c and understandings on the user.  The user is granted the right,
c without any fee or cost, to use, copy, modify, alter, enhance and
c distribute this software, and any derivative works thereof, and its
c supporting documentation for any purpose whatsoever, except commercial
c sales, provided that this entire notice appears in all copies of the
c software, derivative works and supporting documentation.  Further, the
c user agrees to credit UCAR/NCAR/CGD in any publications that result
c from the use of this software or in any software package that includes
c this software.  The names UCAR/NCAR/CGD, however, may not be used in
c any advertising or publicity to endorse or promote any products or
c commercial entity unless specific written permission is obtained from
c UCAR/NCAR/CGD.
c
c THE NCOM MATERIALS ARE MADE AVAILABLE WITH THE UNDERSTANDING THAT
c UCAR/NCAR/CGD IS NOT OBLIGATED TO PROVIDE (AND WILL NOT PROVIDE) THE
c USER WITH ANY SUPPORT, CONSULTING, TRAINING, OR ASSISTANCE OF ANY KIND
c WITH REGARD TO THE USE, OPERATION AND PERFORMANCE OF THIS SOFTWARE, NOR
c TO PROVIDE THE USER WITH ANY UPDATES, REVISIONS, NEW VERSIONS, OR BUG
c FIXES.
c
c THIS SOFTWARE IS PROVIDED BY UCAR/NCAR/CGD "AS IS" AND ANY EXPRESS OR
c IMPLIED WARRANTIES, INCLUDING BUT NOT LIMITED TO, THE IMPLIED
c WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
c DISCLAIMED.  IN NO EVENT SHALL UCAR/NCAR/CGD BE LIABLE FOR ANY
c SPECIAL, INDIRECT OR CONSEQUENTIAL DAMAGES OR ANY DAMAGES WHATSOEVER,
c INCLUDING BUT NOT LIMITED TO CLAIMS ASSOCIATED WITH THE LOSS OF DATA
c OR PROFITS, WHICH MAY RESULT FROM AN ACTION IN CONTRACT, NEGLIGENCE OR
c OTHER TORTIOUS CLAIM THAT ARISES OUT OF OR IN CONNECTION WITH THE
c ACCESS, USE OR PERFORMANCE OF THIS SOFTWARE.
c
 
#include "ocean.h"
#include "mpi_ocean.h"
#ifdef abiotic
#include "abiotic.h"
#endif
#ifdef bioticOCMIP2
#include "bioticOCMIP2.h"
#endif
#ifdef biotic
# include "biotic.h"
# include "biosource.h"
#endif
#ifdef new_eos
# include "density.h"
#endif

#ifdef readnthreads
      integer  omp_get_num_threads
#endif
      integer*4 ierr

      integer   j,k

#ifdef fourfil
      real circle(4)
      data circle /0.,-1.,0.,1./
#endif
      integer i, ibase, idummy, im, imm1, imqc, jbase, nff
      integer ME32o64, indp
      real    fimr, fx, fxa, fxb
      real    zmeter
      character(40) :: outfileName

#include "start.h"  /* This contains executable statements */
c=======================================================================
c     begin introductory section
c=======================================================================

c     iorest      = 21
c     icccri      = 32
c     icccro      = 22
c     iormsk      = 55
c     iunmsflx(1) = 61
c     iunmsflx(2) = 62
c     iuntsflx(1) = 71
c     iuntsflx(2) = 72
c
c#ifdef solar_penetr   
# if !defined biotic 
c     iuntsflx(3) = 73     ! 1-Fice                   (fraction)  
c     iuntsflx(4) = 74     ! open-ccean insolation    (W/m^2)  
c     iuntsflx(5) = 75     ! Climatological Chl       (mgChl/m3) 
#endif  
c 
# if defined abiotic || defined biotic || defined bioticOCMIP2 || defined cfc1112
c     iuntsflx(3) = 73     ! 1-Fice                   (fraction)
c     iuntsflx(4) = 74     ! converted SSMI windspeed (m/s)
c     iuntsflx(5) = 75     ! p/p0 sea-level pressure  (atm)
# endif
# ifdef biotic
c     iuntsflx(6) = 76     ! Qsol insolation          (W/m^2)
#  ifdef bio_Fe_mask
c     iuntsflx(7) = 77     ! Lfe map between (0,1)
#  endif
#  ifdef bio_phbound_array
c     iuntsflx(8) = 78     ! pH bound array
#  endif
# endif
c
# ifdef bioticOCMIP2
c     iuntsflx(6) = 76     ! PO4 restore data         (mmol/m^3)
# endif
# ifdef cfc1112
c     iuntsflx(6) = 76     ! CFC11/CFC12 atm data     (picoatm)
# endif
# ifdef abiotic
#  ifdef run_hist
c     iuntsflx(6) = 76     ! pco2atm                  (microatm)
c     iuntsflx(7) = 77     ! dc14atm                  (permil)
#  endif
#  ifdef run_future
c     iuntsflx(6) = 76     ! pco2atm                  (microatm)
#  endif
# endif /* abiotic */
c


c
c     iunccco     = 81
c     stdin       =  5
      stdout      =  6  ! stdout is 6 on node 0
                        ! stdout is -1 on all other nodes
                        ! unless there is output on all nodes.

c     write(6,*) 'oinit1', 1
                        
      nff = 8
      if (mynode == 0) write(6,*)'nff=8'
 
c#ifdef solar_penetr   
# if !defined biotic 
      nff = 8 + 3  
#endif 
 
# ifdef abiotic
#  ifdef run_carbon_equil
      nff = 8 + 3
#  endif
#  ifdef run_hist
      nff = 8 + 5
#  endif
#  ifdef run_future
      nff = 8 + 4
#  endif
# endif /* abiotic */

# ifdef biotic
      nff = 8 + 4
c
#  ifdef bio_phbound_array
#   ifdef bio_Fe_mask
      nff = 14
#   else
      nff = 13
#   endif
#  else
#   ifdef bio_Fe_mask
      nff = 13
#   endif
#  endif
      if (mynode == 0) write(6,*)'nff = ',nff
# endif /* biotic */

# ifdef bioticOCMIP2
      nff = 8 + 4
# endif /* bioticOCMIP2 */

# ifdef cfc1112
      nff = 8 + 3
# endif /* cfc1112 */

# ifdef constvmix3d
c     WGL June 22/00 add in 3D vertical eddy diffusivity option
c         ### Note address slab array as: fkph3d(i,k,j) ###
      nff = nff + 1
# endif

      R_START_

#ifdef jclpnt_call
      call jclpnt(nff, icccri, icccro, 
     &            iunmsflx(1), iunmsflx(2),
     &            iuntsflx(1), iuntsflx(2), 
c#ifdef solar_penetr   
# if !defined biotic 
     &            iuntsflx(3), iuntsflx(4), iuntsflx(5),  
#endif  

# if defined abiotic || defined biotic || defined bioticOCMIP2 || defined cfc1112
     &            iuntsflx(3), iuntsflx(4), iuntsflx(5),
# endif
# ifdef biotic
     &            iuntsflx(6),
#   ifdef bio_Fe_mask
     &            iuntsflx(7),
#   endif
#   ifdef bio_phbound_array
     &            iuntsflx(8),
#   endif
# endif

# ifdef bioticOCMIP2
     &            iuntsflx(6),
# endif
# ifdef abiotic
#  ifdef run_hist
     &            iuntsflx(6), iuntsflx(7),
#  endif
#  ifdef run_future
     &            iuntsflx(6),
#  endif
# endif /* abiotic */

#  ifdef constvmix3d
     &            ifkp3d,
#  endif
     &            iunccco, stdout)

#else
# ifdef coupler_cgcm
 
c     write(6,*) 'oinit1', 2
c     write(6,*) 'oinit1', 2, icccri
c     write(6,*) 'oinit1', 2, mynode
c     write(6,*) 'oinit1', 2, icccro
c     write(6,*) 'oinit1', 2, iunccco
c     call flush(6)
 
      OPEN(UNIT=icccri,FILE='OLDOS',FORM='UNFORMATTED',
     &     status='old',iostat=ierr)
c     write(6,*) 'oinit1', 2, 101
      if (mynode == 0) then
c     write(6,*) 'oinit1', 2, 102
       OPEN(icccro,FILE='NEWOS',FORM='UNFORMATTED')
c     write(6,*) 'oinit1', 2, 103
       OPEN(iunccco,FILE='NEWGZ',FORM='UNFORMATTED')
c     write(6,*) 'oinit1', 2, 104
c      OPEN(stdout,FILE='unit6_ocean')
c     write(6,*) 'oinit1', 2, 105
c     call flush (6)
      else
c     write(6,*) 'oinit1', 2, 111
      stdout = -1  ! no output on Nodes > 0
#ifdef OUTPUT_ALL_NODES
      stdout = 6
      write(outfileName,'(''ocn_out-'',i3.3)') mynode
      open (unit=stdout,file=outfileName)
#endif
c     write(6,*) 'oinit1', 2, 112
      endif
 
c     write(6,*) 'oinit1', 3
c     call flush (6)
                 
# else
      open (unit=icccri,file='restin',form='unformatted',
     &      status='old',iostat=ierr)
      open (unit=iunmsflx(1),file='taux',form='unformatted')
      open (unit=iunmsflx(2),file='tauy',form='unformatted')
      open (unit=iuntsflx(1),file='sst',form='unformatted')
      open (unit=iuntsflx(2),file='sss',form='unformatted')

c     write(6,*) 'oinit1', 4

# if defined abiotic || defined biotic || defined bioticOCMIP2 || defined cfc1112
      open (unit=iuntsflx(3),file='fice'  ,form='unformatted')
      open (unit=iuntsflx(4),file='xkw'   ,form='unformatted')
      open (unit=iuntsflx(5),file='pres'  ,form='unformatted')
# endif
# ifdef biotic
      open (unit=iuntsflx(6),file='qsol'  ,form='unformatted')
#   ifdef bio_Fe_mask
      open (unit=iuntsflx(7),file='lfemsk',form='unformatted')
#   endif
# endif

c     write(6,*) 'oinit1', 5
c     call flush (6)

# ifdef bioticOCMIP2
      open (unit=iuntsflx(6),file='po4m'  ,form='unformatted')
# endif
# ifdef abiotic
#  ifdef run_hist
      open (unit=iuntsflx(6),file='pco2at',form='unformatted')
      open (unit=iuntsflx(6),file='dc14at',form='unformatted')
#  endif
#  ifdef run_future
      open (unit=iuntsflx(6),file='pco2at',form='unformatted')
#  endif
# endif /* abiotic */

c     write(6,*) 'oinit1', 6
      call flush (6)

#  ifdef constvmix3d
      open (unit=ifkp3d,file='fkp3d',form='unformatted')
#  endif

      rewind iunmsflx(1)
      rewind iunmsflx(2)
      rewind iuntsflx(1)
      rewind iuntsflx(2)
                              
c#ifdef solar_penetr   
# if !defined biotic 
      rewind iuntsflx(3)  
      rewind iuntsflx(4)  
      rewind iuntsflx(5)  
#endif                               
 
c     write(6,*) 'oinit1', 7
       call flush (6)

# if defined abiotic || defined biotic || defined bioticOCMIP2 || defined cfc1112
      rewind iuntsflx(3)
      rewind iuntsflx(4)
      rewind iuntsflx(5)
# endif
# ifdef biotic
      rewind iuntsflx(6)
#  ifdef bio_Fe_mask
      rewind iuntsflx(7)
#  endif
#  ifdef bio_phbound_array
      rewind iuntsflx(8)
#  endif
# endif
# ifdef bioticOCMIP2
      rewind iuntsflx(6)
# endif
# ifdef abiotic
#  ifdef run_hist
      rewind iuntsflx(6)
      rewind iuntsflx(7)
#  endif
#  ifdef run_future
      rewind iuntsflx(6)
#  endif
# endif /* abiotic */

      if (mynode == 0) then 
        open (unit=icccro,file='restout',form='unformatted')
        open (unit=iunccco,file='ocn_dout',form='unformatted')
        open (unit=stdout,file='ocn_out')
      else
        stdout = -1  ! no output on Nodes > 0
#ifdef OUTPUT_ALL_NODES
           stdout = 6
           write(outfileName,'(''ocn_out-'',i3.3)') mynode
           open (unit=stdout,file=outfileName)
#endif
      endif
# endif /* coupler_cgcm */      
#endif

c     write(6,*) 'oinit1', 8
c     call flush (6)

      if (mynode == 0) then
          rewind iunccco
          rewind icccro
      endif    
      iotavg = stdout


c-----------------------------------------------------------------
c     write NCOM copyright information on output
c     write NCOM version info and stamp the output with the present
c     date, time, and system information
c-----------------------------------------------------------------

c wgl   *pdir reserve=16

#ifdef prnt_init1
      if (stdout > 0) write (stdout,9000)
      if (stdout > 0) write (stdout,'(/25x,a80/)') model
#endif
 
c     write(6,*) 'oinit1', 9

c
c-----------------------------------------------------------------------
c     Note:  All namelist read statements now reside in nlread.h
c            Namelists must be read prior to enrolling in message-
c            passing (no longer necessary, because there are no longer
c            any options to select message-passing options)
c-----------------------------------------------------------------------
 
#include "nlread.h"


c-----------------------------------------------------------------------
c     Initialize various quantities
c-----------------------------------------------------------------------

      pi     = 3.1415926535898d0
      radian = c360/(c2*pi)
c     omega  = pi/43082.0

c     June 20, 2002 omega made same as in AGCM (called WW in: spwcon8.F) 
      omega  = 7.292e-5

# if defined abiotic || defined biotic || defined bioticOCMIP2
      permil=1.0/ocn_ref_density
# endif /* abiotic */

c#ifdef solar_penetr   
# if !defined biotic 
c calculate pi accurate to machine precision 
c 
      pic    = acos(-1.0) 
 
#endif 
 
c     write(6,*) 'oinit1', 10

# ifdef biotic

c calculate pi accurate to machine precision
c
      pic    = acos(-1.0)

c
      sal_sref     = ocn_ref_salinity*r1000 ! in msu units
c
      dic_s_sref   = dic_sref/sal_sref
      alk_s_sref   = alk_sref/sal_sref
c
      pt=po4_sref*permil
      sit=sio2_sref*permil
c
      bni_s_sref   = bni_sref/sal_sref
      bph_s_sref   = bph_sref/sal_sref
      bzo_s_sref   = bzo_sref/sal_sref
      bde_s_sref   = bde_sref/sal_sref
#  ifdef bio_varChlN
      bch_s_sref   = bch_sref/sal_sref
#  endif

#  ifdef bio_phlohi_fixed
c     phlo = 6.0
c     phhi = 9.75
c     WGL Feb 12, 2013  revert to old values

      phlo = 7.0
      phhi = 8.75

#  endif

#  ifdef run_carbon_equil
#   ifndef coupler_cgcm
#    if !defined bio_boxatm && !defined bio_climate_concentrations \
                            && !defined bio_climate_emissions
      fxpco2atm    = 288.0      ! ppm
      xco2=fxpco2atm*permeg
#    endif
#   endif
#  endif

      sqroot660    = sqrt(660.0)

# endif  /* biotic */

c     write(6,*) 'oinit1', 11

#ifdef isopycmixspatialvar
# ifdef prnt_init1
      if (stdout > 0) 
     & write(stdout,*) 'isopycmixspatialvar ifdef option: dslope=',
     $                 dslope,' slopec=',slopec,' slmx=',1./slmxr
# endif
#endif

      rests1 = secday / rests1
      rests2 = secday / rests2

#ifdef prnt_init1
      if (stdout > 0) write (stdout,9103) rests1, rests2, aidif
9103  format(/,' Restore time scale T = ',e15.6,2x,' S = ',e15.6
     *,        ' aidif = ',f4.0)
#endif

#ifdef convectout
# ifdef constvmix

c     write(6,*) 'oinit1', 12

c-----------------------------------------------------------------------
c     initialize "nconxy" 
c-----------------------------------------------------------------------

      do 50 k=1,km
        do 50 j=1,jmt
          do 50 i=1,imt
            nconxy(i,j,k) = 0
  50  continue

#  ifdef fullconvect
c KZ 1999/06/17
c Initialize lcven(i,j) as well

      do 51 j=1,jmt
         do 51 i=1,imt
            lcven(i,j) = 0
 51   continue
#  endif /* fullconvect */
# endif  /* constvmix */


# ifdef kmix
c KZ 1999/06/22
c Initialize hmxlacc(i,j)
      do 53 j=1,jmt
         do 53 i=1,imt
            hmxlacc(i,j) = 0.0
 53   continue

# endif  /* kmix */

#endif

c     write(6,*) 'oinit1', 13

c     WGL June 30/06 begin    taken from LQ8 and put into LQG
c     WGL June 2/06 begin     taken from LNB and put into LQ8

c     WGL Aug_12_2005_begin
c         LMGmod includes changes from Bill M's MCKmod (inserted into
c         LMDmod) to  deal with tidal mixing

cwjm12nov03begin tidal_mixing
#ifdef tidal_mixing
c     WGL Aug_16_2005_begin_3
c         unit conflict for tidal mixing and aniso output,
c         so tidal input changed from WM's 52 to WL's 53.
c     WGL Aug_12_2005_begin_2

c     open (unit=53,file='t47_tidal.txt',form='formatted',status='old')

c     write(6,*) 'oinit1', 14

c      open (unit=53,file='uwm_e_mix_t63.dat',
c    &      form='formatted',status='old')

c     WGL Dec 13, 2011 Changed mixing parameter file to be
c     generic:

      open (unit=53,file='tidal_eddy_mix',
     &      form='formatted',status='old')


      rewind 53
c     WGL Aug_12_2005_end_2

      do 60 i=1,imc
        do 61 j=1,jmt
          read(53,*)emix(i,j)
c         write(6,*) i,j,emix(i,j)
 61     continue
 60   continue
c     write(6,*)'wjm',emix(92,48)
      close (unit=53)
c     WGL Aug_16_2005_end_3
#endif
cwjm12nov03end tidal_mixing

c     WGL June 2/06 end       taken from LNB and put into LQ8
c     WGL June 30/06 end      taken from LQ8 and put into LQG

c     write(6,*) 'oinit1', 15

#ifdef kmix

c-----------------------------------------------------------------------
c     initialize kmix vertical mixing scheme by computing look up table
c-----------------------------------------------------------------------

      call kmixinit

#endif
c
c     write(6,*) 'oinit1', 16

#ifdef constvmix3d
c     WGL June 22/00 add in 3D vertical eddy diffusivity option
c         ### Note address slab array as: fkph3d(i,k,j) ###
      call fkph3d_init
c
#endif

c-----------------------------------------------------------------------
c     set up model grids in x, y, & z
c-----------------------------------------------------------------------

c     write(6,*) 'oinit1', 17

      call grdinf
 
c     write(6,*) 'oinit1', 18

      call grids

#ifdef new_eos

c-----------------------------------------------------------------------
c     WGL Aug 21/06
c     set up pressure-from-depth-level look-up table
c     where pressure is in mbars and depth is in meters

      do k = 1,km
         zmeter = zt(k)*0.01
         pfromk(k) = 0.59808*(exp(-0.025*zmeter) - 1)
     &             + 1.00766*zmeter + 2.28405e-7*zmeter**2
         write(6,1234) k, zt(k), zmeter, pfromk(k)
 1234    format('pressure from z(k),'i4,f12.2,f12.2,f14.2)
      enddo
#endif

c     write(6,*) 'oinit1', 19

#ifdef fourfil

c     compute sin and cos values for vector correction before filtering

      fx =  1.0e-10
      fxa = dxt(1)/radius
c
      do 110 i=2,imum1
        fxb = fxa*float(i-2)
        spsin(i) = sin(fxb)
        spcos(i) = cos(fxb)
        if (abs(spsin(i)) .lt. fx) spsin(i) = c0
        if (abs(spcos(i)) .lt. fx) spcos(i) = c0
110   continue
c
      spsin(1) = c0
      spcos(1) = c0
      spsin(imu) = c0
      spcos(imu) = c0
c
c     set up model indices for filtering high latitudes
c
      jfrst  = indp (rjfrst, yt, jmt)
      jft0   = indp (rjft0, yt, jmt)
      jft1   = indp (rjft1, yt, jmt)
      jft2   = indp (rjft2, yt, jmt)
      jfu0   = indp (rjfu0, yu, jmt)
      jfu1   = indp (rjfu1, yu, jmt)
      jfu2   = indp (rjfu2, yu, jmt)
      jskpt  = jft2-jft1
      jskpu  = jfu2-jfu1
      njtbft = (jft1-jfrst+1)+(jmtm1-jft2+1)
      njtbfu = (jfu1-jfrst+1)+(jmtm1-jfu2+1)
      if (njtbft .gt. jmtfil .or. njtbfu .gt. jmtfil) then
        if (stdout > 0) write (stdout,9599) njtbft, njtbfu
        if (stdout > 0) write (stderr,9599) njtbft, njtbfu
        stop '>ocean 1'
      endif

c     write(6,*) 'oinit1', 20

#  ifdef fourfil
c
c       this section sets up tables for Fourier filter.
c       note: "lqmsum" is the sum of (im-1)/2 for im=1,imtp1
c             "lhsum" is the sum of im-1 for im=1,imtp1
c
c       assemble index array
c
        do 181 i=1,imtx8
          ind(i) = i
181     continue
c
c       calculate and save all cosines which will be needed
c
        ibase = 0
        jbase = 0

        do 188 im=1,imtp1
          fimr = c1/float(im)
          imm1 = im-1
          if (imm1.eq.0) goto 183
          do 182 i=1,imm1
            denmsv(ibase+i) = c1/(c1-cos(pi*float(i)*fimr))
182       continue
183       continue
          idbase(im) = ibase
          ibase = ibase + imm1
          imqc = (im-1)/2
          if (imqc .eq. 0) goto 187
          do 186 i=1,imqc
            cossav(jbase+i) = cos(pi*float(i)*fimr)
186       continue
187       continue
          icbase(im) = jbase
          jbase = jbase + imqc
188     continue
c
c       calculate adjustments for general fourier case if im=2*n
c
        do 189 im=1,imt
          cosnpi(im) = circle(mod(im-1,4)+1)
189     continue
#  endif
c
#endif
 
c     write(6,*) 'oinit1', 21

c
c-----------------------------------------------------------------------
c     initialization for upwinding option
c-----------------------------------------------------------------------
c
#ifdef upwind3
       call upwset
#endif

c     write(6,*) 'oinit1', 99

#include "fini.h"
      R_FINI_
      return

#ifdef prnt_init1
 9000 format(
     $ ' NCAR CSM Ocean Model (NCOM), Version 1.3 [06/97]',
     $ /,' Copyright (C) 1997',/,
     $ ' University Corporation for Atmospheric Research',/,
     $ ' All Rights Reserved',//,
     $ ' May 15/02 CCCma modifications in LI4MOD',/)
#endif
9599  format (/,' error => jmtfil must be >= max(njtbft,njtbfu)',
     $        /,'          njtbft=',i8,' njtbfu=',i8)

      end
