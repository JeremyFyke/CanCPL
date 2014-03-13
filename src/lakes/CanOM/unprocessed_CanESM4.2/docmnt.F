#include "CPP_I"
#include "CPP_I_ocean"

      subroutine docmnt (nunit, wrdoc, wrc0, wrc1, wrc2,iprnt)
#include "top.h"


c=======================================================================
c
c     This code arranges data to be written out as a form of
c     documentation summarizing the model characteristics that
c     uniquely define this run.
c     In order to reap the full benefits of this feature, the user will
c     need to review this routine when configuring a model run or adding
c     new options to the code.
c     We envision this feature as being beneficial to those setting up
c     new model runs, comparing different model runs, and for analysis
c     purposes (much of the information used in setting up mapping
c     procedures and other analysis products are contained in the
c     data written by this routine).
c
c     Five namelist writes are available.  Which ones are written
c     is determined from the 4 logical variables passed into the
c     subroutine (wrdoc, wrc0, wrc1, & wrc2).  The unit to which
c     they are written is set by "nunit".
c
c     If "wrdoc" is true, then the "ndocs" & "docums" namelists
c     are written...
c       The 1st, "ndocs" simply contains one variable (ndoc); the
c     dimension of "docum(ndoc)" found in the 2nd namelist write.
c       The 2nd, "docums" consists of a series of 60 character-long
c     lines of information the user should use to list the variables
c     in the subsequent namelist writes, and to describe the model
c     run in general.
c
c     If "wrc0" is true, then the "cntrl0" namelist is written...
c       Namelist "cntrl0" contains the 2 variables needed to restart
c     the model (itt, years).
c
c       The "cntrl1" and "cntrl2" namelists contain information
c     describing the models configuration and specifications.
c
c     If "wrc1" is true, then the "cntrl1" namelist is written...
c       "cntrl1" contains variables (non-dimensioned) that will be
c     common to most, if not all, incarnations of the model code.
c
c     If "wrc2" is true, then the "cntrl2" namelist is written...
c       "cntrl2" is intended to contain the larger (dimensioned)
c     data that will help identify the model specifics to users
c     and analysis programs alike.
c
c=======================================================================

      
#include "param.h"
#include "accel.h"
#include "chmix.h"
#ifdef isopycmix
#include "cisop.h"
#endif
#include "coord.h"
#include "cregin.h"
#include "ctmngr.h"
#include "cvmix.h"
#include "docnam.h"
#include "index.h"
#include "scalar.h"
#include "srfbcd.h"
#include "switch.h"
#include "versno.h"

      integer nunit, iprnt, ndoc, id, jd, kd, ntrace, lsegs, nisl, nhorr
      integer nverr, ntreg, ifdmx, nifdef, lsegsf, m, n, nn, i, ns, ne
      real  acor

c   "ndocum" is the number of 60 character lines of documentation in
c      "docum(ndocum)" describing the model written by namelist.
c   "ifdmax" is the maximum number of 20-character ifdef options (in
c      (dimension of "cifdef") that may be listed as being set in the
c       control block (both ifdmax & the 20-character length can be
c       user specified)
c   "nifdef" is the actual number of ifdef options that are set.

      integer, parameter :: ndocum = 14
      integer, parameter :: ifdmax = 100

      character * 60 docum(ndocum)
      character * 20 cifdef(ifdmax), blnk20

c   the logical variables "wrdoc, wrc0, wrc1, &  wrc2" let the user
c   set which namelists are to be written to unit "nunit".

      logical wrdoc, wrc0, wrc1, wrc2

      namelist /ndocs / ndoc
      namelist /docums/ docum
      namelist /cntrl0/ itt, years
      namelist /cntrl1/
     $      years
     $     ,dtts, dtuv, dtsf, init, nmix, eb, acor, am, ah, fkph, fkpm
#ifdef isopycmix
     $     ,ahisop, slmxr, athkdf
#endif
     $     ,id, jd, kd, ntrace, lsegs, nisl, area, volume
     $     ,nhorr, nverr, ntreg, ifdmx, nifdef
#ifdef fourfil
     $     ,lsegsf, jfrst, jft0, jft1, jft2, jfu0, jfu1, jfu2
#endif
     $     ,rests1, rests2

      namelist /cntrl2/
     $     xt, yt, xu, yu, zt
     $     ,trname, cifdef, hregnm, mskhr, vregnm, mskvr
#ifdef islands
     $     ,alonis, alatis
#endif
     $     ,dtxcel

      save nifdef, cifdef
      data (docum(n),n=1,ndocum)
     1   /'namelist  cntrl0 = itt, years                               '
     2   ,'namelist  cntrl1 =                                          '
     3   ,'                                                 years      '
     5   ,',dtts, dtuv, dtsf, init, nmix, eb, acor, am, ah fkph, fkpm  '
#ifdef isopycmix
     6   ,',ahisop, slmxr, athkdf                                      '
#else
     6   ,'==> isopycmix not set <===                                  '
#endif
     7   ,',id, jd, kd, ntrace, lsegs, nisl, area, volume              '
     8   ,',nhorr, nverr, ntreg, ifdmx, nifdef                         '
#ifdef fourfil
     9   ,',lsegsf, jfrst, jft0, jft1, jft2, jfu0, jfu1, jfu2          '
#else
     9   ,' ==> no filtering set <===                                  '
#endif
     $     ,',rests1, rests2                                           '
     1   ,'namelist  cntrl2 =                                          '
     2   ,'xt(id), yt(jd), xu(id), yu(jd), zt(kd)                      '
     3   ,'trname, cifdef, hregnm, mskhr, vregnm, mskvr                '
#ifdef islands
     4   ,',alonis(nisl), alatis(nisl)                                 '
#else
     4   ,' ==> islands ifdef not set <==                              '
#endif
     5   ,',dtxcel(km)                                                 '
     $    /
      data blnk20 /'                    '/
      R_START_
#include "start.h" /* This contains executable statements */
c
c     User specified tracer names are placed into "trname" here.
c
      do 100 m=1,nt
        trname(m) = '**unknown***'
100   continue
      trname(1) = 'potentl temp'
      trname(2) = 'salinity    '

c-----------------------------------------------------------------------
c     list options that are in effect on first timestep
c-----------------------------------------------------------------------

      if (first) then
c
         if (iprnt.ne.0 .and. stdout > 0) then
            write (stdout,9001)
            write (stdout,9002)
            write (stdout,9003)
            write (stdout,9004)
            write (stdout,9006)
         endif

c     set ifdef list for control block info.
c     (maximum count set in parameter "ifdmax")

        blnk20 = '            '
        do 200 n=1,ifdmax
          cifdef(n) = blnk20
200     continue

        nifdef = 0
        cifdef(1) = '0 ifdefs set'

        if (stdout > 0) write (stdout,'(/,a45)')
     $   ' The following "ifdef" options are in effect:'
#ifdef consthmix
        nifdef = nifdef + 1
        cifdef(nifdef) = 'consthmix           '
#endif
#ifdef constvmix
        nifdef = nifdef + 1
        cifdef(nifdef) = 'constvmix           '
#endif
#ifdef constvmix3d
        nifdef = nifdef + 1
        cifdef(nifdef) = 'constvmix3d         '
#endif
c
c WGL Oct 28/99 from KZs KB8 code
c
#ifdef convectout
        nifdef = nifdef + 1
        cifdef(nifdef) = 'convectout          '
#endif
#ifdef fullconvect
        nifdef = nifdef + 1
        cifdef(nifdef) = 'fullconvect         '
#endif
c---- End Oct 28/99 code insertion
#ifdef cyclic
        nifdef = nifdef + 1
        cifdef(nifdef) = 'cyclic              '
#endif
#ifdef fourfil
        nifdef = nifdef + 1
        cifdef(nifdef) = 'fourfil             '
#endif
#ifdef implicitvmix
        nifdef = nifdef + 1
        cifdef(nifdef) = 'implicitvmix        '
#endif
#  ifdef islands
        nifdef = nifdef + 1
        cifdef(nifdef) = 'islands             '
#  endif
 
#ifdef isopycmix
        nifdef = nifdef + 1
        cifdef(nifdef) = 'isopycmix           '
#endif
#ifdef isopycmixspatialvar
        nifdef = nifdef + 1
        cifdef(nifdef) = 'isopycmixspatialvar '
#endif
#ifdef keepterms
        nifdef = nifdef + 1
        cifdef(nifdef) = 'keepterms           '
#endif
#ifdef kmix
        nifdef = nifdef + 1
        cifdef(nifdef) = 'kmix                '
#endif
#ifdef kmixcheckekmo
        nifdef = nifdef + 1
        cifdef(nifdef) = 'kmixcheckekmo       '
#endif
#ifdef kmixdd
        nifdef = nifdef + 1
        cifdef(nifdef) = 'kmixdd              '
#endif
#ifdef kmixnori
        nifdef = nifdef + 1
        cifdef(nifdef) = 'kmixnori            '
#endif
#ifdef northpole
        nifdef = nifdef + 1
        cifdef(nifdef) = 'northpole           '
#endif
#ifdef readchunk
        nifdef = nifdef + 1
        cifdef(nifdef) = 'readchunk           '
#endif
#ifdef taperhrzvd
        nifdef = nifdef + 1
        cifdef(nifdef) = 'taperhrzvd          '
#endif
#ifdef testcfl
        nifdef = nifdef + 1
        cifdef(nifdef) = 'testcfl             '
#endif
#ifdef upwind3
        nifdef = nifdef + 1
        cifdef(nifdef) = 'upwind3             '
#endif

#ifdef topostress
        nifdef = nifdef + 1
        cifdef(nifdef) = 'topostress          '
#endif
 
c.... Note: rigidlid is the implicit default in the NCAR MOM
        nifdef = nifdef + 1
        cifdef(nifdef) = 'rigidlid            '
c
c-----------------------------------------------------------------
c    Unsupported options:
c-----------------------------------------------------------------
c
#ifdef constvmixdmxl
      nifdef = nifdef + 1
      cifdef(nifdef) = 'constvmixdmxl       '
      if (stdout > 0) write (stdout,*) 
     &               ' warning ==> constvmixdmxl is unsupported in '
     1               // 'NCAR MOM'
#endif
#ifdef constvmixvmxl
      nifdef = nifdef + 1
      cifdef(nifdef) = 'constvmixvmxl       '
      if (stdout > 0) write (stdout,*) 
     & ' warning ==> constvmixvmxl is unsupported in '
     1                  // 'NCAR MOM'
#endif
#ifdef nohilats
      nifdef = nifdef + 1
      cifdef(nifdef) = 'nohilats            '
      if (stdout > 0) write (stdout,*) 
     &     ' warning ==> nohilats is unsupported in '
     1                  // 'NCAR MOM'
#endif
 
        nn = (nifdef+4)/5
        do 300 i=1,nn
          ns = 1+(5*(i-1))
          ne = ns + 4
          if (ne .gt. nifdef) ne = nifdef
          if (stdout > 0) write (stdout,9101) (cifdef(n),n=ns,ne)
300     continue
        if (stdout > 0) write (stdout,'(a21,/)') ' end of options list.'
      endif
c
c-----------------------------------------------------------------------
c     Values set in parameter statements will be stored in local
c     variable names, to allow them to be written out as namelist.
c-----------------------------------------------------------------------
c
      if (wrdoc .and. nunit > 0) then
        ndoc = ndocum
        write (nunit,ndocs)
        write (nunit,docums)
      endif
c
      if (wrc0 .and. nunit > 0) then
        write (nunit,cntrl0)
      endif
c
      if (wrc1) then
        id = imt
        jd = jmt
        kd = km
        ntrace = nt
        lsegs = lseg
        nisl = nisle
        ifdmx = ifdmax
        nhorr = nhreg
        nverr = nvreg
        ntreg = numreg
#ifdef fourfil
        lsegsf = lsegf
#endif
        if (nunit > 0) write (nunit,cntrl1)
      endif
c
      if (wrc2 .and. nunit > 0) then
        write (nunit,cntrl2)
      endif
c
#include "fini.h"
      R_FINI_
      return
c
c--------------------------------------------------------------
c      Document available "ifdef" options.  Mark unsupported
c      options with "c(U)".
c--------------------------------------------------------------
c
9001  format(/' The following "ifdef" options are available:'
     $  /' =========================================================='
     $ //'     >> optimization options <<'
     $ //' necmultitasking =   parallelism at the latitude row level'
     $ //'     >> grid options <<'
     $ //' cyclic     = east-west cyclic conditions are set'
     $  /'              (otherwise assume solid walls in east & west)'
     $ //'     >> filtering options <<'
     $  /' fourfil    = perform Fourier filtering at high latitudes'
     $   )
9002  format(/'     >> external mode velocity options <<'
     $  /'  islands   = include islands in relaxation topography'
     $  /' rigidlid   = use relaxation method for barotropic mode'
     $  /'                (this option is now the default)'
     $  /'  congrad5pt= preconditioned conjugate gradient scheme'
     $   )
9003  format(/'     >> vertical mixing scheme options <<'
     $ //' implicitvmix= implicit treatment of vertical mixing'
     $  /'               (otherwise assume explicit treatment)'
     $  /' constvmix  = constant vertical mixing'
     $  /' constvmix3d = ming li topog-enhanced vertical mixing'
     $  /' fullconvect = Rahmstorf''s full convection scheme'
     $   )
9004  format(/'     >> horizontal mixing scheme options <<'
     $  //' consthmix  = constant horizontal mixing del**2'
     $  /' isopycmix  = orient tracer diffusion along isopycnals'
     $   )
9006  format(/'     >> miscellaneous options <<'
     $ //' testcfl    = monitors velocities & checks for cfl violations'
     $  /' keepterms  = use arrays (instead of statement functions) to'
     $  /'              retain terms in momentum and tracer equations'
c(U) $  /' nohilats   = no advective metric terms in the momentum'
c(U) $  /'              equations.(ie: tropical model domains)'
     $  /' =========================================================='
     $   )

9101  format(5(3x,a20))
c
      end

c--------------------------------------------------------------------------
c    $Id: docmnt.F,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c--------------------------------------------------------------------------
