#include "CPP_I"
#include "CPP_I_ocean"

      subroutine oinit2(iprnt) 
#include "top.h"


#include "ocean.h"
#ifdef precalc_rossby
# include "rossby.h"
#endif

#ifdef biotic 
# include "biotic.h" 
c
# if defined bio_boxatm || defined bio_climate_emissions 
#  include "carbon_daily.h"
# endif
#endif 

      real, parameter :: c1e10=1.0e10, eps=1.0e-25
#ifdef isopycmixspatialvar
      real, parameter :: fbcws=2.e2, rsbymn=15000.e2, rsbymx=100000.e2,
     $           ztovmn=c0, ztovmd=p5*(c1-ztovmn)
#endif

      integer iprnt, i, ibk, iept, ikmu, ilen, isle, isp, j, jrev
      integer k, ks, kz, l, lsegp, m, mask, n, ntask, nv
      real boxat, boxau, diffa, dptmid, dvolt, dvolu, ocnp
      real pctocn, sum, t1, t2

#ifdef mod_river_salt_flux

      integer iland, jland, iriva, jriva, lr

#endif

c     This subroutine has the second part of ocean model initialization
c     that is done after the parameter and restart files are read in

      R_START_
#include "start.h"  /* This contains executable statements */
c-----------------------------------------------------------------------
c     list code options chosen by user for this model run
c     WGL July 30, 2002 -> moved from introductory section
c     Also, diagnostic output for isop parameters and topostress.
c-----------------------------------------------------------------------

      call docmnt (stdout, .false., .false., .false., .false., iprnt)

#ifdef isopycmix
# ifdef prnt_init2
c-----------------------------------------------------------------------
c     print out tracer diffusion coefficients in isopycnal case
c-----------------------------------------------------------------------

      if (stdout > 0) write(stdout,9101) am

      if (stdout > 0) write(stdout,9102) ahisop, athkdf, ah, slmxr
# endif
#endif

#ifdef topostress
# ifdef prnt_init2
      if (stdout > 0)
        write (stdout,'(/,a40)')
     $    ' Parameters for topographic stress (cm):'
        write(stdout,'(a10,f12.2)') '   tslse1   ', tslse1
        write(stdout,'(a10,f12.2)') '   tslsp1   ', tslsp1
        write(stdout,'(a12,i10)')   '   ntsf     ', ntsf
        write(stdout,'(a10,f12.2)') '   tslse2   ', tslse2
        write(stdout,'(a10,f12.2)') '   tslsp2   ', tslsp2
        write(stdout,'(a12,f10.2)') '   restts   ', restts
      endif
# endif
#endif


#if defined bio_boxatm || defined bio_climate_emissions 
      fxpco2atm = bpco2_pdav
      xco2      = fxpco2atm*permeg 
#endif
 
c-----------------------------------------------------------------------
c     compute number of vertical levels on the "u" grid
c-----------------------------------------------------------------------

      do 210 j=1,jmt
        kmu(imt,j) = 0
 210  continue
c
      do 220 i=1,imt
        kmu(i,jmt) = 0
 220  continue
c
      do 230 j=1,jmtm1
        do 225 i=1,imtm1
#ifdef kmijp_opt
c  WGL Mar 6/03 add in kmip1,kmjp1
         kmip1(i,j) = min(kmt(i,j),kmt(i+1,j))
         kmjp1(i,j) = min(kmt(i,j),kmt(i,j+1))
         kmu(i,j) =   min (kmip1(i,j), kmt(i,j+1), kmt(i+1,j+1))
#else
         kmu(i,j) = min (kmt(i,j), kmt(i+1,j), kmt(i,j+1), kmt(i+1,j+1))
#endif
 225  continue
 230  continue
#ifdef cyclic
c
c     set cyclic conditions
c
      do 240 j=1,jmt
        kmu(imt,j) = kmu(2,j)
 240  continue
#endif


#ifdef precalc_fm_gm
      do 258 j = 1,jmt
         do 256 i = 1,imt
            do 252 k = kmt(i,j),km
               fm_arr(i,k,j) = 0.0
  252       continue
            do 254 k = 1,kmt(i,j)
               fm_arr(i,k,j) = 1.0
  254       continue
  256    continue
  258 continue
      do 268 j = 1,jmt
         do 266 i = 1,imt
            do 262 k = kmu(i,j),km
               gm_arr(i,k,j) = 0.0
  262       continue
            do 264 k = 1,kmu(i,j)
               gm_arr(i,k,j) = 1.0
  264       continue
  266    continue
  268 continue
#endif

c
c---------------------------------------------------------------------
c     set the horizontal regional masks and names to be used when
c     computing averages on the "t" grid in subroutine region.
c     also set the vertical regional masks and names for use (along
c     with the horizontal ones) in term balance calculations for
c     tracers & momentum
c---------------------------------------------------------------------
c
c     open unit for tracer averages
c
      if (iotavg .ne. stdout .and. iotavg > 0) 
     &   open (iotavg, access='SEQUENTIAL', form='FORMATTED')

c---------------------------------------------------------------------
c    read in horizontal & vertical regional masks ("mskhr" & "mskvr")
c    and names ("hregnm" & "vregnm") on file "regionmasks" (unit iormsk)
c
c     call reg1st (iormsk, .true., .false., .false., .false., .true.)
c     close (iormsk)
c     this is now done in gridinfo section

c     print out regional mask info

      if (iprnt.ne.0 .and. iotavg > 0) then
        call reg1st (iotavg, .true., .false., .false., .true., .false.)
      endif

c---------------------------------------------------------------------
c     compute the surface area and volume of the ocean regions
c     (values used in subroutine region are done in terms of meters,
c     rather than centimeters)
c---------------------------------------------------------------------

      areag = c0
      volgt  = c0
c
      do 300  k=1,km
        volgk(k) = c0
300   continue
c
      do 380 n=0,numreg
        areat(n) = c0
        areau(n) = c0
        volt(n)  = c0
        volu(n)  = c0
380   continue
      do 400 mask=1,nhreg_max
        areab(mask) = c0
        volbt(mask) = c0
        do 390  k=1,km
          volbk(mask,k) = c0
390     continue
400   continue
c
#ifdef northpole
      do 500 j=2,jmt
#else
      do 500 j=2,jmtm1
#endif
        do 490 i=2,imtm1
          mask = mskhr(i,j)
          kz = kmt(i,j)
          if (kz .gt. 0) then
            boxat = cst(j) * dxt(i) * dyt(j)
            if (j .eq. jmt)  boxat = p25 * csu(jmtm1) * dxt(i) * dyt(j)
            if (kmu(i,j) .ne. 0) then
              boxau = csu(j) * dxu(i) * dyu(j)
            else
              boxau = c0
            endif
            areat(0) = areat(0) +  boxat
            areau(0) = areau(0) +  boxau
            if (mask .gt. 0) areab(mask)  = areab(mask) + boxat * 1.e-4
            do 480 k=1,kz
              if (mask .gt. 0) then
                volbk(mask,k) = volbk(mask,k) + boxat * dzt(k) * 1.e-6
              endif
              dvolt   = boxat * dzt(k)
              if (kmu(i,j) .ge. k) then
                dvolu   = boxau * dzt(k)
              else
                dvolu   = c0
              endif
              volt(0) = volt(0) +  dvolt
              volu(0) = volu(0) +  dvolu
              n = nhreg*(mskvr(k)-1) + mask
              if (n .gt. 0 .and. mask .gt. 0) then
                volt(n) = volt(n) +  dvolt
                volu(n) = volu(n) +  dvolu
                do 470 nv=1,nvreg
                  ks = llvreg(nv,1)
                  if (k .eq. ks) then
                    areat(n) = areat(n) +  boxat
                    areau(n) = areau(n) +  boxau
                  endif
470             continue
              endif
480         continue
          endif
490     continue
500   continue
c
c     prevent possible divides by zero in subroutine diag2 by replacing
c     regions with zero areas or volumes with very small values
c
      do 550 n=0,numreg
        if (areat(n) .eq. c0) areat(n) = epsln
        if (areau(n) .eq. c0) areau(n) = epsln
        if (volt(n)  .eq. c0) volt(n)  = epsln
        if (volu(n)  .eq. c0) volu(n)  = epsln
550   continue
c
      do 600 mask=1,nhreg
        do 590 k=1,km
          volbt(mask) = volbt(mask) + volbk(mask,k)
          volgk(k) = volgk(k) + volbk(mask,k)
590     continue
        areag = areag + areab(mask)
        volgt = volgt + volbt(mask)
600   continue
c
      if (iotavg > 0)
     &   call reg1st (iotavg, .true., .true., .true., .false., .false.)
c
 
c-----------------------------------------------------------------------
c          Compute the areas of individual grid-boxes on the
c          tracer grid.
c-----------------------------------------------------------------------
 
      call box_areas_tracer
 
      area   = c0
      volume = c0
      ocnp   = 0
c
c     these comment directives turn off autotasking on the YMP
c     for the following loop (f77 and f90 versions)
c
!dir$ no task
cfpp$ noconcur l
 
 
      do 700 j=2,jmtm1
        do 690 i=2,imtm1
          if (kmt(i,j) .gt. 0) then
            area   = area   + box_area_t(i,j)
            volume = volume + box_area_t(i,j)*zw(kmt(i,j))
            ocnp   = ocnp   + float(kmt(i,j))
          endif
690     continue
700   continue
 
c
#ifdef northpole
      do 710 i=2,imtm1
        area   = area   + box_area_t(i,jmt)
        volume = volume + box_area_t(i,j)*zw(kmt(i,jmt))
        ocnp   = ocnp   + float(kmt(i,jmt))
710   continue
#endif
 
!dir$ task
 
c
      sum = c0
      do 790 n=1,numreg
        sum = sum + volt(n)
790   continue
      sum    = 100.0*sum/volume
#ifdef northpole
      pctocn = 100.0*ocnp/float((imt-2)*(jmtm1)*km)
#else
      pctocn = 100.0*ocnp/float((imt-2)*(jmt-2)*km)
#endif    
      diffa  = 100.0 * (c1 - (area - 10000.0*areag)/area)
c
#ifdef prnt_init2
      if (stdout > 0) then
        write (stdout,9341) area, volume
        write (stdout,9342) diffa, numreg, sum, pctocn
      endif
#endif
c
 
c
c---------------------------------------------------------------------
c       print map of "kmt" levels. (to print "kmu", set ikmu=1)
c---------------------------------------------------------------------
c
      if (iprnt.ne.0) then
        ikmu = 0
#ifdef prnt_init2
        if (ikmu .ne. 0) then
          if (stdout > 0) write (stdout,9401)
        else
          if (stdout > 0) write (stdout,9402)
        endif
#endif
        do 1300 ibk=1,imt,40
          isp  = ibk
          iept = ibk + 40 - 1
          if(iept.gt.imt) iept=imt
#ifdef prnt_init2
          if (stdout > 0) write (stdout,'(/, 4x, 40i3)')
     &                    (ii, ii=isp,iept)
#endif
          do 1290 jrev=1,jmt
            j=jmt-jrev+1
            if (ikmu .ne. 0) then
              if (stdout > 0) write (stdout,'(1x,i3, 40i3)')
     $               j, (kmu(i,j),i=isp,iept)
            else
              if (stdout > 0) write (stdout,'(1x,i3, 40i3)')
     $               j, (kmt(i,j),i=isp,iept)
            endif
1290      continue
1300    continue
      endif
c
#ifdef islands

c-----------------------------------------------------------------------
c     find the island perimeter paths
c-----------------------------------------------------------------------

      call iperim (kmz,iprnt)

#ifdef clinic_bering
c-----------------------------------------------------------------------
c     Set initial ptd bordering on Americas to zero (this ensures it
c     now vanishes if initially nonzero)
c-----------------------------------------------------------------------
          isle=1
          write(6,*)' wjm',nippts(isle),nippts(isle+1)
          do 691 n=1,nippts(isle)
            i = iperm(iofs(isle)+n)
            j = jperm(iofs(isle)+n)
            write(6,*)' wjm bef',n,i,j,p(i,j,1),p(i,j,2)
            ptd(i,j,1) = 0.
            ptd(i,j,2) = 0.
            p(i,j,1) = 0.
            p(i,j,2) = 0.
            write(6,*)' wjm aft',n,i,j,p(i,j,1),p(i,j,2)
691     continue
#endif
c     save one (i,j) on island boundaries for printing streamfunction

      if (stdout > 0) write (stdout,*) ' '
#ifdef clinic_bering
      do 40 isle=2,nisle
#else
      do 40 isle=1,nisle
#endif
        i = iperm(iofs(isle)+1)
        j = jperm(iofs(isle)+1)
        ipisle(isle) = i
        jpisle(isle) = j
        if (stdout > 0) write (stdout,41) isle,jpisle(isle),ipisle(isle)
   40 continue 
   41 format(2x,' isle no ',i2,'  j = ',i3,' i = ',i3)
      if (stdout > 0) write (stdout,*) ' '
#endif

c---------------------------------------------------------------------
c     compute depths and reciprocal depths
c---------------------------------------------------------------------

      do 1400 j=1,jmt
        do 1390 i=1,imt
          hr(i,j) = c0
          h(i,j)  = c0
          if (kmu(i,j) .ne. 0) then
            hr(i,j) = c1/zw(kmu(i,j))
            h(i,j)  = zw(kmu(i,j))
          endif
1390    continue
1400  continue

#ifdef new_abc_pole
c     WGL May 1/03 attempt to pre-calculate terms re-used in congrd
      do 1440 i = 2,imtm1
         dxuyup(i) = dxu(i)*dyu(jmtm1)
         dxt2hr(i) = c2*dxt(i)/(h(i,jmtm1)+h(i-1,jmtm1))
 1440 continue
#endif

c-----------------------------------------------------------------------
c     compute an array to indicate "interior" stream function grid boxes
c-----------------------------------------------------------------------

      do 1500 j=1,jmt
        kmz(1,j)   = 0
        kmz(imt,j) = 0
1500  continue

      do 1600 i=1,imt
        kmz(i,1)   = 0
        kmz(i,jmt) = 0
1600  continue

      do 1700 j=2,jmtm1
        do 1690 i=2,imu
          kmz(i,j) = min(kmu(i-1,j-1), kmu(i,j-1), kmu(i-1,j), kmu(i,j))
     $
1690    continue
1700  continue
#  ifdef cyclic

c     set cyclic conditions

      do 1800 j=1,jmt
        kmz(1,j) = kmz(imtm1,j)
1800  continue
#  endif
# ifdef topostress

c---------------------------------------------------------------------
c     compute topographic stress (maximum entropy) velocities
c---------------------------------------------------------------------

      call ts
c
# endif

c
c---------------------------------------------------------------------
c     compute longitudinal start & end indices for tracer, velocity &
c     stream function calculations
c---------------------------------------------------------------------
c
      do 1900 l=1,lseg
        do 1890 j=1,jmt
          isz(j,l) = 0
          iez(j,l) = 0
          ist(j,l) = 0
          iet(j,l) = 0
          isu(j,l) = 0
          ieu(j,l) = 0
1890    continue
1900  continue
      lsegp = lseg + 1

c     indices for stream function calculation

      do 2200 j=3,jscan
        l=1
        do 2190 i=2,imum1
          if (kmz(i-1,j) .eq. 0. .and. kmz(i,j) .ne. 0.) isz(j,l)=i
          if (i .eq. 2 .and. kmz(imt,j) .ne. 0.) isz(j,l)=2
          if (kmz(i,j) .ne. 0. .and. kmz(i+1,j) .eq. 0.) iez(j,l)=i
          if (i .eq. imum1 .and. kmz(i+1,j) .ne. 0.) iez(j,l)=i
          if (kmz(i,j) .ne. 0. .and. kmz(i+1,j) .eq. 0.) l=l+1
          if (l .gt. lsegp) then
            if (stdout > 0) write (stderr,9499) ' stream function',
     &          j, lsegp
            stop ' ocean 4'
          endif
2190    continue
2200  continue

      if (iprnt.ne.0 .and. stdout > 0) then
        write (stdout,9451) ' stream function '

        do 2500 jrev=1,jmt
          j = jmt - jrev + 1
          write (stdout,9461) j, 
     &           (isz(j,l),iez(j,l),l=1,lseg)
2500    continue
      endif
c
#ifdef fourfil

c---------------------------------------------------------------------
c     find and print start & end indices for filtering
c---------------------------------------------------------------------

      if (stdout > 0) then
        write (stdout,9551)
        if (lsegf.gt.11) write (stdout,9552)
        write (stdout,9553)
      endif
      call findex (kmt,jmtfil,km,jft1,jft2,imt,istf,ietf,iprnt)
      if (stdout > 0) write (stdout,9554)
      call findex (kmu,jmtfil,km,jfu1,jfu2,imu,isuf,ieuf,iprnt)
      if (stdout > 0) write (stdout,9555)
      call findex (kmz,jmtfil,1 ,jfu1,jfu2,imt,iszf,iezf,iprnt)
#endif

c---------------------------------------------------------------------
c     print out ts timestep multipliers
c---------------------------------------------------------------------

      if (stdout > 0) write (stdout,9601) (dtxcel(k),k=1,km)
#ifdef isopycmix

c-----------------------------------------------------------------------
c     store the square root of the tracer timestep acceleration values
c     into variable "dtxsqr" for use in isopycnal mixing
c-----------------------------------------------------------------------

      do 2550 k=1,km
       dtxsqr(k) = sqrt(dtxcel(k))
2550  continue

c-----------------------------------------------------------------------
c     determine the isopycnal reference pressure levels for the "t"
c     grid point levels, using the depths at the "t" grid points as the
c     reference depth (pressure)
c-----------------------------------------------------------------------

      do 2565 k=1,km
        do 2555 m=2,nrpl+1
          if (zt(k).gt.dptlim(m-1) .and. zt(k).le.dptlim(m)) then
            kisrpl(k) = m-1
            go to 2560
          endif
2555    continue
2560    continue
        if (kisrpl(k) .lt. 1 .or. kisrpl(k) .gt. nrpl) then
          if (stdout > 0) write (stderr,9100) kisrpl(k),k
          stop '> ocean 5'
        endif
2565  continue
9100  format (/,' error stop: kisrpl is ',i3,' at k ',1x,i3)

c     the indices used in isopycnal mixing indicating the location of
c     the reference pressure levels in the 20-level table of polynomial
c     expansion variables are computed

c     REMARK: because the polynomial expansion coefficients are
c             functions of the reference potential temperature and
c             salinity profiles, at the reference pressure level
c             the corresponding potential temperature and salinity
c             values will be used.
c
c     initialize "krplin" first

      do 2570 m=1,nrpl
        krplin(m) = 0
2570  continue

c     then compute "krplin"

      do 2585 m=2,nrpl+1
        dptmid = p5*(dptlim(m-1)+dptlim(m))
        if (dptmid .le. zt(1)) then
          krplin(m-1) = 1
        elseif (dptmid .gt. zt(km)) then
          krplin(m-1) = km
        elseif (dptmid.gt.zt(1) .and. dptmid.le.zt(km)) then
          do 2575 k=2,km
            if (zt(k) .ge. dptmid) then
              t1 = zt(k)-dptmid
              t2 = dptmid-zt(k-1)
              if (t1 .gt. t2) then
                krplin(m-1) = k-1
              else
                krplin(m-1) = k
              endif
              go to 2580 
            endif
2575      continue
2580      continue
        endif
        if (krplin(m-1) .lt. 1 .or. krplin(m-1) .gt. km) then
          if (stdout > 0) write (stderr,9110) krplin(m-1),m-1
          stop '> ocean 6'
        endif
2585  continue

c     write out "kisrpl" and "krplin"

      if (stdout > 0) then
        write (stdout,96) (kisrpl(k),k=1,km)
        write (stdout,97) (krplin(m),m=1,nrpl)
      endif

c     the isopycnal diffusion coefficient may be a function of depth. in
c     the default configuration, the isopycnal diffusion coefficient is
c     constant. consequently, "fzisop", which multiplies "ahisop", is 
c     set to unity. if "ahisop" varies in the vertical, "fzisop" should
c     contain this variation. the value of "ahisop" should be adjusted 
c     accordingly.

      do 2586 k=1,km
c       fzisop(k) = p5+(c1+p5)*exp(-zt(k)/500.0e2) 
        fzisop(k) = c1
2586  continue

c     write out "fzisop"

      if (stdout > 0) then
        write (stdout,98)
        write (stdout,99) (fzisop(k),k=1,km)
      endif

  96  format (/,' isopycnal reference pressure levels (kisrpl) = ',
     >        /,20(1x,i4))
  97  format (/,' reference pressure level indices (krplin) = ',
     >        /,20(1x,i4))
  98  format (/,' vertical variation of "ahisop" (fzisop) = ')
  99  format (5(1x,e12.6))
9110  format (/,' error stop: krplin is ',i3,' at m ',1x,i3)

#endif

c-----------------------------------------------------------------------
c     initialize various things
c-----------------------------------------------------------------------

      do 2600 j=1,jmt
        do 2590 i=1,imt
          ztd(i,j) = c0
          zu(i,j)  = c0
          zv(i,j)  = c0
2590    continue
2600  continue

c     initialize the coriolis factor

      do 2660 j=1,jmt
        fcor(j) = c2*omega*sine(j)
2660  continue

c     WGL June 30/06 begin    taken from LQ8 and put into LQG
c     WGL June 2/06 begin     taken from LNB and put into LQ8
c     WGL Aug_08_2005_begin
c         replacement section from Bill Merryfield's MBBMOD

cwjm26aug03begin
c-----------------------------------------------------------------------
c     compute the viscous and diffusion factors for the momentum
c     and tracer equations, respectively
c-----------------------------------------------------------------------
      call hrz_visc_diff_factors

cc     initialize the diffusion factors

c # ifdef consthmix
c      asubh = ah
c      asubm = am
c # endif
c      do 2670 j=2,jmtm1
c        bbt(j) = asubh*c8*cstr(j)*cstr(j)
c        cct(j) = asubh*csu(j  )*dyur(j  )*dytr(j)*cstr(j)
c        ddt(j) = asubh*csu(j-1)*dyur(j-1)*dytr(j)*cstr(j)
cc
c        bbu(j) = asubm*c8*csur(j)*csur(j)
c        ccu(j) = asubm*cst(j+1)*dytr(j+1)*dyur(j)*csur(j)
c        ddu(j) = asubm*cst(j  )*dytr(j  )*dyur(j)*csur(j)
c        ggu(j) = asubm*(c1-tng(j)*tng(j))/(radius*radius)
c        hhu(j) = asubm*c2*sine(j)/(radius*csu(j)*csu(j))
c 2670  continue
cwjm26aug03end

c     WGL Aug_08_2005_end
c     WGL June 2/06 end       taken from LNB and put into LQ8
c     WGL June 30/06 end      taken from LQ8 and put into LQG

c-----------------------------------------------------------------------
c     set up the division of slabs into chunks by means of starting
c     and ending indices.  there may be one or more slabs per chunk.
c     each chunk will be a task to be completed by a single processor.
c     when "multitasking", multiple processors are deployed against the
c     available tasks. tasks may be done in any order but within a task
c     slabs are handled sequentially (in order).
c-----------------------------------------------------------------------

#ifdef readchunk

      if (stdout > 0) write (6,*)
     &         'computing start and end row with readchunk option'

      nchunk = ntasks

      if (stdout > 0) then
        write(stdout,8763) nchunk, ntasks
 8763   format('nchunk =  ',i6,' ntasks=', i6)

        write (stdout,'(/,1x,"Tasking configuration: ")')
        write (stdout,'(/,1x,a6,4x,a10,4x,a10,4x,a10)') "task #"
     $,        "chunk size","start row","end row"
      endif

      if      ( ntasks .eq. 1 ) then
        do ntask=1,nchunk
          jsrowb(ntask) = 1
        enddo
      else if ( ntasks .eq. 2 ) then
        do ntask=1,nchunk
          jsrowb(ntask) = jstart2(ntask)
        enddo
      else if ( ntasks .eq. 4 ) then
        do ntask=1,nchunk
          jsrowb(ntask) = jstart4(ntask)
        enddo
      else if ( ntasks .eq. 8 ) then
        do ntask=1,nchunk
          jsrowb(ntask) = jstart8(ntask)
        enddo
      else if ( ntasks .eq. 12 ) then
        do ntask=1,nchunk
          jsrowb(ntask) = jstart12(ntask)
        enddo
      else if ( ntasks .eq. 16 ) then
        do ntask=1,nchunk
          jsrowb(ntask) = jstart16(ntask)
        enddo
      else if ( ntasks .eq. 24 ) then
        do ntask=1,nchunk
          jsrowb(ntask) = jstart24(ntask)
        enddo
      else if ( ntasks .eq. 32 ) then
        do ntask=1,nchunk
          jsrowb(ntask) = jstart32(ntask)
        enddo
      endif

      do ntask=1,nchunk-1
          jerowb(ntask) = jsrowb(ntask+1)
      enddo
          jerowb(nchunk) = jmtm1

      do ntask=1,nchunk
        ilen          = jerowb(ntask)-jsrowb(ntask)+1
        if (stdout > 0) write (stdout,'(1x,i5,5x,i10,4x,i10,4x,i10)')
     $         ntask, ilen, jsrowb(ntask), jerowb(ntask)
      enddo
#else
      nchunk = min(ntasks,jmt-2)
      inc   = max((nchunk+jmt-2)/nchunk, 1)
      jxtra = inc*nchunk - (jmt-1)
      jtemp = 1
      if (stdout > 0) then
        write (stdout,'(/,1x,"Tasking configuration: ")')
        write (stdout,'(/,1x,a6,4x,a10,4x,a10,4x,a10)') "task #"
     $,        "chunk size","start row","end row"
      endif
      do 2680 ntask=1,nchunk
        jsrowb(ntask) = jtemp
        jerowb(ntask) = min(jmt-1,jsrowb(ntask)+inc)
        if (ntask .le. jxtra) jerowb(ntask) = jerowb(ntask)-1
        jtemp         = jerowb(ntask)
        ilen          = jerowb(ntask)-jsrowb(ntask)+1
        if (stdout > 0) write (stdout,'(1x,i5,5x,i10,4x,i10,4x,i10)')
     $         ntask, ilen, jsrowb(ntask), jerowb(ntask)
2680  continue
#endif

#ifdef precalc_rossby
c
c-----------------------------------------------------------------------
c     initialize Rossby radius terms
c     Optional pre-caclulation for vaues used in isopyc
c     May 12/03 WGL
c-----------------------------------------------------------------------
c

      do 2683 j = 1,jmt
         rsbyrd = fbcws/(c2*omega*abs(sin(phit(j)))+eps)
         rsbyrd = max(rsbyrd,rsbymn)
         rossby(j) = min(rsbyrd,rsbymx)
 2683 continue
#endif

c
c-----------------------------------------------------------------------
c     do all consistency checks now
c-----------------------------------------------------------------------
c
      call checks
c
c

c     WGL June 30/06 begin    taken from LQ8 and put into LQG
c     WGL June 2/06 begin     taken from LNB and put into LQ8
c     WGL Aug_08_2005_begin
c         Replacement section from Bill Merryfield's MBBMOD

cwjm26aug03begin
cc     ifdef option "taperhrzvd", "tapert" and "taperu" arrays are
cc     defined in "checks.F", and now the affected diffusion coefficients
cc     have to be modified.  note additional coefficients "aau" and "eeu"
cc
c # ifdef taperhrzvd
c      do 2685 j=2,jmtm1
c         bbt(j) = bbt(j)*tapert(j)
c         cct(j) = cct(j)*p5*(tapert(j+1)+tapert(j  ))
c         ddt(j) = ddt(j)*p5*(tapert(j  )+tapert(j-1))
c
c         bbu(j) = bbu(j)*taperu(j)
c         ccu(j) = ccu(j)*p5*(taperu(j+1)+taperu(j  ))
c         ddu(j) = ddu(j)*p5*(taperu(j  )+taperu(j-1))
c         ggu(j) = ggu(j)*taperu(j)
c         hhu(j) = hhu(j)*taperu(j)
c
c         aau(j) = ( asubm*tng(j)/radius )
c    >            * dyu2r(j)*(taperu(j+1)-taperu(j-1))
c         eeu(j) = ( asubm/csu(j) )
c    >            * dyu2r(j)*(taperu(j+1)-taperu(j-1))
c 2685 continue
cc
c # endif
cwjm26aug03end

c     WGL Aug_08_2005_end
c     WGL June 2/06 end       taken from LNB and put into LQ8
c     WGL June 30/06 end      taken from LQ8 and put into LQG

#ifdef mod_river_salt_flux
c
c     Initialize logical array maskrivf = .true. for ocean cells where
c     riverine freshwarer flux is received.
c
      do 2710 j=1,jmt
        do 2705 i=2,imtm1
          maskrivf(i,j)=0
2705    continue
2710  continue
c
c     Initialize river discharge locations (SE corners of AGCM cell
c     footprints) to a land location, then input desired river discharge
c     locations
c
c     iriva = i index of agcm grid box where river runoff is dumped 
c     iriva = j index of agcm grid box where river runoff is dumped 
c
      iland=2
      jland=1
      do 2720 lr=1,nriv
        iriv(lr)=iland
        jriv(lr)=jland
 2720 continue
c
c    Niger
c
# if defined model192x96v5 || defined model192x96l29_3x3v2
      iriva=2
      jriva=26
# endif
# if defined model256x192l29 ||  defined model256x192l33v1 || defined model256x192l40v1 || defined model256x192l45v1
      iriva=3
      jriva=34
# endif
      iriv(1)=io2a*(iriva-1)+1
      jriv(1)=jo2a*(jriva-1)+1
c
c    Congo
c
# if defined model192x96v5 || defined model192x96l29_3x3v2
      iriva=4
      jriva=23
# endif
# if defined  model256x192l29  || defined  model256x192l33v1 || defined model256x192l40v1 || defined model256x192l45v1
      iriva=5
      jriva=30
# endif
      iriv(2)=io2a*(iriva-1)+1
      jriv(2)=jo2a*(jriva-1)+1
c
c    Amazon
c
# if defined model192x96v5 || defined model192x96l29_3x3v2

      iriva=83
c      jriva=25
      jriva=26
# endif
# if defined model256x192l29 || defined model256x192l33v1 || defined model256x192l40v1 || defined model256x192l45v1
      iriva=111
      jriva=34
# endif
      iriv(3)=io2a*(iriva-1)+1
      jriv(3)=jo2a*(jriva-1)+1

      do 2740 lr=1,nriv
        do 2730 j=jriv(lr),jriv(lr)+jo2a-1
          do 2725 i=iriv(lr),iriv(lr)+io2a-1
            maskrivf(i,j)=1
c            write(6,*)'wjm ',lr,i,j
2725      continue
2730    continue
2740  continue
c      write(55,*)maskrivf
c      stop

# if defined greenland_hosing && defined model256x192l33v1
C 
C For Oleg Water hosing experiment near the Greenland coast (uos_adj_t63_1.0Sva), we need
C  to add extra points where water flux downward is introduced 
C

      maskrivf(219,161)=1
      maskrivf(220,161)=1
      maskrivf(221,161)=1
      maskrivf(222,161)=1
      maskrivf(223,161)=1
      maskrivf(224,161)=1
      maskrivf(225,161)=1
      maskrivf(226,161)=1
      maskrivf(227,161)=1
      maskrivf(228,161)=1
      maskrivf(229,161)=1
      maskrivf(230,161)=1

      maskrivf(219,162)=1
      maskrivf(220,162)=1
      maskrivf(221,162)=1
      maskrivf(222,162)=1
      maskrivf(223,162)=1
      maskrivf(224,162)=1
      maskrivf(225,162)=1
      maskrivf(226,162)=1
      maskrivf(227,162)=1
      maskrivf(228,162)=1
      maskrivf(229,162)=1
      maskrivf(230,162)=1

      maskrivf(219,163)=1
      maskrivf(220,163)=1
      maskrivf(229,163)=1
      maskrivf(230,163)=1

      maskrivf(219,164)=1
      maskrivf(220,164)=1
      maskrivf(229,164)=1
      maskrivf(230,164)=1
      maskrivf(231,164)=1
      maskrivf(232,164)=1
      maskrivf(233,164)=1
      maskrivf(234,164)=1

      maskrivf(219,165)=1
      maskrivf(220,165)=1
      maskrivf(229,165)=1
      maskrivf(230,165)=1
      maskrivf(231,165)=1
      maskrivf(232,165)=1
      maskrivf(233,165)=1
      maskrivf(234,165)=1

      maskrivf(233,166)=1
      maskrivf(234,166)=1

      maskrivf(233,167)=1
      maskrivf(234,167)=1

      maskrivf(233,168)=1
      maskrivf(234,168)=1
      maskrivf(235,168)=1
      maskrivf(236,168)=1
      maskrivf(237,168)=1
      maskrivf(238,168)=1
      maskrivf(239,168)=1
      maskrivf(240,168)=1

      maskrivf(239,169)=1
      maskrivf(240,169)=1

      maskrivf(239,170)=1
      maskrivf(240,170)=1

      maskrivf(239,171)=1
      maskrivf(240,171)=1
      maskrivf(241,171)=1
      maskrivf(242,171)=1
      maskrivf(243,171)=1
      maskrivf(244,171)=1

      maskrivf(243,172)=1
      maskrivf(244,172)=1

      maskrivf(243,173)=1
      maskrivf(244,173)=1

      maskrivf(243,174)=1
      maskrivf(243,174)=1

# endif

# if defined labrador_hosing && defined model256x192l33v1
C
C For Oleg Water hosing experiment near the Labrador coast, we need
C  to add extra points where water flux downward is introduced
C

      maskrivf(209,143)=1
      maskrivf(210,143)=1
      maskrivf(211,143)=1
      maskrivf(212,143)=1
      maskrivf(213,143)=1
      maskrivf(214,143)=1

      maskrivf(209,144)=1
      maskrivf(210,144)=1
      maskrivf(211,144)=1
      maskrivf(212,144)=1
      maskrivf(213,144)=1
      maskrivf(214,144)=1

      maskrivf(213,145)=1
      maskrivf(214,145)=1

      maskrivf(213,146)=1
      maskrivf(214,146)=1
      maskrivf(215,146)=1
      maskrivf(216,146)=1
      maskrivf(217,146)=1
      maskrivf(218,146)=1
      maskrivf(219,146)=1
      maskrivf(220,146)=1

      maskrivf(213,147)=1
      maskrivf(214,147)=1
      maskrivf(215,147)=1
      maskrivf(216,147)=1
      maskrivf(217,147)=1
      maskrivf(218,147)=1
      maskrivf(219,147)=1
      maskrivf(220,147)=1

      maskrivf(213,148)=1
      maskrivf(214,148)=1
      maskrivf(215,148)=1
      maskrivf(216,148)=1
      maskrivf(219,148)=1
      maskrivf(220,148)=1

      maskrivf(213,149)=1
      maskrivf(214,149)=1
      maskrivf(215,149)=1
      maskrivf(216,149)=1
      maskrivf(219,149)=1
      maskrivf(220,149)=1

      maskrivf(213,150)=1
      maskrivf(214,150)=1
      maskrivf(215,150)=1
      maskrivf(216,150)=1
      maskrivf(219,150)=1
      maskrivf(220,150)=1

      maskrivf(219,151)=1
      maskrivf(220,151)=1

      maskrivf(219,152)=1
      maskrivf(220,152)=1

      maskrivf(219,153)=1
      maskrivf(220,153)=1

      maskrivf(217,154)=1
      maskrivf(218,154)=1
      maskrivf(219,154)=1
      maskrivf(220,154)=1

      maskrivf(217,155)=1
      maskrivf(218,155)=1
      maskrivf(219,155)=1
      maskrivf(220,155)=1

      maskrivf(217,156)=1
      maskrivf(218,156)=1

      maskrivf(215,157)=1
      maskrivf(216,157)=1
      maskrivf(217,157)=1
      maskrivf(218,157)=1

      maskrivf(215,158)=1
      maskrivf(216,158)=1
      maskrivf(217,158)=1
      maskrivf(218,158)=1

      maskrivf(215,159)=1
      maskrivf(216,159)=1

      maskrivf(209,160)=1
      maskrivf(210,160)=1
      maskrivf(211,160)=1
      maskrivf(212,160)=1
      maskrivf(213,160)=1
      maskrivf(214,160)=1
      maskrivf(215,160)=1
      maskrivf(216,160)=1

      maskrivf(209,161)=1
      maskrivf(210,161)=1
      maskrivf(211,161)=1
      maskrivf(212,161)=1
      maskrivf(213,161)=1
      maskrivf(214,161)=1
      maskrivf(215,161)=1
      maskrivf(216,161)=1

      maskrivf(209,162)=1
      maskrivf(210,162)=1

      maskrivf(209,163)=1
      maskrivf(210,163)=1

      maskrivf(209,164)=1
      maskrivf(210,164)=1
      maskrivf(211,164)=1
      maskrivf(212,164)=1
      maskrivf(213,164)=1
      maskrivf(214,164)=1

      maskrivf(209,165)=1
      maskrivf(210,165)=1
      maskrivf(211,165)=1
      maskrivf(212,165)=1
      maskrivf(213,165)=1
      maskrivf(214,165)=1

      maskrivf(213,166)=1
      maskrivf(214,166)=1

      maskrivf(213,167)=1
      maskrivf(214,167)=1

      maskrivf(213,168)=1
      maskrivf(214,168)=1

# endif


#endif

#ifdef gm_2d_thickness

c     WGL oct 12/06
c     This section determines the grid depths used
c     for determining the 2D GM thickness eddy diffusion coefficient

      ktop_gm = 0
      kbot_gm = 0
      klim_gm = 0

      do k = 1,km
         write(6,3005) k, zt(k), zw(k)
 3005    format(i4,2f10.2)
      enddo

      do 3010 k = 1,km
         if (zw(k).gt.ztop_gm) goto 3020
         ktop_gm = k
 3010 continue

 3020 do 3030 k = 1,km
         if (zt(k).gt.zbot_gm) goto 3040
         kbot_gm = k
 3030 continue

 3040 do 3050 k = 1,km
         if (zw(k).gt.zlim_gm) goto 3330
         klim_gm = k
 3050 continue


 3330 if (kbot_gm.eq.0)                 call xit('oinit2',-1)
      if (ktop_gm.eq.0)                 call xit('oinit2',-2)
      if (klim_gm.eq.0)                 call xit('oinit2',-3)
      if (kbot_gm.le.ktop_gm)           call xit('oinit2',-4)

      write(6,3400) ztop_gm, ktop_gm, zt(ktop_gm), zw(ktop_gm),
     &              zbot_gm, kbot_gm, zt(kbot_gm), zw(kbot_gm),
     &              zlim_gm, klim_gm, zt(klim_gm), zw(klim_gm)
 3400 format(/,' ztop_gm = ',f10.2,'cm   ktop_gm = ',i3,
     &         ' zt(ktop_gm) = ', f10.2,'cm  ',
     &         ' zw(ktop_gm) = ', f10.2,'cm',
     &       /,' zbot_gm = ',f10.2,'cm   kbot_gm = ',i3,
     &         ' zt(kbot_gm) = ', f10.2,'cm  ',
     &         ' zw(kbot_gm) = ', f10.2,'cm',
     &       /,' zlim_gm = ',f10.2,'cm   klim_gm = ',i3,
     &         ' zt(klim_gm) = ', f10.2,'cm  ',
     &         ' zw(klim_gm) = ', f10.2,'cm')

#endif

 9000 format(
     $ ' NCAR CSM Ocean Model (NCOM), Version 1.3 [06/97]',
     $ /,' Copyright (C) 1997',/,
     $ ' University Corporation for Atmospheric Research',/,
     $ ' All Rights Reserved',//,
     $ ' May 15/02 CCCma modifications in LI4MOD',/)
#ifdef isopycmix
9101  format(/' am = ',e12.6,' cm**2/sec for horizontal mixing of ',
     $'momentum')
9102  format(/' ahisop = ',e12.6,' along isopyncal tracer mixing '
     $,  '(cm**2/sec) '/' athkdf = ',e12.6,' isopycnal thickness '
     >,'diffusion (cm**2/sec) '/' ah = ',e12.6,' cm**2/sec for '
     >,'background '
     $,  'horizontal tracer diffusion'/' slmxr = ',e12.6,' to limit '
     $,  'slope used in computing mixing tensors')
c
#endif
9301  format ('lon: ',f5.1,' => ',f5.1,'  lat: ',f5.1,' => ',f5.1,2i7)
9341  format (//,'  Regional & Global ocean statistics:'
     $,/,'  the total ocean surface area (t grid) =',1pe15.8,'cm**2'
     $,/,'  the total ocean volume (t grid)       =',1pe15.8,'cm**3')
9342  format ('  the horizontal regional masks cover',f8.3
     $, '% of the total ocean surface area.'/
     $, '  there are ', i6, ' regions over which tracer & '
     $, 'momentum balances will be computed',/,'  accounting for '
     $, f6.2,'% of the total ocean volume.'/
     $, 1x,f6.2,'% of the grid points lie within the ocean.'/)
9401  format(/t50,'number of levels on "u,v" grid')
9402  format(/t50,'number of levels on "t,s" grid')
9451  format (/' ==== start and end indices for',a17,'====')
9461  format (' j=',i3,5x,5(2i5,10x))
9499  format (/' error => lseg too small for',a15,' indices'
     $        /'          j =',i5,'  lseg + 1 =',i8)
#ifdef firfil
9501  format(/' firfil reference cosine for tracers =',e12.6,' (',
     $       f7.3,' deg)'/'     jrow      jj numflt(jj)  latitude')
9502  format(1x,3i8,6x,f7.3)
9503  format(/' firfil reference cosine for velocities =',e12.6,' (',
     $       f7.3,' deg)'/'     jrow      jj numflu(jj)  latitude')
#endif
#if defined fourfil  || defined firfil
9551  format (/' ==== start and end indices for fourier filtering ====')
9552  format (' only 11 sets of indices fit across the page.',
     $       '  others will not be printed.'/)
9553  format (/,' == filtering indices for t,s ==')
9554  format (/,' == filtering indices for u,v ==')
9555  format (/,' == filtering indices for stream function ==')
9599  format (/,' error => jmtfil must be >= max(njtbft,njtbfu)',
     $        /,'          njtbft=',i8,' njtbfu=',i8)
#endif
9601  format(/,' "dtxcel(km)" tracer timestep multipliers:',/,10(f9.3))
9602  format (1x,'ts=',i7, 1x, a32, ', ke=', 1pe13.6,' dtemp=',1pe13.6
     $,        ' dsalt=',1pe13.6,' scans=',i4)
92922    format (1x, a, ' = ', f25.10)
92923    format (1x, a, ' = ', i10)
c
#include "fini.h"
      R_FINI_
      return
      end

