c====================== include file "surface.h" =======================
c
c     WGL Oct 1, 2002
c
c     *** IMPORTANT NOTE: 
c
c     sst and sss are defined in this include file, but they are
c     not global variables. IF you need sst or sss, subroutine
c     getsst or getsss must be called!
c
c     dimension   sss(imt,jmt), sst(imt,jmt)

c commmon array for surface fields of tracer variables
c
c     common    /sstsss/ tlev1(imt,jmt,nt)
      real tlev1(imt,jmt,nt)

