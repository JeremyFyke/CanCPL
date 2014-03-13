c======================== include file "cisop0.h" ========================
c
c     WGL May 16/03 split from cisop.h into cisiop0.h and cisop1.h
c                   If both sets needed, include cisop.h, which will include 
c                   both parts.
c
c     written by: gokhan danabasoglu
c     date: june 4, 1993
c
c     isopycnal diffusion scheme variables:
c
c     ahisop = isopycnal passive-scalar (tracer) diffusivity (in cm**2/sec) 
c     athkdf = isopycnal thickness diffusivity (in cm**2/sec)
#ifdef isopycmixspatialvar
c     dciso1 = isopycnal tracer diffusivity coefficients modified based
c              on the slopes of the isopycnal surfaces. "dciso1" is used
c              for the first row of the diffusion tensor.
c     dciso2 = isopycnal tracer diffusivity coefficients modified based
c              on the slopes of the isopycnal surfaces. "dciso2" is used
c              for the second row of the diffusion tensor.
#endif
c     dptlim = depth limits for the reference pressure levels (in cm). 
c              the mid point of the two neighboring "dptlim" elements is
c              used as the reference pressure (depth) for that interval,
c              i.e.,
c
c               reference pressure level        reference depth
c              -------------------------- -----------------------------
c                          1              0.5*(dptlim(1)+dptlim(2))
c                          2              0.5*(dptlim(2)+dptlim(3))
c                          .              .
c                        nrpl             0.5*(dptlim(nrpl)+dptlim(nrpl+1))
c
c              REMARK: the first and the last elements of "dptlim" must
c                      be the depth at the top (0m) and the maximum bottom
c                      depth, respectively. also, the elements of "dptlim"
c                      must be in increasing order.
#ifdef isopycmixspatialvar
c     dslope = half length of the interval in which "ahisop" changes
c              with a steep slope from about 0.9*"ahisop" to about
c              0.1*"ahisop"
#endif
c     e      = different things in different places...
c               in "isop0" : density gradients
c                (.,.,1) --> zonal 
c                (.,.,2) --> meridional 
c                (.,.,3) --> vertical 
c               in "isop1" : isopycnal tracer flux = (isopycnal diffusion 
c                            tensor * tracer gradient)
c                (.,.,1) --> zonal component computed at the center of the 
c                            eastern face of the "t" grid box
c                (.,.,2) --> meridional component computed at the center
c                            of the northern face of the "t" grid box
c                (.,.,3) --> vertical component computed at the center of 
c                            the top face of the "t" grid box
c     es     = "e(.,.,2)" from the previous row, i.e., "es" is the same as
c              "e" computed at the center of the southern face of the "t" 
c              grid box. "es" is used in "isop1".
c               (.,.,1) for temperature
c               (.,.,2) for salinity
c     fk1    = (1,3) component of the isopycnal diffusion tensor computed
c              at the center of the eastern face of the "t" grid box
c     fk2    = (2,3) component of the isopycnal diffusion tensor computed
c              at the center of the northern face of the "t" grid box
c     fk3    = (3,.) components of the isopycnal diffusion tensor 
c              computed at the top face of the "t" grid box
c               (.,.,1) --> (3,1) component
c               (.,.,2) --> (3,2) component
c               (.,.,3) --> (3,3) component 
c              REMARK: (1,1) and (2,2) components of the tensor are
c                      assumed to be unity. also, (1,2) and (2,1)
c                      components are assumed to be zero.
c     fzisop = function containing the vertical variation of the isopycnal
c              diffusion coefficient. "fzisop" multiplies "ahisop".
c     kisrpl = isopycnal reference pressure levels for the "t" grid 
c              point levels computed based on the depth (pressure) at the
c              "t" grid points
c     krplin = indices indicating the location of the reference pressure 
c              depth in the 20-level table of polynomial expansion
c              variables
c     slmxm  = - 1/slmxr (maximum slope see slmxr WGL May 12/03)
c     slmxr  = reciprocal of maximum slope of isopycnals allowed in mixing
c              scheme to prevent excessively large vertical mixing that
c              could create numerical instabilities. furthermore, the
c              form of the isopycnal diffusion tensor incorporates the
c              assumption that horizontal density gradients are much
c              smaller than vertical gradients. "slmxr" is also used to
c              satisfy this assumption. a value of 100 for "slmxr"
c              translates to a slope of 1:100.
#ifdef isopycmixspatialvar
c     slopec = slope at which "ahisop" is equal to half of its original
c              value
c
c              REMARK: 0 <= "slopec", "dslope" <= 1/"slmxr".
c              REMARK: because the vertical gradient of density must be
c                      less than zero for isopycnal mixing, 1/"slmxr" is
c                      actually a negative maximum slope. this fact is
c                      taken into account in "isopyc.F". consequently,
c                      "slmxr" must be a positive number in "blkdta.F".
#endif

*PDIR TASKLOCAL(/cisop/)

      common /cisop/ e(imt,kmp1,3), es(imt,km,nt),
     >               fk1(imt,km,3:3), fk2(imt,km,3:3),
     >               fk3(imt,km,3)
# ifdef isopycmixspatialvar
     >              ,dciso1(imt,km), dciso2(imt,km)
# endif

#ifdef openmp
!$OMP THREADPRIVATE (/cisop/)
#endif

      real           e, es,
     >               fk1, fk2,
     >               fk3
# ifdef isopycmixspatialvar
     >              ,dciso1, dciso2
# endif

#ifdef gm_2d_thickness
      common /cisopk/ ktop_gm, kbot_gm, klim_gm

      integer ktop_gm, kbot_gm, klim_gm
#endif

