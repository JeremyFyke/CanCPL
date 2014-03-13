c====================== include file "emode.h" =========================

c     variables for rigid lid calculation of external mode

c     p     = stream function (,,1) is for tau; (,,2) is for tau-1
c     ztd   = time change of vorticity
c     ptd   = time change of stream function
c     h     = depth over "u,v" points
c     hr    = reciprocal depth over "u,v" points
c     zu    = time change of vertically averaged zonal forcing on row j
c     zv    = time change of vertically averaged merid forcing on row j

c     cfn   = relaxation coefficient to the north of point (i,j)
c     cfs   = relaxation coefficient to the south of point (i,j)
c     cfe   = relaxation coefficient to the east of point (i,j)
c     cfw   = relaxation coefficient to the west of point (i,j)
c     cpf   = relaxation coefficient for point (i,j)
c     cfne  = relaxation coefficient to the northeast of point (i,j)
c     cfse  = relaxation coefficient to the southeast of point (i,j)
c     cfnw  = relaxation coefficient to the northwest of point (i,j)
c     cfsw  = relaxation coefficient to the southwest of point (i,j)
c     rmsk  = relaxation mask of (0,1) on (land & perimeter, open ocean)
c     res   = relaxation residual
c     cof   = normalizing coefficient for islands
c     cofis = flow around islands

c     ldb   = new estimate of ptd
c     ld    = old
c     na    = namelist variable for printing mscan, resmax

c     change ptd(imt,jmt) to ptd(imt,jmt,2)

      common /emode/
     $ cfn(imt,jmt), cfs(imt,jmt), cfe(imt,jmt), cfw(imt,jmt)
     $,ptd(imt,jmt,2), dum(imt,jmt), res(imt,jmt), cpf(imt,jmt)
c      ============================
     $,p(imt,jmt,2), ztd(imt,jmt), hr (imt,jmt), h(imt,jmt)
     $,zu(imt,jmt),  zv(imt,jmt)
     $,gdir(imt,jmt), hdir(imt,jmt), fdir(imt,jmt), asum(jmt)
#ifdef islands
     $,cof(imt,jmt), cofis(nisle)
#endif

      real
     $ cfn, cfs, cfe, cfw
     $,ptd, dum, res, cpf
c      ============================
     $,p, ztd, hr , h
     $,zu,  zv
     $,gdir, hdir, fdir, asum
#ifdef islands
     $,cof, cofis
#endif

      common /emode1/ ldb, ld
#ifdef islands
     >,               ipisle(nisle), jpisle(nisle), pisle(nisle)
#endif

      integer         ldb, ld
#ifdef islands
     >,               ipisle, jpisle, pisle
#endif

c--------------------------------------------------------------------------
c    $Id: emode.h,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c--------------------------------------------------------------------------
