c====================== include file "rdchunk.h" =========================
c

C<<BD
C==c----------------------------------------------------------------------
C==c     set start/stop latitudes for model2x2, ntasks=4, 8 or 16
C==c----------------------------------------------------------------------
c----------------------------------------------------------------------
c     set start/stop latitudes for ntasks=4, 8, 16 or 24
c----------------------------------------------------------------------
C==   common /rdchunk/ jstart4(4), jstart8(8), jstart16(16)
      common /rdchunk/ jstart2(2), jstart4(4), jstart8(8), jstart12(12),
     &                 jstart16(16), jstart24(24), jstart32(32)
      integer          jstart2, jstart4, jstart8, jstart12,
     &                 jstart16, jstart24, jstart32
C>>BD
 
c----------------------------------------------------------------------
c    $Id: rdchunk.h,v 1.1 2009/05/12 18:07:54 acrngcm Exp $
c----------------------------------------------------------------------
