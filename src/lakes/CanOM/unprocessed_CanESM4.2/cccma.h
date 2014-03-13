c
c=====================================================
c        
c           **   cccma.h   **
c
c=====================================================
c
c     Include file for CCCma I/O arrays     
c
      common /cccsfc/ ccctmp(imc,jmc)
      real            ccctmp

      common /ccc3do/  ccctem(imt,jmt,km), cccsal(imt,jmt,km)
     &,                cccu(imt,jmt,km),   cccv(imt,jmt,km)  
     &,                cccui(imt,jmt,km),  cccvi(imt,jmt,km)  

      real             ccctem, cccsal
     &,                cccu,   cccv  
     &,                cccui,  cccvi  

      common /icom/ ibuf(8),idat(maxx)
      integer       ibuf,   idat

      COMMON /blanck/  a(65342)
      real             a

      LOGICAL OK,SPEC

      COMMON /MACHTYP/ MACHINE,INTSIZE
      integer          MACHINE,INTSIZE

      integer, parameter :: ncccrg=13
      common /cccrg/ cccreg(imc,jmc,ncccrg)   
      real           cccreg

      character*80 plabel
      integer lbuf(28)
      equivalence (lbuf(9),plabel)
   
