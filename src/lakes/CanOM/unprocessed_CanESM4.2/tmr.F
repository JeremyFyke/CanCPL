#include "CPP_I"
#include "CPP_I_ocean"

      subroutine tmrPrint(lun)
      implicit none
      #include "timerdatum.h"
      integer i, lun
      real tpc

      if (lun <= 0) return

      write(lun, *)
      write(lun, *) '      N   Total Time    time/call nTmr name'
      write(lun, *) '      -   ----------    --------- ---- ----'

      do i = 1, nTimers
        tpc = 0.0
        if (tmrA(i) % count > 0) tpc = tmrA(i) % accW / tmrA(i) % count

        write(lun, 1000) tmrA(i) % count, tmrA(i) % accW, tpc, i,
     &                   tmrA(i) % name

      enddo
      write(lun,*)
      return 
 1000 format(1x,i7, f13.4, f13.4, i5, 1x,a)
      end


      function TimerDatumCtor(name) result(td)
      implicit none
      #include "timerdatum.h"
      type (TimerDatum) :: td
      character (*)     :: name

      td % name  = name
      td % count = 0
      td % accW  = 0.0
      td % start = 0.0
      end
      
      subroutine tmrStart(td)
      implicit none
      #include "timerdatum.h"

      type (TimerDatum) :: td
      character(10) big_ben(3)
      integer date_time(8)

      call date_and_time (big_ben(1), big_ben(2), big_ben(3), date_time)
      call convert2wall(date_time, td % start)
      return 
      end


      subroutine tmrEnd(td)
      implicit none
      #include "timerdatum.h"
      type (TimerDatum) :: td
      character(10) big_ben(3)
      integer date_time(8)
      real  t

c#ifdef USE_TIMERS_jrow
c      integer omp_get_num_threads
c      integer nthreads
c#endif

      call date_and_time (big_ben(1), big_ben(2), big_ben(3), date_time)
      call convert2wall(date_time, t)


      
c#ifdef USE_TIMERS_jrow
c      nthreads = omp_get_num_threads ()
c#endif

      td % accW  = td % accW  + (t - td % start)

c#ifdef USE_TIMERS_jrow
c      td % accW  = td % accW  + (t - td % start)/nthreads
c#endif

      td % count = td % count + 1
      return 
      end

      subroutine convert2wall(date, t)
      integer date(8)
      real t
      t = date(8)*0.001 + date(7) + date(6)*60.0 + date(5)*3600.0 
     &   + date(4)*86400.0
      return
      end
      
