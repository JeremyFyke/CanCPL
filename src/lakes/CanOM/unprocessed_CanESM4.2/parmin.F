#include "CPP_I"
#include "CPP_I_ocean"
      subroutine parami
#include "top.h"

#include "param.h"
#include "accel.h"
#include "chmix.h"
#include "cccma.h"
#include "cisop.h"
#include "ctmngr.h"
#include "cvmix.h"
#include "iounit.h"
#include "scalar.h"
c
 
c#ifdef solar_penetr   
# if !defined biotic 
# include "solarpenetr.h" 
#endif  
 
#ifdef abiotic
# include "abiotic.h"
#endif

#ifdef bioticOCMIP2
# include "bioticOCMIP2.h"
#endif

#ifdef biotic
# include "biotic.h"
# include "biosource.h"
#endif
      R_START_
#include "start.h"  /* This contains executable statements */

      if (stdout > 0) then
        write(stdout,*) icccri
        write(stdout,*) maxx
        write(stdout,*) imc,jmc,km
      endif

c     write(6,*) 'parami', 1

      call getfld2(icccri,am,    4HGRID ,-1,4H  AM,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-11)
      call getfld2(icccri,fkpm,  4HGRID ,-1,4HFKPM,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-12)
      call getfld2(icccri,ah,    4HGRID ,-1,4H  AH,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-13)
      call getfld2(icccri,fkph,  4HGRID ,-1,4HFKPH,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-14)
      call getfld2(icccri,ahisop,4HGRID ,-1,4HAISO,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-15)
      call getfld2(icccri,athkdf,4HGRID ,-1,4HATHD,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-16)
      call getfld2(icccri,slmxr, 4HGRID ,-1,4HSLMX,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-17)
#if defined constvmix && defined implicitvmix
      call getfld2(icccri,vvclim,4HGRID ,-1,4HVVCL,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-18)
      call getfld2(icccri,vdclim,4HGRID ,-1,4HVDCL,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-19)
#endif

c     write(6,*) 'parami', 2

#ifdef kmix      
      call getfld2(icccri,vvcric,4HGRID ,-1,4HVVCR,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-20)
      call getfld2(icccri,vdcric,4HGRID ,-1,4HVDCR,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-21)
#endif
      call getfld2(icccri,dtts,  4HGRID ,-1,4HDTTS,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-22)
      call getfld2(icccri,dtuv,  4HGRID ,-1,4HDTUV,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-23)
      call getfld2(icccri,dtsf,  4HGRID ,-1,4HDTSF,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-24)
      call getfld2(icccri,dtxcel,4HGRID ,-1,4HDTXL,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-25)

c     write(6,*) 'parami', 3

c#ifdef solar_penetr   
# if !defined biotic 
cwjm25jan08      call getfld2(icccri,a_par  ,4HGRID ,-1,4HAPAR,-1,ibuf,maxx,ok)  
cwjm25jan08      call getfld2(icccri,bk_w   ,4HGRID ,-1,4HBIKW,-1,ibuf,maxx,ok)  
cwjm25jan08      call getfld2(icccri,bk_chl ,4HGRID ,-1,4HBKCH,-1,ibuf,maxx,ok) 
      a_par=0.45
      bk_w =0.04 
      bk_chl=0.03
cwjm25jan08
 
c convert some paramaters to model units 
c 
      bk_w_cm       = bk_w/100.0    ! [cm-1] 
      bk_chl_cm_g   = bk_chl*10.0   ! [cm-1/ gChl/m^3] 
      radtohr       = 24.0/pic  
#endif  

c     write(6,*) 'parami', 4

#ifdef abiotic
      call getfld2(icccri,phbound,4HGRID ,-1,4HPHBD,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-40)
#endif

c     write(6,*) 'parami', 5

#ifdef bioticOCMIP2
      call getfld2(icccri,phbound,4HGRID ,-1,4HPHBD,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-41)
#endif
 
c     write(6,*) 'parami', 6

#ifdef biotic
      call getfld2(icccri,a_par  ,4HGRID ,-1,4HAPAR,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-42)
      call getfld2(icccri,bk_w   ,4HGRID ,-1,4HBIKW,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-43)
      call getfld2(icccri,bk_c   ,4HGRID ,-1,4HBIKC,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-44)
      call getfld2(icccri,balpha ,4HGRID ,-1,4HBALP,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-44)
c
# ifdef bio_varChlN
#  ifdef bio_lightatt_chl1
      call getfld2(icccri,bk_chl ,4HGRID ,-1,4HBKCH,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-45)
#  endif
      call getfld2(icccri,balchl ,4HGRID ,-1,4HBALC,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-46)
      call getfld2(icccri,bth_m  ,4HGRID ,-1,4HBTHM,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-47)
      call getfld2(icccri,tau_chl,4HGRID ,-1,4HTCHL,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-48)
# endif
# ifdef bio_Tfunc
      call getfld2(icccri,aTfunc ,4HGRID ,-1,4HATFN,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-49)
# endif

c     write(6,*) 'parami', 7

# ifdef bio_Tfunc_re
      call getfld2(icccri,aTfunc_re ,4HGRID ,-1,4HATRE,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-50)
# endif
      call getfld2(icccri,bv_m   ,4HGRID ,-1,4HBIVM,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-51)
      call getfld2(icccri,bk_n   ,4HGRID ,-1,4HBIKN,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-52)
      call getfld2(icccri,bm_pd  ,4HGRID ,-1,4HBMPD,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-53)
      call getfld2(icccri,bm_pn  ,4HGRID ,-1,4HBMPN,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-54)
# ifdef bio_Paggr
      call getfld2(icccri,b_agg  ,4HGRID ,-1,4HBAGG,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-55)
# endif
      call getfld2(icccri,br_m   ,4HGRID ,-1,4HBIRM,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-56)
      call getfld2(icccri,bk_p   ,4HGRID ,-1,4HBIKP,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-57)
      call getfld2(icccri,bg_a   ,4HGRID ,-1,4HBIGA,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-58)
      call getfld2(icccri,bm_zn  ,4HGRID ,-1,4HBMZN,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-59)
      call getfld2(icccri,bm_zd  ,4HGRID ,-1,4HBMZD,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-60)
# ifdef bio_zoo_mort2
      call getfld2(icccri,bm_zd2 ,4HGRID ,-1,4HBMZQ,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-61)
# endif
# ifdef bio_PON_sink_vel
      call getfld2(icccri,bw_s   ,4HGRID ,-1,4HBIWS,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-62)
# endif
      call getfld2(icccri,br_e   ,4HGRID ,-1,4HBIRE,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-63)
c
# ifdef bio_N2fixpr
      call getfld2(icccri,bn2conc_m,4HGRID ,-1,4HN2CM,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-64)
      call getfld2(icccri,bn2rate_m,4HGRID ,-1,4HN2RM,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-65)
# endif
c
      call getfld2(icccri,br_ca  ,4HGRID ,-1,4HBRCA,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-66)
      call getfld2(icccri,bd_ca  ,4HGRID ,-1,4HBDCA,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-67)
c
      call getfld2(icccri,bl_fe  ,4HGRID ,-1,4HBLFE,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-68)
      call getfld2(icccri,br_cn  ,4HGRID ,-1,4HBRCN,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-69)
c
      call getfld2(icccri,phbound,4HGRID ,-1,4HPHBD,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-70)

c min concentrations for P and Z in mol/m3 (micromol/cm3)
c
      tPHmin = 1.e-7
      tZOmin = 1.e-7

c convert some paramaters to model units
c
      bk_w_cm   = bk_w/100.0    ! [cm-1]
c
      bk_c_cm_mol   = bk_c*10.0 ! [cm-1/ molN/m^3]

#ifdef bio_varChlN
# ifdef bio_lightatt_chl1
      bk_chl_cm_g   = bk_chl*10.0 ! [cm-1/ gChl/m^3]
# endif
      br_cnm   = br_cn * 12.0
      balchl_N = balchl/br_cnm
      bth_m_N  = br_cnm * bth_m
      bth_b    = 0.5 * bth_m * balchl / bv_m
c     
      br_tau   = 1.0/(tau_chl*86400.0)
c     
#endif

      bv_m_sec  = bv_m/86400.0  ! [1/s]
      bk_n_mol  = bk_n/1000.0   ! [mol N /m^3]
      bm_pd_sec = bm_pd/86400.0 ! [1/s]
      bm_pn_sec = bm_pn/86400.0 ! [1/s]
# ifdef bio_Paggr
      b_agg_mol_s = b_agg/86.4  ! [1/(mol/m3)/s]
# endif
      
      br_m_sec  = br_m/86400.0  ! [1/s]
      bk_p_mol  = bk_p/1000.0   ! [mol N /m^3]
      bk_p2     = bk_p_mol*bk_p_mol
      bm_zn_sec = bm_zn/86400.0 ! [1/s]
      bm_zd_sec = bm_zd/86400.0 ! [1/s]
#ifdef bio_zoo_mort2
      bm_zd2_mol_s = bm_zd2/86.4 ! [1/(molN/m3)/s]
#endif

c     write(6,*) 'parami', 8

# ifdef bio_PON_sink_vel
      bw_s_cm   = bw_s/864.0    ! [cm/s]
# endif

      br_e_sec  = br_e/86400.0  ! [1/s]
           
      bd_ca_cm  = bd_ca*100.0   ! [cm]
      
#ifdef bio_N2fix
      bn2fixc = (500.0*0.685*3.e-9)/(10.0*3600.0)
#endif
#ifdef bio_N2fixpr
c convert to units of molN/m3/s
c
      bn2fixc    = (bn2conc_m*bn2rate_m*1.e-9)
     $                            /((30.0-20.0)*3600.0)
# ifdef model192x96v5
      bn2coef = 0.685
# endif
# ifdef model192x96l33v1
      data bn2coef/1.855,0.912,0.233/
# endif
# ifdef model256x192l40v1
      data bn2coef/2.041,1.744,0.780,0.309,0.126/
# endif
#endif
 
c     write(6,*) 'parami', 9
     
      hflux_factor = c100/rho_cp_o

c avoid round-off errors
c
c      radtohr = (2.0/15.0) * radian
c
c      radtohr = 24.0/pi
c
c      radtohr = 24.0/acos(-1.0)
c

      radtohr = 24.0/pic


#endif /* biotic */

c     write(6,*) 'parami', 10

                          
      call getfld2(icccri,osyr,  4HGRID ,-1,4HOSYR,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-80)
      call getfld2(icccri,osdy,  4HGRID ,-1,4HOSDY,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-81)
      call getfld2(icccri,ossc,  4HGRID ,-1,4HOSSC,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-82)
      call getfld2(icccri,obyr,  4HGRID ,-1,4HOBYR,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-83)
      call getfld2(icccri,obdy,  4HGRID ,-1,4HOBDY,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-84)
      call getfld2(icccri,obsc,  4HGRID ,-1,4HOBSC,-1,ibuf,maxx,ok)
      if (.not.ok)           call                  xit('parmin',-85)
 
c     write(6,*) 'parami', 11
                         
      call ctm2etm(osyr,osdy,ossc,
     1             eyear,emon,eday,ehour,emin,esec)
                          
      years  = osyr + (osdy-1.0)/365.0 + ossc/86400.0/365.0

# if defined abiotic || defined biotic || defined bioticOCMIP2
      if (stdout > 0) write(stdout,*)'phbound is ', phbound
# endif

c     write(6,*) 'parami', 12
             
#include "fini.h"
      R_FINI_
      return 
      end    
