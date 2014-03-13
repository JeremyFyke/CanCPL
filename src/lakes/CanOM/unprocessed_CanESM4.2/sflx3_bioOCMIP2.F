#include "CPP_I"
#include "CPP_I_ocean"

      subroutine sflx3_bioOCMIP2
#include "top.h"

#ifdef bioticOCMIP2
c----------------------------------------------------------------------
c  Purpose:
c
c       This subroutine calculates the total surface flux of
c
c         I. co2, as a sum of
c
c (1) air-sea gas exchange flux, calculated using
c     - 1-Fice, xKw and p/p0 data;
c
c (2) virtual flux, calculated using
c     - the salinity flux computed previously in sflx_stf_restore
c
c        II. alk, as a
c
c (1) virtual flux, calculated using
c     - the salinity flux computed previously in sflx_stf_restore
c
c       III. po4, as a
c
c (1) virtual flux, calculated using
c     - the salinity flux computed previously in sflx_stf_restore
c
c       IV. dop, as a
c
c (1) virtual flux, calculated using
c     - the salinity flux computed previously in sflx_stf_restore
c
c        V. o2, as a sum of
c
c (1) air-sea gas exchange flux, calculated using
c     - 1-Fice, xKw and p/p0 data;
c
c (2) virtual flux, calculated using
c     - the salinity flux computed previously in sflx_stf_restore
c----------------------------------------------------------------------

 
#include "param.h"
c
#include "bioticOCMIP2.h"
#include "carbon_time_avg.h"
#include "carbon_ph.h"
#include "carbon_ice.h"
c
#include "accel.h"
#include "cregin.h"
#include "ctmngr.h"
#include "cvbc.h"
#include "grdvar.h"
#include "iounit.h"
#include "levind.h"
#include "scalar.h"
#include "cshrbf.h"
#include "srfbcd.h"
#include "switch.h"
#include "coord.h"
#include "cccma.h"
c
#include "surface.h"

#ifdef coupler_sa
      include "mpif.h"
# include "coupling.h"
# include "taginfo.h"
#endif


c Define local arrays
c
      real tsrfC(imt,jmt,ntsrfC)


c Define local variables
c
      real kwco2
      real invtk,is,is2,k12,k12p,k123p
      real k1,k2,kb,k1p,k2p,k3p,ksi,kw,ks,kf


c===========================================================
c
c Read in fluxes
c

      R_START_
#include "start.h"  /* This contains executable statements */
#ifdef coupler_cgcm

c
c do nothing for now; need to add carbon stuff here
c

#else

c
c     Read in Fice values

      call getfld2(iuntsflx(3),ccctmp,4HGRID,-1,4HFICE,-1,
     &             ibuf,maxx,ok)
      IF(.NOT.OK) CALL           XIT('errFICE',4)

      do 518 j = 1,jmc
 512     do 515 i=1,imc
            tsrfC(i,j,1) = 1 - ccctmp(i,j)
 515     continue
         tsrfC(imt,j,1) = tsrfC(2,j,1)
 518  continue
         
      itrcbt = ibuf(2)


c
c     Read in xKw values

      call getfld2(iuntsflx(4),ccctmp,4HGRID,-1,4H XKW,-1,
     &             ibuf,maxx,ok)
      IF(.NOT.OK) CALL           XIT('errXKW',4)

      do 528 j = 1,jmc
 522     do 525 i=1,imc
            tsrfC(i,j,2) = ccctmp(i,j)
 525     continue
         tsrfC(imt,j,2) = tsrfC(2,j,2)
 528  continue

      if (itrcbt.ne.ibuf(2)) call xit ('err_xkw',-5)

c
c     Read in atm Pressure values

      call getfld2(iuntsflx(5),ccctmp,4HGRID,-1,4H   P,-1,
     &             ibuf,maxx,ok)
      IF(.NOT.OK) CALL           XIT('errP',4)

      do 538 j = 1,jmc
 532     do 535 i=1,imc
            tsrfC(i,j,3) = ccctmp(i,j)/p0
 535     continue
         tsrfC(imt,j,3) = tsrfC(2,j,3)
 538  continue

      if (itrcbt.ne.ibuf(2)) call xit ('err_ppo',-5)


c
c     Read in Qsol insolation values (in W/m^2)

      call getfld2(iuntsflx(6),ccctmp,4HGRID,-1,4HQSOL,-1,
     &             ibuf,maxx,ok)
      IF(.NOT.OK) CALL           XIT('errQSOL',4)
      
      do 558 j = 1,jmc
 552     do 555 i=1,imc
            tsrfC(i,j,4) = ccctmp(i,j)
            qsol(i,j)    = tsrfC(i,j,4)
 555     continue
         tsrfC(imt,j,4) = tsrfC(2,j,4)
         qsol(imt,j)    = qsol(2,j)
 558  continue

      if (itrcbt.ne.ibuf(2)) call xit ('err_qsol',-5)

#endif /* NOT coupler_cgcm */

      
c 
c Compute some constants outside the loops
c
      ittchk        = itt - nb
c
      sqroot660    = sqrt(660.0)
c
      sal_sref     = ocn_ref_salinity*r1000        ! in msu units
c
      dic_s_sref   = dic_sref/sal_sref
c
      alk_s_sref   = alk_sref/sal_sref
c
      po4_s_sref   = po4_sref/sal_sref
      dop_s_sref   = dop_sref/sal_sref
      o2_s_sref    = o2_sref /sal_sref

c conversion factor for converting o2sato from mL/L to mol/m^3
c    rho_o2_ref = 1.4291 g/L at zero deg.C
c    mol_o2     = 32 g/mol
c    32/1.4291  = 22.3917 (but use 22.3916 as in OCMIP2)
c
      conv_o2sat = 1.0/22.3916

c
# ifdef run_carbon_equil
      fxpco2atm    = 278.0         ! ppm
# endif


      do 2000 j=1,jmt
         do 1990 i=2,imtm1

c Set up quantities needed in co2calc subroutine (and elsewhere)
c

            ttt    = tlev1(i,j,1)
            ttt2   = ttt*ttt
            sss    = (tlev1(i,j,2) + 0.035)*c1000       ! in psu units now
            dicc   = tlev1(i,j,3) + 1.e-20*msklnd(i,j)  ! make land val. nonzero
            alkc   = tlev1(i,j,4) + 1.e-20*msklnd(i,j) ! make land val. nonzero
c
            phlo = phold(i,j) - phbound*mskocn(i,j) ! make phhi=phlo=ph_init
            phhi = phold(i,j) + phbound*mskocn(i,j) !  if it is a land point

c Get values for forcing, interpolated to model timestep 
c
            fxice = tsrfC(i,j,1)
            fxxkw = tsrfC(i,j,2)
            fxpp0 = tsrfC(i,j,3)

c save fxice values to frice
c
            frice(i,j) = fxice


c Calculate the Schmidt number for CO2
c
            scco2  = 2073.1 - 125.62*ttt + 3.6276*ttt2
     &                                  - 0.043219*ttt2*ttt

c Calculate the Schmidt number for O2
c
            sco2  = 1638.0 -  81.83*ttt + 1.483*ttt2
     &                                  - 0.008004*ttt2*ttt


c Compute kwco2, the piston velocity for co2
c
            kwco2 = fxice*fxxkw*sqroot660/sqrt(scco2)

c Compute kwo2,  the piston velocity for o2
c
            kwo2  = fxice*fxxkw*sqroot660/sqrt(sco2)


c Compute quantities needed for air-sea gas exchange fluxes
c
C INPUT
C       fxpp0     = atmospheric pressure in atmospheres (1 atm==1013.25mbar)
C       fxpco2atm = atmospheric mole fraction CO2 in dry air (ppmv) 
c
C       ttt       = temperature (degrees C)
C       sss       = salinity (PSU)
C       dicc      = total inorganic carbon (mol/m^3)
C       alkc      = total alkalinity (eq/m^3) 
C       po4_sref  = inorganic phosphate (mol/m^3)
C       sio2_sref = inorganic silicate (mol/m^3)
C       phlo      = lower limit of pH range
C       phhi      = upper limit of pH range
C
C       Note: arguments dicc, alkc, po4_sref, sio2_sref, and fxpco2atm are 
C             used to initialize variables dic, alk, pt, sit, and xco2.
C
C OUTPUT
c       ph       = pH
c       csat     = CO2*air   (mol/m^3)
C       co2star  = CO2*water (mol/m^3)
C       dco2star = delta CO2 (mol/m^3)
c       pco2surf = oceanic pCO2 (ppmv)
c       dpco2    = Delta pCO2, i.e, pCO2ocn - pCO2atm (ppmv)
C
C IMPORTANT: Some words about units - (JCO, 4/4/1999)
c     - Models carry tracers in mol/m^3 | micromol/cm^3 (on a per volume basis)
c     - Conversely, this routine, which was written by observationalists 
c       (C. Sabine and R. Key), passes input arguments in umol/kg  
c       (i.e., on a per mass basis)
c     - I have changed things slightly so that input arguments are in mol/m^3,
c     - Thus, all input concentrations 
c       should be given in mol/m^3; output arguments "co2star" and "dco2star"  
c       are likewise in mol/m^3.


c       ---------------------------------------------------------------------
C       Change units from the input of mol/m^3 -> mol/kg:
c       (1 mol/m^3)  x (1 m^3/ocn_ref_density kg)
c       where the oceans mean surface density is 1025.0 kg/m^3
c       Note: mol/kg are actually what the body of this routine uses 
c       for calculations.  
c       ---------------------------------------------------------------------
c
            pt=po4_sref*permil
            sit=sio2_sref*permil
            alk=alkc*permil
            dic=dicc*permil

c       ---------------------------------------------------------------------
C       Change units from uatm to atm. That is, atm is what the body of 
c       this routine uses for calculations.
c       ---------------------------------------------------------------------
c
            xco2=fxpco2atm*permeg

c
c       ---------------------------------------------------------------------
C
C*************************************************************************
C Calculate all constants needed to convert between various measured
C carbon species. References for each equation are noted in the code. 
c The original version of this
C code was based on the code by Dickson in Version 2 of {Handbook of Methods
C for the Analysis of the Various Parameters of the Carbon Dioxide System
C in Seawater}, DOE, 1994 (SOP No. 3, p25-26). 
C
C Derive simple terms used more than once
C
            tk = 273.16 + ttt   ! changed from 273.15 to 273.16 for consistency
            tk100 = tk/100.0
            tk1002=tk100*tk100
            invtk=1.0/tk
            dlogtk=log(tk)
            is=19.924*sss/(1000.-1.005*sss)
            is2=is*is
            sqrtis=sqrt(is)
            s2=sss*sss
            sqrts=sqrt(sss)
            s15=sss**1.5
            scl=sss/1.80655

C
C f = k0(1-pH2O)*correction term for non-ideality
C
C Weiss & Price (1980, Mar. Chem., 8, 347-359; Eq 13 with table 6 values)
C
            ff = exp(-162.8301 + 218.2968/tk100  +
     &          90.9241*log(tk100) - 1.47696*tk1002 +
     &          sss * (.025695 - .025225*tk100 + 
     &          0.0049867*tk1002))


C k1 = [H][HCO3]/[H2CO3]
C k2 = [H][CO3]/[HCO3]
C
C Millero p.664 (1995) using Mehrbach et al. data on seawater scale 
C
            k1=10**(-1*(3670.7*invtk - 62.008 + 9.7944*dlogtk -
     &          0.0118 * sss + 0.000116*s2))

C
            k2=10**(-1*(1394.7*invtk + 4.777 - 
     &          0.0184*sss + 0.000118*s2))

C kb = [H][BO2]/[HBO2]
C
C Millero p.669 (1995) using data from Dickson (1990)
C
            kb=exp((-8966.90 - 2890.53*sqrts - 77.942*sss +
     &          1.728*s15 - 0.0996*s2)*invtk +
     &          (148.0248 + 137.1942*sqrts + 1.62142*sss) +
     &          (-24.4344 - 25.085*sqrts - 0.2474*sss) *
     &          dlogtk + 0.053105*sqrts*tk)

C k1p = [H][H2PO4]/[H3PO4]
C
C DOE(1994) eq 7.2.20 with footnote using data from Millero (1974)
C
            k1p = exp(-4576.752*invtk + 115.525 - 18.453 * dlogtk +
     &          (-106.736*invtk + 0.69171) * sqrts +
     &          (-0.65643*invtk - 0.01844) * sss)

C k2p = [H][HPO4]/[H2PO4]
C
C DOE(1994) eq 7.2.23 with footnote using data from Millero (1974))
C
            k2p = exp(-8814.715*invtk + 172.0883 - 27.927 * dlogtk +
     &          (-160.340*invtk + 1.3566) * sqrts +
     &          (0.37335*invtk - 0.05778) * sss)

C------------------------------------------------------------------------
C k3p = [H][PO4]/[HPO4]
C
C DOE(1994) eq 7.2.26 with footnote using data from Millero (1974)
C
            k3p = exp(-3070.75*invtk - 18.141 + 
     &          (17.27039*invtk + 2.81197) *
     &          sqrts + (-44.99486*invtk - 0.09984) * sss)

C------------------------------------------------------------------------
C ksi = [H][SiO(OH)3]/[Si(OH)4]
C
C Millero p.671 (1995) using data from Yao and Millero (1995)
C
            ksi = exp(-8904.2*invtk + 117.385 - 19.334 * dlogtk +
     &          (-458.79*invtk + 3.5913) * sqrtis +
     &          (188.74*invtk - 1.5998) * is +
     &          (-12.1652*invtk + 0.07871) * is2 +
     &          log(1.0-0.001005*sss))

C------------------------------------------------------------------------
C kw = [H][OH]
C
C Millero p.670 (1995) using composite data
C
            kw = exp(-13847.26*invtk + 148.9652 - 23.6521 * dlogtk +
     &          (118.67*invtk - 5.977 + 1.0495 * dlogtk) *
     &          sqrts - 0.01615 * sss)

C------------------------------------------------------------------------
C ks = [H][SO4]/[HSO4]
C
C Dickson (1990, J. chem. Thermodynamics 22, 113)
C
            ks=exp(-4276.1*invtk + 141.328 - 23.093*dlogtk +
     &          (-13856*invtk + 324.57 - 47.986*dlogtk) * sqrtis +
     &          (35474*invtk - 771.54 + 114.723*dlogtk) * is -
     &          2698*invtk*is**1.5 + 1776*invtk*is2 +
     &          log(1.0 - 0.001005*sss))

C------------------------------------------------------------------------
C kf = [H][F]/[HF]
C
C Dickson and Riley (1979) -- change pH scale to total
C
            kf=exp(1590.2*invtk - 12.641 + 1.525*sqrtis +
     &          log(1.0 - 0.001005*sss) + 
     &          log(1.0 + (0.1400/96.062)*(scl)/ks))


C------------------------------------------------------------------------
C Calculate concentrations for borate, sulfate, and fluoride
C
C Uppstrom (1974)
            bt = 0.000232 * scl/10.811
C Morris & Riley (1966)
            st = 0.14 * scl/96.062
C Riley (1965)
            ft = 0.000067 * scl/18.9984

C*************************************************************************
C
C Calculate [H+] total when DIC and TA are known at T, S and 1 atm.
c
            xh = 10.0**(-phhi)
            xh2= xh*xh
            xh3= xh2*xh
c
            xl = 10.0**(-phlo)
            xl2= xl*xl
            xl3= xl2*xl
c
c
            k12 = k1*k2
            k12p = k1p*k2p
            k123p = k12p*k3p
            stks = 1.0 + st/ks
c
c
            ahh = xh3 + k1p*xh2 + k12p*xh + k123p
            bhh = xh2 + k1*xh + k12
c
            all = xl3 + k1p*xl2 + k12p*xl + k123p
            bll = xl2 + k1*xl + k12

c
c
            fnh = k1*xh*dic/bhh +
     &           2.0*dic*k12/bhh +
     &           bt/(1.0 + xh/kb) +
     &           kw/xh +
     &           pt*k12p*xh/ahh +
     &           2.0*pt*k123p/ahh +
     &           sit/(1.0 + xh/ksi) -
     &           xh/stks -
     &           st/(1.0 + ks/xh/stks) -
     &           ft/(1.0 + kf/xh) -
     &           pt*xh3/ahh -
     &           alk
c
            fnl = k1*xl*dic/bll +
     &           2.0*dic*k12/bll +
     &           bt/(1.0 + xl/kb) +
     &           kw/xl +
     &           pt*k12p*xl/all +
     &           2.0*pt*k123p/all +
     &           sit/(1.0 + xl/ksi) -
     &           xl/stks -
     &           st/(1.0 + ks/xl/stks) -
     &           ft/(1.0 + kf/xl) -
     &           pt*xl3/all -
     &           alk

c
            ph = phlo - 
     &       (fnl*(phhi-phlo)/(fnh-fnl+1.e-20*msklnd(i,j)))*mskocn(i,j)
c     
            htotal = 10.0**(-ph)

C Calculate [CO2*] as defined in DOE Methods Handbook 1994 Ver.2, 
C ORNL/CDIAC-74, Dickson and Goyet, eds. (Ch 2 p 10, Eq A.49)
C

            htotal2=htotal*htotal
c
            csat=xco2*ff*fxpp0
            co2star=dic*htotal2/(htotal2 + k1*htotal + k1*k2)
            dco2star=csat-co2star


c ---------------------------------------------------------------
c      Add two output arguments for storing pCO2surf
c      Note: pCO2surf and dpCO2 are calculated in atm.
c      Convert pco2surf and dpco2 to uatm
c ---------------------------------------------------------------
c     
            pco2surfc = co2star / ff
            dpco2c    = pco2surfc - xco2*fxpp0
 
            pco2surfc = pco2surfc / permeg
            dpco2c    = dpco2c / permeg

C  Convert units 
c      Note: csat, co2star and dco2star are calculated in mol/kg.
c      Thus Convert now from mol/kg -> mol/m^3
c
            csat     = csat / permil
            co2star  = co2star / permil
            dco2star = dco2star / permil

c
            pco2surf(i,j) = pco2surfc*mskocn(i,j)
            dpco2(i,j)    = dpco2c*mskocn(i,j)
c
            phold(i,j)    = ph

C ********************************************************************
C
C Compute the oxygen saturation concentration at 1 atm total pressure
c in mol/m^3 given the temperature (t, in deg C) and the salinity (s,
c in permil).
C
C FROM GARCIA AND GORDON (1992), LIMNOLOGY and OCEANOGRAPHY.
c v. 37, 1307-1312.
C THE FORMULA USED IS FROM PAGE 1310, EQUATION (8).
c
C *** NOTE: THE "A3*TS^2" TERM (IN THE PAPER) IS INCORRECT. ***
C *** IT SHOULD NOT BE THERE.                               ***
C
C o2sato IS DEFINED BETWEEN T(freezing) <= T <= 40(deg C) AND
c 0 permil <= S <= 42 permil
C C
C CHECK VALUE:  T = 10.0 deg C, S = 35.0 permil,
c o2sato = 0.282015 mol/m^3
c

c Set up quantities needed for calculating o2sat (o2 in atmosphere)
c NB     use tk defined earlier
c
            tkn = 298.16-ttt
c
            tsn = log(tkn/tk)
            tsn2 = tsn*tsn
            tsn3 = tsn2*tsn
            tsn4 = tsn3*tsn
            tsn5 = tsn4*tsn

            o2sato = exp( 2.00907 + 3.22014*tsn + 4.05010*tsn2 +
     &                4.94457*tsn3 - 0.256847*tsn4 + 3.88767*tsn5 +
     &                sss*(-0.00624523 - 0.00737614*tsn -
     &                0.0103410*tsn2 - 0.00817083*tsn3) -
     &                (4.88682e-7)*s2 )

c convert o2sato from mL/L (i.e. L/m^3) to mol/m^3
c and calculate o2sat at the given atm. pressure
c
            o2sat   = o2sato*conv_o2sat*fxpp0
            do2star = o2sat - o2c

c Compute the gas exchange fluxes [in mol/m^3 * m/s]
c
            co2ex(i,j)    = kwco2*dco2star*mskocn(i,j)
            o2ex(i,j)     = kwo2 *do2star *mskocn(i,j)
  

c Compute the virtual fluxes [in mol/m^3 * m/s]
c
            co2ep(i,j)    = dic_s_sref*stft(i,j,2)*r100*mskocn(i,j)
            alkep(i,j)    = alk_s_sref*stft(i,j,2)*r100*mskocn(i,j)
            po4ep(i,j)    = po4_s_sref*stft(i,j,2)*r100*mskocn(i,j)
            dopep(i,j)    = dop_s_sref*stft(i,j,2)*r100*mskocn(i,j)
            o2ep(i,j)     = o2_s_sref *stft(i,j,2)*r100*mskocn(i,j)




c Finally, assemble total fluxes for dic,alk,bni,bph,bzo, and bde
c
c (these are converted to model units [micromol/cm^3 * cm/s])
c Note that mol/m^3 is the same as micromol/cm^3
c
            stft(i,j,3)   = (co2ex(i,j) + co2ep(i,j))*c100*mskocn(i,j)
            stft(i,j,4)   = alkep(i,j)*c100*mskocn(i,j)
            stft(i,j,5)   = po4ep(i,j)*c100*mskocn(i,j)
            stft(i,j,6)   = dopep(i,j)*c100*mskocn(i,j)
            stft(i,j,7)   = ( o2ex(i,j) + o2ep(i,j) )*c100*mskocn(i,j)


 1990    continue
 2000 continue  
      
#endif  /* bioticOCMIP2 */

#include "fini.h"
      R_FINI_
      return
      end
