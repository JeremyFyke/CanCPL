#include "CPP_I"
#include "CPP_I_ocean"

      block data carbonbdta


#include "param.h"

#ifdef abiotic
# include "abiotic.h"

c define standard atm. pressure p0 (in atm)
c
      data p0 /1.0/

c define surface-mean dic (in mol/m^3 and micromol/cm^3)
c
      data dic_sref /2.05205/

c define surface-mean alkalinity (in eq/m^3)
c
      data alk_sref /2.36775/

c define surface-mean po4 (in mol/m^3 and micromol/cm^3)
c
      data po4_sref /0.5125e-3/

c define surface-mean sio2 (in mol/m^3 and micromol/cm^3)
c
      data sio2_sref /7.6875e-3/

# ifndef run_future
c define surface-mean dic14 (in mol/m^3 and micromol/cm^3)
c as -60 permil = 0.94*dic_sref*r14_std
c
      data dic14_sref /2.26842e-12/

c define radioactive decay constant for dic14 Lambda (in s^-1)
c
      data Lambda /0., 0., 0., 3.83587310814e-12/

c define standard c14/c12 ratio r14_std
c
      data r14_std /1.176e-12/
# endif

c To change units from uatm to atm
c
      data permeg /1.e-6/

c Value for error in convergence for calculating ph
c
      data xacc  /1.e-10/

c bound around old ph value for determining new value
c
      data phbound / 0.1 /

#endif  /* abiotic */

#ifdef biotic
# include "biotic.h"
# include "biosource.h"

c
c Set parameters declared in biotic.h
c

c define standard atm. pressure p0 (in atm)
c
      data p0 /1.0/

c define surface-mean dic (in mol/m^3 and micromol/cm^3)
c
      data dic_sref /2.05205/

c define surface-mean alkalinity (in eq/m^3)
c
      data alk_sref /2.36775/

c define surface-mean po4 (in mol/m^3 and micromol/cm^3)
c
      data po4_sref /0.5125e-3/

c define surface-mean sio2 (in mol/m^3 and micromol/cm^3)
c
      data sio2_sref /7.6875e-3/

c define surface-mean N (in mol/m^3 and micromol/cm^3)
c
      data bni_sref /3.74e-3/

c define surface-mean P (in mol/m^3 and micromol/cm^3)
c
      data bph_sref /0.3e-3 /

c define surface-mean Z (in mol/m^3 and micromol/cm^3)
c
      data bzo_sref /0.1e-3/

c define surface-mean D (in mol/m^3 and micromol/cm^3)
c
      data bde_sref /0.2e-3/

#ifdef bio_varChlN
c define surface-mean Chl (in g Chl/m^3)
c
      data bch_sref /7.1e-4/
#endif

c To change units from uatm to atm
c
      data permeg /1.e-6/

c Value for error in convergence for calculating ph
c
      data xacc  /1.e-10/

c bound around old ph value for determining new value
c
      data phbound / 0.1 /


c
c Set parameters declared in biosource.h
c

c define fraction of Qsol that is I_par (photosynthetically-active)
c
c      data a_par  /0.45/

c define attenuation coefficient for light (in 1/metres)
c
c      data bk_w   /0.04/

c definePH and De shading coefficient (in 1/metres/(mmolN/m^3))
c
c      data bk_c   /0.06/

c define initial slope of P-I curve (in 1/day/(W/m^2))
c
c      data balpha /0.08/

#ifdef bio_varChlN

# ifdef bio_lightatt_chl1
c define Chl-specific shading coefficient (in 1/metres/(mgChl/m^3))
c
c      data bk_chl /0.03/
#endif

c define initial slope of Chl-spec P-I curve[ gC/gChl/day(/W/m^2) ]
c
c      data balchl /5.0/

c define maximum Chl:C ratio [ gChl/gC ]
c
c      data bth_m  /0.08/

c define time scale for Chl relaxation to balanced Theta ratio [day]
c
c      data tau_chl /2.0/

#endif   /* bio_varChlN */

#ifdef bio_Tfunc
c define E_a/R = Arrhenius slope of temp. dep. of metabolic rates [K]
c      data aTfunc /4000.0/
#endif
#ifdef bio_Tfunc_re
c define E_a/R = Arrhenius slope of temp. dep. of metabolic rates [K]
c      data aTfunc_re /8000.0/
#endif

c define maximum phytoplankton growth rate (in 1/day)
c
c      data bv_m   /3.0/

c define Nitro half-saturation constant (in mmol N /m^3)
c
c      data bk_n   /0.1/

c define Phyto mortality rate (to D) (in 1/day)
c
c      data bm_pd  /0.05/

c define Phyto mortality rate (to N) (in 1/day)
c
c      data bm_pn  /0.0/

#ifdef bio_Paggr
c define Phyto aggregation coefficient
c
c      data b_agg  /0.1/

#endif

c define Zooplankton maximum grazing rate (in 1/day)
c
c      data br_m   /2.0/

c define Zoo grazing half-saturation constant (in mmol N /m^3)
c
c      data bk_p   /0.4/

c define Zoo assimilation efficiency
c
c      data bg_a   /0.7/

c define Zoo losses (to N) (in 1/day): linear
c
c      data bm_zn  /0.2/

c define Zoo losses (to D) (in 1/day): linear
c
c      data bm_zd  /0.05/

#ifdef bio_zoo_mort2
c define Zoo losses (to D) (in 1/day): quadratic
c
c      data bm_zd2 /0.1/
#endif

#ifndef bio_PON_sink_vel
c define fraction of Detritus that is DON (dissolved/non-sinking)
c
c      data bsigma /0.5/

c define power law constant for PON flux below euphotic zone
c
c      data pona   /0.9/
#endif

#ifdef bio_PON_sink_vel
c define PON sinking speed  bw_s (m/day)
c
c      data bw_s  /10.0/

#endif

c define Detritus remineralization rate (in 1/day)
c
c      data br_e   /0.12/

c define molar CaCO3/POC "rain" ratio within euphotic zone
c
c      data br_ca  /0.0675/

c define exp depth scale for CaCo3 dissolution (in metres)
c
c      data bd_ca  /2700.0/

c define Iron (Fe) limiting growth factor 
c
c      data bl_fe  /1.0/

c define constant Redfield r_C:N ratio
c
c      data br_cn  /6.6/

#endif  /* biotic */

#ifdef bioticOCMIP2

# include "bioticOCMIP2.h"
# include "biosourceOCMIP2.h"

c
c Set parameters declared in bioticOCMIP2.h
c

c define standard atm. pressure p0 (in atm)
c
      data p0 /1.0/

c define surface-mean dic (in mol/m^3 and micromol/cm^3)
c
      data dic_sref /2.05205/

c define surface-mean alkalinity (in eq/m^3)
c
      data alk_sref /2.36775/

c define surface-mean po4 (in mol/m^3 and micromol/cm^3)
c
      data po4_sref /0.5125e-3/

c define surface-mean sio2 (in mol/m^3 and micromol/cm^3)
c
      data sio2_sref /7.6875e-3/

c define surface-mean DOP (in mol/m^3 and micromol/cm^3)
c
      data dop_sref /0.0205e-3/

c define surface-mean O2 (in mol/m^3 and micromol/cm^3)
c
      data o2_sref /0.17425/


c To change units from uatm to atm
c
      data permeg /1.e-6/

c Value for error in convergence for calculating ph
c
      data xacc  /1.e-10/

c bound around old ph value for determining new value
c
      data phbound / 0.1 /


c
c Set parameters declared in biosourceOCMIP2.h
c

c--PHOSPHORUS---
c
c define timescale for nudging PO4 (in days)
c
      data btau   /30.0/

c define fraction of P converted to DOP
c
      data bsigma /0.67/

c define semi-labile DOP consumption rate (in 1/year)
c
      data bkappa /2.0/

c define compensation/production/euphotic zone depth (in metres)
c
      data bz_c   /50.0/

c define power law exp. for POP flux remin. below euphotic zone
c
      data ba_pop /0.9/

c--OXYGEN-------
c
c define Redfield r_O2:P ratio
c
      data br_o2p /170.0/

c define critical oxygen level (in mmol O2 /m^3 )
c
      data bo2_0  /4.1/

c--CaCO3--------
c
c define molar CaCO3/POC "rain" ratio within euphotic zone
c
      data br_ca  /0.07/

c define exp depth scale for CaCo3 dissolution (in metres)
c
      data bd_ca  /3500.0/

c define Redfield r_C:P ratio
c
      data br_cp  /117.0/

c--DIC-and-ALK--
c
c define Redfield r_N:P ratio
c
      data br_np  /16.0/


#endif  /* bioticOCMIP2 */


#ifdef cfc1112
# include "cfc1112.h"

c define standard atm. pressure p0 (in atm)
c
      data p0 /1.0/

#endif  /* cfc1112 */

      end
