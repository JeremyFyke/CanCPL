# Created Mon May 12 16:56:37 EDT 2014 by Larry Solheim using cccmf with the following options:
#   cccmf cpl_a2ogrid.F cpl_o2agrid.F

# Makefile to compile:
#    /home/crb_ccrn/pollux/acrn/rls/ocean/CanESM4.2/cpl_a2ogrid.F
#    /home/crb_ccrn/pollux/acrn/rls/ocean/CanESM4.2/cpl_o2agrid.F

# *** Requires GNU make ***


# Determine kernel type and machine name
MACH_TYPE := $(shell uname -s|tr '[A-Z]' '[a-z]')
MACH_NAME := $(word 1,$(subst ., ,$(shell uname -n|awk -F'.' '{print $1}' -)))

ifeq ($(MACH_TYPE), linux)
  # Determine dns domain name
  DOMAIN := $(subst int.cmc.,cmc.,$(shell dnsdomainname))
endif

ifeq ($(MACH_TYPE), aix)
  # Determine dns domain name
  DOMAIN := $(subst int.cmc.,cmc.,$(word 2,$(shell grep -E 'search|domain' /etc/resolv.conf)))
endif

# Determine location, typically either cccma or cmc
# Knowing location is useful for setting lib paths etc
LOCATION := $(word 1,$(subst ., ,$(DOMAIN)))
ifndef LOCATION
  $(error Unable to determine a value for LOCATION.)
endif


# Set the fortran compiler name and compiler flags
# Remove any options that determine source format (e.g. "-qfixed=72" and "-qfree=f90" when using xlf)
# Source format is pre-determined for each file and rules are written to use the FIXED or FREE macros defined below

FC := pgf90_116
FFLAGS := -r8 -i8 -tp x64 -O2 -gopt -mcmodel=medium -fastsse -Mbyteswapio -Mbackslash -Mpreprocess -Mlfs -Kieee -uname -Ktrap=fp -Bstatic -Mlist

AR := ar
ARFLAGS := -r

# Compiler specific definitions

ifeq ($(FC:pgf%=pgf), pgf)
  # Assume portland group fortran compiler
  FIXED := -Mfixed
  FREE  := -Mfree
endif

ifeq ($(FC:xlf%=xlf), xlf)
  # Assume IBM xlf fortran compiler
  FIXED := -qfixed=72
  FREE  := -qfree=f90
endif

ifeq ($(FC:mpxlf%=mpxlf), mpxlf)
  # Assume IBM xlf fortran compiler
  FIXED := -qfixed=72
  FREE  := -qfree=f90
endif

ifeq ($(FC:gfo%=gfo), gfo)
  # Assume GNU fortran compiler
  FIXED := -ffixed-form
  FREE  := -ffree-form
endif


# Kernel or machine specific definitions are set separately

ifeq ($(MACH_TYPE), linux)
  CPP := /usr/bin/cpp
  CPPFLAGS := -P
  CC := gcc
  CFLAGS := -g

  NETCDF_INCS := -I/home/rls/local/linux64/netcdf3.6.3/include
  NETCDF_LIBS := -L/home/rls/local/linux64/netcdf3.6.3/lib -lnetcdf

  ifeq ($(LOCATION), cmc)
    # Assume pollux or joule
    NETCDF_INCS := -I/users/tor/acrn/rls/local/linux64/netcdf3.6.3/include
    NETCDF_LIBS := -L/users/tor/acrn/rls/local/linux64/netcdf3.6.3/lib -lnetcdf
  endif

endif

ifeq ($(MACH_TYPE), aix)
  CPP := /usr/bin/cpp
  CPPFLAGS := -P
  CC := xlc_r
  CFLAGS := -g

  NETCDF_INCS := -I/users/tor/acrn/rls/local/aix64/netcdf3.6.3/include
  NETCDF_LIBS := -L/users/tor/acrn/rls/local/aix64/netcdf3.6.3/lib -lnetcdf

endif

LIBS := 
INCS := -I.

.SILENT: clean

.DEFAULT:
	@echo Target $@ does not exist.

ifndef FIXED
  $(error The macro FIXED is undefined. You may need to add a definition to your include file)
endif

ifndef FREE
  $(error The macro FREE is undefined. You may need to add a definition to your include file)
endif

all:  cpl_a2ogrid.o cpl_o2agrid.o

CPP_I_bio_geo_chem : /home/crb_ccrn/pollux/acrn/rls/ocean/CanESM4.2/CPP_I_bio_geo_chem
/home/crb_ccrn/pollux/acrn/rls/ocean/CanESM4.2/CPP_I_bio_geo_chem :
CPP_I_coupler : /home/crb_ccrn/pollux/acrn/rls/ocean/CanESM4.2/CPP_I_coupler
/home/crb_ccrn/pollux/acrn/rls/ocean/CanESM4.2/CPP_I_coupler :
CPP_I_ocean : /home/crb_ccrn/pollux/acrn/rls/ocean/CanESM4.2/CPP_I_ocean
/home/crb_ccrn/pollux/acrn/rls/ocean/CanESM4.2/CPP_I_ocean :
CPP_I_ocean_debug : /home/crb_ccrn/pollux/acrn/rls/ocean/CanESM4.2/CPP_I_ocean_debug
/home/crb_ccrn/pollux/acrn/rls/ocean/CanESM4.2/CPP_I_ocean_debug :
CPP_I_ocean_main : /home/crb_ccrn/pollux/acrn/rls/ocean/CanESM4.2/CPP_I_ocean_main
/home/crb_ccrn/pollux/acrn/rls/ocean/CanESM4.2/CPP_I_ocean_main :
alatlon.o : /home/crb_ccrn/pollux/acrn/src/source/lssub/comm/ocean/alatlon.f   xit.o gaussg.o trigl.o ordleg.o
	$(FC) -c $(FIXED) $(FFLAGS) $(INCS)    /home/crb_ccrn/pollux/acrn/src/source/lssub/comm/ocean/alatlon.f
atmos.o : /home/crb_ccrn/pollux/acrn/src/source/lssub/comm/ocean/atmos.f   xit.o
	$(FC) -c $(FIXED) $(FFLAGS) $(INCS)    /home/crb_ccrn/pollux/acrn/src/source/lssub/comm/ocean/atmos.f
betaws.o : /home/crb_ccrn/pollux/acrn/src/source/lssub/comm/ocean/betaws.f   
	$(FC) -c $(FIXED) $(FFLAGS) $(INCS)    /home/crb_ccrn/pollux/acrn/src/source/lssub/comm/ocean/betaws.f
bvintrp.o : /home/crb_ccrn/pollux/acrn/src/source/lssub/comm/ocean/bvintrp.f   
	$(FC) -c $(FIXED) $(FFLAGS) $(INCS)    /home/crb_ccrn/pollux/acrn/src/source/lssub/comm/ocean/bvintrp.f
cpl_a2ogrid.o : /home/crb_ccrn/pollux/acrn/rls/ocean/CanESM4.2/cpl_a2ogrid.F CPP_I_ocean CPP_I_coupler CPP_I_ocean_debug CPP_I_ocean_main CPP_I_bio_geo_chem  xit.o alatlon.o betaws.o indexao.o bvintrp.o gridcon.o limitao.o gaussg.o trigl.o ordleg.o
	$(FC) -c $(FIXED) $(FFLAGS) $(INCS)    /home/crb_ccrn/pollux/acrn/rls/ocean/CanESM4.2/cpl_a2ogrid.F
cpl_o2agrid.o : /home/crb_ccrn/pollux/acrn/rls/ocean/CanESM4.2/cpl_o2agrid.F CPP_I_ocean  alatlon.o xit.o indexoa.o atmos.o
	$(FC) -c $(FIXED) $(FFLAGS) $(INCS)    /home/crb_ccrn/pollux/acrn/rls/ocean/CanESM4.2/cpl_o2agrid.F
gaussg.o : /home/crb_ccrn/pollux/acrn/src/source/lssub/comm/gen/gaussg.f   ordleg.o
	$(FC) -c $(FIXED) $(FFLAGS) $(INCS)    /home/crb_ccrn/pollux/acrn/src/source/lssub/comm/gen/gaussg.f
gridcon.o : /home/crb_ccrn/pollux/acrn/src/source/lssub/comm/ocean/gridcon.f   xit.o
	$(FC) -c $(FIXED) $(FFLAGS) $(INCS)    /home/crb_ccrn/pollux/acrn/src/source/lssub/comm/ocean/gridcon.f
indexao.o : /home/crb_ccrn/pollux/acrn/src/source/lssub/comm/ocean/indexao.f   
	$(FC) -c $(FIXED) $(FFLAGS) $(INCS)    /home/crb_ccrn/pollux/acrn/src/source/lssub/comm/ocean/indexao.f
indexoa.o : /home/crb_ccrn/pollux/acrn/src/source/lssub/comm/ocean/indexoa.f   
	$(FC) -c $(FIXED) $(FFLAGS) $(INCS)    /home/crb_ccrn/pollux/acrn/src/source/lssub/comm/ocean/indexoa.f
limitao.o : /home/crb_ccrn/pollux/acrn/src/source/lssub/comm/ocean/limitao.f   xit.o
	$(FC) -c $(FIXED) $(FFLAGS) $(INCS)    /home/crb_ccrn/pollux/acrn/src/source/lssub/comm/ocean/limitao.f
ordleg.o : /home/crb_ccrn/pollux/acrn/src/source/lssub/comm/gen/ordleg.f   
	$(FC) -c $(FIXED) $(FFLAGS) $(INCS)    /home/crb_ccrn/pollux/acrn/src/source/lssub/comm/gen/ordleg.f
trigl.o : /home/crb_ccrn/pollux/acrn/src/source/lssub/comm/gen/trigl.f   
	$(FC) -c $(FIXED) $(FFLAGS) $(INCS)    /home/crb_ccrn/pollux/acrn/src/source/lssub/comm/gen/trigl.f
xit.o : /home/crb_ccrn/pollux/acrn/src/source/lssub/comm/gen/xit.f   
	$(FC) -c $(FIXED) $(FFLAGS) $(INCS)    /home/crb_ccrn/pollux/acrn/src/source/lssub/comm/gen/xit.f

clean:
	@rm -f *.o *.lst *.mod 

veryclean: clean
	@rm -f  pax_global_header

.PHONY: debug
debug:
	@echo FC         = $(FC)
	@echo FFLAGS     = $(FFLAGS)
	@echo CPP        = $(CPP)
	@echo CPPFLAGS   = $(CPPFLAGS)
	@echo LIBS       = $(LIBS)
	@echo INCS       = $(INCS)
	@echo DOMAIN     = $(DOMAIN)
	@echo LOCATION   = $(LOCATION)

# (re)define certain default rules
%.o: %.f
	$(FC) -c $(FIXED) $(FFLAGS) $< $(INCS) -o $*.o
%.o: %.F
	$(FC) -c $(FIXED) $(FFLAGS) $< $(INCS) -o $*.o
%.o: %.F90
	$(FC) -c $(FREE) $(FFLAGS) $< $(INCS) -o $*.o
%.o: %.f90
	$(FC) -c $(FREE) $(FFLAGS) $< $(INCS) -o $*.o
%.o: %.F95
	$(FC) -c $(FREE) $(FFLAGS) $< $(INCS) -o $*.o
%.o: %.f95
	$(FC) -c $(FREE) $(FFLAGS) $< $(INCS) -o $*.o

# Cancel the implicit RCS extraction rule to avoid getting
# unwanted source files copied to the build directory
% :: RCS/%,v

