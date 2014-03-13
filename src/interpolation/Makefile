# Created Thu Feb 20 11:41:00 PST 2014 by Larry Solheim using cccmf with the following options:
#   cccmf --netcdf --omp path="scrip1.5 scrip1.5/serial" test_remapper.f90

# Makefile to compile:
#    /home/rls/src/coupler/src/interpolation/test_remapper.f90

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

FC := pgf90
FFLAGS := -r8 -i8 -tp px-64 -O2 -gopt -mcmodel=medium -fastsse -Mbyteswapio -Mbackslash -Mpreprocess -Mlfs -Kieee -uname -Ktrap=fp -Bstatic -mp=nonuma -Mlist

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

LIBS :=  $(NETCDF_LIBS)
INCS := -I. $(NETCDF_INCS)

.SILENT: clean

.DEFAULT:
	@echo Target $@ does not exist.

ifndef FIXED
  $(error The macro FIXED is undefined. You may need to add a definition to your include file)
endif

ifndef FREE
  $(error The macro FREE is undefined. You may need to add a definition to your include file)
endif

all:  test_remapper


IDEPS1 = 
MDEPS1 = SCRIP_KindsMod.o constants.o remap_vars.o SCRIP_CommMod.o SCRIP_IOUnitsMod.o SCRIP_ErrorMod.o SCRIP_ConfigMod.o SCRIP_InitMod.o timers.o remapper.o SCRIP_NetcdfMod.o grids.o remap_conservative.o remap_distance_weight.o remap_bilinear.o remap_bicubic.o SCRIP_RemapParticleMod.o remap_write.o SCRIP_BroadcastMod.o
ODEPS1 = xit.o putfld2.o me32o64.o inteflt.o recpk2.o recput.o lblchk.o prtlab.o ieeepk.o paccrn.o encodr2.o nc4to8.o lendian.o bf1bi64.o bf2bi64.o cf1ci64.o sbytesb.o gbytesb.o reverse.o wrtbuf.o

test_remapper.o : /home/rls/src/coupler/src/interpolation/test_remapper.f90 $(IDEPS1) $(MDEPS1) $(ODEPS1)
	$(FC) -c $(FREE) $(FFLAGS) $(INCS)    /home/rls/src/coupler/src/interpolation/test_remapper.f90
test_remapper : test_remapper.o
	$(FC) $(FREE) $(FFLAGS) $(INCS) $(MDEPS1) $(ODEPS1) $(LIBS) test_remapper.o -o test_remapper

SCRIP_BroadcastMod.o : /home/rls/src/coupler/src/interpolation/scrip1.5/serial/SCRIP_BroadcastMod.F90  SCRIP_KindsMod.o SCRIP_CommMod.o SCRIP_ErrorMod.o 
	$(FC) -c $(FREE) $(FFLAGS) $(INCS)    /home/rls/src/coupler/src/interpolation/scrip1.5/serial/SCRIP_BroadcastMod.F90
SCRIP_CommMod.o : /home/rls/src/coupler/src/interpolation/scrip1.5/serial/SCRIP_CommMod.F90  SCRIP_KindsMod.o 
	$(FC) -c $(FREE) $(FFLAGS) $(INCS)    /home/rls/src/coupler/src/interpolation/scrip1.5/serial/SCRIP_CommMod.F90
SCRIP_ConfigMod.o : /home/rls/src/coupler/src/interpolation/scrip1.5/SCRIP_ConfigMod.F90  SCRIP_KindsMod.o SCRIP_IOUnitsMod.o SCRIP_ErrorMod.o SCRIP_CommMod.o SCRIP_BroadcastMod.o 
	$(FC) -c $(FREE) $(FFLAGS) $(INCS)    /home/rls/src/coupler/src/interpolation/scrip1.5/SCRIP_ConfigMod.F90
SCRIP_ErrorMod.o : /home/rls/src/coupler/src/interpolation/scrip1.5/SCRIP_ErrorMod.F90  SCRIP_KindsMod.o SCRIP_IOUnitsMod.o 
	$(FC) -c $(FREE) $(FFLAGS) $(INCS)    /home/rls/src/coupler/src/interpolation/scrip1.5/SCRIP_ErrorMod.F90
SCRIP_IOUnitsMod.o : /home/rls/src/coupler/src/interpolation/scrip1.5/SCRIP_IOUnitsMod.F90  SCRIP_KindsMod.o 
	$(FC) -c $(FREE) $(FFLAGS) $(INCS)    /home/rls/src/coupler/src/interpolation/scrip1.5/SCRIP_IOUnitsMod.F90
SCRIP_InitMod.o : /home/rls/src/coupler/src/interpolation/scrip1.5/SCRIP_InitMod.F90  SCRIP_KindsMod.o SCRIP_CommMod.o SCRIP_ErrorMod.o 
	$(FC) -c $(FREE) $(FFLAGS) $(INCS)    /home/rls/src/coupler/src/interpolation/scrip1.5/SCRIP_InitMod.F90
SCRIP_KindsMod.o : /home/rls/src/coupler/src/interpolation/scrip1.5/SCRIP_KindsMod.F90   
	$(FC) -c $(FREE) $(FFLAGS) $(INCS)    /home/rls/src/coupler/src/interpolation/scrip1.5/SCRIP_KindsMod.F90
SCRIP_NetcdfMod.o : /home/rls/src/coupler/src/interpolation/scrip1.5/SCRIP_NetcdfMod.F90  SCRIP_KindsMod.o SCRIP_ErrorMod.o 
	$(FC) -c $(FREE) $(FFLAGS) $(INCS)    /home/rls/src/coupler/src/interpolation/scrip1.5/SCRIP_NetcdfMod.F90
SCRIP_RemapParticleMod.o : /home/rls/src/coupler/src/interpolation/scrip1.5/SCRIP_RemapParticleMod.F90  SCRIP_KindsMod.o SCRIP_ErrorMod.o constants.o grids.o remap_vars.o 
	$(FC) -c $(FREE) $(FFLAGS) $(INCS)    /home/rls/src/coupler/src/interpolation/scrip1.5/SCRIP_RemapParticleMod.F90
bf1bi64.o : /home/acrnsrc/sv08src/source/lssub/comm/io/bf1bi64.f   
	$(FC) -c $(FIXED) $(FFLAGS) $(INCS)    /home/acrnsrc/sv08src/source/lssub/comm/io/bf1bi64.f
bf2bi64.o : /home/acrnsrc/sv08src/source/lssub/comm/io/bf2bi64.f   
	$(FC) -c $(FIXED) $(FFLAGS) $(INCS)    /home/acrnsrc/sv08src/source/lssub/comm/io/bf2bi64.f
cf1ci64.o : /home/acrnsrc/sv08src/source/lssub/comm/io/cf1ci64.f   
	$(FC) -c $(FIXED) $(FFLAGS) $(INCS)    /home/acrnsrc/sv08src/source/lssub/comm/io/cf1ci64.f
constants.o : /home/rls/src/coupler/src/interpolation/scrip1.5/constants.f  SCRIP_KindsMod.o 
	$(FC) -c $(FIXED) $(FFLAGS) $(INCS)    /home/rls/src/coupler/src/interpolation/scrip1.5/constants.f
encodr2.o : /home/acrnsrc/sv08src/source/lssub/comm/io/encodr2.f   bf1bi64.o bf2bi64.o cf1ci64.o
	$(FC) -c $(FIXED) $(FFLAGS) $(INCS)    /home/acrnsrc/sv08src/source/lssub/comm/io/encodr2.f
gbytesb.o : /home/acrnsrc/sv08src/source/lssub/comm/io/gbytesb.f   
	$(FC) -c $(FIXED) $(FFLAGS) $(INCS)    /home/acrnsrc/sv08src/source/lssub/comm/io/gbytesb.f
grids.o : /home/rls/src/coupler/src/interpolation/scrip1.5/grids.f  SCRIP_KindsMod.o SCRIP_IOUnitsMod.o SCRIP_ErrorMod.o constants.o SCRIP_NetcdfMod.o 
	$(FC) -c $(FIXED) $(FFLAGS) $(INCS)    /home/rls/src/coupler/src/interpolation/scrip1.5/grids.f
ieeepk.o : /home/acrnsrc/sv08src/source/lssub/comm/io/ieeepk.f   bf1bi64.o bf2bi64.o cf1ci64.o
	$(FC) -c $(FIXED) $(FFLAGS) $(INCS)    /home/acrnsrc/sv08src/source/lssub/comm/io/ieeepk.f
inteflt.o : /home/acrnsrc/sv08src/source/lssub/comm/io/inteflt.f   
	$(FC) -c $(FIXED) $(FFLAGS) $(INCS)    /home/acrnsrc/sv08src/source/lssub/comm/io/inteflt.f
lblchk.o : /home/acrnsrc/sv08src/source/lssub/comm/io/lblchk.f   xit.o nc4to8.o me32o64.o inteflt.o lendian.o
	$(FC) -c $(FIXED) $(FFLAGS) $(INCS)    /home/acrnsrc/sv08src/source/lssub/comm/io/lblchk.f
lendian.o : /home/acrnsrc/sv08src/source/lssub/comm/io/lendian.f   
	$(FC) -c $(FIXED) $(FFLAGS) $(INCS)    /home/acrnsrc/sv08src/source/lssub/comm/io/lendian.f
me32o64.o : /home/acrnsrc/sv08src/source/lssub/comm/io/me32o64.f   
	$(FC) -c $(FIXED) $(FFLAGS) $(INCS)    /home/acrnsrc/sv08src/source/lssub/comm/io/me32o64.f
nc4to8.o : /home/acrnsrc/sv08src/source/lssub/comm/io/nc4to8.f   me32o64.o inteflt.o lendian.o
	$(FC) -c $(FIXED) $(FFLAGS) $(INCS)    /home/acrnsrc/sv08src/source/lssub/comm/io/nc4to8.f
paccrn.o : /home/acrnsrc/sv08src/source/lssub/comm/io/paccrn.f   xit.o sbytesb.o gbytesb.o
	$(FC) -c $(FIXED) $(FFLAGS) $(INCS)    /home/acrnsrc/sv08src/source/lssub/comm/io/paccrn.f
prtlab.o : /home/acrnsrc/sv08src/source/lssub/comm/io/prtlab.f   
	$(FC) -c $(FIXED) $(FFLAGS) $(INCS)    /home/acrnsrc/sv08src/source/lssub/comm/io/prtlab.f
putfld2.o : /home/acrnsrc/sv08src/source/lssub/comm/io/putfld2.f   recpk2.o recput.o lblchk.o prtlab.o xit.o ieeepk.o paccrn.o encodr2.o nc4to8.o me32o64.o inteflt.o lendian.o bf1bi64.o bf2bi64.o cf1ci64.o sbytesb.o gbytesb.o reverse.o wrtbuf.o
	$(FC) -c $(FIXED) $(FFLAGS) $(INCS)    /home/acrnsrc/sv08src/source/lssub/comm/io/putfld2.f
recpk2.o : /home/acrnsrc/sv08src/source/lssub/comm/io/recpk2.f   lblchk.o prtlab.o xit.o ieeepk.o paccrn.o encodr2.o nc4to8.o me32o64.o inteflt.o lendian.o bf1bi64.o bf2bi64.o cf1ci64.o sbytesb.o gbytesb.o
	$(FC) -c $(FIXED) $(FFLAGS) $(INCS)    /home/acrnsrc/sv08src/source/lssub/comm/io/recpk2.f
recput.o : /home/acrnsrc/sv08src/source/lssub/comm/io/recput.f   lblchk.o reverse.o wrtbuf.o xit.o nc4to8.o lendian.o
	$(FC) -c $(FIXED) $(FFLAGS) $(INCS)    /home/acrnsrc/sv08src/source/lssub/comm/io/recput.f
remap_bicubic.o : /home/rls/src/coupler/src/interpolation/scrip1.5/remap_bicubic.f  SCRIP_KindsMod.o constants.o grids.o remap_vars.o 
	$(FC) -c $(FIXED) $(FFLAGS) $(INCS)    /home/rls/src/coupler/src/interpolation/scrip1.5/remap_bicubic.f
remap_bilinear.o : /home/rls/src/coupler/src/interpolation/scrip1.5/remap_bilinear.f  SCRIP_KindsMod.o constants.o grids.o remap_vars.o 
	$(FC) -c $(FIXED) $(FFLAGS) $(INCS)    /home/rls/src/coupler/src/interpolation/scrip1.5/remap_bilinear.f
remap_conservative.o : /home/rls/src/coupler/src/interpolation/scrip1.5/remap_conservative.f  SCRIP_KindsMod.o constants.o timers.o grids.o remap_vars.o 
	$(FC) -c $(FIXED) $(FFLAGS) $(INCS)    /home/rls/src/coupler/src/interpolation/scrip1.5/remap_conservative.f
remap_distance_weight.o : /home/rls/src/coupler/src/interpolation/scrip1.5/remap_distance_weight.f  SCRIP_KindsMod.o constants.o grids.o remap_vars.o 
	$(FC) -c $(FIXED) $(FFLAGS) $(INCS)    /home/rls/src/coupler/src/interpolation/scrip1.5/remap_distance_weight.f
remap_vars.o : /home/rls/src/coupler/src/interpolation/scrip1.5/remap_vars.f  SCRIP_KindsMod.o constants.o SCRIP_IOUnitsMod.o SCRIP_ErrorMod.o SCRIP_NetcdfMod.o grids.o 
	$(FC) -c $(FIXED) $(FFLAGS) $(INCS)    /home/rls/src/coupler/src/interpolation/scrip1.5/remap_vars.f
remap_write.o : /home/rls/src/coupler/src/interpolation/scrip1.5/remap_write.f  SCRIP_KindsMod.o SCRIP_ErrorMod.o SCRIP_NetcdfMod.o constants.o grids.o remap_vars.o 
	$(FC) -c $(FIXED) $(FFLAGS) $(INCS)    /home/rls/src/coupler/src/interpolation/scrip1.5/remap_write.f
remapper.o : /home/rls/src/coupler/src/interpolation/remapper.f  SCRIP_KindsMod.o constants.o remap_vars.o SCRIP_CommMod.o SCRIP_IOUnitsMod.o SCRIP_ErrorMod.o SCRIP_ConfigMod.o SCRIP_InitMod.o timers.o grids.o remap_conservative.o remap_distance_weight.o remap_bilinear.o remap_bicubic.o SCRIP_RemapParticleMod.o SCRIP_NetcdfMod.o remap_write.o SCRIP_BroadcastMod.o xit.o
	$(FC) -c $(FIXED) $(FFLAGS) $(INCS)    /home/rls/src/coupler/src/interpolation/remapper.f
reverse.o : /home/acrnsrc/sv08src/source/lssub/comm/io/reverse.f   
	$(FC) -c $(FIXED) $(FFLAGS) $(INCS)    /home/acrnsrc/sv08src/source/lssub/comm/io/reverse.f
sbytesb.o : /home/acrnsrc/sv08src/source/lssub/comm/io/sbytesb.f   
	$(FC) -c $(FIXED) $(FFLAGS) $(INCS)    /home/acrnsrc/sv08src/source/lssub/comm/io/sbytesb.f
timers.o : /home/rls/src/coupler/src/interpolation/scrip1.5/timers.f  SCRIP_KindsMod.o 
	$(FC) -c $(FIXED) $(FFLAGS) $(INCS)    /home/rls/src/coupler/src/interpolation/scrip1.5/timers.f
wrtbuf.o : /home/acrnsrc/sv08src/source/lssub/comm/io/wrtbuf.f   
	$(FC) -c $(FIXED) $(FFLAGS) $(INCS)    /home/acrnsrc/sv08src/source/lssub/comm/io/wrtbuf.f
xit.o : /home/acrnsrc/sv08src/source/lssub/comm/gen/xit.f   
	$(FC) -c $(FIXED) $(FFLAGS) $(INCS)    /home/acrnsrc/sv08src/source/lssub/comm/gen/xit.f

clean:
	@rm -f *.o *.lst *.mod 

veryclean: clean
	@rm -f  test_remapper pax_global_header

.PHONY: debug
debug:
	@echo FC         = $(FC)
	@echo FFLAGS     = $(FFLAGS)
	@echo CPP        = $(CPP)
	@echo CPPFLAGS   = $(CPPFLAGS)
	@echo LIBS       = $(LIBS)
	@echo INCS       = $(INCS)
	@echo IDEPS1     = $(IDEPS1)
	@echo MDEPS1     = $(MDEPS1)
	@echo ODEPS1     = $(ODEPS1)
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

