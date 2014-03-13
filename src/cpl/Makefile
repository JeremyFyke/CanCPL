#
# Compile coupler driver
#
# Larry Solheim Feb 21,2014


# Define a string to append to certain file names
STAMP := $(shell date "+%Y%b%d_%H%M%S")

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
LOCATION := $(word 1,$(subst ., ,$(DOMAIN)))
ifndef LOCATION
  $(error Unable to determine a value for LOCATION.)
endif

# INSTALL_BIN and INSTALL_LIB name the directories on the remote machine
# into which the files will be installed via rsync
INSTALL_BIN := '$$CCRNSRC/cccjob_dir/cccmake/bin'
INSTALL_LIB := '$$CCRNSRC/cccjob_dir/cccmake/lib'

ifndef RMACH
  ifeq ($(LOCATION), cccma)
    RMACH := lxsrv
  endif

  ifeq ($(LOCATION), cmc)
    RMACH := joule
  endif

  ifndef RMACH
    $(error Unable to determine RMACH. Invalid LOCATION = $(LOCATION))
  endif
endif

MODVER := gcm17

# kernel default defs

ifeq ($(MACH_TYPE), linux)
  CC := gcc
  CFLAGS :=
  LDFLAGS := -lm
  CPPFLAGS := -DpgiFortran
  FC := pgf90
  KIND8 := -i8 -r8
  LISTSRC := -Mlist
  FFLAGS_FIXED := -O2 -gopt -Mbyteswapio -Mbackslash -Mpreprocess -Mlfs -Kieee -uname -Ktrap=fp -Bstatic $(KIND8) $(LISTSRC)
  FFLAGS := -Mfree $(FFLAGS_FIXED)

  NETCDF_INCS := -I${HOME}/local/linux64/netcdf3.6.3/include
  NETCDF_LIBS := -L${HOME}/local/linux64/netcdf3.6.3/lib -lnetcdf

  ifeq ($(LOCATION), cmc)
    # Assume joule
    NETCDF_INCS := -I${HOME}/local/linux64/netcdf3.6.3/include
    NETCDF_LIBS := -L${HOME}/local/linux64/netcdf3.6.3/lib -lnetcdf
  endif
endif

ifeq ($(MACH_TYPE), aix)
  FC := mpxlf90
  KIND8 := -qintsize=8 -qrealsize=8
  KIND4 := -qintsize=4 -qrealsize=4
  LISTSRC := -qsource
  COM_FFLAGS := -O -qmaxmem=-1 -qarch=auto -q64 -qextname $(KIND8) $(LISTSRC)
  FFLAGS := -qfree=f90 $(COM_FFLAGS)
  FFLAGS_FIXED := -qfixed=72 $(COM_FFLAGS)

  NETCDF_INCS := -I${HOME}/local/aix64/netcdf3.6.3/include
  NETCDF_LIBS := -L${HOME}/local/aix64/netcdf3.6.3/lib -lnetcdf
endif

LIBS := $(NETCDF_LIBS)
INCS := -I../mpi $(NETCDF_INCS)

MAIN_CPL := cpl_main.F ocn_main.F
MAIN_DATA := cpl_main.F90 data_atm.F90 data_ocn.F90
MAINS := $(MAIN_CPL) $(MAIN_DATA)

# Keep module names separate from other subroutines
# so that the modules can be compiled first

# MSRC := $(shell grep -i '^[ \t]*module ' $(wildcard *.f *.F *.f90 *.F90))
# $(error MSRC = $(MSRC))

MSRC := com_ccdata.F90 com_mpi.F90
MOBJ := $(patsubst %.f90,%.o,$(patsubst %.F90,%.o,$(patsubst %.F,%.o,$(patsubst %.f,%.o,$(MSRC)))))

# Get the file to compile list from the cwd
FSUBS := $(filter-out $(MSRC) $(MAINS), $(wildcard *.f *.F *.f90 *.F90))
OBJS := $(patsubst %.f90,%.o,$(patsubst %.F90,%.o,$(patsubst %.F,%.o,$(patsubst %.f,%.o,$(FSUBS)))))

# Object files required by cpl_main data_atm data_ocn
DATAOBJS := com_ccdata.o com_mpi.o xit2.o me32o64.o

# CCCFSUBS := $(notdir $(shell cat CCC_DEPENDS))
# CCCOBJS  := $(patsubst %.F,%.o,$(patsubst %.f,%.o,$(CCCFSUBS)))
# CCCOBJS  := $(sort $(patsubst %.cdk,%.o,$(patsubst %.dk,%.o,$(CCCOBJS))))

# Where to find lsmod "decks"
vpath %.dk $(CCRNSRC)/source/lsmod/agcm/$(MODVER)
vpath %.cdk $(CCRNSRC)/source/lsmod/agcm/$(MODVER)

VPATH := ../mpi \
         $(CCRNSRC)/source/lssub/comm/io \
         $(CCRNSRC)/source/lssub/comm/gen \
         $(CCRNSRC)/source/lssub/comm/nrecipes \
         $(CCRNSRC)/source/lssub/comm/trans \
         $(CCRNSRC)/source/lssub/comm/ocean \
         $(CCRNSRC)/source/lssub/diag/gen \
         $(CCRNSRC)/source/lssub/diag/trans

.SILENT: clean

all: data

.PHONY: debug
debug:
	@echo DOMAIN = $(DOMAIN)
	@echo LOCATION = $(LOCATION)
	@echo LIBS = $(LIBS)
	@echo INCS = $(INCS)
	@echo MSRC = $(MSRC)
	@echo MOBJ = $(MOBJ)
	@echo FSUBS = $(FSUBS)
	@echo OBJS = $(OBJS)

depends: $(CCCSUBS)
	@echo "Creating dependency file for $<"
	fordep --filepath=DEPENDS --filepath_copy --nofilepath_macros --clean $<

# $(MAINEXE): $(MOBJ) $(OBJS) $(CCCOBJS) nccrip_main.F90
# 	$(FC) $(FFLAGS) $(MOBJ) $(INCS) $(LIBS) -o $(MAINEXE) nccrip_main.F90 $(OBJS) $(CCCOBJS)

cpl_main: cpl_main.F90 $(DATAOBJS)
	$(FC) $(FFLAGS) $(INCS) $(DATAOBJS) -o $(basename $<) $<

data: cpl_main data_atm data_ocn

data_atm: data_atm.F90 $(DATAOBJS)
	$(FC) $(FFLAGS) $(INCS) $(DATAOBJS) -o $(basename $<) $<

data_ocn: data_ocn.F90 $(DATAOBJS)
	$(FC) $(FFLAGS) $(INCS) $(DATAOBJS) -o $(basename $<) $<

%.o: %.cdk
	up2cpp --out_file=$*.F --overwrite --quiet modver=$(MODVER) $*.cdk
	$(FC) -c $(FFLAGS_FIXED) $*.F $(INCS) -o $*.o

%.o: %.f
	$(FC) -c $(FFLAGS_FIXED) $< $(INCS) -o $*.o

%.o: %.F
	$(FC) -c $(FFLAGS) $< $(INCS) -o $*.o

%.o: %.F90
	$(FC) -c $(FFLAGS) $< $(INCS) -o $*.o

# Cancel the implicit RCS extraction rule to avoid getting out of date files
# or unwanted source files copied to the build directory
% :: RCS/%,v

# # Define an explicit rule for xit
# xit2.o: xit2.cdk
# 	up2cpp --out_file=xit2.F --overwrite --quiet modver=gcm17 xit2.cdk
# 	$(FC) $(FFLAGS_FIXED) -c xit2.F -o xit2.o && rm -f xit2.F
# 
# xit2.cdk:

# # This target will delete and then recreate the remote mirrored dir as an empty repo
# # It can then be repopulated using the mirror target below
# create_nccrip.git_dorval:
# ifneq ($(MACH_NAME), lx01)
# 	$(error The create_nccrip.git_dorval target may only excute on lx01)
# endif
# 	ssh pollux cd $(REM_REPO_DIR)\; \
# 	  rm -fr nccrip.git \&\& git init --shared=0755 --bare nccrip.git
# 
# # This target will delete and then recreate the remote mirrored dir as an empty repo
# # It can then be repopulated using the mirror target below
# create_nccrip.git_vic:
# ifneq ($(MACH_NAME), lx01)
# 	$(error The create_nccrip.git_vic target may only excute on lx01)
# endif
# 	ssh lxsrv2 cd $(REM_REPO_DIR)\; \
# 	  rm -fr nccrip.git \&\& git init --shared=0755 --bare nccrip.git
# 
# # Push to the mirrored repository
# mirror:
# ifneq ($(MACH_NAME), lx01)
# 	$(error The sync target may only excute on lx01)
# endif
# 	git push --mirror pollux.cmc.ec.gc.ca:$(MIRROR_DORVAL)
# 	git push --mirror lxsrv3.cccma.ec.gc.ca:$(MIRROR_VIC)

clean:
	rm -f *.o *.mod cpl_main data_atm data_ocn
