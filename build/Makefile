# Makefile that calls mkmf generates all the makefiles and orchestrates compilation of the Coupler
#
# CPP_CONFIG_FILE 	: pathname for the configuration cpp keys
# CPP_SIZES_FILE 	: pathname for the size defining cpp keys
CPP_CONFIG_FILE ?=
CPP_SIZES_FILE ?=
MKMF_TEMPLATE ?=
CPL_EXE ?= cancpl.exe
RGD_EXE ?= cancpl_regrid.exe
JOBS ?= 16

.PHONY = clean
.DEFAULT_GOAL := $(CPL_EXE)

MKMFDIR = $(abspath ../../CCCma_tools/mkmf/)
MKMF = $(MKMFDIR)/bin/mkmf -v
CPL_INCLUDE_DIR = $(abspath ./include)

TARGETS_DEPS = include/cppdef_config.h include/cppdef_sizes.h mkmf.template

# warn if no cpp/template files were given
ifndef CPP_CONFIG_FILE
$(warning For all targets but 'clean' CPP_CONFIG_FILE must be given to the make call)
endif
ifndef CPP_SIZES_FILE
$(warning For all targets but 'clean' CPP_CONFIG_FILE must be given at the make call)
endif
ifndef MKMF_TEMPLATE
$(warning For all targets but 'clean' MKMF_TEMPLATE must be given at the make call)
endif

# add coupler specific compilation flags
FFLAGS_COUPLER = -I$(CPL_INCLUDE_DIR)

# link in cpp header files to the include directory
include/cppdef_config.h: $(CPP_CONFIG_FILE)
	ln -sf $(<) $(@)
include/cppdef_sizes.h:  $(CPP_SIZES_FILE)
	ln -sf $(<) $(@)

# link in the general mkmf template along with the component specific one
mkmf.template: $(MKMF_TEMPLATE)
	ln -sf $(<) $(@)

# build CanDIAG dependencies
Makefile.CanDIAG:
	$(MKMF) -t mkmf.template -p libdiag.a -m Makefile.CanDIAG -o "-I$(CPL_INCLUDE_DIR)" path_names_diag

libdiag.a: $(TARGETS_DEPS) Makefile.CanDIAG
	make -j$(JOBS) -f Makefile.CanDIAG COMPILE_32BIT=0

# build AGCM dependencies
Makefile.AGCMdeps:
	$(MKMF) -t mkmf.template -p libAGCMdeps.a -m Makefile.AGCMdeps -o "-I$(CPL_INCLUDE_DIR)" path_names_agcm

libAGCMdeps.a: $(TARGETS_DEPS) Makefile.AGCMdeps
	make -j$(JOBS) -f Makefile.AGCMdeps COMPILE_32BIT=0

# build coupler executable with 64bit flags
$(RGD_EXE): libdiag.a libAGCMdeps.a $(TARGETS_DEPS)
	$(MKMF) -t mkmf.template -p $(RGD_EXE) -m Makefile.RGD -l "-L./ -ldiag -lAGCMdeps" -o "$(FFLAGS_COUPLER)" path_names_regrid
	make -j$(JOBS) -f Makefile.RGD COMPILE_32BIT=0 COMPILE_WITH_ESMF=1

# build coupler executable with 64bit flags
$(CPL_EXE): libdiag.a libAGCMdeps.a $(TARGETS_DEPS) $(RGD_EXE)
	$(MKMF) -t mkmf.template -p $(CPL_EXE) -m Makefile.CPL -l "-L./ -ldiag -lAGCMdeps" -o "$(FFLAGS_COUPLER)" path_names_cancpl
	make -j$(JOBS) -f Makefile.CPL COMPILE_32BIT=0 COMPILE_WITH_ESMF=1

clean:
	rm -f Makefile.RGD Makefile.CPL Makefile.AGCMdeps Makefile.CanDIAG *.o *.mod *.lst *.a CPL *.lst.db
