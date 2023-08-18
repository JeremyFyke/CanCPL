# Makefile that calls mkmf generates all the makefiles and orchestrates compilation of the Coupler
#
MKMF_TEMPLATE ?=
CPL_EXE ?= cancpl.exe
RGD_EXE ?= cancpl_regrid.exe
JOBS ?= 16
USE_GEM ?= 0

.PHONY = clean
.DEFAULT_GOAL := $(CPL_EXE)

MKMFDIR = $(abspath ../../CCCma_tools/mkmf/)
MKMF = $(MKMFDIR)/bin/mkmf -v
CPL_INCLUDE_DIR = $(abspath ./include)

TARGETS_DEPS = mkmf.template

# warn if no template files were given
ifndef MKMF_TEMPLATE
$(warning For all targets but 'clean' MKMF_TEMPLATE must be given at the make call)
endif

# if use gem is activated, compile the gem supporting driver
ifeq ($(USE_GEM),1)
COUPLER_SRC_LIST=path_names_cancpl_gem
else
COUPLER_SRC_LIST=path_names_cancpl
endif

# add coupler specific compilation flags
FFLAGS_COUPLER = -I$(CPL_INCLUDE_DIR)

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
$(CPL_EXE): libdiag.a libAGCMdeps.a $(TARGETS_DEPS)
	$(MKMF) -t mkmf.template -p $(CPL_EXE) -m Makefile.CPL -l "-L./ -ldiag -lAGCMdeps" -o "$(FFLAGS_COUPLER)" $(COUPLER_SRC_LIST)
	make -j$(JOBS) -f Makefile.CPL COMPILE_32BIT=0 COMPILE_WITH_ESMF=1

$(RGD_EXE): libdiag.a libAGCMdeps.a $(TARGETS_DEPS)
	$(MKMF) -t mkmf.template -p $(RGD_EXE) -m Makefile.RGD -l "-L./ -ldiag -lAGCMdeps" -o "$(FFLAGS_COUPLER)" path_names_regrid
	make -j$(JOBS) -f Makefile.RGD COMPILE_32BIT=0 COMPILE_WITH_ESMF=1
	
clean:
	rm -f Makefile.RGD Makefile.CPL Makefile.AGCMdeps Makefile.CanDIAG *.o *.mod *.lst *.a CPL *.lst.db
