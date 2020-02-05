# Makefile that calls mkmf generates all the makefiles and orchestrates compilation of the Coupler
MKMFDIR := ../../CCCma_tools/mkmf/
MKMF := $(MKMFDIR)/bin/mkmf -v
JOBS := 16
MKMF_TEMPLATE := mkmf.ifort 
CPL_EXE := CPL

.DEFAULT_GOAL := CPL

# build CanDIAG dependencies
libdiag.a Makefile.CanDIAG:
	$(MKMF) -t $(MKMF_TEMPLATE) -p libdiag.a -m Makefile.CanDIAG path_names_diag
	make -j$(JOBS) -f Makefile.CanDIAG

# build AGCM dependencies
libAGCMdeps.a Makefile.AGCMdeps: 
	$(MKMF) -t $(MKMF_TEMPLATE) -p libAGCMdeps.a -m Makefile.AGCMdeps path_names_agcm
	make -j$(JOBS) -f Makefile.AGCMdeps

# build coupler executable with 64bit flags
CPL: libdiag.a libAGCMdeps.a
	$(MKMF) -t $(MKMF_TEMPLATE) -p $(CPL_EXE) -m Makefile.CPL -o "-r8 -i8" -l "-L./ -ldiag -lAGCMdeps" path_names_cplr
	make -j$(JOBS) -f Makefile.CPL

clean:
	rm -f Makefile.CPL Makefile.AGCMdeps Makefile.CanDIAG *.o *.mod *.lst *.a CPL *.lst.db
