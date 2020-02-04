# Makefile that calls mkmf generates all the makefiles and orchestrates compilation of the Coupler
MKMFDIR := ../../CCCma_tools/mkmf/
MKMF := $(MKMFDIR)/bin/mkmf -v
JOBS := 16
MKMF_TEMPLATE := mkmf.64bit.ifort 
CPL_EXE := CPL

.DEFAULT_GOAL := CPL

CPL:
	$(MKMF) -t $(MKMF_TEMPLATE) -p $(CPL_EXE) -m Makefile.CPL path_names_cplr
	make -j$(JOBS) -f Makefile.CPL

clean:
	rm -f Makefile.CPL *.o *.mod *.lst *.a CPL *.lst.db
