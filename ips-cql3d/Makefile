VPATH = $(PWD)
OBJDIR= .
F90_SOURCE_FORM = -ffixed-form

include $(or $(IPS_MAKE_CONFIG),Makefile.config.perlmutter)

F90_MOD_INCLUDE =  $(F90_MOD_INCLUDE_PREFIX). $(F90_INCLUDE_PREFIX)$(NETCDFHOME)/include

EXECUTABLES = prepare_cql3d_input process_cql3d_output
SCRIPTS = fp_cql3d.py

TARGETS = $(EXECUTABLES)

all:
	- $(MAKE) $(TARGETS)
	@ for i in `echo $(EXECUTABLES)`; do \
	   if [ -f $$i ]; then \
                echo "SUCCESS building $$i" >> make-result;\
        else \
                echo "***FAILURE building $$i" >> make-result;\
        fi;\
	done;

# ../common has the sources which are also used by ips-toric. They are in free form
COMMON = strings.o evolved_species.o
$(COMMON): %.o: ../common/%.f90
	$(F90) $(F90FLAGS) -ffree-form $(F90_MOD_INCLUDE) -c $< -o $@
evolved_species.o: strings.o

# Namelists of CQL3D and their defaults
HEADERS = param.h name.h name_decl.h frname.h frname_decl.h
DEFAULTS = aindflt.o aindfpa.o eqindflt.o frinitl.o urfindfl.o zcunix.o
$(DEFAULTS): $(HEADERS)
prepare_cql3d_input.o: $(HEADERS) $(COMMON)
process_cql3d_output.o: $(COMMON)

prepare_cql3d_input: prepare_cql3d_input.o $(COMMON) $(DEFAULTS)
	$(F90) -o $@ $^ $(LIBS)

process_cql3d_output: process_cql3d_output.o $(COMMON)
	$(F90) -o $@ $^ $(LIBS)

install:
	$(INSTALL) $(EXECUTABLES) $(SCRIPTS) $(IPS_ROOT)/bin

clean:
	$(RM) *.o *.a *.mod $(TARGETS) make-result

distclean: clean
