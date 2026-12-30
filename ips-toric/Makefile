VPATH = $(PWD):../common
OBJDIR= .

include $(or $(IPS_MAKE_CONFIG),Makefile.config.perlmutter)

F90_MOD_INCLUDE =  $(F90_MOD_INCLUDE_PREFIX). $(F90_MOD_INCLUDE_PREFIX)$(NETCDFHOME)/include

EXECUTABLES = prepare_toric_input process_toric_output

SCRIPTS = rf_toric.py toric_tools.py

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

# ../common has the sources which are also used by ips-cql3d
evolved_species.o: strings.o
prepare_toric_input.o process_toric_output.o: strings.o evolved_species.o

prepare_toric_input: prepare_toric_input.o evolved_species.o strings.o
	$(F90) -o $@ $^ $(LIBS)

process_toric_output: process_toric_output.o evolved_species.o strings.o
	$(F90) -o $@ $^ $(LIBS)

install:
	$(INSTALL) $(EXECUTABLES) $(SCRIPTS) $(IPS_ROOT)/bin

clean:
	$(RM) *.o *.a *.mod $(TARGETS) make-result

distclean: clean
