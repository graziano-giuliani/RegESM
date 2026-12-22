#-----------------------------------------------------------------------
#
#     This file is part of ITU RegESM.
#
#     ITU RegESM is free software: you can redistribute it and/or modify
#     it under the terms of the GNU General Public License as published by
#     the Free Software Foundation, either version 3 of the License, or
#     (at your option) any later version.
#
#-----------------------------------------------------------------------
#
#     Test of the data exchange, with make check. The driver is compiled
#     here once more with stand-ins for RegCM, MITgcm and CHyM: it does not
#     depend on the models given to configure and needs no input data.
#
TESTS = exchange_sequential.sh exchange_concurrent.sh exchange_debug.sh \
        exchange_blank.sh
AM_TESTS_ENVIRONMENT = MPIRUN='$(MPIRUN)'; export MPIRUN; \
                       ESMFLIBPTH='$(ESMFLIBPTH)'; export ESMFLIBPTH;
MPIRUN = mpirun

check_DATA = exchange.x
EXTRA_DIST = $(TESTS) run_exchange.sh namelist.rc exfield.tbl README.md \
             check_fields.F90 fake_regcm.F90 fake_mitgcm.F90 fake_chym.F90

UTIL = $(top_srcdir)/util
DRIVER = $(top_srcdir)
TESTCPP = -DCHYM_SUPPORT -I. $(ESMFINCPTH)

UTILOBJ = mod_types.o mod_shared.o mod_config.o mod_utils.o
OBJS = $(UTILOBJ) \
       check_fields.o fake_regcm.o fake_mitgcm.o fake_chym.o \
       mod_esmf_atm_rcm.o mod_esmf_ocn_mit.o mod_esmf_rtm_chym.o \
       mod_esmf_wav_void.o mod_esmf_cop_void.o mod_esmf_cpl.o \
       mod_esmf_esm.o regesm.o

exchange.x: $(OBJS)
	$(MPIFC) $(FCFLAGS) $(LDFLAGS) -o $@ $(OBJS) $(ESMFLIBPTH)

mod_types.o: $(UTIL)/mod_types.F90
	$(MPIFC) $(TESTCPP) $(FCFLAGS) -c $(UTIL)/mod_types.F90
mod_shared.o: $(UTIL)/mod_shared.F90 mod_types.o
	$(MPIFC) $(TESTCPP) $(FCFLAGS) -c $(UTIL)/mod_shared.F90
mod_config.o: $(UTIL)/mod_config.F90 mod_shared.o
	$(MPIFC) $(TESTCPP) $(FCFLAGS) -c $(UTIL)/mod_config.F90
mod_utils.o: $(UTIL)/mod_utils.F90 mod_types.o
	$(MPIFC) $(TESTCPP) $(FCFLAGS) -c $(UTIL)/mod_utils.F90
check_fields.o: $(srcdir)/check_fields.F90
	$(MPIFC) $(TESTCPP) $(FCFLAGS) -c $(srcdir)/check_fields.F90
fake_regcm.o: $(srcdir)/fake_regcm.F90 check_fields.o
	$(MPIFC) $(TESTCPP) $(FCFLAGS) -c $(srcdir)/fake_regcm.F90
fake_mitgcm.o: $(srcdir)/fake_mitgcm.F90 check_fields.o
	$(MPIFC) $(TESTCPP) $(FCFLAGS) -c $(srcdir)/fake_mitgcm.F90
fake_chym.o: $(srcdir)/fake_chym.F90 check_fields.o
	$(MPIFC) $(TESTCPP) $(FCFLAGS) -c $(srcdir)/fake_chym.F90
mod_esmf_atm_rcm.o: $(DRIVER)/mod_esmf_atm_rcm.F90 fake_regcm.o $(UTILOBJ)
	$(MPIFC) $(TESTCPP) $(FCFLAGS) -c $(DRIVER)/mod_esmf_atm_rcm.F90
mod_esmf_ocn_mit.o: $(DRIVER)/mod_esmf_ocn_mit.F90 fake_mitgcm.o $(UTILOBJ)
	$(MPIFC) $(TESTCPP) $(FCFLAGS) -c $(DRIVER)/mod_esmf_ocn_mit.F90
mod_esmf_rtm_chym.o: $(DRIVER)/mod_esmf_rtm_chym.F90 fake_chym.o $(UTILOBJ)
	$(MPIFC) $(TESTCPP) $(FCFLAGS) -c $(DRIVER)/mod_esmf_rtm_chym.F90
mod_esmf_wav_void.o: $(DRIVER)/mod_esmf_wav_void.F90 $(UTILOBJ)
	$(MPIFC) $(TESTCPP) $(FCFLAGS) -c $(DRIVER)/mod_esmf_wav_void.F90
mod_esmf_cop_void.o: $(DRIVER)/mod_esmf_cop_void.F90 $(UTILOBJ)
	$(MPIFC) $(TESTCPP) $(FCFLAGS) -c $(DRIVER)/mod_esmf_cop_void.F90
mod_esmf_cpl.o: $(DRIVER)/mod_esmf_cpl.F90 $(UTILOBJ)
	$(MPIFC) $(TESTCPP) $(FCFLAGS) -c $(DRIVER)/mod_esmf_cpl.F90
mod_esmf_esm.o: $(DRIVER)/mod_esmf_esm.F90 mod_esmf_atm_rcm.o \
                mod_esmf_ocn_mit.o mod_esmf_rtm_chym.o mod_esmf_cpl.o \
                mod_esmf_wav_void.o mod_esmf_cop_void.o
	$(MPIFC) $(TESTCPP) $(FCFLAGS) -c $(DRIVER)/mod_esmf_esm.F90
regesm.o: $(DRIVER)/regesm.F90 mod_esmf_esm.o
	$(MPIFC) $(TESTCPP) $(FCFLAGS) -c $(DRIVER)/regesm.F90

clean-local:
	rm -f *.o *.mod *.smod exchange.x
	rm -rf run_sequential run_concurrent run_debug
