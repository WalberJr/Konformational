# Makefile for conformational.x (Quantum ESPRESSO plugin package CONFORMATIONAL)

include ../../make.inc

# optional engines, written by CONFORMATIONAL/install.sh (--with-xtb, --with-uma):
#   CONF_DFLAGS (-D__XTB -D__UMA), XTB_MODFLAGS, XTB_LIBS
# without it conformational.x is built with the uff and dft engines only
-include ../make.conf

MANUAL_DFLAGS += $(CONF_DFLAGS)

MODFLAGS= $(BASEMOD_FLAGS) \
          $(MOD_FLAG)../../PW/src \
          $(MOD_FLAG)../../Modules \
          $(MOD_FLAG)../../dft-d3/ \
          $(XTB_MODFLAGS)

PWOBJS = ../../PW/src/libpw.a ../../KS_Solvers/libks_solvers.a ../../dft-d3/libdftd3qe.a
QEMODS = $(BASEMODS)

CONFOBJS = \
conf_c.o \
conf_config.o \
conf_util.o \
conf_params.o \
conf_system.o \
conf_xtb.o \
conf_uma.o \
conf_dft.o \
conf_uff.o \
conf_engine.o \
conf_opt.o \
conf_moves.o \
conf_ensemble.o \
conf_search.o

TLDEPS= pwlibs

all : tldeps conformational.x

conformational.x : conformational.o libconf.a $(PWOBJS) $(QEMODS)
	$(LD) $(LDFLAGS) -o $@ conformational.o libconf.a $(PWOBJS) $(QEMODS) \
		$(XTB_LIBS) $(QELIBS)
	- ( cd ../../bin ; ln -fs ../CONFORMATIONAL/src/$@ . )
	- chmod +x ../tools/conf_status
	- ( cd ../../bin ; ln -fs ../CONFORMATIONAL/tools/conf_status . )

libconf.a : $(CONFOBJS)
	$(AR) $(ARFLAGS) $@ $?
	$(RANLIB) $@

tldeps :
	if test -n "$(TLDEPS)" ; then \
	( cd ../.. ; $(MAKE) $(TLDEPS) || exit 1 ) ; fi

clean :
	- /bin/rm -f *.x *.o *.a *~ *_tmp.f90 *.d *.mod *.i *.L

# dependencies
conf_util.o :
conf_config.o : conf_build.inc ../make.conf
conf_params.o : conf_util.o conf_c.o conf_config.o
conf_system.o : conf_util.o conf_params.o
conf_xtb.o : ../make.conf
conf_uma.o : ../make.conf
conf_dft.o :
conf_uff.o : conf_util.o
conf_engine.o : conf_config.o conf_xtb.o conf_uma.o conf_dft.o conf_uff.o conf_system.o conf_params.o
conf_opt.o :
conf_moves.o : conf_util.o conf_system.o conf_params.o
conf_ensemble.o : conf_util.o conf_system.o conf_moves.o conf_params.o
conf_search.o : conf_util.o conf_params.o conf_system.o conf_moves.o conf_engine.o conf_opt.o conf_ensemble.o
conformational.o : libconf.a conf_config.o

../make.conf :
	echo '# no optional engines: uff + dft only' > $@
