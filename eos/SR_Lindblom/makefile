# Makefile

# program file names
PROG = spectral_eos
CHECK = check_table
# compiler
FXX = gfortran
FFLAGS = -g -O3
ifeq ($(shell uname -s),Darwin)
  LAPACK_BLAS_LIBS ?= -framework Accelerate
else
  LAPACK_BLAS_LIBS ?= -llapack -lblas
endif
LIBS ?= $(LAPACK_BLAS_LIBS)

# existing GRASS modules, compiled unmodified
SRCDIR = ../../src
.SUFFIXES: .F90 .f90 .o

.PHONY: all
all: $(PROG) $(CHECK)

precision_mod.o: $(SRCDIR)/core/precision_mod.f90
	$(FXX) $(FFLAGS) -c $<

spectral_hub_mod.o: $(SRCDIR)/tool/spectral_hub_mod.f90 lapack_interfaces_mod.o
	$(FXX) $(FFLAGS) -c $<

lapack_interfaces_mod.o: $(SRCDIR)/tool/lapack_interfaces_mod.f90 precision_mod.o
	$(FXX) $(FFLAGS) -c $<

brent_mod.o: $(SRCDIR)/tool/brent_mod.f90 precision_mod.o
	$(FXX) $(FFLAGS) -c $<

ad_mod.o: $(SRCDIR)/tool/ad_mod.f90 precision_mod.o
	$(FXX) $(FFLAGS) -c $<

# eos_mod needs para_mod. Use the tracked CI panel so the generator builds in a fresh checkout.
para_panel.o: ../../tests/CI/para_panel.f90 precision_mod.o
	$(FXX) $(FFLAGS) -c $<

eos_mod.o: $(SRCDIR)/core/eos_mod.f90 para_panel.o ad_mod.o brent_mod.o
	$(FXX) $(FFLAGS) -c $<

# the HP04 fit of the SLy crust, shared with eos/Potekhin
potekhin_fit.o: ../Potekhin/potekhin_fit.F90 para_panel.o ad_mod.o brent_mod.o spectral_hub_mod.o
	$(FXX) $(FFLAGS) -c $<

spectral_eos_mod.o: spectral_eos_mod.F90 spectral_hub_mod.o potekhin_fit.o
	$(FXX) $(FFLAGS) -c $<

spectral_eos.o: spectral_eos.F90 spectral_eos_mod.o eos_mod.o
	$(FXX) $(FFLAGS) -c $<

check_table.o: check_table.F90 spectral_eos_mod.o eos_mod.o
	$(FXX) $(FFLAGS) -c $<

MODS = precision_mod.o spectral_hub_mod.o lapack_interfaces_mod.o brent_mod.o \
       ad_mod.o para_panel.o eos_mod.o potekhin_fit.o spectral_eos_mod.o

$(PROG): $(MODS) spectral_eos.o
	$(FXX) $(FFLAGS) -o $@ $^ $(LIBS)

$(CHECK): $(MODS) check_table.o
	$(FXX) $(FFLAGS) -o $@ $^ $(LIBS)

# clean rule
.PHONY: clean
clean:
	$(RM) $(PROG) $(CHECK) *.o *.mod
