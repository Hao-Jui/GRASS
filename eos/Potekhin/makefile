# Makefile

# program file name
PROG = a.out

# for gfortran
FXX = gfortran
FFLAGS = -g -O3
ifeq ($(shell uname -s),Darwin)
  LIBS ?= -framework Accelerate
else
  LIBS ?= -llapack -lblas
endif

# suffix rule
.SUFFIXES: .F90 .o

# source files: the fit module (also compiled by eos/SR_Lindblom) and the builder
SRC = potekhin_fit.F90 potekhin.F90
OBJS = $(SRC:%.F90=%.o)

# existing GRASS modules: the table constructor write_eos_table (eos_mod) and Gauss-Legendre nodes (spectral_hub_mod)
SRCDIR = ../../src
GRASS_MODS = precision_mod.o brent_mod.o ad_mod.o para_panel.o eos_mod.o lapack_interfaces_mod.o spectral_hub_mod.o

.PHONY: all
all: $(PROG)

# 1st rule
$(PROG): $(GRASS_MODS) $(OBJS)
	$(FXX) $(FFLAGS) -o $(PROG) $(GRASS_MODS) $(OBJS) $(LIBS)

$(OBJS): eos_mod.o spectral_hub_mod.o
potekhin.o: potekhin_fit.o

.F90.o:
	$(FXX) $(FFLAGS) -c $<

# existing GRASS modules, compiled unmodified
precision_mod.o: $(SRCDIR)/core/precision_mod.f90
	$(FXX) $(FFLAGS) -c $<

brent_mod.o: $(SRCDIR)/tool/brent_mod.f90 precision_mod.o
	$(FXX) $(FFLAGS) -c $<

ad_mod.o: $(SRCDIR)/tool/ad_mod.f90 precision_mod.o
	$(FXX) $(FFLAGS) -c $<

lapack_interfaces_mod.o: $(SRCDIR)/tool/lapack_interfaces_mod.f90 precision_mod.o
	$(FXX) $(FFLAGS) -c $<

spectral_hub_mod.o: $(SRCDIR)/tool/spectral_hub_mod.f90 lapack_interfaces_mod.o
	$(FXX) $(FFLAGS) -c $<

# eos_mod needs para_mod. Use the tracked CI panel so the builder builds in a fresh checkout.
para_panel.o: ../../tests/CI/para_panel.f90 precision_mod.o
	$(FXX) $(FFLAGS) -c $<

eos_mod.o: $(SRCDIR)/core/eos_mod.f90 para_panel.o ad_mod.o brent_mod.o
	$(FXX) $(FFLAGS) -c $<

# clean rule
.PHONY: clean
clean:
	$(RM) $(PROG) $(OBJS) $(GRASS_MODS) *.mod
