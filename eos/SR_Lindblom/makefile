# Makefile

# program file names
PROG = spectral_eos
CHECK = check_table
# compiler
FXX = gfortran
FFLAGS = -g -O3

# existing GRASS modules, compiled unmodified
SRCDIR = ../../src
.SUFFIXES: .F90 .f90 .o

.PHONY: all
all: $(PROG) $(CHECK)

precision_mod.o: $(SRCDIR)/core/precision_mod.f90
	$(FXX) $(FFLAGS) -c $<

spectral_hub_mod.o: $(SRCDIR)/tool/spectral_hub_mod.f90 precision_mod.o
	$(FXX) $(FFLAGS) -c $<

spectral_eos_mod.o: spectral_eos_mod.F90 spectral_hub_mod.o
	$(FXX) $(FFLAGS) -c $<

spectral_eos.o: spectral_eos.F90 spectral_eos_mod.o
	$(FXX) $(FFLAGS) -c $<

check_table.o: check_table.F90 spectral_eos_mod.o
	$(FXX) $(FFLAGS) -c $<

MODS = precision_mod.o spectral_hub_mod.o spectral_eos_mod.o

$(PROG): $(MODS) spectral_eos.o
	$(FXX) $(FFLAGS) -o $@ $^

$(CHECK): $(MODS) check_table.o
	$(FXX) $(FFLAGS) -o $@ $^

# clean rule
.PHONY: clean
clean:
	$(RM) $(PROG) $(CHECK) *.o *.mod
