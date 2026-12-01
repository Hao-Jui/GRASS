# program file name
PROG = a.out
# compiler
FXX = gfortran
#FXX = ifort
# comiler option
FFLAGS= -O3 -fopenmp -g -cpp #--warn-all
#FFLAGS = -warn nousage -m64 -xHOST -O3 -ip -prec-div -pg
# suffix rule
.SUFFIXES: .f90 .c .o .mod
# source file
SRC = make_gamma_tab.f90

OBJS = $(SRC:%.f90=%.o)

# existing GRASS modules for the table constructor write_eos_table (eos_mod)
SRCDIR = ../../src
GRASS_MODS = precision_mod.o brent_mod.o ad_mod.o para_panel.o eos_mod.o

.PHONY: all
all: $(PROG)

# 1st rule
$(PROG): $(GRASS_MODS) $(OBJS)
	$(FXX) $(FFLAGS) -o $(PROG) $(GRASS_MODS) $(OBJS)

$(OBJS): eos_mod.o

%.o: %.f90
	$(FXX) -c -o $@ $< $(FFLAGS)

%.mod: %.f90 %.o
	@test -f $@ || $(FXX) -c -o $(@:.mod=.o) $< $(FFLAGS)

# existing GRASS modules, compiled unmodified
precision_mod.o: $(SRCDIR)/core/precision_mod.f90
	$(FXX) $(FFLAGS) -c $<

brent_mod.o: $(SRCDIR)/tool/brent_mod.f90 precision_mod.o
	$(FXX) $(FFLAGS) -c $<

ad_mod.o: $(SRCDIR)/tool/ad_mod.f90 precision_mod.o
	$(FXX) $(FFLAGS) -c $<

# eos_mod needs para_mod. Use the tracked CI panel so the builder builds in a fresh checkout.
para_panel.o: ../../tests/CI/para_panel.f90 precision_mod.o
	$(FXX) $(FFLAGS) -c $<

eos_mod.o: $(SRCDIR)/core/eos_mod.f90 para_panel.o ad_mod.o brent_mod.o
	$(FXX) $(FFLAGS) -c $<

# clean rule
.PHONY: clean

clean:
	$(RM) $(OBJS) $(GRASS_MODS) fort* *.mod

# Module Dependence

