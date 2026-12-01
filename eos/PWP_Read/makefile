# Makefile

# program file name
PROG = a.out
#PROG = GPP
# compiler
#FXX = ifort
# compiler option
#FFLAGS = -warn nousage -m64 -xHOST -O3 -ip -prec-div -pg
#FFLAGS = -warn nousage -m64 -xHOST -O3 -ipo -prec-div -pg
#FFLAGS = -warn nousage -m64 -xHOST -O3 -ipo -prec-div
#FFLAGS = -cm -w -xHOST -O3 -ip -prec-div
#FFLAGS = -cm -w -O0 -ip
OMPFLAGS = -qopenmp #-qopenmp-report2

# for gfortran
FXX = gfortran
FFLAGS = -g -O3
OMPFLAGS = -fopenmp

# suffix rule
.SUFFIXES: .F90 .o

# source file
SRC = piecewisepoly.F90
#SRC = gpp.F90
#SRC = NS_GR.F90
OBJS = $(SRC:%.F90=%.o)

# existing GRASS modules for the table constructor write_eos_table (eos_mod)
SRCDIR = ../../src
GRASS_MODS = precision_mod.o brent_mod.o ad_mod.o para_panel.o eos_mod.o

.PHONY: all
all: $(PROG)

# 1st rule
$(PROG): $(GRASS_MODS) $(OBJS)
	$(FXX) $(FFLAGS) -o $(PROG) $(OMPFLAGS) $(GRASS_MODS) $(OBJS)

$(OBJS): eos_mod.o

.F90.o:
	$(FXX) $(FFLAGS) $(OMPFLAGS) -c $<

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
	$(RM) $(PROG) $(OBJS) $(GRASS_MODS) *.mod
