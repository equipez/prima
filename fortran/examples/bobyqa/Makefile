# This Makefile illustrates how to use the modern-Fortran version of Powell's solvers. We intend to
# try as many compilers as possible.
#
# Coded by Zaikun Zhang (www.zhangzk.net).
#
# Started: July 2020
#
# Last Modified: February 13, 2026
#
# N.B.:
# The .F90 and .f90 files will be compiled in the enumeration order of the .o files. The order
# matters, because the compilation of each .o file depends on the .o files (and the corresponding
# .mod files) preceding it.


.PHONY: test clean

# All the tests
test:
	$(MAKE) dtest
	$(MAKE) ftest
	$(MAKE) gtest
	$(MAKE) itest
	$(MAKE) mtest
	$(MAKE) ntest
	$(MAKE) vtest
	$(MAKE) xtest
	$(MAKE) rtest

# Variables
SOLVER := $(shell basename $(CURDIR))
# Define the Fortran standard to follow. We aim to make the code compatible with F2008 and above.
# Make sure that your compiler supports the selected standard.
FS ?= 18  # Set FS if it does not have a value.
FSTD := 20$(FS)
# Default options for all the compilers.
FFLAGS := -O -g
# Common directories.
COMMON := ../../common
# Headers.
HEADERS := $(COMMON)/*.h
# Solver source files.
SOLVER_SRC := ../../$(SOLVER)
# Overridable selection for the program to compile.
EXAMPLE_NUM ?= 1
EXAMPLE_SRC := $(SOLVER)_example_$(EXAMPLE_NUM).f90

# Include the common Makefile defining the compilers and their options.
include ../Makefile.common

# Skip vtest with nvfortran up to and including major version 26.
ifneq ($(filter vtest,$(MAKECMDGOALS)),)
SKIPPED_VERSION := $(shell $(VFORT) --version 2>&1 | \
    awk '$$1 == "nvfortran" && $$2 ~ /^[0-9]/ && int($$2) <= 26 {print $$2; exit}')
ifneq ($(SKIPPED_VERSION),)
.PHONY: vtest
vtest:
	@echo "Skipping vtest because nvfortran $(SKIPPED_VERSION) may miscompile the implied" \
	    "do-loop calling XINBD in bobyqb.f90, leading to a segmentation fault. See" \
		"\n\nhttps://forums.developer.nvidia.com/t/nvfortran-26-11-uses-the-previous-index-value-in-an-array-constructor-with-an-implied-do\n"
endif
endif

####################################################################################################
# Compile the binary needed for a compiler-specific test
%test: $(EXAMPLE_SRC) \
	consts.o infos.o debug.o huge.o inf.o infnan.o memory.o string.o linalg.o powalg.o univar.o ratio.o \
	redrho.o history.o checkexit.o fprint.o message.o preproc.o pintrf.o evaluate.o shiftbase.o \
	xinbd.o update.o initialize.o rescue.o trustregion.o geometry.o bobyqb.o bobyqa.o
	$(FC) $(FFLAGS) -o $@ $(EXAMPLE_SRC) *.o
	./$@
	@$(MAKE) clean

# Compile the Fortran code providing common modules
%.o: $(COMMON)/%.*90 $(HEADERS)
	$(FC) $(FFLAGS) -c -o $@ $<

# Compile the Fortran code providing solver-specific modules
%.o: $(SOLVER_SRC)/%.f90 $(HEADERS)
	$(FC) $(FFLAGS) -c -o $@ $<

####################################################################################################
# Cleaning up.
clean:
	@rm -f *.o *.mod *.dbg *.cmdx *.cmod *.ilm *.stb
	@rm -f *test
