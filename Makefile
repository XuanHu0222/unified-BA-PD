# ====== Config ======
FC      ?= gfortran
# FC means Fortran Compiler
# ?= means "if not defined, set to"
FFLAGS  ?= -O3 -fimplicit-none -w   # -w disables all warnings
# FFLAGS means Fortran Flags
# -O3 means optimization level 3
# -fimplicit-none means all variables must be explicitly declared
# -w means disable all warnings
AR      ?= ar
# AR means Archive (to create static libraries), 'ar' is the standard Unix archiver
ARFLAGS ?= rcs
# ARFLAGS means Archive Flags
# r means insert with replacement
# c means create the archive if it doesn't exist
# s means create an index

SRCDIR  := pd_src
INPUTDIR:= pd_input
BUILDDIR:= pd_build
OBJDIR  := $(BUILDDIR)/obj
MODDIR  := $(BUILDDIR)/mod
LIBDIR  := pd_lib
BINDIR  := pd_bin

LIBNAME := lib_pd_mods.a
LIBPATH := $(LIBDIR)/$(LIBNAME)

# ====== OpenMP detection ======
ifdef OMP
# ifdef OMP means "if OMP is defined and not empty"
# if you run "make OMP=-fopenmp" or "make OMP=-qopenmp" etc., OMPFLAGS will be set to that value
  OMPFLAGS := $(OMP)
else
  ifneq (,$(findstring gfortran,$(FC)))
# ifneq (,$(...)) means "if the result of ... is not empty"
    OMPFLAGS := -fopenmp
  else ifneq (,$(findstring ifort,$(FC)))
    OMPFLAGS := -qopenmp
  else ifneq (,$(findstring ifx,$(FC)))
    OMPFLAGS := -qopenmp
  else ifneq (,$(findstring nvfortran,$(FC)))
    OMPFLAGS := -mp
  else ifneq (,$(findstring pgfortran,$(FC)))
    OMPFLAGS := -mp
  else
    OMPFLAGS := -fopenmp
  endif
endif

FFLAGS  += $(OMPFLAGS)
LDFLAGS += $(OMPFLAGS)
# LDFLAGS means Linker Flags
# += means "append to the variable"

# ====== Modules ======
MODULE_SRCS := \
  module_const.f90 \
  module_math.f90 \
  module_dat.f90 \
  module_preprocess.f90 \
  module_output.f90 \
  module_int_halfstep.f90 \
  module_constitutive_law.f90 \
  module_model_CPD.f90 \
  module_model_BHPD.f90 \
  module_model_HPPD.f90 \
  module_model_BCPD.f90 \
  module_model_LMPD.f90 \
  module_model_NSPD.f90

MODULE_OBJS := $(patsubst %.f90,$(OBJDIR)/%.o,$(MODULE_SRCS))
# patsubst means "pattern substitution", it replaces %.f90 with $(OBJDIR)/%.o for each file in MODULE_SRCS
# % means "match any string"

# ====== Goals parsing ======
PROGRAM_GOAL := $(firstword $(MAKECMDGOALS))
MODEL_GOAL   := $(word 2,$(MAKECMDGOALS))
# firstword means "the first word of the command line arguments"
# word 2 means "the second word of the command line arguments"
# example: make pwh CPD
# MAKECMDGOALS will be "pwh CPD"
# PROGRAM_GOAL will be "pwh"
# MODEL_GOAL will be "CPD"

PROG  := $(shell printf '%s' '$(PROGRAM_GOAL)' | tr '[:upper:]' '[:lower:]')
# first we use printf to print PROGRAM_GOAL as string
# then we PIPE it to TR and translate upper case to lower case
# example of pipe: 
#   echo "PWH" | tr '[:upper:]' '[:lower:]' will output "pwh"
# tr is a command that translates characters
# [:upper:] means all upper case letters
MODEL := $(shell printf '%s' '$(MODEL_GOAL)'   | tr '[:lower:]' '[:upper:]')

VALID_PROGS  := pwh bar3d
VALID_MODELS := CPD BHPD HPPD BCPD LMPD NSPD

ifeq ($(filter help clean veryclean lib,$(PROGRAM_GOAL)),)
# if PROGRAM_GOAL is not one of help, clean, veryclean, lib
  ifneq ($(PROGRAM_GOAL),)
#   if PROGRAM_GOAL is not empty
    ifeq (,$(filter $(PROG),$(VALID_PROGS)))
      $(error Unknown PROGRAM '$(PROGRAM_GOAL)'. Use one of: $(VALID_PROGS). Example: make pwh CPD)
    endif
    ifeq ($(MODEL),)
#   if MODEL is empty
      $(error Missing MODEL. Example: make $(PROG) CPD)
    endif
    ifeq (,$(filter $(MODEL),$(VALID_MODELS)))
#     if MODEL is not in VALID_MODELS
      $(error Unknown MODEL '$(MODEL_GOAL)'. Use one of: $(VALID_MODELS))
    endif
  endif
endif

MAIN_SRC ?= $(SRCDIR)/main_$(PROG)_$(MODEL).f90
EXE      ?= $(BINDIR)/$(PROG)_$(MODEL)

# ====== Phony targets ======
.PHONY: all help clean veryclean lib \
        pwh bar3d \
        CPD BHPD HPPD BCPD LMPD NSPD

all: help

help:
	@echo ""
	@echo "=============================================="
	@echo "            BA-PD Build & Run Help"
	@echo "=============================================="
	@echo ""
	@echo "Usage:"
	@echo "  make <PROGRAM> <MODEL> [OMP=<flag>] [OMP_NUM_THREADS=N]"
	@echo ""
	@echo "Programs (case-insensitive):"
	@echo "  pwh        Build/Run the 'pwh' program"
	@echo "  bar3d      Build/Run the 'bar3d' program"
	@echo ""
	@echo "Models (case-insensitive):"
	@echo "  CPD, BHPD, HPPD, BCPD, LMPD, NSPD"
	@echo ""
	@echo "Examples:"
	@echo "  make pwh CPD                       # Build & run bin/pwh_CPD"
	@echo "  make bar3d nspd                    # Build & run bin/bar3d_NSPD"
	@echo "  make pwh CPD OMP=-fopenmp          # Override OpenMP compile flag"
	@echo "  OMP_NUM_THREADS=8 make pwh CPD     # Run with 8 threads"
	@echo ""
	@echo "Utility Targets:"
	@echo "  make help          # Show this help message"
	@echo "  make clean         # Remove object files & module files"
	@echo "  make veryclean     # Remove all build artifacts, bin/, and lib/"
	@echo "  make lib           # Build only the static library (no executable)"
	@echo ""
	@echo "Notes:"
	@echo "  - Input files are automatically copied from pd_input/"
	@echo "    pwh_*:   pwh_node.dat, pwh_elmt.dat"
	@echo "    bar3d_*: bar3D_node.dat, bar3D_elmt.dat"
	@echo "  - Program is case-insensitive for PROGRAM and MODEL."
	@echo "  - Defaults to 4 OpenMP threads if OMP_NUM_THREADS is not set."
	@echo ""


CPD BHPD HPPD BCPD LMPD NSPD:
	@true
# this is a dummy target to avoid errors when user runs "make pwh CPD" or "make bar3d NSPD"
# because CPD, BHPD, etc. are not real targets, just parameters
# @true means "do nothing and succeed"
# without this, make would try to find a file named CPD, BHPD, etc. and fail

# # Program targets
# pwh bar3d: $(EXE)
# # this means that both pwh and bar3d targets depend on $(EXE)
# # the prerequisite $(EXE) must be built before executing the commands below
# 	@echo "================================================="
# # @ means "do not print this command, only print its output"
# # example:
# #  echo "Hello" will print "echo Hello" and then "Hello"
# # @echo "Hello" will only print "Hello"
# 	@echo " Running $(EXE) with OpenMP threads = $${OMP_NUM_THREADS:-4}"
# 	@echo " Model: $(MODEL)"
# 	@if [ "$(PROG)" = "pwh" ]; then \
# 	    echo " Using data files: pwh_node.dat, pwh_elmt.dat"; \
# 	elif [ "$(PROG)" = "bar3d" ]; then \
# 	    echo " Using data files: bar3D_node.dat, bar3D_elmt.dat"; \
# 	fi
# 	@echo "================================================="
# 	@OMP_NUM_THREADS=$${OMP_NUM_THREADS:-4} ./$(EXE)
# Program targets
pwh bar3d: $(EXE)
	@echo "================================================="
	@echo " Running $(EXE) with OpenMP threads = $${OMP_NUM_THREADS:-4}"
	@echo " Model: $(MODEL)"
	@if [ "$(PROG)" = "pwh" ]; then \
	    echo " Using data files: $(INPUTDIR)/pwh_node.dat, $(INPUTDIR)/pwh_elmt.dat"; \
	elif [ "$(PROG)" = "bar3d" ]; then \
	    echo " Using data files: $(INPUTDIR)/bar3D_node.dat, $(INPUTDIR)/bar3D_elmt.dat"; \
	fi
	@echo "================================================="
	@if [ "$(PROG)" = "pwh" ]; then \
	    test -f "$(INPUTDIR)/pwh_node.dat"  || { echo "ERROR: Missing $(INPUTDIR)/pwh_node.dat";  exit 1; }; \
	    test -f "$(INPUTDIR)/pwh_elmt.dat"  || { echo "ERROR: Missing $(INPUTDIR)/pwh_elmt.dat";  exit 1; }; \
	    cp "$(INPUTDIR)/pwh_node.dat" . && cp "$(INPUTDIR)/pwh_elmt.dat" .; \
	elif [ "$(PROG)" = "bar3d" ]; then \
	    test -f "$(INPUTDIR)/bar3D_node.dat" || { echo "ERROR: Missing $(INPUTDIR)/bar3D_node.dat"; exit 1; }; \
	    test -f "$(INPUTDIR)/bar3D_elmt.dat" || { echo "ERROR: Missing $(INPUTDIR)/bar3D_elmt.dat"; exit 1; }; \
	    cp "$(INPUTDIR)/bar3D_node.dat" . && cp "$(INPUTDIR)/bar3D_elmt.dat" .; \
	fi
	@OMP_NUM_THREADS=$${OMP_NUM_THREADS:-4} ./$(EXE)
# to pass $ to the shell, we need to escape it as $$ in the Makefile
# ${OMP_NUM_THREADS:-4} follows ${VAR:-default}
# means "use the value of OMP_NUM_THREADS if set, otherwise use 4"
# Example of setting OMP_NUM_THREADS:
#  OMP_NUM_THREADS=8 make pwh CPD

# ====== Library build ======
lib: $(LIBPATH)

$(LIBPATH): $(MODULE_OBJS) | $(LIBDIR)
# : means "depends on", 
#       left of : -> the output file or phony target being built
#       right of : -> files or targets that must exist or be updated first
# | means "order-only prerequisite", 
#       item before | -> if they change, the target is rebuilt.
#       item after |  -> must exist before building, but don’t cause a rebuild 
#                        if their timestamp changes (common for directories).
	@$(AR) $(ARFLAGS) $@ $^
#   $@ means "the target file", in this case $(LIBPATH)
#   Example:
#    output.txt: input.txt
#       cp input.txt $@
#   $^ means "all prerequisites", in this case $(MODULE_OBJS)
#  Example:
#   prog: a.o b.o c.o
#       gcc $^ -o $@ 

# ====== Object rules ======
$(OBJDIR)/%.o: $(SRCDIR)/%.f90 | $(OBJDIR) $(MODDIR)
	@$(FC) $(FFLAGS) -c $< -J$(MODDIR) -I$(MODDIR) -o $@
# $< means "the first prerequisite", in this case $(SRCDIR)/%.f90
# -c means compile only, do not link
# -J$(MODDIR) means put module files (.mod) in $(MODDIR)
# -I$(MODDIR) means look for module files in $(MODDIR)

# ====== Link chosen main with the library ======
$(EXE): $(MAIN_SRC) $(LIBPATH) | $(BINDIR)
	@$(FC) $(FFLAGS) -I$(MODDIR) $< $(LIBPATH) $(LDFLAGS) -o $@

# ====== Dirs ======
$(OBJDIR) $(MODDIR) $(LIBDIR) $(BINDIR):
	@mkdir -p $@

# ====== Cleaning ======
clean:
	@echo "Cleaning objects and module files..."
	@rm -rf $(OBJDIR) $(MODDIR)
	@echo "Done."

veryclean: clean
	@echo "Removing binaries and library..."
	@rm -rf $(BINDIR) $(LIBDIR)
	@echo "Done."
