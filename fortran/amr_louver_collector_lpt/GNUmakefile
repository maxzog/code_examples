# NGA location
NGA_HOME ?= ../..

# Compilation parameters
PRECISION = DOUBLE
USE_MPI   = TRUE
USE_FFTW  = TRUE
USE_HYPRE = TRUE
USE_LAPACK= FALSE
USE_AMREX = TRUE
USE_HDF5  = TRUE
PROFILE   = FALSE
DEBUG     = FALSE 
COMP      = gnu
EXEBASE   = nga 

# Directories that contain user-defined code
Udirs   := src

# Include user-defined sources
Upack   += $(foreach dir, $(Udirs), $(wildcard $(dir)/Make.package))
Ulocs   += $(foreach dir, $(Udirs), $(wildcard $(dir)))
include $(Upack)
INCLUDE_LOCATIONS += $(Ulocs)
VPATH_LOCATIONS   += $(Ulocs)

# NGA compilation definitions
include $(NGA_HOME)/tools/GNUMake/Make.defs

# Prevent <mpi.h> from declaring the legacy MPI C++ bindings (MPI::*).
# Without this, amrex_wrapper.cpp pulls them in via AMReX_ccse-mpi.H, which
# then requires linking apt's libmpi_cxx.so.40 at link time; at runtime that
# library silently binds against whichever libmpi.so.40 happens to win the
# RPATH race (here: spack's OpenMPI 5.0.9, which dropped the C++ bindings
# entirely), causing an undefined-symbol crash. Skipping the C++ bindings
# avoids the mismatch altogether, since they are never used by this code.
CXXFLAGS += -DOMPI_SKIP_MPICXX

# Include NGA base code
Bdirs   := amrbase amrsolvers amrlpt libraries core
Bpack   += $(foreach dir, $(Bdirs), $(NGA_HOME)/src/$(dir)/Make.package)
include $(Bpack)

# Inform user of Make.packages used
ifdef Ulocs
   $(info Taking user code from: $(Ulocs))
endif
$(info Taking base code from: $(Bdirs))

# Target definition
all: $(executable)
	@echo COMPILATION SUCCESSFUL

# NGA compilation rules
include $(NGA_HOME)/tools/GNUMake/Make.rules
