# Template CIME cmake macros file for FATES standalone tests.
# Copy this file to ~/.cime/gnu_HOSTNAME.cmake, replacing HOSTNAME with
# your machine's hostname (run: hostname -s).
# Then replace all PLACEHOLDER_* values with the correct paths for your machine.
# See docs/cime_setup.md for instructions.

# Use /usr/bin/nc-config and /usr/bin/nf-config (not nc-config) to find these paths,
# to avoid picking up a conda environment's NetCDF instead of the system-installed one.
set(NETCDF_C_PATH "PLACEHOLDER_NETCDF_C_PATH")
set(NETCDF_FORTRAN_PATH "PLACEHOLDER_NETCDF_F_PATH")

string(APPEND LDFLAGS " PLACEHOLDER_NETCDF_LDFLAGS")

# pFUnit: set PFUNIT_PATH in your shell environment before building.
# See docs/cime_setup.md for instructions on building pFUnit.
if (MPILIB STREQUAL mpi-serial AND NOT compile_threaded)
  set(PFUNIT_PATH "$ENV{PFUNIT_PATH}")
endif()

set(SFC "PLACEHOLDER_GFORTRAN_PATH")
set(SCC "PLACEHOLDER_GCC_PATH")
set(SCXX "PLACEHOLDER_GPP_PATH")
set(MPIFC "PLACEHOLDER_MPIF90_PATH")
set(MPICC "PLACEHOLDER_MPICC_PATH")
set(MPICXX "PLACEHOLDER_MPICXX_PATH")
