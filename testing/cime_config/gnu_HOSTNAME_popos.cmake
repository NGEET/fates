# CIME cmake macros for FATES standalone tests on Pop!_OS or other
# Ubuntu/Debian-based Linux systems with apt-installed libraries.
#
# To use:
# 1. Copy to ~/.cime/gnu_HOSTNAME.cmake, replacing HOSTNAME with your
#    machine's hostname (run: hostname -s)
# 2. No further changes needed unless your library paths differ from the
#    apt defaults below.

set(NETCDF_C_PATH "/usr")
set(NETCDF_FORTRAN_PATH "/usr")

string(APPEND LDFLAGS " -lnetcdff -lnetcdf -L/usr/lib/x86_64-linux-gnu -llapack -lblas")

# pFUnit: set PFUNIT_PATH in your shell environment before building.
# See docs/cime_setup.md for instructions on building pFUnit.
if (MPILIB STREQUAL mpi-serial AND NOT compile_threaded)
  set(PFUNIT_PATH "$ENV{PFUNIT_PATH}")
endif()

set(SFC "/usr/bin/gfortran")
set(SCC "/usr/bin/gcc")
set(SCXX "/usr/bin/g++")
set(MPIFC "/usr/bin/mpif90")
set(MPICC "/usr/bin/mpicc")
set(MPICXX "/usr/bin/mpic++")
