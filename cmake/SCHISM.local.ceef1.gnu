###W&M ceef1 cluster

set (SCHISM_EXE_BASENAME pschism_CEEF CACHE STRING "Base name (modules and file extension to be added of the executable. If you want a machine name, add it here")

#set(CMAKE_Fortran_COMPILER ifort CACHE PATH "Path to serial Fortran compiler")
set(CMAKE_Fortran_COMPILER $ENV{FC_S} CACHE PATH "Path to serial Fortran compiler")
set(CMAKE_C_COMPILER $ENV{CC_S} CACHE PATH "Path to serial C compiler")
set(CMAKE_CXX_COMPILER $ENV{CXX_S}  CACHE PATH "Path to serial C++ compiler")
set(CMAKE_Fortran_COMPILER $ENV{FC} CACHE PATH "Path to parallel Fortran compiler")
set(CMAKE_C_COMPILER $ENV{CC} CACHE PATH "Path to parallel C compiler")

# GNU Fortran optimization flags
set(CMAKE_Fortran_FLAGS_RELEASE "-O3 -mcmodel=medium -march=x86-64-v3 -finit-local-zero -ffree-line-length-none -fallow-argument-mismatch" CACHE STRING "Fortran flags" FORCE)

# GNU C optimization flags
set(CMAKE_C_FLAGS_RELEASE "-O1 -march=x86-64-v3" CACHE STRING "C flags" FORCE)
