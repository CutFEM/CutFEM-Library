# cpp/solver/CMakeLists.txt

# ---- Options come from parent: USE_MPI, USE_OMP, USE_MUMPS, USE_LAPACK, USE_UMFPACK

# ---- Dependencies
if (USE_MPI)
  find_package(MPI REQUIRED COMPONENTS CXX)
endif()

if (USE_OMP)
  find_package(OpenMP REQUIRED)
endif()

if (USE_MUMPS)
  # Uses your cmake/FindMUMPS.cmake -> MUMPS::MUMPS
  find_package(MUMPS REQUIRED)
endif()


# ---- UMFPACK (SuiteSparse) from micromamba
if (USE_UMFPACK)
  message(STATUS "Configuring UMFPACK support")

  # FindBLAS prefers OpenBLAS when it is installed; select another BLAS with -DBLA_VENDOR=<vendor>
  find_package(BLAS   REQUIRED)
  find_package(LAPACK REQUIRED)

  # Headers
  find_path(UMFPACK_INCLUDE_DIR
    NAMES umfpack.h
    HINTS $ENV{CONDA_PREFIX} ${CMAKE_PREFIX_PATH}
    PATH_SUFFIXES include include/suitesparse)

  # Libraries
  find_library(UMFPACK_LIBRARY        NAMES umfpack        HINTS $ENV{CONDA_PREFIX} PATH_SUFFIXES lib)
  find_library(AMD_LIBRARY            NAMES amd            HINTS $ENV{CONDA_PREFIX} PATH_SUFFIXES lib)
  find_library(COLAMD_LIBRARY         NAMES colamd         HINTS $ENV{CONDA_PREFIX} PATH_SUFFIXES lib)
  find_library(SUITESPARSECONFIG_LIBRARY
               NAMES suitesparseconfig SuiteSparse_config
               HINTS $ENV{CONDA_PREFIX} PATH_SUFFIXES lib)

  message(STATUS "UMFPACK_INCLUDE_DIR = ${UMFPACK_INCLUDE_DIR}")
  message(STATUS "UMFPACK_LIBRARY     = ${UMFPACK_LIBRARY}")
  message(STATUS "AMD_LIBRARY         = ${AMD_LIBRARY}")
  message(STATUS "COLAMD_LIBRARY      = ${COLAMD_LIBRARY}")
  message(STATUS "SS_CONFIG_LIBRARY   = ${SUITESPARSECONFIG_LIBRARY}")
  message(STATUS "BLAS_LIBRARIES      = ${BLAS_LIBRARIES}")
  message(STATUS "LAPACK_LIBRARIES    = ${LAPACK_LIBRARIES}")

  if (UMFPACK_INCLUDE_DIR AND UMFPACK_LIBRARY AND AMD_LIBRARY AND COLAMD_LIBRARY AND SUITESPARSECONFIG_LIBRARY)
    add_library(UMFPACK::UMFPACK INTERFACE IMPORTED)
    set_target_properties(UMFPACK::UMFPACK PROPERTIES
      INTERFACE_INCLUDE_DIRECTORIES "${UMFPACK_INCLUDE_DIR}"
      INTERFACE_LINK_LIBRARIES
        "${UMFPACK_LIBRARY};${AMD_LIBRARY};${COLAMD_LIBRARY};${SUITESPARSECONFIG_LIBRARY};${BLAS_LIBRARIES};${LAPACK_LIBRARIES}"
    )
    message(STATUS "Found UMFPACK in ${UMFPACK_INCLUDE_DIR}")
  else()
    message(FATAL_ERROR "UMFPACK or dependencies not found. Ensure suitesparse/openblas are in the env.")
  endif()
endif() # USE_UMFPACK






# BLAS/LAPACK (+ LAPACKE header/lib because your code includes lapacke.h)
set(_BLAS_LINK "" )
set(_LAPACK_LINK "" )

if (USE_LAPACK)
  find_package(BLAS   REQUIRED)
  find_package(LAPACK REQUIRED)
  # Prefer imported targets when available
  if (TARGET BLAS::BLAS)
    set(_BLAS_LINK BLAS::BLAS)
  else()
    set(_BLAS_LINK ${BLAS_LIBRARIES})
  endif()
  if (TARGET LAPACK::LAPACK)
    set(_LAPACK_LINK LAPACK::LAPACK)
  else()
    set(_LAPACK_LINK ${LAPACK_LIBRARIES})
  endif()

  # LAPACKE (needs cmake/FindLAPACKE.cmake that creates LAPACKE::LAPACKE)
  find_package(LAPACKE REQUIRED)
endif()

# (Optional) UMFPACK support if you use it elsewhere
if (USE_UMFPACK)
  find_package(UMFPACK)
endif()

# ---- Sources
set(SOLVER_SOURCES
  ${CMAKE_CURRENT_SOURCE_DIR}/solver.cpp
)
if (USE_MUMPS AND USE_MPI)
  list(APPEND SOLVER_SOURCES ${CMAKE_CURRENT_SOURCE_DIR}/solverMumpsMPI.cpp)
elseif (USE_MUMPS)
  list(APPEND SOLVER_SOURCES ${CMAKE_CURRENT_SOURCE_DIR}/solverMumps.cpp)
endif()

add_library(solver SHARED ${SOLVER_SOURCES})

target_include_directories(solver PRIVATE
  ${CMAKE_CURRENT_SOURCE_DIR}
  ${CMAKE_CURRENT_BINARY_DIR}
  ${PROJECT_BINARY_DIR}
)

# ---- Link the libs this target actually uses
target_link_libraries(solver PRIVATE
  common::common
  parallel::parallel
  $<$<BOOL:${USE_MPI}>:MPI::MPI_CXX>
  $<$<BOOL:${USE_OMP}>:OpenMP::OpenMP_CXX>
  $<$<BOOL:${USE_MUMPS}>:MUMPS::MUMPS>
  $<$<BOOL:${USE_UMFPACK}>:UMFPACK::UMFPACK>
)


# Propagate feature flags used in your code
target_compile_definitions(solver PUBLIC
  $<$<BOOL:${USE_MPI}>:CUTFEM_USE_MPI>
  $<$<BOOL:${USE_MUMPS}>:CUTFEM_USE_MUMPS>
)

