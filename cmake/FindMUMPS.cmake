# FindMUMPS.cmake — creates imported target MUMPS::MUMPS
# Looks for headers and core libs: dmumps, mumps_common, pord.
# Optionally links parmetis/metis/scotch/ptscotch and ScaLAPACK/BLAS/LAPACK if present.

include(FindPackageHandleStandardArgs)

set(_MUMPS_HINTS
  "$ENV{MUMPS_DIR}"
  "$ENV{CONDA_PREFIX}"
  "/opt/homebrew"
  "/usr/local"
  "/usr"
)

# Headers
find_path(MUMPS_INCLUDE_DIR
  NAMES dmumps_c.h mumps_c_types.h
  HINTS ${_MUMPS_HINTS}
  PATH_SUFFIXES include)

# Core libraries
find_library(MUMPS_DMUMPS_LIBRARY
  NAMES dmumps libdmumps
  HINTS ${_MUMPS_HINTS}
  PATH_SUFFIXES lib)

find_library(MUMPS_COMMON_LIBRARY
  NAMES mumps_common libmumps_common
  HINTS ${_MUMPS_HINTS}
  PATH_SUFFIXES lib)

find_library(MUMPS_PORD_LIBRARY
  NAMES pord libpord
  HINTS ${_MUMPS_HINTS}
  PATH_SUFFIXES lib)

# Optional graph partitioners
find_library(MUMPS_PARMETIS_LIBRARY NAMES parmetis HINTS ${_MUMPS_HINTS} PATH_SUFFIXES lib)
find_library(MUMPS_METIS_LIBRARY    NAMES metis    HINTS ${_MUMPS_HINTS} PATH_SUFFIXES lib)
find_library(MUMPS_PTSCOTCH_LIBRARY NAMES ptscotch HINTS ${_MUMPS_HINTS} PATH_SUFFIXES lib)
find_library(MUMPS_SCOTCH_LIBRARY   NAMES scotch   HINTS ${_MUMPS_HINTS} PATH_SUFFIXES lib)

# Optional ScaLAPACK
find_library(SCALAPACK_LIBRARY
  NAMES scalapack scalapack-openmpi scalapack_mpich
  HINTS ${_MUMPS_HINTS}
  PATH_SUFFIXES lib)

# Optional BLAS/LAPACK (use imported targets if available)
find_package(BLAS   QUIET)
find_package(LAPACK QUIET)

# Handle result
find_package_handle_standard_args(MUMPS
  REQUIRED_VARS MUMPS_INCLUDE_DIR MUMPS_DMUMPS_LIBRARY MUMPS_COMMON_LIBRARY MUMPS_PORD_LIBRARY
  FAIL_MESSAGE "MUMPS not found. Set MUMPS_DIR or CMAKE_PREFIX_PATH to your install (e.g. \$CONDA_PREFIX).")

# Imported target
if (MUMPS_FOUND AND NOT TARGET MUMPS::MUMPS)
  add_library(MUMPS::MUMPS INTERFACE IMPORTED)
  target_include_directories(MUMPS::MUMPS INTERFACE "${MUMPS_INCLUDE_DIR}")

  set(_MUMPS_LIBS
    ${MUMPS_DMUMPS_LIBRARY}
    ${MUMPS_COMMON_LIBRARY}
    ${MUMPS_PORD_LIBRARY}
  )

  if (MUMPS_PARMETIS_LIBRARY)
    list(APPEND _MUMPS_LIBS ${MUMPS_PARMETIS_LIBRARY})
  endif()
  if (MUMPS_METIS_LIBRARY)
    list(APPEND _MUMPS_LIBS ${MUMPS_METIS_LIBRARY})
  endif()
  if (MUMPS_PTSCOTCH_LIBRARY)
    list(APPEND _MUMPS_LIBS ${MUMPS_PTSCOTCH_LIBRARY})
  endif()
  if (MUMPS_SCOTCH_LIBRARY)
    list(APPEND _MUMPS_LIBS ${MUMPS_SCOTCH_LIBRARY})
  endif()
  if (SCALAPACK_LIBRARY)
    list(APPEND _MUMPS_LIBS ${SCALAPACK_LIBRARY})
  endif()

  if (TARGET BLAS::BLAS)
    list(APPEND _MUMPS_LIBS BLAS::BLAS)
  endif()
  if (TARGET LAPACK::LAPACK)
    list(APPEND _MUMPS_LIBS LAPACK::LAPACK)
  endif()

  target_link_libraries(MUMPS::MUMPS INTERFACE ${_MUMPS_LIBS})
endif()

