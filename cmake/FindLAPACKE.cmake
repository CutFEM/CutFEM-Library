# FindLAPACKE.cmake  -> creates LAPACKE::LAPACKE
include(FindPackageHandleStandardArgs)

set(_HINTS "$ENV{CONDA_PREFIX}" "/opt/homebrew" "/usr/local" "/usr")

find_path(LAPACKE_INCLUDE_DIR lapacke.h
  HINTS ${_HINTS} PATH_SUFFIXES include)

find_library(LAPACKE_LIBRARY NAMES lapacke
  HINTS ${_HINTS} PATH_SUFFIXES lib)

find_package_handle_standard_args(LAPACKE
  REQUIRED_VARS LAPACKE_INCLUDE_DIR LAPACKE_LIBRARY)

if (LAPACKE_FOUND AND NOT TARGET LAPACKE::LAPACKE)
  add_library(LAPACKE::LAPACKE INTERFACE IMPORTED)
  target_include_directories(LAPACKE::LAPACKE INTERFACE "${LAPACKE_INCLUDE_DIR}")
  target_link_libraries(LAPACKE::LAPACKE INTERFACE "${LAPACKE_LIBRARY}")
endif()
