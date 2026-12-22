## Dependencies
# Let the parent pass USE_MPI / USE_OMP as options. Require CXX wrapper if used.
if (USE_MPI)
  find_package(MPI REQUIRED COMPONENTS CXX)
endif()

if (USE_OMP)
  find_package(OpenMP REQUIRED)
endif()

set(PARALLEL_SOURCES
  cfmpi.cpp
)

## Build
add_library(parallel SHARED ${PARALLEL_SOURCES})
add_library(parallel::parallel ALIAS parallel)

# If you have local headers in this folder
target_include_directories(parallel
  PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}
)

# Link what this target actually uses
target_link_libraries(parallel
  PUBLIC
    $<$<BOOL:${USE_MPI}>:MPI::MPI_CXX>
    $<$<BOOL:${USE_OMP}>:OpenMP::OpenMP_CXX>
)

# Propagate your compile defs if you gate MPI code with them
target_compile_definitions(parallel
  PUBLIC
    $<$<BOOL:${USE_MPI}>:CUTFEM_USE_MPI>
)
