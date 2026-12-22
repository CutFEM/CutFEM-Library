# set(CMAKE_CXX_STANDARD 20)
# set(CMAKE_CXX_STANDARD_REQUIRED ON)

# if(USE_OMP)
# set(CMAKE_CXX_FLAGS  "${CMAKE_CXX_FLAGS} ${LDFLAGS} -L/opt/homebrew/opt/libomp/lib/ -fopenmp -std=c++2a -fPIC -O3")
# else()
# set(CMAKE_CXX_FLAGS  "${CMAKE_CXX_FLAGS} ${LDFLAGS}   -std=c++2a -fPIC -O3")
# endif()


# # if(USE_MPI)
# #   find_package(MPI REQUIRED)
# #   include_directories(${MPI_CXX_INCLUDE_DIR})
# #   set(CMAKE_CXX_COMPILER ${MPI_CXX_COMPILER})
# # endif()

# if (USE_MPI)
#   find_package(MPI REQUIRED COMPONENTS CXX)
#   add_compile_definitions(CUTFEM_USE_MPI)
# endif()

# if (USE_OMP)
#   find_package(OpenMP REQUIRED)
# endif()

# find_package(Boost REQUIRED)
# include_directories(${Boost_INCLUDE_DIRS})


# add_subdirectory(parallel)
# list(APPEND CUTFEM_LIBS parallel)
# add_subdirectory(common)
# list(APPEND CUTFEM_LIBS common)
# add_subdirectory(FESpace)
# list(APPEND CUTFEM_LIBS FESpace)
# add_subdirectory(solver)
# list(APPEND CUTFEM_LIBS solver)
# add_subdirectory(problem)
# list(APPEND CUTFEM_LIBS problem)


# add_library(cutfem INTERFACE)
# target_link_libraries(cutfem INTERFACE
#   parallel
#   common
#   FESpace
#   solver
#   problem
#   ${Boost_LIBRARIES}
#   $<$<BOOL:${USE_MPI}>:MPI::MPI_CXX>
#   $<$<BOOL:${USE_OMP}>:OpenMP::OpenMP_CXX>
# )

# if(${CUTFEM_BUILD_EXAMPLE})
# add_subdirectory(example/)
# endif()


# Language / standard
set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Packages
if (USE_MPI)
  find_package(MPI REQUIRED COMPONENTS CXX)
  add_compile_definitions(CUTFEM_USE_MPI)
endif()

if (USE_OMP)
  find_package(OpenMP REQUIRED)
endif()


# Optional MUMPS
if (USE_MUMPS)
  list(APPEND CMAKE_MODULE_PATH "${CMAKE_SOURCE_DIR}/cmake")
  find_package(MUMPS REQUIRED)   # provides MUMPS::MUMPS
  add_compile_definitions(CUTFEM_USE_MUMPS)
endif()

# Optional LAPACKE (required for Algoim's bernstein eigenvalue routines)
if (USE_LAPACK)
  list(APPEND CMAKE_MODULE_PATH "${CMAKE_SOURCE_DIR}/cmake")
  find_package(LAPACKE REQUIRED)   # provides LAPACKE::LAPACKE
  add_compile_definitions(CUTFEM_USE_LAPACKE)
endif()

# Subdirectories (each on its own line)
add_subdirectory(parallel)
list(APPEND CUTFEM_LIBS parallel)

add_subdirectory(common)
list(APPEND CUTFEM_LIBS common)

add_subdirectory(FESpace)
list(APPEND CUTFEM_LIBS FESpace)

add_subdirectory(solver)
list(APPEND CUTFEM_LIBS solver)

add_subdirectory(problem)
list(APPEND CUTFEM_LIBS problem)

# Interface umbrella target
add_library(cutfem INTERFACE)

target_compile_features(cutfem INTERFACE cxx_std_20)

target_link_libraries(cutfem INTERFACE
  ${CUTFEM_LIBS}
  $<$<BOOL:${USE_MPI}>:MPI::MPI_CXX>
  $<$<BOOL:${USE_OMP}>:OpenMP::OpenMP_CXX>
  $<$<BOOL:${USE_MUMPS}>:MUMPS::MUMPS>
  $<$<BOOL:${USE_LAPACK}>:LAPACKE::LAPACKE>
)

if (CUTFEM_BUILD_EXAMPLE)
  add_subdirectory(example)
endif()
