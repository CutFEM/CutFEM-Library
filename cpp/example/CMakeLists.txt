
find_package(PYTHON)

message(${CMAKE_SOURCE_DIR})

function(add_example FULL_NAME)
    get_filename_component(EXE_NAME ${FULL_NAME} NAME_WLE )
    add_executable(${EXE_NAME} ${FULL_NAME})
    target_link_libraries(${EXE_NAME} PRIVATE   cutfem  ${PYTHON_LIBRARIES})
    target_include_directories(${EXE_NAME} PRIVATE ${CMAKE_CURRENT_BINARY_DIR}
                                                    ${CMAKE_SOURCE_DIR}
                                                    ${PYTHON_INCLUDES})
endfunction()


add_example(hyberbolic_conservation_law/DG_CutFEM_ex_1.cpp)
add_example(hyberbolic_conservation_law/DG_CutFEM_ex_2.cpp)

add_example(hyberbolic_conservation_law/limiter_smooth_solution.cpp)
add_example(hyberbolic_conservation_law/limiter_accuracy_conservation_test.cpp)
add_example(hyberbolic_conservation_law/limiter_non_smooth_initial_data.cpp)


add_example(darcy_fictitious/DF_example1.cpp)


add_example(darcy_interface/DI_example1.cpp)
add_example(darcy_interface/DI_example1_3D.cpp)
add_example(darcy_interface/DI_example2.cpp)


add_example(convection_diffusion/bulk.cpp)
add_example(convection_diffusion/coupled.cpp)
add_example(convection_diffusion/merging.cpp)


# Maxwell experiments (see data/maxwell/README.md at the repository root). Gmsh is optional for `eigenvalues` (it only generates the
# fitted-ball meshes that are not supplied in meshes/maxwell at the repository root) and required by the source-problem drivers.
add_example(maxwell/eigenvalues.cpp)
find_path(GMSH_INCLUDE_DIR NAMES gmsh.h)
find_library(GMSH_LIBRARY NAMES gmsh)
set(MAXWELL_TARGETS eigenvalues)
if(GMSH_INCLUDE_DIR AND GMSH_LIBRARY)
    add_example(maxwell/wave_source.cpp)
    add_example(maxwell/kikuchi_source.cpp)
    add_example(maxwell/3field_source.cpp)
    list(APPEND MAXWELL_TARGETS wave_source kikuchi_source 3field_source)
else()
    message(STATUS "Gmsh not found: eigenvalues cannot generate missing fitted-ball meshes, and the Maxwell source-problem examples are not built")
endif()
foreach(target ${MAXWELL_TARGETS})
    target_include_directories(${target} PRIVATE ${CMAKE_SOURCE_DIR}/cpp)   # for #include "cutfem.hpp"
    if(GMSH_INCLUDE_DIR AND GMSH_LIBRARY)
        target_compile_definitions(${target} PRIVATE CUTFEM_HAS_GMSH)
        target_include_directories(${target} PRIVATE ${GMSH_INCLUDE_DIR})
        target_link_libraries(${target} PRIVATE ${GMSH_LIBRARY})
    endif()
endforeach()

# if(PYTHON_FOUND)
# add_example(stokes/fictitious_problem/stokes_fictitious_example1.cpp)
# add_example(stokes/fictitious_problem/stokes_fictitious_vorticity_example1.cpp)
# add_example(stokes/interface_problem/stokesRT_static_drop.cpp)
# add_example(stokes/interface_problem/stokesRT_dynamic_drop.cpp)
# endif()

                                                                                



