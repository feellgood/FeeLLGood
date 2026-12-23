PROJECT (feellgood CXX)
message(STATUS " *** unit test cmaking *** ")
find_package(Boost CONFIG COMPONENTS unit_test_framework REQUIRED)
find_package(OpenMP REQUIRED)
find_package(Eigen3 5.0 QUIET NO_MODULE)
if(NOT Eigen3_FOUND)
    find_package(Eigen3 3.4 REQUIRED NO_MODULE)
endif()

find_library(GMSH_LIB gmsh)
if(NOT GMSH_LIB)
    message(STATUS "Could not find libgmsh")
    set(GMSH_TARGET "GMSH::GMSH")
endif()

find_path(GMSH_INC gmsh.h)
if(NOT GMSH_INC)
  message(FATAL_ERROR "Could not find gmsh.h")
endif()

include_directories (${CMAKE_SOURCE_DIR}/src ${Boost_INCLUDE_DIRS} ${GMSH_INC})

set( BOOST_TEST_LOG_LEVEL "all" )

add_definitions ( -DBOOST_TEST_DYN_LINK )
#add_compile_options( -fsanitize=leak )
#add_link_options( -fsanitize=leak )

add_executable (test_ut_solver ut_solver.cpp)

add_executable (test_ut_algebra_bicg ut_algebra_bicg.cpp)

add_executable (test_ut_algebra ut_algebra.cpp)

add_executable (test_ut_OMP_solver ut_OMP_solver.cpp)

add_executable(test_ut_dukTapeParser ../src/expression_parser.cpp ut_dukTapeParser.cpp)

add_executable (test_ut_node ut_node.cpp)

add_executable (test_ut_absorbing_ends ut_absorbing_ends.cpp)

add_executable (test_ut_index ut_index.cpp)

add_executable (test_ut_octree_height ut_octree_height.cpp)

SET(SOURCES ut_legendre.cpp)
add_executable (test_ut_legendre ${SOURCES})

add_executable (test_ut_fmm ut_fmm.cpp)

SET(SOURCES ../src/triangle.cpp ../src/tetra.cpp ut_element.cpp)
add_executable (test_ut_element ${SOURCES})

SET(SOURCES ../src/triangle.cpp ut_triangle.cpp)
add_executable (test_ut_triangle ${SOURCES})

SET(SOURCES ../src/triangle.cpp ut_tri_charges.cpp)
add_executable (test_ut_tri_charges ${SOURCES})

SET(SOURCES ../src/tetra.cpp ut_tetra.cpp)
add_executable (test_ut_tetra ${SOURCES})

SET(SOURCES ../src/tetra.cpp ut_tet_spinAccumulation.cpp)
add_executable(test_ut_tet_spinAccumulation ${SOURCES})

SET(SOURCES ../src/tetra.cpp ut_thiele.cpp)
add_executable (test_ut_thiele ${SOURCES})

SET(SOURCES ../src/tetra.cpp ut_tet_lumping.cpp)
add_executable (test_ut_tet_lumping ${SOURCES})

SET(SOURCES ../src/tetra.cpp ut_DMI.cpp)
add_executable (test_ut_DMI ${SOURCES})

SET(SOURCES ../src/tetra.cpp ut_tet_charges.cpp)
add_executable (test_ut_tet_charges ${SOURCES})

SET(SOURCES ../src/tetra.cpp ut_energy.cpp ../src/triangle.cpp)
add_executable (test_ut_energy ${SOURCES})

SET(SOURCES ../src/tetra.cpp ut_anisotropy.cpp)
add_executable (test_ut_anisotropy ${SOURCES})

add_executable (test_ut_tiny ut_tiny.cpp)

set(SOURCES ../src/tetra.cpp ut_time_int.cpp)
add_executable (test_ut_time_int ${SOURCES})

add_executable (test_ut_log-stats ut_log-stats.cpp)

set_source_files_properties(
    ${CMAKE_BINARY_DIR}/src/default-settings.o
    PROPERTIES GENERATED TRUE)
set(SOURCES ../src/tags.cpp ../src/triangle.cpp ../src/tetra.cpp ../src/expression_parser.cpp ../src/settings.cpp
    ../src/read.cpp  ../src/chronometer.cpp ${CMAKE_BINARY_DIR}/src/default-settings.o ../src/mesh.cpp ut_readMesh.cpp)
add_executable(test_ut_readMesh ${SOURCES})

target_link_libraries(test_ut_solver
    ${Boost_FILESYSTEM_LIBRARY}
    ${Boost_SYSTEM_LIBRARY}
    ${Boost_UNIT_TEST_FRAMEWORK_LIBRARY}
    Eigen3::Eigen
    )

target_link_libraries(test_ut_legendre
    ${Boost_FILESYSTEM_LIBRARY}
    ${Boost_SYSTEM_LIBRARY}
    ${Boost_UNIT_TEST_FRAMEWORK_LIBRARY}
    OpenMP::OpenMP_CXX
    )

target_link_libraries(test_ut_fmm
    ${Boost_UNIT_TEST_FRAMEWORK_LIBRARY}
    OpenMP::OpenMP_CXX
    )

target_link_libraries(test_ut_element
    ${Boost_FILESYSTEM_LIBRARY}
    ${Boost_SYSTEM_LIBRARY}
    ${Boost_UNIT_TEST_FRAMEWORK_LIBRARY}
    OpenMP::OpenMP_CXX
    )

target_link_libraries(test_ut_tetra
    ${Boost_FILESYSTEM_LIBRARY}
    ${Boost_SYSTEM_LIBRARY}
    ${Boost_UNIT_TEST_FRAMEWORK_LIBRARY}
    OpenMP::OpenMP_CXX
    )

target_link_libraries(test_ut_tet_spinAccumulation
    ${Boost_FILESYSTEM_LIBRARY}
    ${Boost_SYSTEM_LIBRARY}
    ${Boost_UNIT_TEST_FRAMEWORK_LIBRARY}
    OpenMP::OpenMP_CXX
    )

target_link_libraries(test_ut_thiele
    ${Boost_FILESYSTEM_LIBRARY}
    ${Boost_SYSTEM_LIBRARY}
    ${Boost_UNIT_TEST_FRAMEWORK_LIBRARY}
    OpenMP::OpenMP_CXX
    )

target_link_libraries(test_ut_anisotropy
    ${Boost_FILESYSTEM_LIBRARY}
    ${Boost_SYSTEM_LIBRARY}
    ${Boost_UNIT_TEST_FRAMEWORK_LIBRARY}
    OpenMP::OpenMP_CXX
    )

target_link_libraries(test_ut_tet_lumping
    ${Boost_FILESYSTEM_LIBRARY}
    ${Boost_SYSTEM_LIBRARY}
    ${Boost_UNIT_TEST_FRAMEWORK_LIBRARY}
    OpenMP::OpenMP_CXX
    )

target_link_libraries(test_ut_DMI
    ${Boost_FILESYSTEM_LIBRARY}
    ${Boost_SYSTEM_LIBRARY}
    ${Boost_UNIT_TEST_FRAMEWORK_LIBRARY}
    OpenMP::OpenMP_CXX
    )

target_link_libraries(test_ut_tet_charges
    ${Boost_FILESYSTEM_LIBRARY}
    ${Boost_SYSTEM_LIBRARY}
    ${Boost_UNIT_TEST_FRAMEWORK_LIBRARY}
    OpenMP::OpenMP_CXX
    )

target_link_libraries(test_ut_energy
    ${Boost_FILESYSTEM_LIBRARY}
    ${Boost_SYSTEM_LIBRARY}
    ${Boost_UNIT_TEST_FRAMEWORK_LIBRARY}
    OpenMP::OpenMP_CXX
    )

if (MKL_FOUND)
    #target_compile_options(test_ut_solver PUBLIC -fsanitize=leak )
    #target_link_options(test_ut_solver PUBLIC -fsanitize=leak )
    target_link_libraries(test_ut_solver PkgConfig::MKL)

    #target_compile_options(test_ut_element PUBLIC -fsanitize=leak )
    #target_link_options(test_ut_element PUBLIC -fsanitize=leak ) # -> SEGFAULT
    target_link_libraries(test_ut_element PkgConfig::MKL)

    #target_compile_options(test_ut_tetra PUBLIC -fsanitize=leak )
    #target_link_options(test_ut_tetra PUBLIC -fsanitize=leak )
    target_link_libraries(test_ut_tetra PkgConfig::MKL)

    target_link_libraries(test_ut_tet_spinAccumulation PkgConfig::MKL)

    target_link_libraries(test_ut_tet_lumping PkgConfig::MKL)

    target_link_libraries(test_ut_DMI PkgConfig::MKL)

    target_link_libraries(test_ut_tet_charges PkgConfig::MKL)

    target_link_libraries(test_ut_energy PkgConfig::MKL)

    target_link_libraries(test_ut_anisotropy PkgConfig::MKL)
endif()

target_link_libraries(test_ut_algebra_bicg
  ${Boost_FILESYSTEM_LIBRARY}
  ${Boost_SYSTEM_LIBRARY}
  ${Boost_UNIT_TEST_FRAMEWORK_LIBRARY}
  OpenMP::OpenMP_CXX
  )

target_link_libraries(test_ut_algebra
        ${Boost_FILESYSTEM_LIBRARY}
        ${Boost_SYSTEM_LIBRARY}
        ${Boost_UNIT_TEST_FRAMEWORK_LIBRARY}
        OpenMP::OpenMP_CXX
        )

#target_compile_options(test_ut_OMP_solver PUBLIC -fsanitize=leak )
#target_link_options(test_ut_OMP_solver PUBLIC -fsanitize=leak )
target_link_libraries(test_ut_OMP_solver
  ${Boost_FILESYSTEM_LIBRARY}
  ${Boost_SYSTEM_LIBRARY}
  ${Boost_UNIT_TEST_FRAMEWORK_LIBRARY}
  Eigen3::Eigen
  OpenMP::OpenMP_CXX
  )

target_link_libraries(test_ut_dukTapeParser
  ${Boost_FILESYSTEM_LIBRARY}
  ${Boost_SYSTEM_LIBRARY}
  ${Boost_UNIT_TEST_FRAMEWORK_LIBRARY}
  duktape
  Eigen3::Eigen
  )

#target_compile_options(test_ut_node PUBLIC -fsanitize=leak )
#target_link_options(test_ut_node PUBLIC -fsanitize=leak ) # -> random SEGFAULT
target_link_libraries(test_ut_node
  ${Boost_FILESYSTEM_LIBRARY}
  ${Boost_SYSTEM_LIBRARY}
  ${Boost_UNIT_TEST_FRAMEWORK_LIBRARY}
  )

target_link_libraries(test_ut_absorbing_ends
  ${Boost_FILESYSTEM_LIBRARY}
  ${Boost_SYSTEM_LIBRARY}
  ${Boost_UNIT_TEST_FRAMEWORK_LIBRARY}
  Eigen3::Eigen
  )

target_compile_options(test_ut_index PUBLIC -Wno-deprecated-declarations )
# warning about deprecated code is silented here because it is the goal of one test in test_ut_index
# to check the replacement of a transform(...,bind2nd(...)) by a loop
# the deprecated code is found in the LLG solver of feellgood research version for LLG + spin accumulation (June 2025)
target_link_libraries(test_ut_index
  ${Boost_FILESYSTEM_LIBRARY}
  ${Boost_SYSTEM_LIBRARY}
  ${Boost_UNIT_TEST_FRAMEWORK_LIBRARY}
  )

target_link_libraries(test_ut_octree_height
  ${Boost_UNIT_TEST_FRAMEWORK_LIBRARY}
  Eigen3::Eigen
  )

#target_compile_options(test_ut_triangle PUBLIC -fsanitize=leak )
#target_link_options(test_ut_triangle PUBLIC -fsanitize=leak )
target_link_libraries(test_ut_triangle
  ${Boost_FILESYSTEM_LIBRARY}
  ${Boost_SYSTEM_LIBRARY}
  ${Boost_UNIT_TEST_FRAMEWORK_LIBRARY}
  OpenMP::OpenMP_CXX
  )

target_link_libraries(test_ut_tri_charges
  ${Boost_FILESYSTEM_LIBRARY}
  ${Boost_SYSTEM_LIBRARY}
  ${Boost_UNIT_TEST_FRAMEWORK_LIBRARY}
  OpenMP::OpenMP_CXX
  )

#target_compile_options(test_ut_tiny PUBLIC -fsanitize=leak )
#target_link_options(test_ut_tiny PUBLIC -fsanitize=leak )
target_link_libraries(test_ut_tiny
  ${Boost_FILESYSTEM_LIBRARY}
  ${Boost_SYSTEM_LIBRARY}
  ${Boost_UNIT_TEST_FRAMEWORK_LIBRARY}
  )

#target_compile_options(test_ut_time_int PUBLIC -fsanitize=leak )
#target_link_options(test_ut_time_int PUBLIC -fsanitize=leak )
target_link_libraries(test_ut_time_int
  ${Boost_FILESYSTEM_LIBRARY}
  ${Boost_SYSTEM_LIBRARY}
  ${Boost_UNIT_TEST_FRAMEWORK_LIBRARY}
  OpenMP::OpenMP_CXX
  )

#target_compile_options(test_ut_log-stats PUBLIC -fsanitize=leak )
#target_link_options(test_ut_log-stats PUBLIC -fsanitize=leak )
target_link_libraries(test_ut_log-stats
  ${Boost_UNIT_TEST_FRAMEWORK_LIBRARY}
  )

target_link_libraries(test_ut_readMesh
  ${Boost_UNIT_TEST_FRAMEWORK_LIBRARY}
  ${GMSH_LIB}
  yaml-cpp
  duktape
  OpenMP::OpenMP_CXX
  )

# setarch --addr-no-randomize ./test_ut_* to disable ASLR to avoid -fsanitize=leak to bug
add_test (NAME ut_solver COMMAND test_ut_solver)
add_test (NAME ut_algebra_bicg COMMAND test_ut_algebra_bicg)
add_test (NAME ut_OMP_solver COMMAND test_ut_OMP_solver)
add_test (NAME ut_algebra COMMAND test_ut_algebra)
add_test (NAME ut_dukTapeParser COMMAND test_ut_dukTapeParser)
add_test (NAME ut_node COMMAND test_ut_node)
add_test (NAME ut_absorbing_ends COMMAND test_ut_absorbing_ends)
add_test (NAME ut_index COMMAND test_ut_index)
add_test (NAME ut_octree_height COMMAND test_ut_octree_height)
add_test (NAME ut_legendre COMMAND test_ut_legendre)
add_test (NAME ut_fmm COMMAND test_ut_fmm)
add_test (NAME ut_element COMMAND test_ut_element)
add_test (NAME ut_triangle COMMAND test_ut_triangle)
add_test (NAME ut_tri_charges COMMAND test_ut_tri_charges)
add_test (NAME ut_tetra COMMAND test_ut_tetra)
add_test (NAME ut_tet_spinAccumulation COMMAND test_ut_tet_spinAccumulation)
add_test (NAME ut_thiele COMMAND test_ut_thiele)
add_test (NAME ut_tet_lumping COMMAND test_ut_tet_lumping)
add_test (NAME ut_DMI COMMAND test_ut_DMI)
add_test (NAME ut_tet_charges COMMAND test_ut_tet_charges)
add_test (NAME ut_energy COMMAND test_ut_energy)
add_test (NAME ut_anisotropy COMMAND test_ut_anisotropy)
add_test (NAME ut_tiny COMMAND test_ut_tiny)
add_test (NAME ut_time_int COMMAND test_ut_time_int)
add_test (NAME ut_log-stats COMMAND test_ut_log-stats)
add_test (NAME ut_readMesh COMMAND test_ut_readMesh)
