cmake_minimum_required(VERSION 3.9)
project(x2camf)

# Put the compiled files in the x2camf directory
#set(CMAKE_LIBRARY_OUTPUT_DIRECTORY ${CMAKE_SOURCE_DIR}/x2camf)

#find_package (Eigen3 3.3 REQUIRED NO_MODULE)
find_package(OpenMP)
set(SHARED_SRC
  src/dhf_sph_ca.cpp
  src/dhf_sph_pcc.cpp
  src/dhf_sph.cpp
  src/general.cpp
  src/int_sph_basic.cpp
  src/int_sph_gauge.cpp
  src/int_sph_gaunt.cpp
  src/int_sph.cpp
)

#set(CMAKE_CXX_FLAGS "-fPIC")

# The submodules are not checked out in a linked worktree: allow pointing at existing copies.
set(PYBIND11_DIR "${CMAKE_SOURCE_DIR}/pybind11" CACHE PATH "pybind11 source directory")
set(EIGEN_DIR "${CMAKE_SOURCE_DIR}/eigen" CACHE PATH "Eigen source directory")
add_subdirectory(${PYBIND11_DIR} pybind11)
include_directories(include)
include_directories(${EIGEN_DIR})
#link_libraries(Eigen3::Eigen)
link_libraries(OpenMP::OpenMP_CXX)

add_library(shared_objects OBJECT ${SHARED_SRC})

pybind11_add_module(libx2camf ${SHARED_SRC} executables/pyx2camf.cpp)
# Link the C++ runtime statically and write no compiler RPATH: a shared libstdc++ of the
# build compiler, loaded before numpy, hides the newer one numpy needs (GLIBCXX not found).
target_link_options(libx2camf PRIVATE -static-libstdc++ -static-libgcc)
set_target_properties(libx2camf PROPERTIES SKIP_BUILD_RPATH TRUE)
# add_executable(amf_pyscf $<TARGET_OBJECTS:shared_objects> executables/pyscf_interface.cpp)

# 
add_executable(xray      $<TARGET_OBJECTS:shared_objects> executables/xrayCorrection.cpp)
#add_executable(basisGenerator      $<TARGET_OBJECTS:shared_objects> executables/basisGenerator.cpp)
#add_executable(main      $<TARGET_OBJECTS:shared_objects> executables/main.cpp)
#add_executable(test      $<TARGET_OBJECTS:shared_objects> executables/test.cpp)

# 
#enable_language (Fortran)
#include(FortranCInterface)
#FortranCInterface_VERIFY(CXX)
#add_executable(xx2camf      $<TARGET_OBJECTS:shared_objects> src/finterface.f90 executables/cfour_interface.cpp)

#install(TARGETS amf_pyscf main test)
