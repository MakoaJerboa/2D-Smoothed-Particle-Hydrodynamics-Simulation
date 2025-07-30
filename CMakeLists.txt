cmake_minimum_required(VERSION 3.16)
project(sph VERSION 0.0.0)

set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin)

# Set C++ standard to C++17
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# You can set this flag to `-g -Wall` when developing to enable debugging
set(CMAKE_CXX_FLAGS "-O3 -Wall")

# Find OpenMP and MPI
find_package(OpenMP REQUIRED)
find_package(MPI REQUIRED)
find_package(Catch2 3 REQUIRED)

# Set include directory and add source directory
include_directories(${CMAKE_SOURCE_DIR}/lib/src)
add_subdirectory(lib)
add_subdirectory(app)
add_subdirectory(test)
add_subdirectory(benchmark)

target_link_libraries(sph_lib PUBLIC OpenMP::OpenMP_CXX)
