add_executable(BenchmarkSPH sph_benchmarks.cpp)
target_include_directories(BenchmarkSPH PUBLIC ${CMAKE_SOURCE_DIR}/lib/include)
target_link_libraries(BenchmarkSPH PUBLIC sph_lib)
