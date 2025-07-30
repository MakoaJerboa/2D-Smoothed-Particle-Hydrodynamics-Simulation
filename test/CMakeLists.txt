add_executable(sph_tests sph_tests.cpp)
target_link_libraries(sph_tests PUBLIC sph_lib Catch2 Catch2::Catch2WithMain)
