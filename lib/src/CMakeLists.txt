add_library(sph_lib STATIC sph.cpp sph_physics.cpp sph_init.cpp sph_writer.cpp)

target_include_directories(sph_lib PUBLIC ${CMAKE_SOURCE_DIR}/lib/include)