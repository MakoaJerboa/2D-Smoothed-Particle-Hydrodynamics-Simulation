add_executable(SerialSPH sph_simulator.cpp)
target_include_directories(SerialSPH PUBLIC ${CMAKE_SOURCE_DIR}/lib/include)
target_link_libraries(SerialSPH PUBLIC sph_lib) 

add_executable(EnsemberSPH sph_simulator_ensemble.cpp)
target_include_directories(EnsemberSPH PUBLIC ${CMAKE_SOURCE_DIR}/lib/include)
target_link_libraries(EnsemberSPH PUBLIC sph_lib MPI::MPI_CXX)