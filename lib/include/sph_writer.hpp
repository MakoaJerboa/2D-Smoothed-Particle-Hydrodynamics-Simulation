#pragma once
#include <string>
#include "sph.hpp"

// Forward declaration
struct SPHConstants;

namespace sph {

/// Write a VTK snapshot using the provided header.
void write_state_vtk(const Particles& P,
                     const ::SPHConstants& C,
                     const std::string& output_dir,
                     int step);

/// Write an ASCII snapshot using the provided header.
void write_state_ascii(const Particles& P,
                       const ::SPHConstants& C,
                       const std::string& output_dir,
                       int step);

}