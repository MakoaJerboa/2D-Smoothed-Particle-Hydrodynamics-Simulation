// Header-only output functions for writing VTK or ASCII files of SPH data.

#pragma once
#include <cstddef>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>

// #define USE_VTK_OUTPUT // Allows you to use a pre-processor #ifdef USE_VTK_OUTPUT to control the type of output in your code

inline void ensure_dir_exists(const std::string &dir) {
  std::filesystem::create_directories(dir);
}

template <typename X, typename Y, typename VX, typename VY, typename RHO,
          typename PRES>
void writeVTK(const std::string &output_dir, int step, X x_view, Y y_view,
              VX vx_view, VY vy_view, RHO rho_view, PRES pres_view,
              std::size_t N) {
  ensure_dir_exists(output_dir);
  std::ostringstream filename;
  filename << output_dir << "particles" << std::setw(4) << std::setfill('0')
           << step << ".vtk";
  std::ofstream file(filename.str());
  file << "# vtk DataFile Version 3.0\n";
  file << "SPH particle data\n";
  file << "ASCII\n";
  file << "DATASET UNSTRUCTURED_GRID\n";
  file << "POINTS " << N << " float\n";
  for (std::size_t i = 0; i < N; ++i)
    file << x_view(i) << " " << y_view(i) << " 0.0\n";
  file << "\nCELLS " << N << " " << 2 * N << "\n";
  for (std::size_t i = 0; i < N; ++i)
    file << "1 " << i << "\n";
  file << "\nCELL_TYPES " << N << "\n";
  for (std::size_t i = 0; i < N; ++i)
    file << "1\n";
  file << "\nPOINT_DATA " << N << "\n";
  file << "SCALARS rho float 1\nLOOKUP_TABLE default\n";
  for (std::size_t i = 0; i < N; ++i)
    file << rho_view(i) << "\n";
  file << "SCALARS pressure float 1\nLOOKUP_TABLE default\n";
  for (std::size_t i = 0; i < N; ++i)
    file << pres_view(i) << "\n";
  file << "VECTORS velocity float\n";
  for (std::size_t i = 0; i < N; ++i)
    file << vx_view(i) << " " << vy_view(i) << " 0.0\n";
}

template <typename X, typename Y, typename VX, typename VY, typename RHO,
          typename PRES>
void writeASCII(const std::string &output_dir, int step, X x_view, Y y_view,
                VX vx_view, VY vy_view, RHO rho_view, PRES pres_view,
                std::size_t N) {
  ensure_dir_exists(output_dir);
  std::ostringstream filename;
  filename << output_dir << "particles" << std::setw(4) << std::setfill('0')
           << step << ".dat";
  std::ofstream file(filename.str());
  file << "# x y vx vy rho pressure\n";
  for (std::size_t i = 0; i < N; ++i) {
    file << x_view(i) << " " << y_view(i) << " " << vx_view(i) << " "
         << vy_view(i) << " " << rho_view(i) << " " << pres_view(i) << " "
         << "\n";
  }
}
