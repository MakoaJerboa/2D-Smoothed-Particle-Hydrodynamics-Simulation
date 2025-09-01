#include <omp.h>
#include <iostream>
#include <string>
#include <vector>
#include <stdexcept>
#include <cstdlib>
#include <cmath>

#include "sph.hpp"
#include "sph_init.hpp"
#include "sph_physics.hpp"

using sph::real;
using sph::Particles;
using sph::CellGrid;
using sph::ExternalAccelFn;

/// Show help message
static void print_help(const char* exe) {
  std::cout
    << "Usage: " << exe << " [options]\n\n"
    << "  -h, --help                               Show help message and exit\n"
    << "  -c, --case <#>                           Case to simulate: 1=Dam Break 2=Sloshing\n"
    << "  -t, --time <t>                           Simulation time (seconds)\n"
    << "  -i, --interval <dt_out>                  Output interval (seconds). Defaults to 0 (only initial and final are shown)\n"
    << "  -a, --artificial-visc <artificial_visc>  Artificial viscosity coefficient. Defaults to 0.01\n"
    << "  -d, --dx <dx>                            Initial particle spacing. Defaults to 0.01\n"
    << "  -o, --out <dir>                          Output directory. Defaults to case subfolder\n"
    << "  --ascii                                  Write ASCII instead of VTK. Defaults to VTK\n"
    << "\n"
    << "  Sloshing options\n"
    << "  -A, --amp <A>             Sloshing amplitude A. Defaults to 0.05\n"
    << "  -f, --freq <f>            Sloshing frequency f in Hz. Defaults to 0.75\n"
    << std::endl;
}

/// Read the next float argument from the command line
static float read_next_float(int& i, int argc, char** argv, const char* flag) {
  if (i + 1 >= argc) {
    throw std::invalid_argument(std::string("Missing value for ") + flag);
  }
  ++i;
  return std::stof(argv[i]);
}

/// Read the next string argument from the command line
static std::string read_next_string(int& i, int argc, char** argv, const char* flag) {
  if (i + 1 >= argc) {
    throw std::invalid_argument(std::string("Missing value for ") + flag);
  }
  ++i;
  return std::string(argv[i]);
}

int main(int argc, char** argv) try {
  // Default simulation values
  int   whichCase        = 1;       // 1 for Dam Break, 2 for Sloshing
  bool  write_ascii      = false;   // default to VTK output
  real  t_end            = -0.0f;   // t is required so if 0 simulation won't run
  real  output_interval  = 0.0f;    // default to only initial & final
  float artificial_visc  = 0.01f;   // default artificial viscosity coefficient
  float dx               = 0.01f;   // default particle spacing
  std::string outdir;               // default depends on case

  // Default sloshing values
  float A = 0.05f;
  float f = 0.75f;

  // Parse arguments
  for (int i = 1; i < argc; ++i) {
    std::string arg = argv[i];
    if (arg == "-h" || arg == "--help") {
      print_help(argv[0]);
      return 0;
    } else if (arg == "-c" || arg == "--case") {
      whichCase = static_cast<int>(read_next_float(i, argc, argv, arg.c_str()));
      if (whichCase != 1 && whichCase != 2)
        throw std::invalid_argument("Case must be 1 or 2.");
    } else if (arg == "-t" || arg == "--time") {
      t_end = read_next_float(i, argc, argv, arg.c_str());
      if (t_end <= 0.0f) throw std::invalid_argument("Total time must be positive.");
    } else if (arg == "-i" || arg == "--interval") {
      output_interval = read_next_float(i, argc, argv, arg.c_str());
      if (output_interval < 0.0f) throw std::invalid_argument("Output interval must be >= 0.");
    } else if (arg == "-a" || arg == "--artificial-visc") {
      artificial_visc = read_next_float(i, argc, argv, arg.c_str());
      if (artificial_visc < 0.0f) throw std::invalid_argument("Artificial viscosity coefficient must be >= 0.");
    } else if (arg == "-d" || arg == "--dx") {
      dx = read_next_float(i, argc, argv, arg.c_str());
      if (dx <= 0.0f) throw std::invalid_argument("dx must be positive.");
    } else if (arg == "-o" || arg == "--out") {
      outdir = read_next_string(i, argc, argv, arg.c_str());
    } else if (arg == "--ascii") {
      write_ascii = true;
    } else if (arg == "-A" || arg == "--amp") {
      A = read_next_float(i, argc, argv, arg.c_str());
      if (A < 0.0f) throw std::invalid_argument("Amplitude A must be >= 0.");
    } else if (arg == "-f" || arg == "--freq") {
      f = read_next_float(i, argc, argv, arg.c_str());
      if (f <= 0.0f) throw std::invalid_argument("Frequency f must be > 0.");
    } else {
      throw std::invalid_argument("Unknown argument: " + arg);
    }
  }

  if (t_end <= 0.0f) {
    std::cerr << "Error: please specify time (-t or --time).\n\n";
    print_help(argv[0]);
    return 1;
  }

  // Set up cases
  real box_xmin, box_xmax, box_ymin, box_ymax;
  real init_xmin, init_xmax, init_ymin, init_ymax;

  // Set case and appropriate values
  if (whichCase == 1) {
    // Dam Break
    box_xmin=0.0f; box_xmax=1.0f; box_ymin=0.0f; box_ymax=1.0f;
    init_xmin=0.0f; init_xmax=0.3f; init_ymin=0.0f; init_ymax=0.5f;
    if (outdir.empty()) outdir = "Results/DamBreak/";
  } else {
    // Sloshing
    box_xmin=0.0f; box_xmax=1.0f; box_ymin=0.0f; box_ymax=1.2f;
    init_xmin=0.0f; init_xmax=1.0f; init_ymin=0.0f; init_ymax=0.6f;
    if (outdir.empty()) outdir = "Results/Sloshing/";
  }

  // Calculate fluid height
  const float fluid_height = static_cast<float>(init_ymax - init_ymin);

  // Calculate and set constants (h, c0, P0, etc.) using dx and the fluid height.
  ::SPHConstants C(dx, fluid_height, artificial_visc);

  // Initialise particles on a uniform grid in the initial fluid rectangle
  Particles P;
  sph::initialise_uniform(P, init_xmin, init_xmax, init_ymin, init_ymax, dx, C);

  // Cell grid should use bounds of box
  CellGrid G(box_xmin, box_xmax, box_ymin, box_ymax, C.h);

  // Set external acceleration depending on case
  ExternalAccelFn aext = nullptr;

  // Only needed for sloshing
  if (whichCase == 2) {
    const float omega = 2.0f * pi * f;
    const float w2    = omega * omega;
    aext = [A, omega, w2](real t) -> sph::Vec2 {
      const float ax = -A * w2 * std::sin(omega * t);
      return sph::Vec2{ ax, 0.0f };
    };
  }

  // Run the simulation
  sph::run_simulation(P, G, C, /*t_end=*/t_end,
                          /*output_interval=*/output_interval,
                          /*output_dir=*/outdir,
                          /*extra_accel=*/aext,
                          /*write_ascii=*/write_ascii);
  return 0;

}
  catch (const std::exception& e) {
  std::cerr << "Error: " << e.what() << "\n";
  return 1;
}
