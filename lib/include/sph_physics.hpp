#pragma once

#include <cmath>

constexpr float pi = 3.14159265358979323846;

// Struct to hold all SPH constants that depend on particle spacing (dp)
struct SPHConstants
{
  static constexpr float rho_0 = 1000.0f; // Reference density for water
  static constexpr float gamma = 7.0f;    // Adiabatic constant
  static constexpr float g = -9.81f;      // Gravitational acceleration
  static constexpr float cfl = 0.1f;      // Courant–Friedrichs–Lewy (CFL) number

  float h;          // Smoothing length
  float c0;         // Speed of sound
  float P0;         // Reference pressure
  float alpha_dw;   // Kernel gradient normalization constant
  float mass;       // Particle mass
  float artificial_visc; // Artificial viscosity coefficient
  float damping;    // Wall bounce-back damping
  SPHConstants(float dp, float fluid_height, float artificial_visc_ = 0.1f,
               float damping_ = -0.95)
      : h(1.5f * dp), c0(20.0f * std::sqrt(2.0f * std::abs(g) * fluid_height)),
        P0(rho_0 * c0 * c0 / gamma), alpha_dw(7.0f / (4.0f * pi * h * h * h)),
        mass(rho_0 * dp * dp), artificial_visc(artificial_visc_), damping(damping_) {}
};

namespace sph_physics
{

  // Gradient of (2D) Wendland kernel. Returns the normalised coefficient that needs
  // to be multiplied by (dx, dy) to get the kernel derivative components (dw_x, dw_y).
  float wendlandGrad(float r, float h, float alpha_dw);

  // Equation of state
  float equationOfState(float rho, float P0, float rho_0, float gamma);

  // Calculate density gradient contribution
  float calculateDensityGradient(float dvx_ij, float dvy_ij, float dwx_ij,
                                 float dwy_ij, float mass);

  // Calculate pressure force contribution
  void calculatePressureAcceleration(float pres_i, float pres_j, float rho_i,
                                     float rho_j, float dwx_ij, float dwy_ij, float mass,
                                     float &ax_ij, float &ay_ij);

  // Calculate artificial viscosity contribution
  void calculateArtificialViscosity(float dvx_ij, float dvy_ij, float dx,
                                    float dy, float rho_i, float rho_j, float r2,
                                    float dwx_ij, float dwy_ij, float mass,
                                    float h, float c0, float artificial_visc,
                                    float &ax_ij, float &ay_ij);

} // namespace sph_physics
