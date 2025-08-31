#include "sph_physics.hpp"

namespace sph_physics
{

  // Gradient of Wendland kernel (returns a vector)
  float wendlandGrad(float r, float h, float alpha_dw)
  {
    float q = r / h;
    float fac = 1.0f - 0.5f * q;
    return alpha_dw * (-5.0f * q * std::pow(fac, 3));
  }

  float equationOfState(float rho, float P0, float rho_0, float gamma)
  {
    return P0 * (std::pow(rho / rho_0, gamma) - 1.0f);
  }

  // Calculate density gradient contribution
  float calculateDensityGradient(float dvx_ij, float dvy_ij, float dwx_ij, float dwy_ij, float mass)
  {
    return mass * (dvx_ij * dwx_ij + dvy_ij * dwy_ij);
  }

  // Calculate pressure force contribution
  void calculatePressureAcceleration(float pres_i, float pres_j, float rho_i, float rho_j,
                                     float dwx_ij, float dwy_ij, float mass,
                                     float &ax_ij, float &ay_ij)
  {
    float pres_grad = mass * (pres_i / (rho_i * rho_i) + pres_j / (rho_j * rho_j));
    ax_ij = -pres_grad * dwx_ij;
    ay_ij = -pres_grad * dwy_ij;
  }

  // Calculate artificial viscosity contribution
  void calculateArtificialViscosity(float dvx_ij, float dvy_ij, float dx, float dy,
                                    float rho_i, float rho_j, float r2,
                                    float dwx_ij, float dwy_ij, float mass,
                                    float h, float c0, float artificial_visc,
                                    float &ax_ij, float &ay_ij)
  {
    float dvdotr = dvx_ij * dx + dvy_ij * dy;

    if (dvdotr >= 0.0f)
    {
      ax_ij = 0.0f;
      ay_ij = 0.0f;
      return;
    }

    float mu_ij = dvdotr / (r2 + 0.01f * h * h);
    float rho_bar = 0.5f * (rho_i + rho_j);
    float pi_ij = mass * (-artificial_visc * h * c0 * mu_ij / rho_bar);

    ax_ij = -pi_ij * dwx_ij;
    ay_ij = -pi_ij * dwy_ij;
  }

} // namespace sph_physics
