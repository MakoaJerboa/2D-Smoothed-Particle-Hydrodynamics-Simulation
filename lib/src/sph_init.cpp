#include "sph_init.hpp"
#include <cassert>
#include <cmath>

namespace sph {

  /**
   * @brief Calculate hydrostatic density at a given y position.
   * @param yi The y position to evaluate.
   * @param ymax The maximum y position.
   * @param C The SPH constants.
   * @return The calculated hydrostatic density.
   */
  static real hydrostatic_density(real yi, real ymax, const SPHConstants& C) {
    const real Pi   = SPHConstants::rho_0 * std::abs(SPHConstants::g) * (ymax - yi);
    const real expo = real(1.0f) / SPHConstants::gamma;
    return SPHConstants::rho_0 * std::pow((Pi / C.P0) + real(1.0f), expo);
  }

  /**
   * @brief Initialise particles in a uniform grid.
   * @param P The particle system to initialise.
   * @param xmin The minimum x position.
   * @param xmax The maximum x position.
   * @param ymin The minimum y position.
   * @param ymax The maximum y position.
   * @param dx The spacing between particles.
   */
  void initialise_uniform(Particles& P,
                          real xmin, real xmax,
                          real ymin, real ymax,
                          real dx,
                          const SPHConstants& C) {
    // Validate input parameters
    assert(dx > 0);
    assert(xmax >= xmin && ymax >= ymin);

    // Calculate width and height
    const real width  = xmax - xmin;
    const real height = ymax - ymin;

    // Calculate number of particles
    const std::size_t nx = static_cast<std::size_t>(std::floor(width  / dx)) + 1u;
    const std::size_t ny = static_cast<std::size_t>(std::floor(height / dx)) + 1u;
    const std::size_t N  = nx * ny;

    // Resize particle system
    P.resize(N);

    // Iterate through grid
    std::size_t k = 0;
    for (std::size_t j = 0; j < ny; ++j) {
      const real y = ymin + static_cast<real>(j) * dx;
      for (std::size_t i = 0; i < nx; ++i, ++k) {
        const real x = xmin + static_cast<real>(i) * dx;

        // Set particle positions
        P.x(k) = x;  P.y(k) = y;

        // Initial values should be zero
        P.vx(k) = 0.0f;  P.vy(k) = 0.0f;
        P.ax(k) = 0.0f;  P.ay(k) = 0.0f;
        P.rhoDot(k) = 0.0f;
        P.gradRho(k) = Vec2{0.0f, 0.0f};

        // Calculate hydrostatic density
        P.rho(k) = hydrostatic_density(y, ymax, C);
              }
          }
      }
}