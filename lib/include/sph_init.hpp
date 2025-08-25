#pragma once
#include "sph.hpp"
#include "sph_physics.hpp"

namespace sph {

/**
 * @brief Initialise particles in a uniform grid.
 * @param P The Particles object to be initialised.
 * @param xmin Minimum x coordinate of the grid.
 * @param xmax Maximum x coordinate of the grid.
 * @param ymin Minimum y coordinate of the grid.
 * @param ymax Maximum y coordinate of the grid.
 * @param dx Particle spacing.
 * @param C The SPH constants object.
 */
void initialise_uniform(Particles& P,
                        real xmin, real xmax,
                        real ymin, real ymax,
                        real dx,
                        const SPHConstants& C);

}
