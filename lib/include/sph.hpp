#pragma once

#include "write_output.hpp"
#include "sph_physics.hpp"
#include <vector>
#include <cstddef>
#include <cstdint>

namespace sph {

// Forward declaration
class Particles;  

// For now floats wil be used to reduce computational cost however assigning them this way will make switching to doubles easier if needed.
using real  = float;

// Same thing here. size_t should do the job but just in case.
using index = std::size_t;

/// 2D vector for 2D fields such as acceleration and density gradients.
struct Vec2 {
  real x{0.0f}, y{0.0f};
};

/// Cell grid for 2D simulations.
struct CellGrid {
  real xmin, xmax, ymin, ymax, h;
  std::size_t nx, ny, nc;

  // Constructor
  CellGrid(real xmin_, real xmax_, real ymin_, real ymax_, real h_);

  // Store cell indices
  std::size_t index(std::size_t cx, std::size_t cy) const;
  std::size_t cellIndexOfXY(real x, real y) const;
};

/// External acceleration function
using ExternalAccelFn = std::function<Vec2(real t)>;

/// Compute CFL time step
real compute_cfl_dt(const Particles& P, const ::SPHConstants& C);

/// Run simulation using 2nd order Runge Kutta
void run_simulation_RK2(Particles& P,
                        const CellGrid& G,
                        const ::SPHConstants& C,
                        real t_end,
                        real output_interval,
                        const std::string& output_dir,
                        ExternalAccelFn extra_accel = nullptr,
                        bool write_ascii = false);

/// Reflect a particle's position and velocity across a boundary
void reflect_axis(real& p, real& v, real min, real max, real dbc_abs);

/// Apply bounce back boundary conditions
void apply_bounce_back(Particles& P,
                      real xmin, real xmax,
                      real ymin, real ymax,
                      const ::SPHConstants& C);

// Compute SPH interactions for all particles.
void compute_interactions(Particles& P,
                        const CellGrid& G,
                        const std::vector<std::size_t>& Lc,
                        const ::SPHConstants& C,
                        real t,
                        ExternalAccelFn extra_accel = nullptr);

// Return mapping of cell rearrangement and Lc
struct CellOrdering {
  std::vector<std::size_t> Lc;
  std::vector<index>       new_to_old;
};

// Calculate Lc and generate new_to_old mapping.
CellOrdering create_cell_ordering(const Particles& P, const CellGrid& G);

// Reorder particles by cell and return Lc.
std::vector<std::size_t> sort_particles_by_cell(Particles& P, const CellGrid& G);

/// Store particle data (positions, velocities, density, etc.).
class Particles {
public:
  explicit Particles(index n = 0, bool with_ids = true);

  // Manage particles
  void  resize(index n);         // Change number of particles
  void  reserve(index n);        // Reserve space for particles
  index size() const noexcept;   // Get current number of particles
  bool  hasIDs() const noexcept; // Check if IDs are being used

  // Access individual particle attributes.
  real& x(index i);        const real& x(index i) const;
  real& y(index i);        const real& y(index i) const;
  real& vx(index i);       const real& vx(index i) const;
  real& vy(index i);       const real& vy(index i) const;
  real& ax(index i);       const real& ax(index i) const;
  real& ay(index i);       const real& ay(index i) const;
  real& rho(index i);      const real& rho(index i) const;
  real& rhoDot(index i);   const real& rhoDot(index i) const;
  Vec2& gradRho(index i);  const Vec2& gradRho(index i) const;
  std::uint32_t id(index i) const;

  // Access all particle attributes (read only).
  const std::vector<real>& xs() const noexcept;
  const std::vector<real>& ys() const noexcept;
  const std::vector<real>& vxs() const noexcept;
  const std::vector<real>& vys() const noexcept;
  const std::vector<real>& axs() const noexcept;
  const std::vector<real>& ays() const noexcept;
  const std::vector<real>& rhos() const noexcept;
  const std::vector<real>& rhoDots() const noexcept;
  const std::vector<Vec2>& gradRhos() const noexcept;
  const std::vector<std::uint32_t>& ids() const noexcept;

  // Reorder particles
  void reorder(const std::vector<index>& new_to_old);

private:
  bool m_withIDs{true};              // Whether particle IDs are used
  std::vector<real> m_x, m_y;        // Position
  std::vector<real> m_vx, m_vy;      // Velocity
  std::vector<real> m_ax, m_ay;      // Acceleration
  std::vector<real> m_rho;           // Density
  std::vector<real> m_rhoDot;        // Density rate
  std::vector<Vec2> m_gradRho;       // Density gradient
  std::vector<std::uint32_t> m_id;   // Unique particle IDs
};
} //namespace sph
