#include "sph.hpp"
#include "write_output.hpp"
#include "sph_writer.hpp"
#include <cassert>
#include <numeric>
#include <utility>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <omp.h>

using namespace sph;

namespace sph {

Particles::Particles(index n, bool with_ids) : m_withIDs(with_ids) {
  resize(n);
}

/**
 * @brief Reflect a particle's position and velocity against a boundary.
 * @param p Position of the particle.
 * @param v Velocity of the particle.
 * @param min Minimum boundary.
 * @param max Maximum boundary.
 * @param dbc_abs Damping factor for velocity.
 */
void reflect_axis(real& p, real& v, real min, real max, real dbc_abs)
{
  // If the particle is beyond the left/bottom wall
  if (p < min) {
    const real delta = min - p; // Calculate distance
    p = min + delta;            // Reflect position
    v = -dbc_abs * v;           // Reverse and dampen velocity
  }
  // If the particle is beyond the right/top wall
  else if (p > max) {
    const real delta = p - max;
    p = max - delta;
    v = -dbc_abs * v;
  }
}

/**
 * @brief Apply bounce back boundary conditions to particles.
 * @param P Particle set.
 * @param xmin Minimum x boundary.
 * @param xmax Maximum x boundary.
 * @param ymin Minimum y boundary.
 * @param ymax Maximum y boundary.
 * @param C SPH constants.
 */
void apply_bounce_back(Particles& P,
                       real xmin, real xmax,
                       real ymin, real ymax,
                       const ::SPHConstants& C)
{
  // dbc should always be 0-1
  const real dbc = std::clamp(std::abs(static_cast<real>(C.damping)), 0.0f, 1.0f);

  // Iterate through particles and apply bounce back
  const index N = P.size();
  #pragma omp parallel for default(none) shared(P,N,xmin,xmax,ymin,ymax,dbc) schedule(runtime)
  for (index i = 0; i < N; ++i) {
    reflect_axis(P.x(i),  P.vx(i), xmin, xmax, dbc);
    reflect_axis(P.y(i),  P.vy(i), ymin, ymax, dbc);
  }
}

// Helper function for directory paths
static std::string sanitise_path(std::string dir) {
  if (dir.empty()) return std::string("./");
  if (dir.back() != '/' && dir.back() != '\\') dir.push_back('/');
  return dir;
}

/**
 * @brief Compute the CFL time step for the simulation.
 * @param P Particle data.
 * @param C SPH constants.
 * @return CFL
 */
real calculate_cfl_dt(const Particles& P, const ::SPHConstants& C) {
  const index N = P.size();
  real vmax = 0.0f, amax = 0.0f;
  #pragma omp parallel for default(none) shared(P,N) reduction(max:vmax) reduction(max:amax) schedule(runtime)
  for (index i = 0; i < N; ++i) {
    const real vmag = std::sqrt(P.vx(i) * P.vx(i) + P.vy(i) * P.vy(i));
    const real amag = std::sqrt(P.ax(i) * P.ax(i) + P.ay(i) * P.ay(i));
    vmax = std::max(vmax, vmag);
    amax = std::max(amax, amag);
  }
  const real eps  = 1e-6f; // Add a small value to avoid division by zero
  const real dt_v = C.h / (C.c0 + vmax);
  const real dt_a = C.h / (amax + eps);
  return ::SPHConstants::cfl * std::min(dt_v, dt_a);
}

// Helper function for mapping particle data
template <class T>
static void apply_mapping(std::vector<T>& v, const std::vector<index>& new_to_old) {
  const index n = static_cast<index>(v.size());
  if (n == 0) return;
  std::vector<T> tmp(n);
  for (index i = 0; i < n; ++i) tmp[i] = v[new_to_old[i]];
  v.swap(tmp);
}

/**
 * @brief Run the SPH simulation
 * @param P Particle data.
 * @param G Cell grid.
 * @param C SPH constants.
 * @param t_end End time.
 * @param output_interval Output interval.
 * @param output_dir Output directory.
 * @param extra_accel External acceleration function (not gravity).
 * @param write_ascii Whether to write output in ASCII format.
 */
void run_simulation(Particles& P,
                        const CellGrid& G,
                        const ::SPHConstants& C,
                        real t_end,
                        real output_interval,
                        const std::string& output_dir,
                        ExternalAccelFn extra_accel,
                        bool write_ascii)
{
  // Clean output path string and select output format
  const std::string outdir = sanitise_path(output_dir);
  auto write_state = [&](int step){
    if (write_ascii) write_state_ascii(P, C, outdir, step);
    else             write_state_vtk  (P, C, outdir, step);
  };

  // Time bookkeeping
  real t = 0.0f;
  int  frame = 0;
  write_state(frame++); // Write initial state

  // Determine output interval
  const bool do_interval = (output_interval > 0.0f);
  real next_out_time = do_interval ? output_interval : std::numeric_limits<real>::infinity();

  while (t < t_end) {
    // Sort by cell, calculate Lc and interactions at time t
    CellOrdering ord0 = create_cell_ordering(P, G);
    if (P.size() > 0) P.reorder(ord0.new_to_old);
    compute_interactions(P, G, ord0.Lc, C, t, extra_accel);

    // Calculate CFL
    real dt = calculate_cfl_dt(P, C);
    if (t + dt > t_end) dt = t_end - t; // Must be within simulation time

    
    const index N = P.size();

    // Record original state
    std::vector<real> x0(N), y0(N), vx0(N), vy0(N), rho0(N);
    #pragma omp parallel for default(none) shared(N,P,x0,y0,vx0,vy0,rho0) schedule(runtime)
    for (index i = 0; i < N; ++i) {
      x0[i]  = P.x(i);   y0[i]  = P.y(i);
      vx0[i] = P.vx(i);  vy0[i] = P.vy(i);
      rho0[i]= P.rho(i);
    }

    // Calculate midpoint
    #pragma omp parallel for default(none) shared(N,P,x0,y0,vx0,vy0,rho0,dt) schedule(runtime)
    for (index i = 0; i < N; ++i) {
      const real half = 0.5f * dt;
      const real vx_m = vx0[i] + half * P.ax(i);
      const real vy_m = vy0[i] + half * P.ay(i);
      const real x_m  = x0[i]  + half * vx0[i];
      const real y_m  = y0[i]  + half * vy0[i];
      const real r_m  = rho0[i]+ half * P.rhoDot(i);

      P.vx(i) = vx_m;  P.vy(i) = vy_m;
      P.x(i)  = x_m;   P.y(i)  = y_m;
      P.rho(i)= r_m;
    }

    // Apply bounce back to midpoint
    apply_bounce_back(P, G.xmin, G.xmax, G.ymin, G.ymax, C);

    // Calculate cell ordering at the midpoint
    CellOrdering midOrder = create_cell_ordering(P, G);
    if (P.size() > 0) P.reorder(midOrder.new_to_old);

    // Realign particle data after reordering
    apply_mapping(x0,  midOrder.new_to_old);
    apply_mapping(y0,  midOrder.new_to_old);
    apply_mapping(vx0, midOrder.new_to_old);
    apply_mapping(vy0, midOrder.new_to_old);
    apply_mapping(rho0,midOrder.new_to_old);

    // Compute interactions at the midpoint
    compute_interactions(P, G, midOrder.Lc, C, t + 0.5f * dt, extra_accel);

    // Advance to next step
    #pragma omp parallel for default(none) shared(N,P,x0,y0,vx0,vy0,rho0,dt) schedule(runtime)
    for (index i = 0; i < N; ++i) {
      // Calculate new values
      const real x_new  = x0[i]  + dt * P.vx(i);
      const real y_new  = y0[i]  + dt * P.vy(i);
      const real vx_new = vx0[i] + dt * P.ax(i);
      const real vy_new = vy0[i] + dt * P.ay(i);
      const real rho_new= rho0[i]+ dt * P.rhoDot(i);

      P.x(i) = x_new;   P.y(i) = y_new;
      P.vx(i)= vx_new;  P.vy(i)= vy_new;
      P.rho(i)= rho_new;
    }

    // Apply bounce back at tn+1
    apply_bounce_back(P, G.xmin, G.xmax, G.ymin, G.ymax, C);

    // Clamp density
    const real rho_min = 0.7f * ::SPHConstants::rho_0;
    const real rho_max = 1.3f * ::SPHConstants::rho_0;
    #pragma omp parallel for default(none) shared(N,P,rho_min,rho_max) schedule(runtime)
    for (index i = 0; i < N; ++i) {
      P.rho(i) = std::clamp(P.rho(i), rho_min, rho_max);
    }

    // Increment time
    t += dt;

    // Output at output interval
    if (do_interval) {
      while (t + 1e-6f >= next_out_time) { // Tolerance was changed to ensure correct number of outputs
        write_state(frame++);
        next_out_time += output_interval;
      }
    }
  }

  // Always write final state
  write_state(frame++);
}

/**
 * @brief Construct a cell grid for 2D simulations.
 * @param xmin Minimum x coordinate.
 * @param xmax Maximum x coordinate.
 * @param ymin Minimum y coordinate.
 * @param ymax Maximum y coordinate.
 * @param h Cell size.
 */
CellGrid::CellGrid(real xmin_, real xmax_, real ymin_, real ymax_, real h_)
  : xmin(xmin_), xmax(xmax_), ymin(ymin_), ymax(ymax_), h(h_),
    nx(0), ny(0), nc(0)
{
  // Store width and height
  const real w   = std::max<real>(0, xmax - xmin);
  const real hgt = std::max<real>(0, ymax - ymin);

  // Calculate number of cells
  nx = static_cast<std::size_t>(std::ceil(w   / h));
  ny = static_cast<std::size_t>(std::ceil(hgt / h));
  nx = std::max<std::size_t>(nx, 1);
  ny = std::max<std::size_t>(ny, 1);
  nc = nx * ny;
}

// Calculate cell index
std::size_t CellGrid::index(std::size_t cx, std::size_t cy) const {
  return cy * nx + cx;
}

// Get cell index of particle at (x,y)
std::size_t CellGrid::cellIndexOfXY(real x, real y) const {
  // Map coordinates to cell indices
  long long ix = (x == xmax)
                   ? static_cast<long long>(nx - 1)
                   : static_cast<long long>(std::floor((x - xmin) / h));
  long long iy = (y == ymax)
                   ? static_cast<long long>(ny - 1)
                   : static_cast<long long>(std::floor((y - ymin) / h));

  // Clamp values to grid boundaries
  ix = std::clamp<long long>(ix, 0, static_cast<long long>(nx) - 1);
  iy = std::clamp<long long>(iy, 0, static_cast<long long>(ny) - 1);

  // Return cell index
  return index(static_cast<std::size_t>(ix), static_cast<std::size_t>(iy));
}

/**
 * @brief Resize all particle attribute arrays to hold n particles.
 * @param n New number of particles.
 */
void Particles::resize(index n) {
  m_x.assign(n, 0.0f);   m_y.assign(n, 0.0f);
  m_vx.assign(n, 0.0f);  m_vy.assign(n, 0.0f);
  m_ax.assign(n, 0.0f);  m_ay.assign(n, 0.0f);
  m_rho.assign(n, 0.0f); m_rhoDot.assign(n, 0.0f);
  m_gradRho.assign(n, {});
  if (m_withIDs) {
    m_id.resize(n);
    std::iota(m_id.begin(), m_id.end(), 0u);
  } else {
    m_id.clear();
  }
}

/**
 * @brief Reserve space for particle attribute arrays.
 * @param n Number of particles.
 */
void Particles::reserve(index n) {
  m_x.reserve(n); m_y.reserve(n);
  m_vx.reserve(n); m_vy.reserve(n);
  m_ax.reserve(n); m_ay.reserve(n);
  m_rho.reserve(n); m_rhoDot.reserve(n);
  m_gradRho.reserve(n);
  if (m_withIDs) m_id.reserve(n);
}

// Getters for size and ID usage.
index Particles::size() const noexcept { return m_x.size(); }
bool  Particles::hasIDs() const noexcept { return m_withIDs; }

// Access individual particle attributes.
real& Particles::x(index i)       { assert(i < size()); return m_x[i]; }
real& Particles::y(index i)       { assert(i < size()); return m_y[i]; }
real& Particles::vx(index i)      { assert(i < size()); return m_vx[i]; }
real& Particles::vy(index i)      { assert(i < size()); return m_vy[i]; }
real& Particles::ax(index i)      { assert(i < size()); return m_ax[i]; }
real& Particles::ay(index i)      { assert(i < size()); return m_ay[i]; }
real& Particles::rho(index i)     { assert(i < size()); return m_rho[i]; }
real& Particles::rhoDot(index i)  { assert(i < size()); return m_rhoDot[i]; }
Vec2& Particles::gradRho(index i) { assert(i < size()); return m_gradRho[i]; }

// Access individual particle attributes (read only).
const real& Particles::x(index i) const       { assert(i < size()); return m_x[i]; }
const real& Particles::y(index i) const       { assert(i < size()); return m_y[i]; }
const real& Particles::vx(index i) const      { assert(i < size()); return m_vx[i]; }
const real& Particles::vy(index i) const      { assert(i < size()); return m_vy[i]; }
const real& Particles::ax(index i) const      { assert(i < size()); return m_ax[i]; }
const real& Particles::ay(index i) const      { assert(i < size()); return m_ay[i]; }
const real& Particles::rho(index i) const     { assert(i < size()); return m_rho[i]; }
const real& Particles::rhoDot(index i) const  { assert(i < size()); return m_rhoDot[i]; }
const Vec2& Particles::gradRho(index i) const { assert(i < size()); return m_gradRho[i]; }

// Access all particle attributes (read only).
const std::vector<real>& Particles::xs() const noexcept { return m_x; }
const std::vector<real>& Particles::ys() const noexcept { return m_y; }
const std::vector<real>& Particles::vxs() const noexcept { return m_vx; }
const std::vector<real>& Particles::vys() const noexcept { return m_vy; }
const std::vector<real>& Particles::axs() const noexcept { return m_ax; }
const std::vector<real>& Particles::ays() const noexcept { return m_ay; }
const std::vector<real>& Particles::rhos() const noexcept { return m_rho; }
const std::vector<real>& Particles::rhoDots() const noexcept { return m_rhoDot; }
const std::vector<Vec2>& Particles::gradRhos() const noexcept { return m_gradRho; }
const std::vector<std::uint32_t>& Particles::ids() const noexcept { return m_id; }

/**
 * @brief Reorder particle attributes based on a new to old index mapping.
 * @param new_to_old Vector mapping new indices to old indices.
 */
void Particles::reorder(const std::vector<index>& new_to_old) {
  const index n = size();
  assert(new_to_old.size() == n);

  auto reord = [&](auto& vec) {
    using VecT = std::decay_t<decltype(vec)>;
    VecT tmp; tmp.resize(n);
    for (index i = 0; i < n; ++i) tmp[i] = vec[new_to_old[i]];
    vec.swap(tmp);
  };

  reord(m_x);     reord(m_y);
  reord(m_vx);    reord(m_vy);
  reord(m_ax);    reord(m_ay);
  reord(m_rho);   reord(m_rhoDot);
  reord(m_gradRho);
  if (m_withIDs)  reord(m_id);
}

/**
 * @brief Find new_to_old mapping for particles.
 * @param P Particles
 * @param G Cell grid information.
 * @return CellOrdering struct with Lc and new_to_old mapping.
 */
CellOrdering create_cell_ordering(const Particles& P, const CellGrid& G) {
  const index N = P.size();
  CellOrdering out;
  out.Lc.assign(G.nc + 1, 0);

  // Get particle counts per cell
  std::vector<std::size_t> counts(G.nc, 0);
  std::vector<std::size_t> cell_of(N);
  for (index i = 0; i < N; ++i) {
    const auto c = G.cellIndexOfXY(P.x(i), P.y(i));
    cell_of[i] = c;
    ++counts[c];
  }

  // Calculate prefix sums for particle counts.
  out.Lc[0] = 0;
  for (std::size_t c = 0; c < G.nc; ++c)
    out.Lc[c + 1] = out.Lc[c] + counts[c];

  // Create new_to_old mapping
  out.new_to_old.assign(N, 0);
  std::vector<std::size_t> head = out.Lc; // Copy Lc to head for each cell
  for (index i = 0; i < N; ++i) {
    const std::size_t c = cell_of[i];
    const std::size_t pos = head[c]++;
    out.new_to_old[pos] = i; // Create new index
  }

  return out;
}

/**
 * @brief Reorder particles by cell
 * @param P Particles to reorder
 * @param G Cell grid information
 * @return Lc (Nc+1)
 */
std::vector<std::size_t> sort_particles_by_cell(Particles& P, const CellGrid& G) {
  CellOrdering ord = create_cell_ordering(P, G);
  if (P.size() > 0) P.reorder(ord.new_to_old);
  return ord.Lc;
}

/**
 * @brief Compute SPH interactions for all particles
 * @param P   Particle set
 * @param G   Cell grid
 * @param Lc  Cell start index array
 * @param C   SPH constants
 * @param t   Current simulation time.
 * @param extra_accel Extra acceleration from external force
 */
void compute_interactions(Particles& P,
                          const CellGrid& G,
                          const std::vector<std::size_t>& Lc,
                          const ::SPHConstants& C,
                          real t,
                          ExternalAccelFn extra_accel)
{
  const index N = P.size();
  // Ensure Lc is the correct size
  assert(Lc.size() == G.nc + 1);

  // Calculate pressures
  std::vector<real> pressure(N, 0.0f);
  #pragma omp parallel for default(none) shared(pressure,P,N,C) schedule(runtime)
  for (index i = 0; i < N; ++i) {
    pressure[i] = sph_physics::equationOfState(
        P.rho(i), C.P0, ::SPHConstants::rho_0, ::SPHConstants::gamma);
  }

  // Acceleration is gravity + external acceleration
  const Vec2 g{0.0f, ::SPHConstants::g};
  const Vec2 aext_now = [&](){
    if (!extra_accel) return g;
    const Vec2 e = extra_accel(t);
    return Vec2{ g.x + e.x, g.y + e.y };
  }();

  // Define kernel support radius
  const real rc  = 2.0f * C.h;
  const real rc2 = rc * rc;

  // Initialise outputs to external acceleration
  #pragma omp parallel for default(none) shared(P,N,aext_now) schedule(runtime)
  for (index i = 0; i < N; ++i) {
    P.ax(i) = aext_now.x;
    P.ay(i) = aext_now.y;
    P.rhoDot(i) = 0.0f;
  }

  // Iterate through particles
  #pragma omp parallel for default(none) shared(P,G,Lc,C,N,pressure,rc2) schedule(runtime)
  for (index i = 0; i < N; ++i) {
    const real xi = P.x(i), yi = P.y(i);
    const real vxi = P.vx(i), vyi = P.vy(i);
    const real rhoi = P.rho(i);
    const real presi = pressure[i];

    // Get cell index and coordinates
    const std::size_t ci = G.cellIndexOfXY(xi, yi);
    const long long cx = static_cast<long long>(ci % G.nx);
    const long long cy = static_cast<long long>(ci / G.nx);

    // Define neighbour cell range
    const long long x0 = std::max<long long>(0, cx - 2);
    const long long x1 = std::min<long long>(static_cast<long long>(G.nx) - 1, cx + 2);
    const long long y0 = std::max<long long>(0, cy - 2);
    const long long y1 = std::min<long long>(static_cast<long long>(G.ny) - 1, cy + 2);

    // Iterate through neighbour cells
    for (long long ny = y0; ny <= y1; ++ny) {
      for (long long nx = x0; nx <= x1; ++nx) {
        const std::size_t nc = G.index(static_cast<std::size_t>(nx),
                                       static_cast<std::size_t>(ny));
        const std::size_t begin = Lc[nc];
        const std::size_t end   = Lc[nc + 1];

        // Iterate particles in neighbour cell
        for (std::size_t j = begin; j < end; ++j) {
          if (j == static_cast<std::size_t>(i)) continue;

          const real dx = xi - P.x(j);
          const real dy = yi - P.y(j);
          const real r2 = dx*dx + dy*dy;

          // Reject values outside kernel support OR zero value
          if (r2 >= rc2 || r2 == 0.0f) continue;

          const real r    = std::sqrt(r2);
          const real invr = 1.0f / r;

          // Calculate kernel gradient
          const real dw_mag = sph_physics::wendlandGrad(r, C.h, C.alpha_dw);
          const real dwx = dw_mag * (dx * invr);
          const real dwy = dw_mag * (dy * invr);

          // Calculate relative velocity
          const real dvx = vxi - P.vx(j);
          const real dvy = vyi - P.vy(j);

          // Calculate density range contribution
          P.rhoDot(i) += sph_physics::calculateDensityGradient(dvx, dvy, dwx, dwy, C.mass);

          // Calculate pressure acceleration
          real axp = 0.0f, ayp = 0.0f;
          sph_physics::calculatePressureAcceleration(
              presi, pressure[j], rhoi, P.rho(j), dwx, dwy, C.mass, axp, ayp);

          // Calculate artificial viscosity
          real axv = 0.0f, ayv = 0.0f;
          sph_physics::calculateArtificialViscosity(
              dvx, dvy, dx, dy, rhoi, P.rho(j), r2,
              dwx, dwy, C.mass, C.h, C.c0, C.artificial_visc,
              axv, ayv);

          // Update accelerations
          P.ax(i) += (axp + axv);
          P.ay(i) += (ayp + ayv);
        }
      }
    }
  }
}

// Access particle ID.
std::uint32_t Particles::id(index i) const {
  assert(m_withIDs && i < size());
  return m_id[i];
}

}