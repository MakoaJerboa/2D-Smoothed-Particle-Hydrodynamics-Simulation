#include "sph.hpp"
#include "write_output.hpp"
#include <cassert>
#include <numeric>
#include <utility>

using namespace sph;

namespace sph {

Particles::Particles(index n, bool with_ids) : m_withIDs(with_ids) {
  resize(n);
}

/**
 * @brief Resize all particle attribute arrays to hold n particles.
 * @param n New number of particles.
 */
void Particles::resize(index n) {
  m_x.assign(n, 0.f);   m_y.assign(n, 0.f);
  m_vx.assign(n, 0.f);  m_vy.assign(n, 0.f);
  m_ax.assign(n, 0.f);  m_ay.assign(n, 0.f);
  m_rho.assign(n, 0.f); m_rhoDot.assign(n, 0.f);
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

// Access particle ID.
std::uint32_t Particles::id(index i) const {
  assert(m_withIDs && i < size());
  return m_id[i];
}

}