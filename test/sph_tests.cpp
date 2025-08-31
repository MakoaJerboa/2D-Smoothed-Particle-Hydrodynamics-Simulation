#include "sph.hpp"
#include "sph_init.hpp"
#include "sph_physics.hpp"
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_all.hpp>
#include <algorithm>

using namespace Catch::Matchers;

TEST_CASE("Test uniform initialisation","[init]")
{
  using sph::Particles; using SPHConstants = ::SPHConstants; using sph::real;

  // Define simulation parameters
  const real xmin = 0.0f, xmax = 0.30f;
  const real ymin = 0.0f, ymax = 0.50f;
  const real dx   = 0.10f;

  // Calculate SPH constants
  SPHConstants C(dx, ymax - ymin);

  // Initialise particle data
  Particles P;
  sph::initialise_uniform(P, xmin, xmax, ymin, ymax, dx, C);

  // Particle count should be the same as the number in x times the number in y
  const std::size_t nx = static_cast<std::size_t>(std::floor((xmax - xmin)/dx)) + 1u;
  const std::size_t ny = static_cast<std::size_t>(std::floor((ymax - ymin)/dx)) + 1u;
  REQUIRE(P.size() == nx * ny);

  // Iterate through particles
  for (std::size_t j = 0; j < ny; ++j) {
    for (std::size_t i = 0; i < nx; ++i) {
      const std::size_t k = j*nx + i;
      REQUIRE(P.x(k) == Catch::Approx(xmin + i*dx));  // Check x position
      REQUIRE(P.y(k) == Catch::Approx(ymin + j*dx));  // Check y position
      REQUIRE(P.vx(k) == Catch::Approx(0.0f));         // Check x velocity
      REQUIRE(P.vy(k) == Catch::Approx(0.0f));         // Check y velocity

      // Hydrostatic pressure calculated by function should be as expected
      const float Pi = SPHConstants::rho_0 * std::abs(SPHConstants::g) * (ymax - P.y(k));
      const float rho_expected =
      SPHConstants::rho_0 * std::pow((Pi / C.P0) + 1.0f, 1.0f / SPHConstants::gamma);
      REQUIRE(P.rho(k) == Catch::Approx(rho_expected).epsilon(1e-5));
    }
  }

  // Check particle IDs
  if (P.hasIDs()) {
    const auto& ids = P.ids();
    std::vector<std::uint32_t> sorted(ids.begin(), ids.end());
    std::sort(sorted.begin(), sorted.end());
    for (std::size_t i = 0; i < sorted.size(); ++i)
      REQUIRE(sorted[i] == i);
  }
}

TEST_CASE("Ensure cells are counted and sorted correctly", "[cells][sort]") {
  using sph::Particles;
  using sph::CellGrid;
  using sph::real;

  // Create a 2x2 grid
  const real xmin=0.0f, xmax=0.2f, ymin=0.0f, ymax=0.2f, h=0.1f;
  CellGrid G(xmin, xmax, ymin, ymax, h);
  REQUIRE(G.nc == 4); // Should have 4 cells

  // Create 6 particles
  Particles P(6);

  // Place 2 particles in cell 0
  P.x(0)=0.01f; P.y(0)=0.01f;
  P.x(1)=0.05f; P.y(1)=0.03f;

  // Place 3 particles in cell 2
  P.x(2)=0.02f; P.y(2)=0.11f;
  P.x(3)=0.08f; P.y(3)=0.19f;
  P.x(4)=0.09f; P.y(4)=0.15f;

  // Place 1 particle in cell 3
  P.x(5)=0.12f; P.y(5)=0.12f;

  // Sort particles by cell and get Lc
  auto Lc = sph::sort_particles_by_cell(P, G);

  // Lc should have one more element than the number of cells
  REQUIRE(Lc.size() == G.nc + 1);

  // The last element of Lc should be the number of particles
  REQUIRE(Lc.back() == P.size());

  // Check that Lc is as expected
  const std::vector<std::size_t> expectedLc{0,2,2,5,6};
  REQUIRE(Lc == expectedLc);

  // After reordering IDs should be in increasing order
  std::size_t prev = 0;
  for (std::size_t i = 0; i < P.size(); ++i) {
    const std::size_t c = G.cellIndexOfXY(P.x(i), P.y(i));
    if (i > 0) REQUIRE(c >= prev);
    prev = c;
  }

  // Check that particles in each cell are indeed in that cell
  for (std::size_t c = 0; c < G.nc; ++c) {
    for (std::size_t i = Lc[c]; i < Lc[c+1]; ++i) {
      REQUIRE(G.cellIndexOfXY(P.x(i), P.y(i)) == c);
    }
  }
}

TEST_CASE("Ensure CellGrid clamps coordinates to grid", "[cells][clamp]") {
  using sph::CellGrid;
  using sph::real;

  // Create 2x2 cell grid
  const real xmin=0.0f, xmax=0.2f, ymin=0.0f, ymax=0.2f, h=0.1f;
  CellGrid G(xmin, xmax, ymin, ymax, h);

  // Coordinates should be clamped to grid
  REQUIRE(G.cellIndexOfXY(0.2f, 0.05f) == G.index(1,0)); // Should be clamped to (1,0) (bottom right)
  REQUIRE(G.cellIndexOfXY(0.05f, 0.2f) == G.index(0,1)); // Should be clamped to (0,1) (top left)
  REQUIRE(G.cellIndexOfXY(0.2f, 0.2f) == G.index(1,1)); // Should be clamped to (1,1) (top right)
}

TEST_CASE("Particles should bounce from boundaries and be dampened",
          "[boundary][bounceback]")
{
  using sph::Particles;
  using sph::real;

  // Set parameters
  const real xmin = 0.0f, xmax = 1.0f, ymin = 0.0f, ymax = 1.2f;
  ::SPHConstants C(/*dp*/0.1f, /*fluid_height*/ (ymax - ymin),
                   /*artificial_visc*/0.01f, /*damping*/0.9f);

  // Create 5 particles
  Particles P(5, /*with_ids*/false);

  // Particle beyond the left wall
  P.x(0) = xmin - 0.02f; P.vx(0) = +3.0f;
  P.y(0) = 0.5f;         P.vy(0) =  0.0f;

  // Beyond the right wall
  P.x(1) = xmax + 0.03f; P.vx(1) = -4.0f;
  P.y(1) = 0.6f;         P.vy(1) =  0.0f;

  // Beyond the bottom wall
  P.y(2) = ymin - 0.05f; P.vy(2) = +2.0f;
  P.x(2) = 0.7f;         P.vx(2) =  0.0f;

  // Beyond the top wall
  P.y(3) = ymax + 0.01f; P.vy(3) = -5.0f;
  P.x(3) = 0.4f;         P.vx(3) =  0.0f;

  // Particle beyond top left corner
  P.x(4) = xmin - 0.04f; P.vx(4) = +1.0f;
  P.y(4) = ymax + 0.02f; P.vy(4) = -1.5f;

  // Apply bounce back with a dbc of 0.9
  sph::apply_bounce_back(P, xmin, xmax, ymin, ymax, C);
  const real dbc = 0.9f;

  // Check reflection off left wall is as expected
  CHECK(P.x(0) == Catch::Approx(xmin + 0.02f));
  CHECK(P.vx(0) == Catch::Approx(-dbc * 3.0f));
  CHECK(P.y(0) == Catch::Approx(0.5f));

  // Right wall
  CHECK(P.x(1) == Catch::Approx(xmax - 0.03f));
  CHECK(P.vx(1) == Catch::Approx(-dbc * -4.0f));
  CHECK(P.y(1) == Catch::Approx(0.6f));

  // Bottom wall
  CHECK(P.y(2) == Catch::Approx(ymin + 0.05f));
  CHECK(P.vy(2) == Catch::Approx(-dbc * 2.0f));
  CHECK(P.x(2) == Catch::Approx(0.7f));

  // Top wall
  CHECK(P.y(3) == Catch::Approx(ymax - 0.01f));
  CHECK(P.vy(3) == Catch::Approx(-dbc * -5.0f));
  CHECK(P.x(3) == Catch::Approx(0.4f));

  // Corner
  CHECK(P.x(4) == Catch::Approx(xmin + 0.04f));
  CHECK(P.vx(4) == Catch::Approx(-dbc * 1.0f));
  CHECK(P.y(4) == Catch::Approx(ymax - 0.02f));
  CHECK(P.vy(4) == Catch::Approx(-dbc * -1.5f));
}