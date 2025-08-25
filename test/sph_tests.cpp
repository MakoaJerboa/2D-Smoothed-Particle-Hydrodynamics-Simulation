#include "sph.hpp"
#include "sph_init.hpp"
#include "sph_physics.hpp"
#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_all.hpp>
#include <algorithm>

using namespace Catch::Matchers;

TEST_CASE( "A test", "Example test" ) {
  int a = 5;
  REQUIRE( a < 6 );
}

TEST_CASE("Test uniform initialisation","[init]")
{
  using sph::Particles; using SPHConstants = ::SPHConstants; using sph::real;

  // Define simulation parameters
  const real xmin = 0.f, xmax = 0.30f;
  const real ymin = 0.f, ymax = 0.50f;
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
      REQUIRE(P.vx(k) == Catch::Approx(0.f));         // Check x velocity
      REQUIRE(P.vy(k) == Catch::Approx(0.f));         // Check y velocity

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