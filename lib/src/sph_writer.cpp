#include "sph_writer.hpp"
#include "write_output.hpp"
#include "sph_physics.hpp"

namespace sph {

    /**
     * @brief Write a VTK snapshot using the provided header
     * @param P The particles to write
     * @param C The SPH constants to use
     * @param output_dir The directory to write the output files to
     * @param step The current simulation step
     */
    void write_state_vtk(const Particles& P,
                        const ::SPHConstants& C,
                        const std::string& output_dir,
                        int step)
    {
    // Create views for particle attributes
    auto x_view   = [&](std::size_t i) { return static_cast<float>(P.x(i)); };
    auto y_view   = [&](std::size_t i) { return static_cast<float>(P.y(i)); };
    auto vx_view  = [&](std::size_t i) { return static_cast<float>(P.vx(i)); };
    auto vy_view  = [&](std::size_t i) { return static_cast<float>(P.vy(i)); };
    auto rho_view = [&](std::size_t i) { return static_cast<float>(P.rho(i)); };

    // Calculate pressure
    auto pres_view = [&](std::size_t i) {
        const float rho = static_cast<float>(P.rho(i));
        return sph_physics::equationOfState(rho, C.P0, ::SPHConstants::rho_0, ::SPHConstants::gamma);
    };

    // Write the VTK file
    writeVTK(output_dir, step, x_view, y_view, vx_view, vy_view, rho_view, pres_view, P.size());
    }

    /**
     * @brief Write an ASCII snapshot using the provided header.
     * @param P The particles to write
     * @param C The SPH constants to use
     * @param output_dir The directory to write the output files to
     * @param step The current simulation step
     */
    void write_state_ascii(const Particles& P,
                        const ::SPHConstants& C,
                        const std::string& output_dir,
                        int step)
    {
    // Create views for particle attributes
    auto x_view   = [&](std::size_t i) { return static_cast<float>(P.x(i)); };
    auto y_view   = [&](std::size_t i) { return static_cast<float>(P.y(i)); };
    auto vx_view  = [&](std::size_t i) { return static_cast<float>(P.vx(i)); };
    auto vy_view  = [&](std::size_t i) { return static_cast<float>(P.vy(i)); };
    auto rho_view = [&](std::size_t i) { return static_cast<float>(P.rho(i)); };

    // Calculate pressure
    auto pres_view = [&](std::size_t i) {
        const float rho = static_cast<float>(P.rho(i));
        return sph_physics::equationOfState(rho, C.P0, ::SPHConstants::rho_0, ::SPHConstants::gamma);
    };

    // Write the ASCII file
    writeASCII(output_dir, step, x_view, y_view, vx_view, vy_view, rho_view, pres_view, P.size());
    }

}