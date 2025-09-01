#include <omp.h>
#include <mpi.h>
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "sph.hpp"
#include "sph_init.hpp"
#include "sph_physics.hpp"

using sph::real;
using sph::Particles;
using sph::CellGrid;
using sph::ExternalAccelFn;
using sph::Vec2;
using Index = sph::index;

namespace fs = std::filesystem;

/// Show help message
static void print_help(const char* exe) {
  std::cout
    << "Usage: " << exe << " [options]\n\n"
    << "  -h                     Show help message and exit\n"
    << "  -p <periods>           Number of oscillation periods to run (default 0.5)\n"
    << "  -i <dt_out>            Sampling interval for mean velocity (default none)\n"
    << "  -a <artificial_visc>   Artificial viscosity coefficient (default 0.01)\n"
    << "  -d <dx>                Initial particle spacing (default 0.01)\n"
    << "  -o <dir>               Output directory (defaults to Ensemble subfolder)\n"
    << "  -f <csv>               Frequencies separated by commas\n"
    << "  -A <csv>               Amplitudes separated by commas\n"
    << std::endl;
}

/**
 * @brief Helper function to parse a CSV string into a vector of doubles
 * @param s Input CSV string
 * @return Vector of parsed doubles
 */
static std::vector<double> parse_csv_doubles(const std::string& s) {
  std::vector<double> out;
  std::stringstream ss(s);
  std::string tok;
  while (std::getline(ss, tok, ',')) {
    if (!tok.empty()) out.push_back(std::stod(tok));
  }
  return out;
}

// Helper function for mapping particle data
template <class T>
static void apply_mapping(std::vector<T>& v, const std::vector<Index>& new_to_old) {
  const Index n = static_cast<Index>(v.size());
  if (n == 0) return;
  std::vector<T> tmp(n);
  for (Index i = 0; i < n; ++i) tmp[i] = v[new_to_old[i]];
  v.swap(tmp);
}

struct Cmd {
  double periods         = 0.5;                 // Number of periods
  double output_interval = -1.0;                // Output interval
  double artificial_visc = 0.01;                // Artificial viscosity coefficient
  double dx              = 0.01;                // Particle spacing
  std::string outdir     = "Results/Ensemble/"; // Output directory
  std::vector<double> freqs;                    // Frequencies
  std::vector<double> amps;                     // Amplitudes
};

/**
 * @brief Parse command line arguments into a Cmd structure
 * @param argc Argument count
 * @param argv Argument vector
 * @return Parsed Cmd structure
 */
static Cmd parse_cmd(int argc, char** argv) {
  Cmd cmd;
  for (int i = 1; i < argc; ++i) {
    std::string a = argv[i];
    auto need = [&](const char* flag) {
      if (i + 1 >= argc) throw std::invalid_argument(std::string("Missing value for ")+flag);
    };
    if (a == "-h") { print_help(argv[0]); std::exit(0); }
    else if (a == "-p") { need("-p"); cmd.periods = std::stod(argv[++i]); }
    else if (a == "-i") { need("-i"); cmd.output_interval = std::stod(argv[++i]); }
    else if (a == "-a") { need("-a"); cmd.artificial_visc = std::stod(argv[++i]); }
    else if (a == "-d") { need("-d"); cmd.dx = std::stod(argv[++i]); }
    else if (a == "-o") { need("-o"); cmd.outdir = argv[++i]; }
    else if (a == "-f") { need("-f"); cmd.freqs = parse_csv_doubles(argv[++i]); }
    else if (a == "-A") { need("-A"); cmd.amps  = parse_csv_doubles(argv[++i]); }
    else {
      throw std::invalid_argument("Unknown argument: " + a);
    }
  }
  if (cmd.freqs.empty() || cmd.amps.empty())
    throw std::invalid_argument("Both -f and -A must be provided.");
  return cmd;
}

// Helper function for directory paths
static std::string sanitise_path(std::string dir) {
  if (dir.empty()) return std::string("./");
  if (dir.back() != '/' && dir.back() != '\\') dir.push_back('/');
  return dir;
}

/**
 * @brief Calculate the mean speed of particles
 * @param P Particle system
 * @return Mean speed of particles
 */
static double mean_speed(const Particles& P) {
  const Index N = P.size();
  double sum = 0.0;
  #pragma omp parallel for reduction(+:sum) default(none) shared(P,N) schedule(runtime)
  for (Index i = 0; i < N; ++i) {
    const double vx = P.vx(i), vy = P.vy(i);
    sum += std::sqrt(vx*vx + vy*vy);
  }
  return (N > 0) ? (sum / static_cast<double>(N)) : 0.0;
}

/**
 * @brief Run a sloshing simulation and collect data
 * @param A Amplitude
 * @param f Frequency
 * @param cmd Command line parameters
 * @param times Vector to store time data
 * @param means Vector to store mean speed data
 */
static void run_sloshing_collect(double A, double f,
                                 const Cmd& cmd,
                                 std::vector<double>& times,
                                 std::vector<double>& means)
{
  // Set initial conditions for sloshing
  const float box_xmin=0.0f, box_xmax=1.0f, box_ymin=0.0f, box_ymax=1.2f;
  const float init_xmin=0.0f, init_xmax=1.0f, init_ymin=0.0f, init_ymax=0.6f;
  const float fluid_height = init_ymax - init_ymin;
  const float dx           = static_cast<float>(cmd.dx);

  // Calculate and set constants (h, c0, P0, etc) using dx and the fluid height.
  ::SPHConstants C(dx, fluid_height, static_cast<float>(cmd.artificial_visc));

  // Initialise particles on a uniform grid in the initial fluid rectangle
  Particles P;
  sph::initialise_uniform(P, init_xmin, init_xmax, init_ymin, init_ymax, dx, C);

  // Construct cell grid using the bounds of the box
  CellGrid G(box_xmin, box_xmax, box_ymin, box_ymax, C.h);

  // Set external acceleration for sloshing
  const double omega = 2.0 * M_PI * f;
  const double w2    = omega * omega;
  ExternalAccelFn aext = [A, omega, w2](real t) -> Vec2 {
    const float ax = static_cast<float>(-A * w2 * std::sin(omega * static_cast<double>(t)));
    return Vec2{ ax, 0.0f };
  };

  // Calculate total run time
  const float t_end = static_cast<float>(cmd.periods / f);

  // Time stepping and sampling parameters
  const bool do_interval = (cmd.output_interval > 0.0);
  const float out_dt     = do_interval ? static_cast<float>(cmd.output_interval)
                                       : std::numeric_limits<float>::infinity();
  float next_out_time    = do_interval ? out_dt : std::numeric_limits<float>::infinity();

  // First timestep should always be recorded
  times.clear(); means.clear();
  times.push_back(0.0);
  means.push_back(mean_speed(P));

  // Run simulation loop
  float t = 0.0f;
  // First interactions at t = 0
  {
    auto ord0 = sph::create_cell_ordering(P, G);
    if (P.size() > 0) P.reorder(ord0.new_to_old);
    sph::compute_interactions(P, G, ord0.Lc, C, /*t=*/t, aext);
  }

  while (t < t_end) {
    float dt = sph::calculate_cfl_dt(P, C);
    if (t + dt > t_end) dt = t_end - t; // Must be within simulation time

    // Save state at tn
    const Index N = P.size();
    std::vector<real> x0(N), y0(N), vx0(N), vy0(N), rho0(N);
    #pragma omp parallel for default(none) shared(N,P,x0,y0,vx0,vy0,rho0) schedule(runtime)
    for (Index i = 0; i < N; ++i) {
      x0[i]  = P.x(i);   y0[i]  = P.y(i);
      vx0[i] = P.vx(i);  vy0[i] = P.vy(i);
      rho0[i]= P.rho(i);
    }

    // Calculate midpoint values
    #pragma omp parallel for default(none) shared(N,P,x0,y0,vx0,vy0,rho0,dt) schedule(runtime)
    for (Index i = 0; i < N; ++i) {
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

    // Apply bounce back and midpoint interactions
    sph::apply_bounce_back(P, G.xmin, G.xmax, G.ymin, G.ymax, C);
    auto mid = sph::create_cell_ordering(P, G);
    if (P.size() > 0) P.reorder(mid.new_to_old);
    apply_mapping(x0,  mid.new_to_old);
    apply_mapping(y0,  mid.new_to_old);
    apply_mapping(vx0, mid.new_to_old);
    apply_mapping(vy0, mid.new_to_old);
    apply_mapping(rho0,mid.new_to_old);
    sph::compute_interactions(P, G, mid.Lc, C, /*t=*/t + 0.5f*dt, aext);

    // Corrector step
    #pragma omp parallel for default(none) shared(N,P,x0,y0,vx0,vy0,rho0,dt) schedule(runtime)
    for (Index i = 0; i < N; ++i) {
      P.x(i)  = x0[i]  + dt * P.vx(i);
      P.y(i)  = y0[i]  + dt * P.vy(i);
      P.vx(i) = vx0[i] + dt * P.ax(i);
      P.vy(i) = vy0[i] + dt * P.ay(i);
      P.rho(i)= rho0[i]+ dt * P.rhoDot(i);
    }

    // Apply bounce back and clamp density
    sph::apply_bounce_back(P, G.xmin, G.xmax, G.ymin, G.ymax, C);
    const real rho_min = 0.7f * ::SPHConstants::rho_0;
    const real rho_max = 1.3f * ::SPHConstants::rho_0;
    #pragma omp parallel for default(none) shared(N,P,rho_min,rho_max) schedule(runtime)
    for (Index i = 0; i < N; ++i) {
      P.rho(i) = std::clamp(P.rho(i), rho_min, rho_max);
    }

    // Advance time
    t += dt;

    // Prepare next step interactions at new time
    {
      auto ord = sph::create_cell_ordering(P, G);
      if (P.size() > 0) P.reorder(ord.new_to_old);
      sph::compute_interactions(P, G, ord.Lc, C, /*t=*/t, aext);
    }

    // Record if within output interval
    if (do_interval) {
      while (t + 1e-6f >= next_out_time) {
        times.push_back(next_out_time);
        means.push_back(mean_speed(P));
        next_out_time += out_dt;
      }
    }
  }

  // Always record final sample
  if (times.empty() || times.back() < static_cast<double>(t_end) - 1e-6) {
    times.push_back(t_end);
    means.push_back(mean_speed(P));
  }
}

// Tags for communication between mpi processes
enum : int {
  TAG_JOB_CONTROL = 100, // Control whether to start or stop jobs
  TAG_JOB_PAYLOAD,       // Job payload data
  TAG_RESPONSE_HEADER,   // Response header
  TAG_RESPONSE_DATA      // Response data
};

// Job structure for carrying out tasks
struct Job {
  int id;
  double A;
  double f;
};

/**
 * @brief Main leader function to manage the simulation jobs
 * @param cmd Command line parameters
 * @param world_size Size of the MPI world
 */
static void leader_main(const Cmd& cmd, int world_size) {
  // Create list of jobs
  std::vector<Job> jobs;
  int jobid = 0;
  for (double A : cmd.amps)
    for (double f : cmd.freqs)
      jobs.push_back(Job{jobid++, A, f});

  // Check number of workers
  const int nWorkers = world_size - 1;
  // Ensure number of workers is at least 2
  if (nWorkers <= 0) {
    std::cerr << "Needs at least 1 leader and 1 worker process\n";
    return;
  }

  // Prepare output CSV
  const std::string outdir = sanitise_path(cmd.outdir);
  fs::create_directories(outdir);
  std::ofstream csv(outdir + "velocity_history.csv");
  csv << std::setprecision(10);

  // Initialise job tracking
  int nextJob = 0;
  int finished = 0;

  // Start by assigning one job to each worker
  for (int rank = 1; rank <= nWorkers; ++rank) {
    if (nextJob < static_cast<int>(jobs.size())) {
      const int control = 1;
      MPI_Send(&control, 1, MPI_INT, rank, TAG_JOB_CONTROL, MPI_COMM_WORLD);
      const Job jb = jobs[nextJob++];

      // Payload of job info (jobId, A, f, periods etc.)
      double payload[7] = {
        static_cast<double>(jb.id), jb.A, jb.f,
        cmd.periods, cmd.output_interval, cmd.dx, cmd.artificial_visc
      };
      // Send job payload
      MPI_Send(payload, 7, MPI_DOUBLE, rank, TAG_JOB_PAYLOAD, MPI_COMM_WORLD);
    } else {

      // No more jobs available
      const int control = 0;
      // Stop the worker
      MPI_Send(&control, 1, MPI_INT, rank, TAG_JOB_CONTROL, MPI_COMM_WORLD);
    }
  }

  // Continue to send jobs and receive results until finished
  while (finished < static_cast<int>(jobs.size())) {
    MPI_Status st{};
    // Header contains jobId, n, A, F
    int header[2];
    // Meta contains A, f
    double meta[2];

    // Receive completed job header
    MPI_Recv(header, 2, MPI_INT, MPI_ANY_SOURCE, TAG_RESPONSE_HEADER, MPI_COMM_WORLD, &st);
    // Record source of completed job
    const int src = st.MPI_SOURCE;
    // Receive job metadata
    MPI_Recv(meta, 2, MPI_DOUBLE, src, TAG_RESPONSE_HEADER, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    // Record job information
    const int jobId = header[0]; // Job ID
    const int n     = header[1]; // Number of data points

    // Verify job ID is valid
    assert(jobId >= 0 && jobId < (int)jobs.size());

    // Receive job data
    std::vector<double> buf(2 * static_cast<std::size_t>(n));
    MPI_Recv(buf.data(), static_cast<int>(buf.size()), MPI_DOUBLE, src,
                      TAG_RESPONSE_DATA, MPI_COMM_WORLD, MPI_STATUS_IGNORE);

    
    // Write data to csv
    const double A = meta[0], f = meta[1];
    std::ostringstream label;
    label.setf(std::ios::fixed);
    label << "amp"  << std::setprecision(6) << A
          << "_freq"<< std::setprecision(6) << f;
    csv.unsetf(std::ios::floatfield);
    csv << std::setprecision(6);
    for (int i = 0; i < n; ++i) {
      const double t = buf[2*i + 0];
      const double m = buf[2*i + 1];
      csv << label.str() << ',' << t << ',' << m << '\n';
    }
    csv.flush(); // It will be easier to monitor progress if the file is updated after each write
    ++finished;

    // If another job is available
    if (nextJob < static_cast<int>(jobs.size())) {
      // Send job to worker
      const int control = 1;
      MPI_Send(&control, 1, MPI_INT, src, TAG_JOB_CONTROL, MPI_COMM_WORLD);
      const Job jb = jobs[nextJob++];
      double payload[7] = {
        static_cast<double>(jb.id), jb.A, jb.f,
        cmd.periods, cmd.output_interval, cmd.dx, cmd.artificial_visc
      };
      MPI_Send(payload, 7, MPI_DOUBLE, src, TAG_JOB_PAYLOAD, MPI_COMM_WORLD);
    } else {
      // If not, stop the worker
      const int control = 0;
      MPI_Send(&control, 1, MPI_INT, src, TAG_JOB_CONTROL, MPI_COMM_WORLD);
    }
  }

  // Finish writing to CSV and close it
  csv.flush();
  csv.close();
}

static void worker_main() {
  while (true) {
    // Receive job control message
    int control = 0;
    MPI_Recv(&control, 1, MPI_INT, 0, TAG_JOB_CONTROL, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    
    // If control is 0 then stop the worker
    if (control == 0) break;

    // Receive job payload
    double payload[7];
    MPI_Recv(payload, 7, MPI_DOUBLE, 0, TAG_JOB_PAYLOAD, MPI_COMM_WORLD, MPI_STATUS_IGNORE);

    // Extract parameters from payload
    const int jobId = static_cast<int>(payload[0]);
    const double A  = payload[1];
    const double f  = payload[2];
    Cmd cmd{};
    cmd.periods         = payload[3];
    cmd.output_interval = payload[4];
    cmd.dx              = payload[5];
    cmd.artificial_visc = payload[6];

    // Run the simulation and collect the series
    std::vector<double> times, means;
    run_sloshing_collect(A, f, cmd, times, means);
    const int n = static_cast<int>(times.size());

    // Send job header and job metadata
    int header[2] = { jobId, n };
    double meta[2] = { A, f };
    MPI_Send(header, 2, MPI_INT, 0, TAG_RESPONSE_HEADER, MPI_COMM_WORLD);
    MPI_Send(meta,   2, MPI_DOUBLE, 0, TAG_RESPONSE_HEADER, MPI_COMM_WORLD);

    std::vector<double> buf(2 * static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) { buf[2*i + 0] = times[i]; buf[2*i + 1] = means[i]; }
    MPI_Send(buf.data(), static_cast<int>(buf.size()), MPI_DOUBLE, 0, TAG_RESPONSE_DATA, MPI_COMM_WORLD);
  }
}

/**
 * @brief Main function to run ensemble simulations
 * @param argc Argument count
 * @param argv Argument vector
 * @return Exit code
 */
int main(int argc, char** argv) {
  MPI_Init(&argc, &argv);
  int rank = 0, size = 1;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &size);

  int exit_code = 0;

  try {
    Cmd cmd = parse_cmd(argc, argv);
    if (rank == 0) {
      leader_main(cmd, size);
    } else {
      worker_main();
    }
    // Catch and report errors
  } catch (const std::exception& e) {
    if (rank == 0) std::cerr << "Error: " << e.what() << "\n";
    exit_code = 1;
  }

  MPI_Finalize();
  return exit_code;
}