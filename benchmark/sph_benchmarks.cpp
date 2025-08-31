#include <iostream>
#include <string>
#include <omp.h>
#include <chrono>
#include <vector>
#include <sstream>
#include <stdexcept>
#include <iomanip>
#include <cmath>

#include "sph.hpp"
#include "sph_physics.hpp"
#include "sph_init.hpp"

class BenchmarkData
{
public:
    BenchmarkData(std::string benchmarkName, unsigned int threads)
        : name(benchmarkName), numThreads(threads)
    {
    }
    double time;
    std::string name;
    unsigned int numThreads;
    std::string info;

    void start()
    {
        t1 = std::chrono::high_resolution_clock::now();
    }

    void finish()
    {
        std::chrono::high_resolution_clock::time_point t2 =
            std::chrono::high_resolution_clock::now();
        time = (t2 - t1).count() / 1e9;
    }

    std::chrono::high_resolution_clock::time_point t1;
};

inline void parseThreads(std::vector<unsigned int> &threads,
                         const std::string &input)
{
    std::stringstream ss(input);
    std::string token;

    while (std::getline(ss, token, ','))
    {

        if (std::stol(token) < 0)
            throw std::invalid_argument(
                "Negative argument in --numthreads option: " + token);
        try
        {
            threads.push_back(std::stoul(token));
        }
        catch (...)
        {
        }
    }
}

struct Cmd {
  std::vector<unsigned int> threads{1}; // Comma separated list of thread counts
  bool weak = false;                    // Use weak scaling by default
  int whichCase = 1;                    // Default to dam break case
  float dx = 0.01f;                     // Default particle spacing of 0.01
  std::string schedule = "static";      // Default to static schedule
};

static void print_help(const char* exe){
  std::cerr <<
    "Usage: " << exe << " [options]\n"
    "Options:\n"
    "  -h, --help                   Show this help message\n"
    "  -n <threads>                 Comma-separated threads\n"
    "  --weak                       Use weak scaling (defaults to strong if not used)\n"
    "  --case <case>                Choose case (1 for dam break, 2 for sloshing) Defaults to 1\n"
    "  -d <dx>                      Change particle spacing (defaults to 0.01)\n"
    "  --schedule <S>               Choose schedule (static,dynamic or guided) Defaults to static\n";
}

/**
 * @brief Parse command line arguments
 * @param argc Argument count
 * @param argv Argument vector
 * @return Parsed command options
 */
static Cmd parse_cmd(int argc, char** argv){
  Cmd cmd;
  for (int i=1;i<argc;++i){
    std::string a = argv[i];
    auto need = [&](const char* f){ if (i+1>=argc) throw std::invalid_argument(std::string("Missing value for ")+f); };
    if (a=="-h"||a=="--help"){ print_help(argv[0]); std::exit(0); }
    else if (a=="-n"){ need(a.c_str()); cmd.threads.clear(); parseThreads(cmd.threads, argv[++i]); }
    else if (a=="--weak"){ cmd.weak = true; }
    else if (a=="--case"){ need("--case"); cmd.whichCase = std::stoi(argv[++i]); }
    else if (a=="-d"){ need("-d"); cmd.dx = std::stof(argv[++i]); }
    else if (a=="--schedule"){ need("--schedule"); cmd.schedule = argv[++i]; }
    else throw std::invalid_argument("Unknown argument: "+a);
  }
  if (cmd.whichCase!=1 && cmd.whichCase!=2) throw std::invalid_argument("Case must be 1 or 2");
  if (cmd.threads.empty()) cmd.threads.push_back(1);
  return cmd;
}
/**
 * @brief Set OpenMP runtime schedule
 * @param s Schedule type
 */
#ifdef _OPENMP
static void set_schedule(const std::string& s){
  omp_sched_t ty = omp_sched_static;
  if (s=="dynamic") ty = omp_sched_dynamic;
  else if (s=="guided") ty = omp_sched_guided;
  else if (s!="static") std::cerr << "Unknown schedule '"<<s<<"', falling back to static.\n";
  omp_set_schedule(ty, 0);
}
#endif

/**
 * @brief Build particle and grid for chosen case
 * @param whichCase Which case to use (sloshing or dam break)
 * @param dx_effective Effective particle spacing dependant on scaling
 * @param P Particle container
 * @param G Cell grid
 * @param C SPH constants
 */
static void build_case(int whichCase, float dx_effective,
                          sph::Particles& P, sph::CellGrid& G, ::SPHConstants& C)
{
  using real = sph::real;
  real box_xmin, box_xmax, box_ymin, box_ymax;
  real init_xmin, init_xmax, init_ymin, init_ymax;

  if (whichCase==1){
    // Set dam break parameters
    box_xmin=0.0f; box_xmax=1.0f; box_ymin=0.0f; box_ymax=1.0f;
    init_xmin=0.0f; init_xmax=0.3f; init_ymin=0.0f; init_ymax=0.5f;
  } else {
    // Set sloshing parameters
    box_xmin=0.0f; box_xmax=1.0f; box_ymin=0.0f; box_ymax=1.2f;
    init_xmin=0.0f; init_xmax=1.0f; init_ymin=0.0f; init_ymax=0.6f;
  }

  const float fluid_h = static_cast<float>(init_ymax - init_ymin);
  C = ::SPHConstants(dx_effective, fluid_h, /*artificial_visc=*/0.01f);

  // Initialise particles
  P = sph::Particles{};
  sph::initialise_uniform(P, init_xmin, init_xmax, init_ymin, init_ymax, dx_effective, C);

  // Build grid
  G = sph::CellGrid(box_xmin, box_xmax, box_ymin, box_ymax, C.h);
}

// Set up timers
using Clock = std::chrono::steady_clock;
using Sec   = std::chrono::duration<double>;

/**
 * @brief Benchmark CFL calculation
 * @param P Particle container
 * @param C SPH constants
 * @return Time taken
 */
static double benchmark_cfl(sph::Particles& P, const ::SPHConstants& C){
  auto t0 = Clock::now(); // Initial time
  volatile sph::real sink = sph::calculate_cfl_dt(P, C); // Run function
  auto t1 = Clock::now(); // Final time
  (void)sink; // Safeguard to prevent unwanted compiler optimisations
  return std::chrono::duration_cast<Sec>(t1-t0).count();
}

/**
 * @brief Benchmark bounce back function
 * @param P Particle container
 * @param G Cell grid
 * @param C SPH constants
 * @return Time taken
 */
static double benchmark_bounce(sph::Particles& P, const sph::CellGrid& G, const ::SPHConstants& C){
  auto t0 = Clock::now(); // Initial time
  sph::apply_bounce_back(P, G.xmin, G.xmax, G.ymin, G.ymax, C); // Run function
  auto t1 = Clock::now(); // Final time
  return std::chrono::duration_cast<Sec>(t1-t0).count();
}

/**
 * @brief Benchmark particle interaction function
 * @param P Particle container
 * @param G Cell grid
 * @param C SPH constants
 * @return Time taken
 */
static double benchmark_interactions(sph::Particles& P, sph::CellGrid& G, const ::SPHConstants& C){
  auto t0 = Clock::now(); // Initial time
  auto ord = sph::create_cell_ordering(P, G);
  if (P.size()>0) P.reorder(ord.new_to_old);
  sph::compute_interactions(P, G, ord.Lc, C, /*t=*/0.0f, /*extra_accel=*/nullptr); // No extra acceleration for this benchmark
  auto t1 = Clock::now(); // Final time
  return std::chrono::duration_cast<Sec>(t1-t0).count();
}

/**
 * @brief Print benchmark data to output stream
 * @param os Output stream
 * @param b Benchmark data
 */
static void print_benchmark_data(std::ostream &os, const BenchmarkData &b)
{
    os << "Benchmarking " << b.name << " with " << b.numThreads
       << " threads. \n"
       << "Time = " << b.time << " seconds.\n"
       << "Info: " << b.info;
}

int main(int argc, char **argv)
{
  try {
    Cmd cmd = parse_cmd(argc, argv);

    std::cout.setf(std::ios::fixed);
    std::cout << std::setprecision(6);
    std::cout << "Benchmark mode: " << (cmd.weak ? "weak scaling" : "strong scaling")
              << "  Schedule type: " << cmd.schedule << "\n";
    std::cout << "Number of threads: ";
    for (auto t : cmd.threads) std::cout << t << ' ';
    std::cout << "\n";

#ifdef _OPENMP
    set_schedule(cmd.schedule);
#else
    if (cmd.schedule != "static")
      // If custom schedule is used but OpenMP cannot be enabled throw an error
      std::cerr << "Warning: OpenMP not enabled\n";
#endif

    // Set placeholder values for baseline
    double base_inter = -1.0, base_bounce = -1.0, base_cfl = -1.0;

    // Helper function to display speedup information and baseline
    auto info_with_speedup = [](double t, double base) {
      std::ostringstream s;
      if (base > 0.0) {
        s << "speedup " << std::fixed << std::setprecision(3) << (base / t) << "x faster";
      } else {
        s << "baseline";
      }
      return s.str();
    };

    for (unsigned int T : cmd.threads) {
#ifdef _OPENMP
      omp_set_num_threads((int)T);
      set_schedule(cmd.schedule);
#endif
      // For weak scaling, the effective dx is reduced
      const float dx_eff = (cmd.weak && T > 1) ? (cmd.dx / std::sqrt((float)T)) : cmd.dx;

      // Set up case
      sph::Particles P;
      sph::CellGrid G(0, 0, 0, 0, 1);
      ::SPHConstants C(cmd.dx, /*fluid_h*/1.0f);
      build_case(cmd.whichCase, dx_eff, P, G, C);

      const std::size_t N = P.size();

      // Run benchmarks and record time taken
      const double t_inter  = benchmark_interactions(P, G, C);
      const double t_bounce = benchmark_bounce(P, G, C);
      const double t_cfl    = benchmark_cfl(P, C);

      // Ensure baselines are set only once
      if (base_inter < 0 && T == 1) {
        base_inter = t_inter; base_bounce = t_bounce; base_cfl = t_cfl;
      }

      // Output thread and grid information
      std::cout << "threads=" << std::setw(2) << T
                << "  N=" << N << "  nx=" << G.nx << " ny=" << G.ny << "\n";

      // Stream benchmark data to print function
      BenchmarkData bi("Interactions", T);
      bi.time = t_inter;
      bi.info = info_with_speedup(t_inter, base_inter);
      print_benchmark_data(std::cout, bi);
      std::cout << "\n";

      BenchmarkData bb("Bounce Back", T);
      bb.time = t_bounce;
      bb.info = info_with_speedup(t_bounce, base_bounce);
      print_benchmark_data(std::cout, bb);
      std::cout << "\n";

      BenchmarkData bc("CFL Calculation", T);
      bc.time = t_cfl;
      bc.info = info_with_speedup(t_cfl, base_cfl);
      print_benchmark_data(std::cout, bc);
      std::cout << "\n";
    }

    return 0;
    // Catch exceptions
  } catch (const std::exception& e) {
    std::cerr << "Error: " << e.what() << "\n";
    print_help(argv[0]);
    return 1;
  }
}