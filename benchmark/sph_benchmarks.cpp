#include <iostream>
#include <string>
#include <omp.h>
#include <chrono>

#include "sph.hpp"
#include "sph_physics.hpp"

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

std::ostream &operator<<(std::ostream &os, const BenchmarkData &b)
{
    std::cout << "Benchmarking " << b.name << " with " << b.numThreads
              << " threads." << std::endl;
    std::cout << "Time = " << b.time << std::endl;
    std::cout << "Info: " << b.info << std::endl;
    return os;
}

int main(int argc, char **argv)
{
    std::vector<unsigned int> numThreads = {1}; // Default to single thread

    for (int i = 1; i < argc; ++i)
    {
        std::string arg = argv[i];
        if ((arg == "--numthreads" || arg == "-n") && (i + 1 < argc))
        {
            numThreads.clear();
            parseThreads(numThreads, argv[i + 1]);
            ++i;
        }
    }

    std::cout << "Running benchmarks with the following numbers of threads: ";
    for (unsigned int t : numThreads)
    {
        std::cout << t << " ";
    }
    std::cout << std::endl;

    return 0;
}
