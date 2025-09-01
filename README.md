# 2D Smoothed Particle Hydrodynamics
This program can be used to simulate particles under various conditions for single or multiple cases.

### Building
First make sure all the requirements such as Catch2 and OpenMPI are installed.

To build run `cmake -B build` and then `cmake --build build`

### Running
To run the standard SPH simulation use `./build/bin/SerialSPH` use the `-h` flag for information on how to use it.

To run the SPH benchmarks use `./build/bin/BenchmarkSPH` use the `-h` flag for information on how to use it.

To run the ensemble SPH simulations use `mpirun -np 6 ./build/bin/EnsemberSPH` use the `-h` flag for information on how to use it.
Please note that `-np 6` may need to be changed to a lower number depending on your system.

Examples:
`./build/bin/SerialSPH -c 1 -t 0.1`
`./build/bin/SerialSPH -c 2 -t 0.1`
`./build/bin/BenchmarkSPH -n 1,2,4,8 --case 1 --schedule static`
`mpirun -np 6 ./build/bin/EnsemberSPH -A "0.04,0.05,0.06" -f "0.65,0.75,0.85" -p 0.5 -i 0.01 -d 0.05`

### Extra Repoistory Information
All executable files are stored in `build/bin` after building.

All results are outputted to their respective subfolder in the `Results` directory by default though you may specify an alternate directory if you wish.