### Section 1.2
For now I've used floats to store a lot of data relating to particles. Floats are less computationally expensive than doubles however they also offer less precision. To alleviate this somewhat, I've used aliasing which should make switching to doubles later relatively painless if it ends up being necessary.

I've stored the properites of each partice in a structure of arrays layout. This should make it easy to iterate through properties for a given number of particles and should make counts and sorting easier later on.

I've used consts to create read only views of my arrays to improve safety. If a certain part of the code shouldn't change values then this method will ensure it can't and will cause an error at compile time if it does which will make debugging easier.

I've also set up the basis for IDs since it would possibly be useful for debugging. However it isn't required so I may just remove them if they end up being a pain later.

### Section 2.5
The first step of advancing the timestep is to sort, count and prefix sum over the cells.

- Counting the particles gives O(Np)
- The prefix sum gives O(Nc)
- Making the new to old map gives O(Np)
- Reordering the arrays gives O(Np)
- The total for this step is O(Np+Nc)

The next step is to find neighbours and calculate pairwise interactions. Each particle examines 25 neighbours. The number of particles in each cell is different but must add up to the total number of particles across all cells. So the average number of particles would be Np/Nc. Since each particle has 25 neighbours it has O(25Np/Nc)

- The complexity per particle would be O(Np/Nc)
- The complexity across all particles would be O(Np^2/Nc)

The next step applies boundary conditions for each particle so the complexity is

- The complexity across all particles is O(Np)

The next step is to calculate pressure for each particle which gives O(Np) as before (since it also runs for each particle).
- CFL timestep also gives O(Np)
- Saving the previous state also gives O(Np)
- Calculating the final values for x,y,rho etc. also gives O(Np)

So all of those steps can be considered as just O(Np) in complexity.

Adding all the steps in total gives O((Np+Nc)+Np^2/Nc+Np) which simplifies to just O(Np^2/Nc+Np+Nc)

### Section 3.3
To run the dam break simulation I used `./build/bin/SerialSPH -c 1 -t 0.1`

To run the sloshing simulation I used `./build/bin/SerialSPH -c 2 -t 0.1`

### Section 4.2
My benchmark code tests the time taken to run individual functions with different schedules, scaling and numbers of threads.

To benchmark the dam break simulation using static scheduling I used `./build/bin/BenchmarkSPH -n 1,2,4,8 --case 1 --schedule static`
```
Benchmark  mode: strong scaling  Schedule type: static
Number of threads: 1 2 4 8 
threads= 1  N=1581  nx=67 ny=67
Benchmarking Interactions with 1 threads. 
Time = 0.002606 seconds.
Info: speedup 1.000x faster
Benchmarking Bounce Back with 1 threads. 
Time = 0.000004 seconds.
Info: speedup 1.000x faster
Benchmarking CFL Calculation with 1 threads. 
Time = 0.000005 seconds.
Info: speedup 1.000x faster
threads= 2  N=1581  nx=67 ny=67
Benchmarking Interactions with 2 threads. 
Time = 0.001846 seconds.
Info: speedup 1.412x faster
Benchmarking Bounce Back with 2 threads. 
Time = 0.000004 seconds.
Info: speedup 0.903x faster
Benchmarking CFL Calculation with 2 threads. 
Time = 0.000004 seconds.
Info: speedup 1.119x faster
threads= 4  N=1581  nx=67 ny=67
Benchmarking Interactions with 4 threads. 
Time = 0.000931 seconds.
Info: speedup 2.798x faster
Benchmarking Bounce Back with 4 threads. 
Time = 0.000003 seconds.
Info: speedup 1.070x faster
Benchmarking CFL Calculation with 4 threads. 
Time = 0.000004 seconds.
Info: speedup 1.116x faster
threads= 8  N=1581  nx=67 ny=67
Benchmarking Interactions with 8 threads. 
Time = 0.001019 seconds.
Info: speedup 2.557x faster
Benchmarking Bounce Back with 8 threads. 
Time = 0.000010 seconds.
Info: speedup 0.366x faster
Benchmarking CFL Calculation with 8 threads. 
Time = 0.000004 seconds.
Info: speedup 1.089x faster
```
Similarly for guided and dynamic scheduling `./build/bin/BenchmarkSPH -n 1,2,4,8 --case 1 --schedule guided`
```
Benchmark  mode: strong scaling  Schedule type: guided
Number of threads: 1 2 4 8 
threads= 1  N=1581  nx=67 ny=67
Benchmarking Interactions with 1 threads. 
Time = 0.002791 seconds.
Info: speedup 1.000x faster
Benchmarking Bounce Back with 1 threads. 
Time = 0.000004 seconds.
Info: speedup 1.000x faster
Benchmarking CFL Calculation with 1 threads. 
Time = 0.000005 seconds.
Info: speedup 1.000x faster
threads= 2  N=1581  nx=67 ny=67
Benchmarking Interactions with 2 threads. 
Time = 0.001246 seconds.
Info: speedup 2.241x faster
Benchmarking Bounce Back with 2 threads. 
Time = 0.000005 seconds.
Info: speedup 0.793x faster
Benchmarking CFL Calculation with 2 threads. 
Time = 0.000005 seconds.
Info: speedup 1.080x faster
threads= 4  N=1581  nx=67 ny=67
Benchmarking Interactions with 4 threads. 
Time = 0.000766 seconds.
Info: speedup 3.644x faster
Benchmarking Bounce Back with 4 threads. 
Time = 0.000003 seconds.
Info: speedup 1.087x faster
Benchmarking CFL Calculation with 4 threads. 
Time = 0.000004 seconds.
Info: speedup 1.156x faster
threads= 8  N=1581  nx=67 ny=67
Benchmarking Interactions with 8 threads. 
Time = 0.000857 seconds.
Info: speedup 3.257x faster
Benchmarking Bounce Back with 8 threads. 
Time = 0.000005 seconds.
Info: speedup 0.746x faster
Benchmarking CFL Calculation with 8 threads. 
Time = 0.000007 seconds.
Info: speedup 0.725x faster
```
`./build/bin/BenchmarkSPH -n 1,2,4,8 --case 1 --schedule dynamic`
```
Benchmark  mode: strong scaling  Schedule type: dynamic
Number of threads: 1 2 4 8 
threads= 1  N=1581  nx=67 ny=67
Benchmarking Interactions with 1 threads. 
Time = 0.002460 seconds.
Info: speedup 1.000x faster
Benchmarking Bounce Back with 1 threads. 
Time = 0.000012 seconds.
Info: speedup 1.000x faster
Benchmarking CFL Calculation with 1 threads. 
Time = 0.000011 seconds.
Info: speedup 1.000x faster
threads= 2  N=1581  nx=67 ny=67
Benchmarking Interactions with 2 threads. 
Time = 0.002259 seconds.
Info: speedup 1.089x faster
Benchmarking Bounce Back with 2 threads. 
Time = 0.000022 seconds.
Info: speedup 0.565x faster
Benchmarking CFL Calculation with 2 threads. 
Time = 0.000035 seconds.
Info: speedup 0.310x faster
threads= 4  N=1581  nx=67 ny=67
Benchmarking Interactions with 4 threads. 
Time = 0.002894 seconds.
Info: speedup 0.850x faster
Benchmarking Bounce Back with 4 threads. 
Time = 0.000025 seconds.
Info: speedup 0.487x faster
Benchmarking CFL Calculation with 4 threads. 
Time = 0.000028 seconds.
Info: speedup 0.385x faster
threads= 8  N=1581  nx=67 ny=67
Benchmarking Interactions with 8 threads. 
Time = 0.002570 seconds.
Info: speedup 0.957x faster
Benchmarking Bounce Back with 8 threads. 
Time = 0.000027 seconds.
Info: speedup 0.463x faster
Benchmarking CFL Calculation with 8 threads. 
Time = 0.000171 seconds.
Info: speedup 0.063x faster
```
And for sloshing:
`./build/bin/BenchmarkSPH -n 1,2,4,8 --case 2 --schedule static`
```
Benchmark  mode: strong scaling  Schedule type: static
Number of threads: 1 2 4 8 
threads= 1  N=6161  nx=67 ny=81
Benchmarking Interactions with 1 threads. 
Time = 0.012515 seconds.
Info: speedup 1.000x faster
Benchmarking Bounce Back with 1 threads. 
Time = 0.000014 seconds.
Info: speedup 1.000x faster
Benchmarking CFL Calculation with 1 threads. 
Time = 0.000018 seconds.
Info: speedup 1.000x faster
threads= 2  N=6161  nx=67 ny=81
Benchmarking Interactions with 2 threads. 
Time = 0.006876 seconds.
Info: speedup 1.820x faster
Benchmarking Bounce Back with 2 threads. 
Time = 0.000013 seconds.
Info: speedup 1.072x faster
Benchmarking CFL Calculation with 2 threads. 
Time = 0.000011 seconds.
Info: speedup 1.692x faster
threads= 4  N=6161  nx=67 ny=81
Benchmarking Interactions with 4 threads. 
Time = 0.003852 seconds.
Info: speedup 3.249x faster
Benchmarking Bounce Back with 4 threads. 
Time = 0.000006 seconds.
Info: speedup 2.378x faster
Benchmarking CFL Calculation with 4 threads. 
Time = 0.000008 seconds.
Info: speedup 2.250x faster
threads= 8  N=6161  nx=67 ny=81
Benchmarking Interactions with 8 threads. 
Time = 0.003056 seconds.
Info: speedup 4.096x faster
Benchmarking Bounce Back with 8 threads. 
Time = 0.000079 seconds.
Info: speedup 0.171x faster
Benchmarking CFL Calculation with 8 threads. 
Time = 0.000047 seconds.
Info: speedup 0.383x faster
```
`./build/bin/BenchmarkSPH -n 1,2,4,8 --case 2 --schedule guided`
```
Benchmark  mode: strong scaling  Schedule type: guided
Number of threads: 1 2 4 8 
threads= 1  N=6161  nx=67 ny=81
Benchmarking Interactions with 1 threads. 
Time = 0.011048 seconds.
Info: speedup 1.000x faster
Benchmarking Bounce Back with 1 threads. 
Time = 0.000012 seconds.
Info: speedup 1.000x faster
Benchmarking CFL Calculation with 1 threads. 
Time = 0.000018 seconds.
Info: speedup 1.000x faster
threads= 2  N=6161  nx=67 ny=81
Benchmarking Interactions with 2 threads. 
Time = 0.005416 seconds.
Info: speedup 2.040x faster
Benchmarking Bounce Back with 2 threads. 
Time = 0.000008 seconds.
Info: speedup 1.532x faster
Benchmarking CFL Calculation with 2 threads. 
Time = 0.000010 seconds.
Info: speedup 1.819x faster
threads= 4  N=6161  nx=67 ny=81
Benchmarking Interactions with 4 threads. 
Time = 0.003436 seconds.
Info: speedup 3.215x faster
Benchmarking Bounce Back with 4 threads. 
Time = 0.000006 seconds.
Info: speedup 2.223x faster
Benchmarking CFL Calculation with 4 threads. 
Time = 0.000010 seconds.
Info: speedup 1.748x faster
threads= 8  N=6161  nx=67 ny=81
Benchmarking Interactions with 8 threads. 
Time = 0.002334 seconds.
Info: speedup 4.733x faster
Benchmarking Bounce Back with 8 threads. 
Time = 0.000007 seconds.
Info: speedup 1.719x faster
Benchmarking CFL Calculation with 8 threads. 
Time = 0.000009 seconds.
Info: speedup 2.057x faster
```
`./build/bin/BenchmarkSPH -n 1,2,4,8 --case 2 --schedule dynamic`
```
Benchmark  mode: strong scaling  Schedule type: dynamic
Number of threads: 1 2 4 8 
threads= 1  N=6161  nx=67 ny=81
Benchmarking Interactions with 1 threads. 
Time = 0.012061 seconds.
Info: speedup 1.000x faster
Benchmarking Bounce Back with 1 threads. 
Time = 0.000047 seconds.
Info: speedup 1.000x faster
Benchmarking CFL Calculation with 1 threads. 
Time = 0.000041 seconds.
Info: speedup 1.000x faster
threads= 2  N=6161  nx=67 ny=81
Benchmarking Interactions with 2 threads. 
Time = 0.007704 seconds.
Info: speedup 1.565x faster
Benchmarking Bounce Back with 2 threads. 
Time = 0.000075 seconds.
Info: speedup 0.623x faster
Benchmarking CFL Calculation with 2 threads. 
Time = 0.000101 seconds.
Info: speedup 0.409x faster
threads= 4  N=6161  nx=67 ny=81
Benchmarking Interactions with 4 threads. 
Time = 0.008035 seconds.
Info: speedup 1.501x faster
Benchmarking Bounce Back with 4 threads. 
Time = 0.000078 seconds.
Info: speedup 0.600x faster
Benchmarking CFL Calculation with 4 threads. 
Time = 0.000083 seconds.
Info: speedup 0.497x faster
threads= 8  N=6161  nx=67 ny=81
Benchmarking Interactions with 8 threads. 
Time = 0.009666 seconds.
Info: speedup 1.248x faster
Benchmarking Bounce Back with 8 threads. 
Time = 0.000088 seconds.
Info: speedup 0.532x faster
Benchmarking CFL Calculation with 8 threads. 
Time = 0.000100 seconds.
Info: speedup 0.409x faster
```
Then I repeated all the tests with weak scaling:
`./build/bin/BenchmarkSPH -n 1,2,4,8 --case 1 --schedule static --weak`
```
Benchmark  mode: weak scaling  Schedule type: static
Number of threads: 1 2 4 8 
threads= 1  N=1581  nx=67 ny=67
Benchmarking Interactions with 1 threads. 
Time = 0.002917 seconds.
Info: speedup 1.000x faster
Benchmarking Bounce Back with 1 threads. 
Time = 0.000004 seconds.
Info: speedup 1.000x faster
Benchmarking CFL Calculation with 1 threads. 
Time = 0.000005 seconds.
Info: speedup 1.000x faster
threads= 2  N=3053  nx=95 ny=95
Benchmarking Interactions with 2 threads. 
Time = 0.003093 seconds.
Info: speedup 0.943x faster
Benchmarking Bounce Back with 2 threads. 
Time = 0.000005 seconds.
Info: speedup 0.754x faster
Benchmarking CFL Calculation with 2 threads. 
Time = 0.000007 seconds.
Info: speedup 0.765x faster
threads= 4  N=6161  nx=134 ny=134
Benchmarking Interactions with 4 threads. 
Time = 0.003314 seconds.
Info: speedup 0.880x faster
Benchmarking Bounce Back with 4 threads. 
Time = 0.000007 seconds.
Info: speedup 0.556x faster
Benchmarking CFL Calculation with 4 threads. 
Time = 0.000007 seconds.
Info: speedup 0.689x faster
threads= 8  N=12070  nx=189 ny=189
Benchmarking Interactions with 8 threads. 
Time = 0.005831 seconds.
Info: speedup 0.500x faster
Benchmarking Bounce Back with 8 threads. 
Time = 0.000012 seconds.
Info: speedup 0.339x faster
Benchmarking CFL Calculation with 8 threads. 
Time = 0.000011 seconds.
Info: speedup 0.454x faster
```
`./build/bin/BenchmarkSPH -n 1,2,4,8 --case 1 --schedule guided --weak`
```
Benchmark  mode: weak scaling  Schedule type: guided
Number of threads: 1 2 4 8 
threads= 1  N=1581  nx=67 ny=67
Benchmarking Interactions with 1 threads. 
Time = 0.002060 seconds.
Info: speedup 1.000x faster
Benchmarking Bounce Back with 1 threads. 
Time = 0.000006 seconds.
Info: speedup 1.000x faster
Benchmarking CFL Calculation with 1 threads. 
Time = 0.000005 seconds.
Info: speedup 1.000x faster
threads= 2  N=3053  nx=95 ny=95
Benchmarking Interactions with 2 threads. 
Time = 0.002501 seconds.
Info: speedup 0.824x faster
Benchmarking Bounce Back with 2 threads. 
Time = 0.000007 seconds.
Info: speedup 0.893x faster
Benchmarking CFL Calculation with 2 threads. 
Time = 0.000007 seconds.
Info: speedup 0.759x faster
threads= 4  N=6161  nx=134 ny=134
Benchmarking Interactions with 4 threads. 
Time = 0.003429 seconds.
Info: speedup 0.601x faster
Benchmarking Bounce Back with 4 threads. 
Time = 0.000010 seconds.
Info: speedup 0.626x faster
Benchmarking CFL Calculation with 4 threads. 
Time = 0.000009 seconds.
Info: speedup 0.537x faster
threads= 8  N=12070  nx=189 ny=189
Benchmarking Interactions with 8 threads. 
Time = 0.004721 seconds.
Info: speedup 0.436x faster
Benchmarking Bounce Back with 8 threads. 
Time = 0.000012 seconds.
Info: speedup 0.520x faster
Benchmarking CFL Calculation with 8 threads. 
Time = 0.000015 seconds.
Info: speedup 0.343x faster
```
`./build/bin/BenchmarkSPH -n 1,2,4,8 --case 1 --schedule dynamic --weak`
```
Benchmark  mode: weak scaling  Schedule type: dynamic
Number of threads: 1 2 4 8 
threads= 1  N=1581  nx=67 ny=67
Benchmarking Interactions with 1 threads. 
Time = 0.003856 seconds.
Info: speedup 1.000x faster
Benchmarking Bounce Back with 1 threads. 
Time = 0.000012 seconds.
Info: speedup 1.000x faster
Benchmarking CFL Calculation with 1 threads. 
Time = 0.000011 seconds.
Info: speedup 1.000x faster
threads= 2  N=3053  nx=95 ny=95
Benchmarking Interactions with 2 threads. 
Time = 0.003608 seconds.
Info: speedup 1.069x faster
Benchmarking Bounce Back with 2 threads. 
Time = 0.000029 seconds.
Info: speedup 0.436x faster
Benchmarking CFL Calculation with 2 threads. 
Time = 0.000027 seconds.
Info: speedup 0.399x faster
threads= 4  N=6161  nx=134 ny=134
Benchmarking Interactions with 4 threads. 
Time = 0.011673 seconds.
Info: speedup 0.330x faster
Benchmarking Bounce Back with 4 threads. 
Time = 0.000102 seconds.
Info: speedup 0.122x faster
Benchmarking CFL Calculation with 4 threads. 
Time = 0.000124 seconds.
Info: speedup 0.086x faster
threads= 8  N=12070  nx=189 ny=189
Benchmarking Interactions with 8 threads. 
Time = 0.019330 seconds.
Info: speedup 0.200x faster
Benchmarking Bounce Back with 8 threads. 
Time = 0.000172 seconds.
Info: speedup 0.073x faster
Benchmarking CFL Calculation with 8 threads. 
Time = 0.000184 seconds.
Info: speedup 0.058x faster
```
`./build/bin/BenchmarkSPH -n 1,2,4,8 --case 2 --schedule static --weak`
```
Benchmark  mode: weak scaling  Schedule type: static
Number of threads: 1 2 4 8 
threads= 1  N=6161  nx=67 ny=81
Benchmarking Interactions with 1 threads. 
Time = 0.012226 seconds.
Info: speedup 1.000x faster
Benchmarking Bounce Back with 1 threads. 
Time = 0.000014 seconds.
Info: speedup 1.000x faster
Benchmarking CFL Calculation with 1 threads. 
Time = 0.000033 seconds.
Info: speedup 1.000x faster
threads= 2  N=12070  nx=95 ny=114
Benchmarking Interactions with 2 threads. 
Time = 0.012488 seconds.
Info: speedup 0.979x faster
Benchmarking Bounce Back with 2 threads. 
Time = 0.000021 seconds.
Info: speedup 0.650x faster
Benchmarking CFL Calculation with 2 threads. 
Time = 0.000035 seconds.
Info: speedup 0.948x faster
threads= 4  N=24321  nx=134 ny=161
Benchmarking Interactions with 4 threads. 
Time = 0.013812 seconds.
Info: speedup 0.885x faster
Benchmarking Bounce Back with 4 threads. 
Time = 0.000021 seconds.
Info: speedup 0.677x faster
Benchmarking CFL Calculation with 4 threads. 
Time = 0.000036 seconds.
Info: speedup 0.909x faster
threads= 8  N=48110  nx=189 ny=227
Benchmarking Interactions with 8 threads. 
Time = 0.018574 seconds.
Info: speedup 0.658x faster
Benchmarking Bounce Back with 8 threads. 
Time = 0.000025 seconds.
Info: speedup 0.553x faster
Benchmarking CFL Calculation with 8 threads. 
Time = 0.000038 seconds.
Info: speedup 0.867x faster
```
`./build/bin/BenchmarkSPH -n 1,2,4,8 --case 2 --schedule guided --weak`
```
Benchmark  mode: weak scaling  Schedule type: guided
Number of threads: 1 2 4 8 
threads= 1  N=6161  nx=67 ny=81
Benchmarking Interactions with 1 threads. 
Time = 0.009861 seconds.
Info: speedup 1.000x faster
Benchmarking Bounce Back with 1 threads. 
Time = 0.000019 seconds.
Info: speedup 1.000x faster
Benchmarking CFL Calculation with 1 threads. 
Time = 0.000019 seconds.
Info: speedup 1.000x faster
threads= 2  N=12070  nx=95 ny=114
Benchmarking Interactions with 2 threads. 
Time = 0.013807 seconds.
Info: speedup 0.714x faster
Benchmarking Bounce Back with 2 threads. 
Time = 0.000014 seconds.
Info: speedup 1.379x faster
Benchmarking CFL Calculation with 2 threads. 
Time = 0.000021 seconds.
Info: speedup 0.898x faster
threads= 4  N=24321  nx=134 ny=161
Benchmarking Interactions with 4 threads. 
Time = 0.015324 seconds.
Info: speedup 0.644x faster
Benchmarking Bounce Back with 4 threads. 
Time = 0.000022 seconds.
Info: speedup 0.863x faster
Benchmarking CFL Calculation with 4 threads. 
Time = 0.000036 seconds.
Info: speedup 0.521x faster
threads= 8  N=48110  nx=189 ny=227
Benchmarking Interactions with 8 threads. 
Time = 0.014988 seconds.
Info: speedup 0.658x faster
Benchmarking Bounce Back with 8 threads. 
Time = 0.000023 seconds.
Info: speedup 0.824x faster
Benchmarking CFL Calculation with 8 threads. 
Time = 0.000035 seconds.
Info: speedup 0.541x faster
```
`./build/bin/BenchmarkSPH -n 1,2,4,8 --case 2 --schedule dynamic --weak`
```
Benchmark  mode: weak scaling  Schedule type: dynamic
Number of threads: 1 2 4 8 
threads= 1  N=6161  nx=67 ny=81
Benchmarking Interactions with 1 threads. 
Time = 0.011329 seconds.
Info: speedup 1.000x faster
Benchmarking Bounce Back with 1 threads. 
Time = 0.000075 seconds.
Info: speedup 1.000x faster
Benchmarking CFL Calculation with 1 threads. 
Time = 0.000052 seconds.
Info: speedup 1.000x faster
threads= 2  N=12070  nx=95 ny=114
Benchmarking Interactions with 2 threads. 
Time = 0.015324 seconds.
Info: speedup 0.739x faster
Benchmarking Bounce Back with 2 threads. 
Time = 0.000135 seconds.
Info: speedup 0.556x faster
Benchmarking CFL Calculation with 2 threads. 
Time = 0.000227 seconds.
Info: speedup 0.228x faster
threads= 4  N=24321  nx=134 ny=161
Benchmarking Interactions with 4 threads. 
Time = 0.032675 seconds.
Info: speedup 0.347x faster
Benchmarking Bounce Back with 4 threads. 
Time = 0.000319 seconds.
Info: speedup 0.235x faster
Benchmarking CFL Calculation with 4 threads. 
Time = 0.000506 seconds.
Info: speedup 0.102x faster
threads= 8  N=48110  nx=189 ny=227
Benchmarking Interactions with 8 threads. 
Time = 0.071905 seconds.
Info: speedup 0.158x faster
Benchmarking Bounce Back with 8 threads. 
Time = 0.000696 seconds.
Info: speedup 0.108x faster
Benchmarking CFL Calculation with 8 threads. 
Time = 0.000835 seconds.
Info: speedup 0.062x faster
```
## Strong Scaling
Using strong scaling for the dam break case the fastest speed up is for computing the interactions using guided scheduler with 4 threads with a 3.64x speedup over the single threaded performance. The bounce back and CFL calculations rarely sees noticeable speedups though the CFL calculation does run slightly faster using 2 threads with a static scheduler. In most cases the overhead from running those functions on multiple threads is not worth it and results in a slower speed, meaning that they should be left single threaded for optimal performance.

For sloshing interactions, the biggest speedup is for computing the interactions with a 4.73x speedup over singlethreaded performance when using 8 threads with guided scheduling. The bounce back and CFL calculation functions sometimes see speedups at 2 or 4 threads but anything more than that ends up hurting performance.

## Weak Scaling
Using weak scaling the goal is to keep the time as constant as possible with increased thread counts. For the interactions function, the CFL and bounce back functions have poor performance. The overhead of running them multithreaded is not worth it. Computing the interactions using static scaling for the dam break case goes from around 3 ms at 1 thread to around 6 ms at 8 threads making it roughly 50% efficient. However running it with 2 threads with static scheduling yields much better performance making it the optimum choice for this case.

Static and guided scheduling seem to be the best choices for this program. However overall guided scheduling with strong scaling seems to be the best choice since it provides the biggest speedup to the slowest part of the program.

### Section 5
For the ensemble simulation I ran `mpirun -np 6 ./build/bin/EnsemberSPH -A "0.04,0.05,0.06" -f "0.65,0.75,0.85" -p 0.5 -i 0.01 -d 0.05`
To plot the velocity histories I used `python .\plot_timehist.py .\velocity_history.csv` (I just moved both files into the same folder for the plot and then moved the image into the correct directory manually)