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