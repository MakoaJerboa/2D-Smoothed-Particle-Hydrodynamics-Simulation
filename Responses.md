### Section 1.2
For now I've used floats to store a lot of data relating to particles. Floats are less computationally expensive than doubles however they also offer less precision. To alleviate this somewhat, I've used aliasing which should make switching to doubles later relatively painless if it ends up being necessary.

I've stored the properites of each partice in a structure of arrays layout. This should make it easy to iterate through properties for a given number of particles and should make counts and sorting easier later on.

I've used consts to create read only views of my arrays to improve safety. If a certain part of the code shouldn't change values then this method will ensure it can't and will cause an error at compile time if it does which will make debugging easier.

I've also set up the basis for IDs since it would possibly be useful for debugging. However it isn't required so I may just remove them if they end up being a pain later.